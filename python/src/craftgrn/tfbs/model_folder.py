"""Train and store your models: one store folder per TF (model + checks + held-out results + summary row), and a
summary table (same as R model_folder.R).

Checks: (a) enough data, (b) beats a random TF, (c) same genome / data type, (d) ready-made model's held-out score.
"""

from __future__ import annotations

import contextlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from craftgrn.core.object import LABEL_ASSAYS, CraftGRN
from craftgrn.core.resources import shared_path
from craftgrn.tfbs import store
from craftgrn.tfbs.registry import read_model
from craftgrn.tfbs.tf_names import label_name
from craftgrn.tfbs.train import TrainingConfig, _hash_order, _train_one

MIN_REGIONS = 50
MIN_PAIRED = 6  # with 5 paired units the smallest exact two-sided p is 0.0625

SUMMARY_COLS = [
    "tf", "model", "status", "input", "training_samples", "training_cell_types", "n_bound", "n_unbound", "evaluation",
    "n_held_out", "tf_specific_auroc", "tf_specific_auprc", "random_tf", "random_tf_specific_auroc",
    "random_tf_specific_auprc", "enough_data", "beats_random_tf", "beats_random_tf_p", "same_genome_input",
    "ready_made_evaluation", "ready_made_n_held_out", "ready_made_tf_specific_auroc",
    "ready_made_tf_specific_auprc", "reason",
]  # fmt: skip
CHECKS = ["enough data", "beats random TF", "same genome and data type", "ready-made model"]


def wilcox_exact(d: Any) -> float:
    """Exact two-sided Wilcoxon signed-rank p (zeros dropped, mid-ranks for ties); same algorithm in R."""
    x = np.asarray(d, np.float64)
    x = x[~np.isnan(x) & (x != 0)]
    if not len(x):
        return float("nan")
    r2 = np.rint(2 * pd.Series(np.abs(x)).rank(method="average").to_numpy()).astype(np.int64)
    w = int(r2[x > 0].sum())
    dp = np.zeros(int(r2.sum()) + 1)
    dp[0] = 1.0
    for k in r2:
        sh = np.r_[np.zeros(k), dp[: len(dp) - k]]
        dp = 0.5 * dp + 0.5 * sh
    lo, hi = float(dp[: w + 1].sum()), float(dp[w:].sum())
    return min(1.0, 2 * min(lo, hi))


def _partners(md: pd.DataFrame, tf: str) -> dict[str, str | None]:
    """Partner TF per training sample of tf: another TF with training_label peaks in the same sample (sha256 order)."""
    lab = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "training_label")]
    out: dict[str, str | None] = {}
    for sid in sorted(set(lab.sample_id[lab.tf.str.upper() == tf.upper()])):
        o = sorted(set(lab.tf[(lab.sample_id == sid) & (lab.tf.str.upper() != tf.upper())]))
        out[sid] = o[int(_hash_order([f"{sid}|{tf}|{t}" for t in o])[0])] if o else None
    return out


def _ready_made(genome: str, tf: str, input: str) -> pd.DataFrame:
    t = pd.read_csv(shared_path("models", f"heldout_{genome}.tsv"), sep="\t", dtype=str, keep_default_na=False)
    return t[(t.tf.str.upper() == tf.upper()) & (t.input == input)]


def _med(x: pd.Series) -> float:
    v = pd.to_numeric(x, errors="coerce").dropna()
    return float(np.median(v)) if len(v) else float("nan")


def _check_random(ho: pd.DataFrame, n_tfs: int) -> tuple[str, float]:
    if "random_tf" not in ho or ho.random_tf.isna().all():
        why = "only one TF in the training data" if n_tfs < 2 else "no other TF in the same samples"
        return f"not possible ({why})", float("nan")
    d = (ho.tf_specific_auprc - ho.random_tf_specific_auprc).dropna().to_numpy()
    if len(d) < MIN_PAIRED:
        return f"n too small (n = {len(d)}; needs {MIN_PAIRED})", float("nan")
    p = wilcox_exact(d)
    ok = not np.isnan(p) and p < 0.05 and float(np.median(d)) > 0
    return ("yes" if ok else "no"), p


def _sig6(v: Any) -> Any:
    return float(f"{v:.6g}") if isinstance(v, float) and not np.isnan(v) else v


def _write_tsv(x: pd.DataFrame, path: Path) -> None:
    """Numbers to 6 significant digits, so R and Python write the same text."""
    x = x.copy()
    for c in x.columns:
        if pd.api.types.is_float_dtype(x[c]) or x[c].dtype == object:
            x[c] = x[c].map(_sig6)
    x.to_csv(path, sep="\t", index=False, na_rep="")


def _one(
    obj: CraftGRN, tf: str, name: str, cfg: TrainingConfig, input: str | None, motif: Any, evaluate: bool,
    fasta: str | None, overwrite: bool, n_tfs: int, single: bool,
) -> dict[str, Any]:  # fmt: skip
    with contextlib.suppress(ValueError):  # the TF's name in your metadata (when you gave another name of it)
        tf = label_name(obj.metadata, tf, obj.genome)
    s: dict[str, Any] = dict.fromkeys(SUMMARY_COLS)
    s["tf"], s["model"] = tf, ""
    checks = pd.DataFrame({"check": CHECKS, "result": [None] * 4, "detail": [""] * 4})
    try:
        model, key, rows, nb, nu = _train_one(
            obj, tf, cfg, input, motif, evaluate, fasta, _partners(obj.metadata, tf), MIN_REGIONS
        )
    except (ValueError, KeyError, RuntimeError, OSError) as e:
        if single:
            raise
        s["status"], s["reason"] = "error", str(e.args[0]) if e.args else str(e)
        return s
    s.update(
        input=key, training_samples=len(rows), training_cell_types=len({r.cell_type for r in rows}), n_bound=nb,
        n_unbound=nu,
    )  # fmt: skip
    enough = nb >= MIN_REGIONS and nu >= MIN_REGIONS
    s["enough_data"] = "yes" if enough else "no"
    checks.loc[0, ["result", "detail"]] = [
        s["enough_data"], f"{nb} bound and {nu} unbound regions (needs {MIN_REGIONS} of each)",
    ]  # fmt: skip
    rm = _ready_made(obj.genome, tf, key)
    if len(rm):
        r = rm.iloc[0]
        s.update(
            ready_made_evaluation=r.evaluation, ready_made_n_held_out=int(r.n_held_out),
            ready_made_tf_specific_auroc=float(r.tf_specific_auroc),
            ready_made_tf_specific_auprc=float(r.tf_specific_auprc),
        )  # fmt: skip
        checks.loc[3, ["result", "detail"]] = [
            "shown",
            f"ready-made {key} model: TF-specific AUPRC {r.tf_specific_auprc}, AUROC {r.tf_specific_auroc} "
            f"({r.evaluation}, n = {r.n_held_out}); not compared",
        ]
    else:
        checks.loc[3, ["result", "detail"]] = ["none", "no ready-made model for this TF and data type"]
    if not enough or model is None:
        s["status"], s["reason"] = "no model", f"not enough data: {checks.detail[0]}; nothing stored"
        if single:
            raise ValueError(f"{tf}: {s['reason']}")
        return s
    full = store.full_name(tf, name)
    ho_list = model.card.get("held_out")
    ho = pd.DataFrame(ho_list) if ho_list else None
    if ho is not None:
        s.update(
            evaluation=ho.evaluation.iloc[0], n_held_out=len(ho), tf_specific_auroc=_med(ho.tf_specific_auroc),
            tf_specific_auprc=_med(ho.tf_specific_auprc),
        )  # fmt: skip
        if "random_tf" in ho:
            s["random_tf"] = ",".join(sorted(set(ho.random_tf.dropna()))) or None
            s["random_tf_specific_auroc"] = _med(ho.random_tf_specific_auroc)
            s["random_tf_specific_auprc"] = _med(ho.random_tf_specific_auprc)
        res, p = _check_random(ho, n_tfs)
        s["beats_random_tf"], s["beats_random_tf_p"] = res, p
        checks.loc[1, ["result", "detail"]] = [
            res,
            f"TF-specific AUPRC on held-out data, own TF vs random TF ({s['random_tf'] or 'none'}); exact two-sided "
            f"Wilcoxon signed-rank" + ("" if np.isnan(p) else f", p = {p:.3g}"),
        ]
    else:
        s["beats_random_tf"] = "not run (evaluate = FALSE)"
        checks.loc[1, "result"] = s["beats_random_tf"]
    model.card["name"] = full
    model.card["held_out_auprc"] = _sig6(s["tf_specific_auprc"]) if ho is not None else None
    s["model"], s["status"] = full, "trained"
    if s["beats_random_tf"] == "no":
        s["reason"] = "check failed: does not beat the random TF"

    def save(d: Path) -> None:
        model.write(d)
        try:
            read_model(d, genome=obj.genome, input=key)
            s["same_genome_input"] = "yes"
            detail = f"{obj.genome}, {key}; every training sample has this data type"
        except ValueError as e:
            s["same_genome_input"], detail = "no", str(e)
        checks.loc[2, ["result", "detail"]] = [s["same_genome_input"], detail]
        _write_tsv(checks, d / "checks.tsv")
        if ho is not None:
            _write_tsv(ho, d / "held_out.tsv")
        _write_tsv(_frame([s]), d / "summary.tsv")

    store.write(save, obj.genome, full, overwrite)
    return s


def _frame(rows: list[dict[str, Any]]) -> pd.DataFrame:
    summary = pd.DataFrame(rows, columns=SUMMARY_COLS)
    for c in ("training_samples", "training_cell_types", "n_bound", "n_unbound", "n_held_out",
              "ready_made_n_held_out"):  # fmt: skip
        summary[c] = summary[c].astype("Int64")
    return summary


def train_store(
    obj: CraftGRN, tfs: list[str], name: str, cfg: TrainingConfig, input: str | None, motif: Any, evaluate: bool,
    fasta: str | None, overwrite: bool,
) -> pd.DataFrame:  # fmt: skip
    store.check_name(name)
    tfs = list(dict.fromkeys(str(t) for t in tfs))
    if motif is not None and len(tfs) > 1 and not isinstance(motif, dict):
        raise ValueError("with several TFs, give motif as a dict keyed by TF, for example {'GATA1': [...]}")
    md = obj.metadata
    if not overwrite:  # stop before any training when a name is taken
        for tf in tfs:
            with contextlib.suppress(ValueError):
                tf = label_name(md, tf, obj.genome)
            old = store.find(obj.genome, store.full_name(tf, name))
            if old is not None:
                raise ValueError(f"a model named {old.name} already exists; choose another name or set overwrite=True")
    lab = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "training_label")]
    n_tfs = lab.tf.str.upper().nunique()
    rows = [
        _one(
            obj,
            tf,
            name,
            cfg,
            input,
            motif.get(tf) if isinstance(motif, dict) else motif,
            evaluate,
            fasta,
            overwrite,
            n_tfs,
            len(tfs) == 1,
        )  # fmt: skip
        for tf in tfs
    ]
    return _frame(rows)

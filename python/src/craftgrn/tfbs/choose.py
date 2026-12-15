"""Which model scores a TF (same rules as R choose.R).

Candidates per TF and input: the ready-made model ("craftgrn"), AlphaGenome 2 ("alphagenome", only with a key) and
the models in your model store. The auto pick scores every candidate on your evaluation rows when you have them
(highest TF-specific AUPRC wins); otherwise each candidate's stored held-out TF-specific AUPRC decides ("different
tests"). AlphaGenome's stored score is the median TF-specific AUPRC over the cell lines of our test data that are not
in AlphaGenome's own training (shared/models/alphagenome_<genome>.tsv, written by dev/alphagenome_heldout.py); it is
shown and it orders AlphaGenome against your own models. It never decides AlphaGenome against the ready-made model:
that was decided on the SAME held-out cell lines (a "default" line beat the model there and stays just above it, a
"fallback" line stays below it), and the two stored medians come from different cell lines, so they are not a
like-for-like comparison. The motif fallback is used only when there is no candidate.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from craftgrn.core import metadata
from craftgrn.core.genome import check_genome
from craftgrn.core.resources import shared_path
from craftgrn.tfbs import store
from craftgrn.tfbs.registry import (
    CUTOFF_COLUMNS,
    INPUT_KEYS,
    KINDS,
    TFBSModel,
    alphagenome_lines,
    read_model,
    registry,
)

TIER_NUM = {"A": 1, "B": 2, "C": 3, "F": 4}
AG_TEST = "held-out cell lines (not in AlphaGenome training)"
AG_NOT_PAIRED = "not the cell lines the ready-made model was tested on"
PRIORITY = {"alphagenome default": 0, "craftgrn": 1, "user": 2, "alphagenome fallback": 3, "fallback": 4}


@dataclass
class Candidate:
    name: str  # "craftgrn", "alphagenome", "fallback" or your model's name
    kind: str  # "craftgrn", "alphagenome", "user" or "fallback"
    priority: int
    auprc: float = float("nan")  # stored held-out TF-specific AUPRC
    test: str = ""  # where `auprc` comes from
    line: pd.Series | None = None  # registry line (craftgrn / fallback) or AlphaGenome line
    how: str = "native"  # craftgrn: 'native', 'partial' or 'subset'
    path: Path | None = None  # your model's folder
    model: TFBSModel | None = None
    card: dict[str, Any] | None = None  # your model's card


@lru_cache(maxsize=4)
def heldout(genome: str) -> dict[tuple[str, str], tuple[float, str, int]]:
    """Ready-made models' held-out TF-specific AUPRC by (TF upper, input): (AUPRC, test, n held out)."""
    t = pd.read_csv(shared_path("models", f"heldout_{genome}.tsv"), sep="\t", dtype=str, keep_default_na=False)
    return {
        (tf.upper(), i): (float(a) if a not in ("", "NA") else float("nan"), ev, int(n) if n.isdigit() else 0)
        for tf, i, a, ev, n in zip(t.tf, t.input, t.tf_specific_auprc, t.evaluation, t.n_held_out)
    }


def _nan(x: Any) -> float:
    try:
        return float(x) if x is not None else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def ag_score(al: pd.Series, cg_auprc: float, has_model: bool) -> tuple[float, str]:
    """AlphaGenome's held-out TF-specific AUPRC and the test it comes from.

    Its stored score (heldout_auprc, median over the held-out cell lines that are not in AlphaGenome's training)
    when the line has one; otherwise its place by kind, as before any score was stored. Those cell lines are not the
    ones the ready-made model was tested on, so the two scores are not a like-for-like comparison (paired_place()).
    """
    a = _nan(al.get("heldout_auprc"))
    if not np.isnan(a):
        n = str(al.get("heldout_n") or "")
        return a, f"{AG_TEST} (n = {n}; {AG_NOT_PAIRED})" if n.isdigit() else AG_TEST
    if al.use == "default" and has_model:
        return cg_auprc, "beat the ready-made model (no stored score)"
    return float("nan"), "no stored score"


def paired_place(cands: list[Candidate]) -> list[Candidate]:
    """Keep AlphaGenome's place against the ready-made model: a 'default' line above it, a 'fallback' line below it.

    That place was decided on the SAME held-out cell lines (AlphaGenome scored on the model's own test folds). The
    stored scores are medians over different cell lines, often very few of them, so they order AlphaGenome against
    your own models, where there is no such paired test, but never move this pair.
    """
    ag = next((c for c in cands if c.kind == "alphagenome"), None)
    cg = next((c for c in cands if c.kind == "craftgrn"), None)
    if ag is None or cg is None:
        return cands
    default = ag.priority == PRIORITY["alphagenome default"]
    if default == (cands.index(ag) < cands.index(cg)):
        return cands
    out = [c for c in cands if c is not ag]
    i = out.index(cg)
    out.insert(i if default else i + 1, ag)
    return out


def order(cands: list[Candidate]) -> list[Candidate]:
    """Best first: candidates with a score by score (high first), then the rest; ties by priority, then name.

    AlphaGenome keeps its paired place against the ready-made model (paired_place()).
    """
    out = sorted(
        cands,
        key=lambda c: (np.isnan(c.auprc), 0.0 if np.isnan(c.auprc) else -c.auprc, c.priority, c.name.encode()),
    )
    return paired_place(out)


def ready_made(genome: str, tf: str, input: str, with_key: bool, resolve: Any) -> list[Candidate]:
    """craftgrn / alphagenome / fallback candidates of a TF for one input (`resolve` = predict.resolve)."""
    out: list[Candidate] = []
    hit = resolve(genome, tf, input)
    cg_auprc = float("nan")
    if hit is not None and hit[0].kind == "model":
        ho = heldout(genome).get((tf.upper(), hit[0].input))
        cg_auprc = ho[0] if ho else float("nan")
        test = f"{ho[1]} (n = {ho[2]})" if ho else ""
        out.append(Candidate("craftgrn", "craftgrn", PRIORITY["craftgrn"], cg_auprc, test, hit[0], hit[1]))
    elif hit is not None:
        out.append(Candidate("fallback", "fallback", PRIORITY["fallback"], line=hit[0], how="fallback"))
    a = alphagenome_lines(genome)
    a = a[(a.tf.str.upper() == tf.upper()) & (a.input == input)]
    if with_key and len(a):
        al = a.iloc[0]
        has_model = bool(out) and out[0].kind == "craftgrn"
        if al.use == "default" or not has_model:
            auprc, test = ag_score(al, cg_auprc, has_model)
            prio = PRIORITY["alphagenome default" if al.use == "default" and has_model else "alphagenome fallback"]
            out.append(Candidate("alphagenome", "alphagenome", prio, auprc, test, al))
    return out


def user_candidates(genome: str, tf: str) -> list[Candidate]:
    """Your stored models of a TF (any input)."""
    out = []
    for name, card in store.stored_cards(genome).items():
        if str(card.get("tf", "")).upper() != tf.upper():
            continue
        out.append(
            Candidate(
                name,
                "user",
                PRIORITY["user"],
                _nan(card.get("held_out_auprc")),
                _user_test(card),
                path=store.stored(genome)[name],
                card=card,
            )  # fmt: skip
        )
    return out


def _user_test(card: dict[str, Any]) -> str:
    ho = card.get("held_out") or []
    return f"{ho[0]['evaluation']} (n = {len(ho)})" if ho else ""


def fits(card: dict[str, Any], sr: Any, fasta: Any) -> bool:
    """A model fits a sample when the sample has the data types it reads, and a FASTA when it uses the motif."""
    feats = set(card["features"])
    have = {f for f, v in (("f_atac", sr.atac), ("f_k27", sr.k27)) if v is not None}
    if not ({"f_atac", "f_k27"} & feats) <= have:
        return False
    return not ({"f_pwm", "f_dn"} & feats and fasta is None)


def load(c: Candidate, genome: str) -> TFBSModel:
    if c.model is None:
        assert c.path is not None
        c.model = read_model(c.path, genome=genome)
        c.model.card.setdefault("name", c.name)
    return c.model


def _paired_place_rows(g: pd.DataFrame) -> list[Any]:
    """Row order of one TF and data type, with AlphaGenome kept in its paired place (paired_place())."""
    idx = list(g.index)
    ag = [i for i in idx if g._kind[i] == "AlphaGenome 2"]
    cg = [i for i in idx if g.model[i] == "craftgrn"]
    if not ag or not cg:
        return idx
    default = g._prio[ag[0]] == PRIORITY["alphagenome default"]
    if default == (idx.index(ag[0]) < idx.index(cg[0])):
        return idx
    idx.remove(ag[0])
    i = idx.index(cg[0])
    idx.insert(i if default else i + 1, ag[0])
    return idx


def list_tfbs_models(genome: str, input: str | None = None, tfs: list[str] | None = None) -> pd.DataFrame:
    """List the models that can score each TF.

    Shows, for each transcription factor (TF) and data type, every model that can score it: the ready-made CraftGRN
    model (``"craftgrn"``), AlphaGenome 2 (``"alphagenome"``, used only with an AlphaGenome API key), your own models
    (made with :func:`train_local_tfbs_model`) and the simple motif score used when there is no model
    (``"fallback"``). Within each TF and data type the rows are sorted best first by their held-out score, and the
    model :func:`predict_tfbs` picks by itself is marked in ``auto_pick``. Nothing is downloaded.

    Parameters
    ----------
    genome : str
        ``"hg38"`` (human) or ``"mm10"`` (mouse).
    input : str or None, default None
        Show only one data type: ``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``. None shows all.
    tfs : list of str or None, default None
        Show only these TFs, for example ``["CTCF", "GATA1"]``. None shows all.

    Returns
    -------
    pandas.DataFrame
        One row per TF, data type and model. Columns:

        * tf, input: the TF and the data type;
        * model: ``"craftgrn"``, ``"alphagenome"``, ``"fallback"`` or the name of your model;
        * training_tier: how much training data the model had: 1 = 3 or more cell types, 2 = 2, 3 = 1, 4 = no
          training (fallback); empty for AlphaGenome;
        * held_out_auprc: the TF-specific AUPRC on data the model was not trained on (0.5 = no better than how open
          the regions are; higher is better). Empty when there is none;
        * held_out_test: how that score was measured (for example ``"held-out cell lines (n = 5)"``). Scores from
          different tests are not strictly comparable: AlphaGenome's score comes from other cell lines than the
          ready-made model's, and whether AlphaGenome or the ready-made model is used was decided on the same
          cell lines for both, not by these two numbers;
        * auto_pick: True for the model :func:`predict_tfbs` uses when you do not choose one and give no
          AlphaGenome key. With a key, an ``"alphagenome"`` row ranked above it is used instead. When your metadata
          has evaluation rows for the TF, :func:`predict_tfbs` tests the models on them and may pick another one;
        * features: what the model looks at (f_atac / f_k27 = peak signal, f_pwm = known DNA motif, f_dn = motif
          learned from the data);
        * cutoff_p50, cutoff_p60, cutoff_p70: the binding_score cutoffs that :func:`predict_tfbs` uses for
          target_precision 0.5, 0.6 and 0.7 (empty = no cutoff; cutoff_note says why);
        * bytes: download size of a ready-made model.

    Examples
    --------
    >>> import craftgrn as cg
    >>> models = cg.list_tfbs_models("hg38", "ATAC", tfs=["CTCF"])
    >>> best = models.iloc[0]
    >>> best.tf, best.model, bool(best.auto_pick)
    ('CTCF', 'craftgrn', True)
    """
    g = check_genome(genome)
    if input is not None and input not in INPUT_KEYS:
        raise ValueError(f"input must be one of {INPUT_KEYS}")
    reg = registry(g)
    ag = alphagenome_lines(g)
    want = {t.upper() for t in tfs} if tfs else None
    ho = heldout(g)
    rows: list[dict[str, Any]] = []
    cols = ["features", *CUTOFF_COLUMNS.values(), "cutoff_note"]

    def base(tf: str, i: str, model: str, kind: str, tier: Any, auprc: float, test: str, prio: int) -> dict[str, Any]:
        return {"tf": tf, "input": i, "model": model, "_kind": kind, "training_tier": tier, "held_out_auprc": auprc,
                "held_out_test": test, "_prio": prio}  # fmt: skip

    for _, e in reg.iterrows():
        if (want is not None and e.tf.upper() not in want) or (input is not None and e.input != input):
            continue
        if e.kind == "model":
            h = ho.get((e.tf.upper(), e.input))
            r = base(e.tf, e.input, "craftgrn", KINDS[e.kind], TIER_NUM.get(e.tier), h[0] if h else float("nan"),
                     f"{h[1]} (n = {h[2]})" if h else "", PRIORITY["craftgrn"])  # fmt: skip
        else:
            r = base(e.tf, e.input, "fallback", KINDS[e.kind], 4, float("nan"), "", PRIORITY["fallback"])
        r.update({c: e[c] for c in cols}, bytes=int(e.bytes))
        rows.append(r)
    has_model = {(r["tf"].upper(), r["input"]): r["held_out_auprc"] for r in rows if r["model"] == "craftgrn"}
    for _, a in ag.iterrows():
        if (want is not None and a.tf.upper() not in want) or (input is not None and a.input != input):
            continue
        k = (a.tf.upper(), a.input)
        default = a.use == "default" and k in has_model
        auprc, test = ag_score(a, has_model.get(k, float("nan")), k in has_model)
        r = base(a.tf, a.input, "alphagenome", "AlphaGenome 2", pd.NA, auprc, test,
                 PRIORITY["alphagenome default" if default else "alphagenome fallback"])  # fmt: skip
        r.update({c: a[c] for c in CUTOFF_COLUMNS.values()}, features="", cutoff_note=a.cutoff_note, bytes=0)
        rows.append(r)
    for name, card in store.stored_cards(g).items():
        i = str(card["input"]).replace(" + ", "+")
        if (want is not None and str(card["tf"]).upper() not in want) or (input is not None and i != input):
            continue
        nct = len(card.get("training_cell_types") or [])
        r = base(card["tf"], i, name, "your model", 1 if nct >= 3 else (2 if nct == 2 else 3),
                 _nan(card.get("held_out_auprc")), _user_test(card), PRIORITY["user"])  # fmt: skip
        r.update({c: _nan(card.get(c)) for c in CUTOFF_COLUMNS.values()}, features=";".join(card["features"]),
                 cutoff_note="" if any(card.get(c) for c in CUTOFF_COLUMNS.values()) else "your model has no cutoff",
                 bytes=0)  # fmt: skip
        rows.append(r)
    out_cols = ["tf", "input", "model", "training_tier", "held_out_auprc", "held_out_test", "auto_pick", "features",
                *CUTOFF_COLUMNS.values(), "cutoff_note", "bytes"]  # fmt: skip
    if not rows:
        return pd.DataFrame(columns=out_cols)
    d = pd.DataFrame(rows)
    d["_tfu"] = d.tf.str.upper()
    d["_ii"] = d.input.map({k: n for n, k in enumerate(INPUT_KEYS)})
    d["_na"] = d.held_out_auprc.isna()
    d["_neg"] = -d.held_out_auprc.fillna(0.0)
    d["_nm"] = d.model.map(lambda x: x.encode())
    d = d.sort_values(["_tfu", "_ii", "_na", "_neg", "_prio", "_nm"], kind="stable")
    d = d.loc[[i for _, g in d.groupby(["_tfu", "_ii"], sort=False) for i in _paired_place_rows(g)]]
    keyless = d._kind != "AlphaGenome 2"
    first = d[keyless].groupby(["_tfu", "input"], sort=False).head(1).index
    d["auto_pick"] = d.index.isin(first)
    d["training_tier"] = d.training_tier.astype("Int64")
    d["bytes"] = d.bytes.astype(np.int64)
    return d[out_cols].reset_index(drop=True)


def resolve_user(spec: Any, genome: str) -> Candidate | str:
    """A model you named: 'craftgrn', 'alphagenome', the name of a stored model, a model folder or a model.
    Returns the Candidate (stored model / folder), or the string 'craftgrn' / 'alphagenome'."""
    if isinstance(spec, TFBSModel):
        nm = str(spec.card.get("name") or f"{spec.card['tf']}_model")
        return Candidate(nm, "user", PRIORITY["user"], model=spec)
    s = str(spec)
    if s.lower() in (store.READY_MADE, store.ALPHAGENOME):
        return s.lower()
    p = store.find(genome, s)
    if p is not None:
        return Candidate(p.name, "user", PRIORITY["user"], path=p)
    if (Path(s) / "model.json").exists():
        return Candidate(Path(s).name, "user", PRIORITY["user"], path=Path(s))
    names = sorted(store.stored(genome))
    raise ValueError(
        f"model '{s}' not found: give 'craftgrn', 'alphagenome', the name of one of your models"
        + (f" ({', '.join(names)})" if names else " (you have none; see train_local_tfbs_model())")
        + " or the folder of a model"
    )


def user_specs(md: pd.DataFrame, models: Any, genome: str) -> dict[tuple[str, str], Any]:
    """Your choices, keyed by (TF upper, data type): metadata rows with assay 'model', then `models` (wins).

    A model row's file_type names the data type it holds for; "" (file_type 'model') holds for every data type, and
    so does every entry of the `models` argument.
    """
    out: dict[tuple[str, str], Any] = {}
    mr = md[md.assay == "model"] if "assay" in md else md.iloc[:0]
    ins = list(metadata.schema()["module1"]["model_inputs"])
    for tf, ft, name in zip(mr.tf, mr.file_type, mr.path):
        out[(str(tf).upper(), metadata.model_input(str(ft), ins))] = name
    if isinstance(models, (str, os.PathLike)):
        from craftgrn.tfbs.registry import load_model_dir

        out.update({(k, ""): v for k, v in load_model_dir(models, genome).items()})
    elif models:
        out.update({(str(k).upper(), ""): v for k, v in dict(models).items()})
    return out


def spec_for(specs: dict[tuple[str, str], Any], tf: str, input: str) -> Any:
    """Your choice for a TF and data type: the row naming that data type, else the one that holds for every type."""
    k = tf.upper()
    return specs.get((k, input), specs.get((k, "")))

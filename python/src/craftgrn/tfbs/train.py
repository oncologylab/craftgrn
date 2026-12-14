"""Local training (per-TF LightGBM on within-sample percentile features), evaluation and blending with shipped models.

Recipe of the shipped models: label = within-sample percentile of the ChIP signal (narrowPeak column 7) among bound
regions, 0 for unbound (ChIP limited to its 50,000 strongest peaks); per training sample 1,500 bound + 3,000 unbound
regions; LightGBM regression (min_data_in_leaf 50, deterministic); num_leaves / learning rate / rounds chosen by 2-fold
CV grouped by sample (median per-sample AUROC of the bound call). Local training draws the regions in a hash order
that R and Python share (the shipped models used a seeded numpy draw).
"""

from __future__ import annotations

import hashlib
import os
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import lightgbm as lgb
import numpy as np
import pandas as pd

from craftgrn import __version__
from craftgrn.core.genome import CHROMS, Fasta
from craftgrn.core.io import read_peaks
from craftgrn.core.object import LABEL_ASSAYS, CraftGRN
from craftgrn.tfbs.features import SampleRegions, feature_matrix, input_key, pct, sample_regions
from craftgrn.tfbs.metrics import auprc, auroc, tf_specific
from craftgrn.tfbs.motifs import motif_library
from craftgrn.tfbs.predict import resolve, score_model
from craftgrn.tfbs.regions import overlap_max, region_ids
from craftgrn.tfbs.registry import TFBSModel, fetch_model, load_model, registry

FEATURES = {
    "ATAC": ["f_atac", "f_pwm"],
    "DNase": ["f_atac", "f_pwm"],
    "H3K27ac": ["f_k27", "f_pwm"],
    "ATAC+H3K27ac": ["f_atac", "f_k27", "f_pwm"],
}
BASE = {"ATAC": "A", "DNase": "D", "H3K27ac": "K", "ATAC+H3K27ac": "M"}


def default_grid() -> list[dict[str, float]]:
    return [
        dict(num_leaves=nl, learning_rate=lr, n_estimators=ne) for nl in (7, 31) for lr in (0.05,) for ne in (100, 300)
    ]


@dataclass
class TrainingConfig:
    """Search space and run settings for :func:`train_tfbs_model`.

    The R package takes the same fields, names and defaults through the constructor ``training_config()``.

    Attributes
    ----------
    grid : list of dict
        Hyperparameter search space (``num_leaves``, ``learning_rate``, ``n_estimators``), chosen by 2-fold
        cross-validation over training samples (median per-sample AUROC). Default: num_leaves 7 / 31 x
        learning_rate 0.05 x n_estimators 100 / 300 (4 settings, the grid the shipped models were tuned on).
    default_params : dict
        Parameters used when fewer than 2 training samples exist (no tuning possible); default num_leaves 15,
        learning_rate 0.05, n_estimators 300.
    n_bound, n_unbound : int
        Regions drawn per training sample (default 1500 bound, 3000 unbound).
    chip_top : int
        ChIP / CUT&Tag / CUT&RUN peaks used per sample, strongest first (default 50000).
    min_data_in_leaf : int
        LightGBM ``min_data_in_leaf`` (default 50).
    use_motif : bool
        Include the motif feature (needs a motif for the TF and a genome FASTA; default True).
    threads : int
        LightGBM threads (default 1).
    seed : int
        LightGBM seed (default 0).

    Examples
    --------
    >>> import craftgrn as cg
    >>> len(cg.TrainingConfig().grid)
    4
    >>> small = cg.TrainingConfig(grid=[dict(num_leaves=7, learning_rate=0.1, n_estimators=50)])
    """

    grid: list[dict[str, float]] = field(default_factory=default_grid)
    default_params: dict[str, float] = field(
        default_factory=lambda: dict(num_leaves=15, learning_rate=0.05, n_estimators=300)
    )
    n_bound: int = 1500
    n_unbound: int = 3000
    chip_top: int = 50000
    min_data_in_leaf: int = 50
    use_motif: bool = True
    threads: int = 1
    seed: int = 0


def _params(p: dict[str, float], cfg: TrainingConfig) -> dict[str, Any]:
    return dict(
        objective="regression",
        deterministic=True,
        force_row_wise=True,
        num_threads=cfg.threads,
        seed=cfg.seed,
        verbose=-1,
        min_data_in_leaf=cfg.min_data_in_leaf,
        num_leaves=int(p["num_leaves"]),
        learning_rate=float(p["learning_rate"]),
    )


def _fit(p: dict[str, float], X: np.ndarray, y: np.ndarray, cfg: TrainingConfig, names: list[str]) -> lgb.Booster:
    ds = lgb.Dataset(X, y, feature_name=names, free_raw_data=False)
    return lgb.train(_params(p, cfg), ds, num_boost_round=int(p["n_estimators"]))


def chip_labels(sr: SampleRegions, chip_files: pd.DataFrame, genome: str, top: int) -> tuple[np.ndarray, np.ndarray]:
    """(ranked label, bound) per region from the sample's TF ChIP / CUT&Tag / CUT&RUN peak files.

    bound = overlaps one of the `top` strongest peaks; label = within-sample percentile of the overlapping peak signal
    among bound regions (0 for unbound regions)."""
    peaks = pd.concat(
        [read_peaks(p, t, genome) for p, t in zip(chip_files.path, chip_files.file_type)], ignore_index=True
    )
    peaks = peaks[peaks.chrom.isin(CHROMS[genome])]
    peaks = peaks.sort_values("signal", ascending=False, kind="stable").head(top)
    sig = overlap_max(sr.regions, peaks.assign(signal=peaks.signal.clip(lower=1e-12)))
    bound = sig > 0
    lab = np.zeros(len(sig))
    if bound.any():
        lab[bound] = pct(sig[bound])
    return lab, bound


def _hash_order(keys: Sequence[str]) -> np.ndarray:
    """Positions ordered by the sha256 hex digest of each key (same order in R and Python)."""
    h = np.array([hashlib.sha256(k.encode()).hexdigest() for k in keys])
    return np.argsort(h, kind="stable")


def _tie(ids: np.ndarray) -> np.ndarray:
    """Tie-break rank of regions by their id string (byte order)."""
    r = np.empty(len(ids), np.int64)
    r[np.argsort(ids, kind="stable")] = np.arange(len(ids))
    return r


@dataclass
class _Row:
    sample_id: str
    cell_type: str
    X: np.ndarray  # features of every region (within-sample percentiles)
    label: np.ndarray
    bound: np.ndarray
    ids: np.ndarray
    signal: np.ndarray  # openness signal used for matching (ATAC / DNase, else H3K27ac)
    chrom: np.ndarray
    names: list[str]  # feature names (columns of X)


def _select(r: _Row, cfg: TrainingConfig, mask: np.ndarray | None = None) -> np.ndarray:
    """Training regions of a sample: the first n_bound bound and n_unbound unbound regions in sha256 order of
    'sample_id|region id' (same draw in R and Python)."""
    ok = np.ones(len(r.ids), bool) if mask is None else mask
    order = _hash_order([f"{r.sample_id}|{i}" for i in r.ids])
    order = order[ok[order]]
    pos, neg = order[r.bound[order]], order[~r.bound[order]]
    return np.sort(np.r_[pos[: cfg.n_bound], neg[: cfg.n_unbound]])


def _stack(
    rows: list[_Row], cfg: TrainingConfig, masks: list[np.ndarray] | None = None
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    X, y, b, g = [], [], [], []
    for i, r in enumerate(rows):
        ix = _select(r, cfg, None if masks is None else masks[i])
        X.append(r.X[ix])
        y.append(r.label[ix])
        b.append(r.bound[ix])
        g.append(np.full(len(ix), i))
    return np.vstack(X), np.concatenate(y), np.concatenate(b), np.concatenate(g)


def _tune(
    rows: list[_Row], cfg: TrainingConfig, masks: list[np.ndarray] | None = None
) -> tuple[dict[str, float], float]:
    """Grid search by 2-fold CV over samples (folds by sha256 of sample_id); score = median per-sample AUROC."""
    if len(rows) < 2:
        return dict(cfg.default_params), float("nan")
    X, y, b, g = _stack(rows, cfg, masks)
    fold_of = np.empty(len(rows), np.int64)
    fold_of[_hash_order([r.sample_id for r in rows])] = np.arange(len(rows)) % 2
    fold = fold_of[g]
    best: tuple[float, dict[str, float]] | None = None
    for p in cfg.grid:
        sc = []
        for k in (0, 1):
            m = _fit(p, X[fold != k], y[fold != k], cfg, rows[0].names)
            pv = m.predict(X[fold == k], num_threads=cfg.threads)
            gk, bk = g[fold == k], b[fold == k]
            sc.append(float(np.nanmedian([auroc(bk[gk == i], pv[gk == i]) for i in np.unique(gk)])))
        s = float(np.nanmean(sc))
        if best is None or s > best[0] + 1e-12:
            best = (s, p)
    assert best is not None
    return dict(best[1]), best[0]


def _train(
    rows: list[_Row], cfg: TrainingConfig, masks: list[np.ndarray] | None = None
) -> tuple[lgb.Booster, dict[str, float], float]:
    p, inner = _tune(rows, cfg, masks)
    X, y, _, _ = _stack(rows, cfg, masks)
    return _fit(p, X, y, cfg, rows[0].names), p, inner


def _rows(
    obj: CraftGRN,
    tf: str,
    role: str,
    fa: Fasta | None,
    input: str | None,
    cfg: TrainingConfig,
    features: list[str] | None,
    motif: list[np.ndarray] | None,
) -> list[_Row]:
    md = obj.metadata
    chip = md[md.assay.isin(LABEL_ASSAYS) & (md.role == role) & (md.tf.str.upper() == tf.upper())]
    out: list[tuple[str, SampleRegions, np.ndarray, np.ndarray, str]] = []
    for sid, files in chip.groupby("sample_id", sort=True):
        sr = sample_regions(md, str(sid), obj.genome, fa, input)
        if out and sr.input != out[0][1].input:
            raise ValueError(f"{tf}: samples have different inputs ({out[0][1].input}, {sr.input}); pass input=")
        lab, bound = chip_labels(sr, files, obj.genome, cfg.chip_top)
        out.append((str(sid), sr, lab, bound, md[md.sample_id == sid].cell_type.iloc[0]))
    if not out:
        raise ValueError(f"no {tf} ChIP / CUT&Tag / CUT&RUN files with role '{role}'")
    feats = features or FEATURES[out[0][1].input]
    rows = []
    for sid, sr, lab, bound, cell in out:
        sig = sr.atac if sr.atac is not None else sr.k27
        assert sig is not None
        rows.append(
            _Row(
                sid,
                cell,
                feature_matrix(sr, feats, motif, f"train:{tf}"),
                lab,
                bound,
                region_ids(sr.regions).to_numpy(),
                sig,
                sr.regions.chrom.to_numpy(),
                list(feats),
            )
        )
    return rows


def _even(chrom: np.ndarray) -> np.ndarray:
    n = pd.Series(chrom).str.replace("chr", "", regex=False)
    return (n.str.isdigit() & (pd.to_numeric(n, errors="coerce") % 2 == 0)).to_numpy(bool)


def train_tfbs_model(
    obj: CraftGRN,
    tf: str,
    config: TrainingConfig | None = None,
    input: str | None = None,
    motif: list[tuple[str, np.ndarray]] | None = None,
    evaluate: bool = True,
    fasta: str | None = None,
) -> TFBSModel:
    """Train a per-TF model on the object's TF ChIP / CUT&Tag / CUT&RUN rows with role 'training_label'.

    Each training sample needs input peak files under the same sample_id. Features are within-sample percentiles of
    the input signal(s) and the TF's motif score; label = within-sample percentile of the ChIP signal among bound
    regions. evaluate=True adds held-out metrics to the model card: leave-one-cell-type-out with >= 2 cell types,
    else a chromosome split (even chromosomes held out).

    Parameters
    ----------
    obj : CraftGRN
        The object.
    tf : str
        TF symbol.
    config : TrainingConfig or None, default None
        Settings (None: ``TrainingConfig()``).
    input : str or None, default None
        Input to train on (None: from the first training sample's peak files).
    motif : list of (id, counts) or None, default None
        Motif matrices (positions x 4 counts, A C G T); None: the built-in motif of the TF.
    evaluate : bool, default True
        Add held-out metrics to the model card.
    fasta : str or None, default None
        Genome FASTA path (None: the object's ``reference`` row).

    Returns
    -------
    TFBSModel
        Card: training samples and cell types, chosen parameters, inner CV AUROC and, with ``evaluate``, held-out
        metrics in ``card["held_out"]``.

    Examples
    --------
    >>> import tempfile
    >>> import pandas as pd
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> ex = shared_path("example")
    >>> md = pd.read_csv(ex / "metadata.tsv", sep="\\t", dtype=str, keep_default_na=False)
    >>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"
    >>> obj = cg.create_craftgrn_object(md, tempfile.mkdtemp(), base_dir=ex)
    >>> params = dict(num_leaves=7, learning_rate=0.1, n_estimators=20)
    >>> cfg = cg.TrainingConfig(default_params=params, use_motif=False)
    >>> m = cg.train_tfbs_model(obj, "CTCF", config=cfg, input="ATAC", evaluate=False)
    >>> m.card["params"]
    {'num_leaves': 7, 'learning_rate': 0.1, 'n_estimators': 20}
    """
    cfg = config or TrainingConfig()
    fa = fasta or obj.fasta
    mats = (motif if motif is not None else motif_library(obj.genome).get(tf)) if cfg.use_motif else None
    md = obj.metadata
    probe = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "training_label") & (md.tf.str.upper() == tf.upper())]
    if probe.empty:
        raise ValueError(f"no {tf} ChIP / CUT&Tag / CUT&RUN files with role 'training_label'")
    sid0 = probe.sample_id.iloc[0]
    key = input or input_key(set(md[(md.sample_id == sid0) & (md.role == "input")].assay))
    feats = FEATURES[key] if mats else [f for f in FEATURES[key] if f != "f_pwm"]
    mc = [c for _, c in mats] if mats else None
    rows = _rows(obj, tf, "training_label", Fasta(fa) if fa else None, key, cfg, feats, mc)
    booster, p, inner = _train(rows, cfg)
    cells = sorted({r.cell_type for r in rows})
    card: dict[str, Any] = dict(
        genome=obj.genome,
        tf=tf,
        input=key,
        features=feats,
        prior_features=[],
        prior_experiments=0,
        scoring="model",
        source="local",
        craftgrn_version=__version__,
        params=p,
        inner_cv_auroc=inner,
        config=asdict(cfg),
        training_rows=[r.sample_id for r in rows],
        training_cell_types=cells,
        motif_ids=[m for m, _ in mats] if mats else [],
    )
    if evaluate:
        card["held_out"] = _heldout(rows, cfg)
    return TFBSModel(card, booster.model_to_string(), motif=list(mats) if mats else None)


def _heldout(rows: list[_Row], cfg: TrainingConfig) -> list[dict[str, Any]]:
    cells = sorted({r.cell_type for r in rows})
    out: list[dict[str, Any]] = []
    if len(cells) >= 2:
        for c in cells:
            m, _, _ = _train([r for r in rows if r.cell_type != c], cfg)
            for r in (r for r in rows if r.cell_type == c):
                s = np.asarray(m.predict(r.X, num_threads=cfg.threads), np.float64)
                out.append(
                    dict(
                        evaluation="leave-one-cell-type-out",
                        held_out=c,
                        sample_id=r.sample_id,
                        **_metrics(r.bound, s, r.signal, r.ids),
                    )
                )
    else:
        m, _, _ = _train(rows, cfg, [~_even(r.chrom) for r in rows])
        for r in rows:
            t = _even(r.chrom)
            s = np.asarray(m.predict(r.X[t], num_threads=cfg.threads), np.float64)
            out.append(
                dict(
                    evaluation="chromosome split",
                    held_out="even chromosomes",
                    sample_id=r.sample_id,
                    **_metrics(r.bound[t], s, r.signal[t], r.ids[t]),
                )
            )
    return out


def _metrics(bound: np.ndarray, s: np.ndarray, signal: np.ndarray, ids: np.ndarray) -> dict[str, float]:
    ta, tp, n = tf_specific(bound, s, signal, _tie(ids))
    return dict(
        tf_specific_auroc=ta,
        tf_specific_auprc=tp,
        matched_pairs=n,
        auroc_all_regions=auroc(bound, s),
        auprc_all_regions=auprc(bound, s),
        n_bound=int(bound.sum()),
        n_regions=len(bound),
    )


def evaluate_tfbs(
    obj: CraftGRN,
    tfs: Sequence[str] | None = None,
    models: dict[str, TFBSModel] | None = None,
    cache: str | os.PathLike[str] | None = None,
    model_dir: str | os.PathLike[str] | None = None,
    random_tf: bool = True,
    fasta: str | None = None,
    chip_top: int = 50000,
) -> pd.DataFrame:
    """Evaluate TFBS models on held-out ChIP.

    Scores the object's TF ChIP / CUT&Tag / CUT&RUN rows with role 'evaluation': TF-specific AUROC / AUPRC (bound vs
    unbound regions of equal openness; 0.5 AUROC = no better than openness), all-region AUROC / AUPRC, and the same
    model scored on another evaluation TF's labels of the same sample (random-TF control).

    Parameters
    ----------
    obj : CraftGRN
        The object.
    tfs : sequence of str or None, default None
        TF symbols (None: every evaluation TF).
    models : dict of str to TFBSModel or None, default None
        Local models used instead of shipped models.
    cache : str, os.PathLike or None, default None
        Model cache folder.
    model_dir : str, os.PathLike or None, default None
        Local copy of the model bundle.
    random_tf : bool, default True
        Add the random-TF control.
    fasta : str or None, default None
        Genome FASTA path (None: the object's ``reference`` row).
    chip_top : int, default 50000
        ChIP peaks used per sample (strongest first).

    Returns
    -------
    pandas.DataFrame
        One row per sample and TF: tf_specific_auroc, tf_specific_auprc, matched_pairs, auroc_all_regions,
        auprc_all_regions, n_bound, n_regions and, with ``random_tf``, random_tf, random_tf_specific_auroc,
        random_tf_specific_auprc (needs a second evaluation TF in the sample).

    Examples
    --------
    >>> import tempfile
    >>> import pandas as pd
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> ex = shared_path("example")
    >>> md = pd.read_csv(ex / "metadata.tsv", sep="\\t", dtype=str, keep_default_na=False)
    >>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"
    >>> obj = cg.create_craftgrn_object(md, tempfile.mkdtemp(), base_dir=ex)
    >>> params = dict(num_leaves=7, learning_rate=0.1, n_estimators=20)
    >>> cfg = cg.TrainingConfig(default_params=params, use_motif=False)
    >>> m = cg.train_tfbs_model(obj, "CTCF", config=cfg, input="ATAC", evaluate=False)
    >>> ev = cg.evaluate_tfbs(obj, tfs=["CTCF"], models={"CTCF": m})
    >>> ev.sample_id.tolist()
    ['B']
    """
    md = obj.metadata
    ev = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "evaluation")]
    if ev.empty:
        raise ValueError("no evaluation rows (TF ChIP / CUT&Tag / CUT&RUN with role 'evaluation')")
    fa = fasta or obj.fasta
    fa_obj = Fasta(fa) if fa else None
    models = {k.upper(): v for k, v in (models or {}).items()}
    want = {t.upper() for t in tfs} if tfs else None
    recs = []
    for sid, sm in ev.groupby("sample_id", sort=True):
        sr = sample_regions(md, str(sid), obj.genome, fa_obj)
        labs = {str(t): chip_labels(sr, f, obj.genome, chip_top)[1] for t, f in sm.groupby("tf", sort=True)}
        ids = region_ids(sr.regions).to_numpy()
        sig = sr.atac if sr.atac is not None else sr.k27
        assert sig is not None
        for t, bound in labs.items():
            if want is not None and t.upper() not in want:
                continue
            m = models.get(t.upper())
            how = "native"
            if m is None:
                hit = resolve(obj.genome, t, sr.input)
                if hit is None or hit[0].kind != "model":
                    continue
                m = load_model(fetch_model(hit[0], cache, model_dir), genome=obj.genome)
                how = "partial" if hit[1] == "partial" else "native"
            s = score_model(m, sr, how)
            rec = dict(
                sample_id=sid,
                tf=t,
                input=sr.input,
                model=m.card.get("source", "shipped"),
                **_metrics(bound, s, sig, ids),
            )
            others = sorted(x for x in labs if x != t)
            if random_tf and others:
                r = others[_hash_order([f"{sid}|{t}|{o}" for o in others])[0]]
                rm = _metrics(labs[r], s, sig, ids)
                rec.update(
                    random_tf=r,
                    random_tf_specific_auroc=rm["tf_specific_auroc"],
                    random_tf_specific_auprc=rm["tf_specific_auprc"],
                )
            recs.append(rec)
    return pd.DataFrame(recs)


def combine_with_pretrained(
    local: TFBSModel, cache: str | os.PathLike[str] | None = None, model_dir: str | os.PathLike[str] | None = None
) -> TFBSModel:
    """Blend a local model with the shipped model of the same TF and input.

    binding_score = 0.5 x percentile(local) + 0.5 x percentile(shipped).

    Parameters
    ----------
    local : TFBSModel
        Local model from :func:`train_tfbs_model`.
    cache : str, os.PathLike or None, default None
        Model cache folder.
    model_dir : str, os.PathLike or None, default None
        Local copy of the model bundle.

    Returns
    -------
    TFBSModel
        Model with ``card["scoring"] == "combine"``.

    Examples
    --------
    >>> import tempfile
    >>> import pandas as pd
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> ex = shared_path("example")
    >>> md = pd.read_csv(ex / "metadata.tsv", sep="\\t", dtype=str, keep_default_na=False)
    >>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"
    >>> obj = cg.create_craftgrn_object(md, tempfile.mkdtemp(), base_dir=ex)
    >>> params = dict(num_leaves=7, learning_rate=0.1, n_estimators=20)
    >>> cfg = cg.TrainingConfig(default_params=params, use_motif=False)
    >>> m = cg.train_tfbs_model(obj, "CTCF", config=cfg, input="ATAC", evaluate=False)
    >>> both = cg.combine_with_pretrained(m)  # downloads the hg38 bundle (about 354 MB)  # doctest: +SKIP
    """
    r = registry(local.card["genome"])
    hit = r[(r.tf.str.upper() == local.card["tf"].upper()) & (r.input == local.card["input"]) & (r.kind == "model")]
    if not len(hit):
        raise ValueError(f"no shipped {local.card['input']} model for {local.card['tf']} to combine with")
    shipped = load_model(fetch_model(hit.iloc[0], cache, model_dir), genome=local.card["genome"])
    card = dict(
        local.card,
        scoring="combine",
        source="local + shipped (0.5 / 0.5 percentile blend)",
        shipped_model=hit.iloc[0].archive,
    )
    return TFBSModel(card, local.start_model, parts=(local, shipped))

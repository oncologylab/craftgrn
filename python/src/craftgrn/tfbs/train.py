"""Local training (per-TF LightGBM on within-sample percentile features) and evaluation.

Recipe of the ready-made models: label = within-sample percentile of the ChIP signal (narrowPeak column 7) among bound
regions, 0 for unbound (ChIP limited to its 50,000 strongest peaks); per training sample 1,500 bound + 3,000 unbound
regions; LightGBM regression (min_data_in_leaf 50, deterministic); num_leaves / learning rate / rounds chosen by 2-fold
CV grouped by sample (median per-sample AUROC of the bound call). Local training draws the regions in a hash order
that R and Python share (the ready-made models used a seeded numpy draw).
"""

from __future__ import annotations

import hashlib
import os
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import lightgbm as lgb
import numpy as np
import pandas as pd

from craftgrn import __version__
from craftgrn.core.genome import CHROMS, Fasta, check_genome
from craftgrn.core.io import read_peaks
from craftgrn.core.metadata import read_metadata
from craftgrn.core.object import LABEL_ASSAYS, CraftGRN
from craftgrn.tfbs.features import SampleRegions, feature_matrix, input_key, pct, sample_regions
from craftgrn.tfbs.metrics import auprc, auroc, tf_specific
from craftgrn.tfbs.motifs import motif_library
from craftgrn.tfbs.predict import resolve, score_model
from craftgrn.tfbs.regions import overlap_max, region_ids
from craftgrn.tfbs.registry import TFBSModel, fetch_model, read_model
from craftgrn.tfbs.tf_names import check_tf_names, label_name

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
    """Settings for training your own models.

    The settings used by :func:`train_local_tfbs_model`. The defaults are the settings the ready-made models were
    built with, so most users can use ``TrainingConfig()`` as it is. R has the same settings, names and defaults in
    ``training_config()``. The models are gradient boosting models made with LightGBM.

    Attributes
    ----------
    grid : list of dict
        The model settings to try. The best one is picked by testing on your training samples. Each setting is a dict
        with num_leaves, learning_rate and n_estimators, for example
        ``[dict(num_leaves=7, learning_rate=0.05, n_estimators=100)]``. Default: 4 settings (num_leaves 7 or 31,
        learning_rate 0.05, n_estimators 100 or 300).
    default_params : dict
        The settings used when you have only 1 training sample, so nothing can be tested (default num_leaves 15,
        learning_rate 0.05, n_estimators 300).
    n_bound, n_unbound : int
        How many bound and unbound regions to use from each training sample (default 1500 and 3000). More is slower
        and rarely better.
    chip_top : int
        How many of the strongest ChIP peaks of each sample count as bound (default 50000).
    min_data_in_leaf : int
        Smallest group of regions the model may split off (default 50). Larger values give a simpler model.
    use_motif : bool
        Use the TF's DNA motif (default True). This needs a genome FASTA in your project. Set False to train on peak
        signal alone.
    threads : int
        Number of CPU cores to use (default 1).
    seed : int
        Random seed (default 0). The same seed gives the same model.

    Examples
    --------
    >>> import craftgrn as cg
    >>> config = cg.TrainingConfig()
    >>> len(config.grid)
    4
    >>> quick = cg.TrainingConfig(grid=[dict(num_leaves=7, learning_rate=0.1, n_estimators=50)])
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
    rand_tf: str | None = None  # random-TF control of the multi-TF checks: partner TF and its bound regions
    rand_bound: np.ndarray | None = None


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
    rand: dict[str, str | None] | None = None,
) -> list[_Row]:
    """Training rows of one TF; rand maps sample_id -> partner TF (random-TF control of the multi-TF checks)."""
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
        p = (rand or {}).get(sid)
        rb = None
        if p is not None:
            pf = md[md.assay.isin(LABEL_ASSAYS) & (md.role == role) & (md.sample_id == sid) & (md.tf == p)]
            rb = chip_labels(sr, pf, obj.genome, cfg.chip_top)[1]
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
                p,
                rb,
            )
        )
    return rows


def _even(chrom: np.ndarray) -> np.ndarray:
    n = pd.Series(chrom).str.replace("chr", "", regex=False)
    return (n.str.isdigit() & (pd.to_numeric(n, errors="coerce") % 2 == 0)).to_numpy(bool)


def train_local_tfbs_model(
    table: str | os.PathLike[str] | pd.DataFrame,
    tf: str | Sequence[str],
    name: str,
    config: TrainingConfig | None = None,
    input: str | None = None,
    motif: list[tuple[str, np.ndarray]] | dict[str, list[tuple[str, np.ndarray]]] | None = None,
    evaluate: bool = True,
    fasta: str | None = None,
    overwrite: bool = False,
    base_dir: str | os.PathLike[str] | None = None,
) -> pd.DataFrame:
    """Train your own model for a TF and keep it under a name.

    If you have ChIP-seq, CUT&Tag or CUT&RUN peaks of a transcription factor (TF) in your own cells, you can train a
    model for that TF that learns from your cells. The model learns which regions are bound from how open each region
    is (peak signal) and, if a genome FASTA is given, how well the region matches the TF's DNA motif.

    The model is saved in your model store (a folder on your computer, see Notes) as ``<TF>_<name>``, for example
    ``GATA1_nutrient``. After that, :func:`predict_tfbs` can use it like the ready-made models, and
    :func:`list_tfbs_models` lists it.

    Parameters
    ----------
    table : str, os.PathLike or pandas.DataFrame
        Your training table: the path of a TSV or CSV file, or a data frame, with the same columns as the metadata
        table of :func:`create_craftgrn_object`. It needs, for each training sample, the TF's peak files with role
        ``training_label`` and the sample's open-chromatin peaks (ATAC-seq, DNase-seq or H3K27ac, role ``input``)
        under the same sample_id. Add the genome FASTA row to use the DNA motif.
    tf : str or list of str
        The TF to train, for example ``"GATA1"``, or several, for example ``["GATA1", "TAL1"]`` (one model per TF).
    name : str
        A short name for the model, for example ``"nutrient"``. The TF is put in front: ``GATA1_nutrient``. Use
        letters, digits, ``.``, ``-`` or ``_``. ``craftgrn``, ``alphagenome`` and ``fallback`` are taken.
    config : TrainingConfig or None, default None
        Training settings. None uses ``TrainingConfig()``, which works for most data.
    input : str or None, default None
        The data type to train on: ``"ATAC"``, ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``. None uses the data
        type of your first training sample.
    motif : list of (id, counts), dict or None, default None
        Your own DNA motif for the TF, if you have one. None uses the TF's motif that comes with CraftGRN. Give a list
        of (name, counts) pairs, where counts is a matrix with one row per motif position and 4 columns of counts for
        A, C, G and T. With several TFs, give a dict keyed by TF, for example ``{"GATA1": [...]}``.
    evaluate : bool, default True
        Test the model on data it did not train on. With 2 or more cell types, each cell type is left out in turn;
        with 1, half of the chromosomes are left out. The result (held-out TF-specific AUPRC) helps
        :func:`predict_tfbs` pick between models.
    fasta : str or None, default None
        Path of the genome sequence (FASTA file). None uses the FASTA row of your table.
    overwrite : bool, default False
        Replace a model of the same name. With False, an existing name stops with an error before any training.
    base_dir : str, os.PathLike or None, default None
        Only used when ``table`` is a data frame: the folder that relative file paths start from. None uses the
        current working folder.

    Returns
    -------
    pandas.DataFrame
        One row per TF. ``model`` is the name the model is kept under (empty when none was made); ``status`` is
        ``trained``, ``no model`` or ``error``; then the check results, the test results and ``reason``.

    Notes
    -----
    Your model store is the folder ``models`` in CraftGRN's data folder on your computer (shared by R and Python).
    Set the environment variable ``CRAFTGRN_MODEL_STORE`` to use another folder. Each model has its own subfolder
    with the model, ``checks.tsv``, ``held_out.tsv`` and ``summary.tsv``. Delete a model with
    :func:`remove_tfbs_model`.

    Each TF is checked:

    - Enough data: at least 50 bound and 50 unbound regions over your training samples. Otherwise no model is kept.
    - Beats a random TF: on the test data, the model should find this TF's peaks better than the peaks of another TF
      from your training samples (TF-specific AUPRC; exact Wilcoxon signed-rank test, needs 6 or more tests). With
      only one TF in your data this check is not possible. A model that fails is still kept, and flagged.
    - Same genome and data type: the saved model opens for your genome and data type.
    - Ready-made model: the test result of the ready-made CraftGRN model for the same TF and data type is shown next
      to yours (``ready_made_*`` columns). The two come from different tests.

    Examples
    --------
    The example table has GATA1 peaks in two samples (A and B):

    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> table = shared_path("example") / "metadata_training.tsv"
    >>> params = dict(num_leaves=7, learning_rate=0.1, n_estimators=20)
    >>> config = cg.TrainingConfig(default_params=params, use_motif=False)
    >>> summary = cg.train_local_tfbs_model(table, "GATA1", "example", config=config, overwrite=True)
    >>> summary[["model", "status"]].iloc[0].tolist()
    ['GATA1_example', 'trained']
    >>> _ = cg.remove_tfbs_model("GATA1_example")
    """
    from craftgrn.tfbs.model_folder import train_store

    obj = training_object(table, base_dir)
    return train_store(obj, [tf] if isinstance(tf, str) else list(tf), name, config or TrainingConfig(), input,
                       motif, evaluate, fasta, overwrite)  # fmt: skip


def training_object(table: str | os.PathLike[str] | pd.DataFrame, base_dir: Any = None) -> CraftGRN:
    """An in-memory CraftGRN object from a training table (nothing is saved)."""
    md = read_metadata(table, base_dir)
    genome = check_genome(md.genome.iloc[0])
    ref = md[(md.assay == "reference") & (md.file_type == "fasta")]
    if len(ref) > 1:
        raise ValueError("give at most one genome FASTA (assay 'reference', file_type 'fasta')")
    if not (md.assay.isin(LABEL_ASSAYS) & (md.role == "training_label")).any():
        raise ValueError("the training table has no ChIP / CUT&Tag / CUT&RUN rows with role 'training_label'")
    keep = ~md.assay.isin(("reference", "model"))
    return CraftGRN(md[keep].reset_index(drop=True), Path.cwd(), genome, ref.path.iloc[0] if len(ref) else None)


def _train_one(
    obj: CraftGRN,
    tf: str,
    cfg: TrainingConfig,
    input: str | None,
    motif: Any,
    evaluate: bool,
    fasta: str | None,
    rand: dict[str, str | None] | None = None,
    min_regions: int = 0,
) -> tuple[TFBSModel | None, str, list[_Row], int, int]:
    """One TF: training rows, then (unless fewer than min_regions bound or unbound regions) the model.
    Returns (model or None, input, rows, n bound, n unbound)."""
    fa = fasta or obj.fasta
    md = obj.metadata
    tf = label_name(md, tf, obj.genome)
    mats = None
    if cfg.use_motif:
        lib = motif_library(obj.genome)
        mats = motif if motif is not None else lib.get(tf)
        if mats is None:
            mats = lib.get(check_tf_names([tf], obj.genome, unknown="keep", verbose=False)[0])
    probe = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "training_label") & (md.tf.str.upper() == tf.upper())]
    if probe.empty:
        raise ValueError(f"no {tf} ChIP / CUT&Tag / CUT&RUN files with role 'training_label'")
    sid0 = probe.sample_id.iloc[0]
    key = input or input_key(set(md[(md.sample_id == sid0) & (md.role == "input")].assay))
    feats = FEATURES[key] if mats else [f for f in FEATURES[key] if f != "f_pwm"]
    mc = [c for _, c in mats] if mats else None
    rows = _rows(obj, tf, "training_label", Fasta(fa) if fa else None, key, cfg, feats, mc, rand)
    nb = int(sum(int(r.bound.sum()) for r in rows))
    nu = int(sum(int((~r.bound).sum()) for r in rows))
    if nb < min_regions or nu < min_regions:
        return None, key, rows, nb, nu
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
    return TFBSModel(card, booster.model_to_string(), motif=list(mats) if mats else None), key, rows, nb, nu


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
                        **_rand_metrics(r, s, np.ones(len(s), bool)),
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
                    **_rand_metrics(r, s, t),
                )
            )
    return out


def _rand_metrics(r: _Row, s: np.ndarray, t: np.ndarray) -> dict[str, Any]:
    if r.rand_bound is None:
        return {}
    m = _metrics(r.rand_bound[t], s, r.signal[t], r.ids[t])
    return dict(
        random_tf=r.rand_tf,
        random_tf_specific_auroc=m["tf_specific_auroc"],
        random_tf_specific_auprc=m["tf_specific_auprc"],
    )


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
    models: dict[str, Any] | str | os.PathLike[str] | None = None,
    cache: str | os.PathLike[str] | None = None,
    model_dir: str | os.PathLike[str] | None = None,
    random_tf: bool = True,
    fasta: str | None = None,
    chip_top: int = 50000,
) -> pd.DataFrame:
    """Test how well models find the real binding sites.

    Compares the predictions with ChIP-seq, CUT&Tag or CUT&RUN peaks that you marked with role ``evaluation`` in the
    metadata table. Regions with a ChIP peak count as truly bound.

    The main results are the TF-specific AUROC and AUPRC. They compare bound and unbound regions that are equally open,
    so they show whether a model knows where this TF binds, beyond finding open DNA. 0.5 means no better than openness
    alone; higher is better. The same values over all regions are given too, but these are high for any model that
    finds open DNA. As a check, the same predictions are also scored against another TF's peaks (the "random TF"
    control): a good model scores lower there.

    Parameters
    ----------
    obj : CraftGRN
        Your CraftGRN object, made by :func:`create_craftgrn_object`.
    tfs : sequence of str or None, default None
        Which TFs to test, for example ``["CTCF"]``. None tests every TF with evaluation peaks.
    models : dict, folder path or None, default None
        Which model to test for each TF, as a dict keyed by TF, for example ``{"CTCF": "CTCF_nutrient"}``: each value
        is ``"craftgrn"`` (the ready-made model), the name of one of your models (see :func:`list_tfbs_models`) or the
        folder of a model. A folder that holds one model folder per TF also works. TFs you do not name, and None, use
        the ready-made CraftGRN models.
    cache : str, os.PathLike or None, default None
        Folder where downloaded models are kept. None uses the standard place on your computer.
    model_dir : str, os.PathLike or None, default None
        Folder with a copy of the model files that you downloaded yourself. None downloads them automatically.
    random_tf : bool, default True
        Add the random-TF check. It needs peaks of a second TF in the same sample.
    fasta : str or None, default None
        Path of the genome sequence (FASTA file). None uses the FASTA in your metadata table.
    chip_top : int, default 50000
        How many of the strongest ChIP peaks of each sample count as bound.

    Returns
    -------
    pandas.DataFrame
        One row per sample and TF. model names the model tested (``"craftgrn"`` or your model's name).
        tf_specific_auroc and tf_specific_auprc are the main results; auroc_all_regions and
        auprc_all_regions use all regions; matched_pairs, n_bound and n_regions give the numbers of regions used. With
        the random-TF check: random_tf (the other TF), random_tf_specific_auroc and random_tf_specific_auprc.

    Examples
    --------
    The example model was trained on sample A; sample B is held out:

    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata_training.tsv", tempfile.mkdtemp())
    >>> my_model = example_dir / "models" / "CTCF_ATAC"
    >>> metrics = cg.evaluate_tfbs(obj, tfs=["CTCF"], models={"CTCF": my_model})
    >>> metrics[["sample_id", "model"]].iloc[0].tolist()
    ['B', 'CTCF_ATAC']
    """
    md = obj.metadata
    ev = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "evaluation")]
    if ev.empty:
        raise ValueError("no evaluation rows (TF ChIP / CUT&Tag / CUT&RUN with role 'evaluation')")
    fa = fasta or obj.fasta
    fa_obj = Fasta(fa) if fa else None
    from craftgrn.tfbs import choose

    specs = choose.user_specs(md.iloc[:0], models, obj.genome)
    named: dict[str, tuple[TFBSModel, str]] = {}
    for (k, _), v in specs.items():
        r = choose.resolve_user(v, obj.genome)
        if r == "alphagenome":
            raise ValueError(
                "evaluate_tfbs() tests trained models; predict_tfbs() tests AlphaGenome on evaluation rows"
            )
        if isinstance(r, choose.Candidate):
            named[k] = (choose.load(r, obj.genome), r.name)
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
            how = "native"
            if t.upper() in named:
                m, label = named[t.upper()]
            else:
                hit = resolve(obj.genome, t, sr.input)
                if hit is None or hit[0].kind != "model":
                    continue
                m, label = read_model(fetch_model(hit[0], cache, model_dir), genome=obj.genome), "craftgrn"
                how = "partial" if hit[1] == "partial" else "native"
            s = score_model(m, sr, how)
            rec = dict(
                sample_id=sid,
                tf=t,
                input=sr.input,
                model=label,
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

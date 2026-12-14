"""predict_tfbs(): score every region of every input sample for the requested TFs with the shipped (or given) models."""

from __future__ import annotations

import os
from collections.abc import Sequence
from typing import Any

import lightgbm as lgb
import numpy as np
import pandas as pd

from craftgrn.core.genome import Fasta
from craftgrn.core.object import CraftGRN
from craftgrn.tfbs import alphagenome as ag2
from craftgrn.tfbs.features import DENOVO_KEY, MotifSpec, SampleRegions, feature_matrix, pct, sample_regions
from craftgrn.tfbs.motifs import motif_library
from craftgrn.tfbs.registry import (
    TFBSModel,
    alphagenome_lines,
    check_local_model,
    cutoff_column,
    fetch_model,
    load_model,
    load_model_dir,
    registry,
)
from craftgrn.tfbs.tf_names import check_tf_names

OUT_COLUMNS = ["sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call", "model", "input", "source"]
AG2_LABEL = {"default": "AlphaGenome 2 (default with a key)", "fallback": "AlphaGenome 2 (fallback)"}
AG2_THREADS = 8  # parallel API requests


def _booster(text: str) -> lgb.Booster:
    return lgb.Booster(model_str=text)


def motif_spec(m: TFBSModel) -> tuple[MotifSpec | None, str]:
    """Motif matrices a model scores with, and their cache key.

    A model archive may carry its own matrices (motif.jaspar / denovo_motif.jaspar). When its card names matrices
    per part (`motif_parts`, e.g. {'K': ['MA0466.4']} for an H3K27ac model trained on JASPAR 2024 scores), each
    part of the sample is scanned with those; parts it does not name use the built-in library matrices."""
    if m.parts is not None:
        return None, ""
    tf, genome = m.card["tf"], m.card["genome"]
    need = {"f_pwm", "f_dn"} & set(m.features + m.card.get("prior_features", []))
    if not need:
        return None, ""
    lib = motif_library(genome).get(tf)
    named: list[tuple[str, list[tuple[str, np.ndarray]]]] = []
    if m.motif is not None and m.card.get("motif_parts"):
        own = dict(m.motif)
        named = [(u, [(i, own[i]) for i in ids]) for u, ids in sorted(m.card["motif_parts"].items())]
        if lib is not None:
            named.append(("*", lib))
        elif not any(u == "*" for u, _ in named):
            named.append(("*", named[0][1]))
    elif m.motif is not None:
        named = [("*", list(m.motif))]
    elif lib is not None:
        named = [("*", lib)]
    else:
        raise ValueError(f"no built-in motif for {tf} ({genome})")
    key = tf + "|" + ";".join(f"{u}={','.join(i for i, _ in mats)}" for u, mats in named)
    if "f_dn" in need:
        key += DENOVO_KEY
    return {u: [c for _, c in mats] for u, mats in named}, key


def _specs(m: TFBSModel, genome: str) -> list[tuple[MotifSpec | None, str]]:
    """Motif specs of a model and of the parts of a combined model."""
    if m.parts is not None:
        return [x for p in m.parts for x in _specs(p, genome)]
    return [motif_spec(m)]


def score_model(m: TFBSModel, sr: SampleRegions, served_as: str = "native", threads: int = 1) -> np.ndarray:
    """Score one model on one sample's regions (start model, TF prior model, or their 50 / 50 percentile blend)."""
    if m.parts is not None:
        loc, shp = m.parts
        return 0.5 * pct(score_model(loc, sr, served_as, threads)) + 0.5 * pct(score_model(shp, sr, served_as, threads))
    motif, mkey = motif_spec(m)
    start = _booster(m.start_model).predict(
        feature_matrix(sr, m.features, motif, mkey, served_as=served_as), num_threads=threads
    )
    scoring = m.card.get("scoring", "model")
    if scoring == "model":
        return np.asarray(start, np.float64)
    assert m.prior_model is not None and m.prior_table is not None
    prior = sr.prior(m.prior_table, int(m.card["prior_experiments"]))
    pv = _booster(m.prior_model).predict(
        feature_matrix(sr, m.card["prior_features"], motif, mkey, prior, served_as=served_as), num_threads=threads
    )
    if scoring == "prior":
        return np.asarray(pv, np.float64)
    return 0.5 * pct(np.asarray(start, np.float64)) + 0.5 * pct(np.asarray(pv, np.float64))


def fallback_spec(tf: str, genome: str) -> tuple[MotifSpec, str]:
    mats = motif_library(genome)[tf]
    return {"*": [c for _, c in mats]}, tf + "|*=" + ",".join(i for i, _ in mats)


def score_fallback(kind: str, sr: SampleRegions, tf: str, genome: str) -> np.ndarray:
    spec, key = fallback_spec(tf, genome)
    m = pct(np.nan_to_num(sr.motif_max(key, spec), nan=-np.inf))
    if kind == "fallback_motif":
        return m
    sig = sr.atac if sr.atac is not None else sr.k27
    assert sig is not None
    return m * pct(sig)


def resolve(genome: str, tf: str, input: str) -> tuple[pd.Series, str] | None:
    """Registry line serving `tf` for `input`, and how ('native', 'partial' or 'subset').

    Order: the TF's best model (a16 pick) given `input` when the cross-input test chose it for that input
    (serve_given_<input> = 'b'; ATAC, DNase or H3K27ac; a column missing from an older registry counts as empty),
    else the line trained on `input`, else a subset input (DNase -> ATAC; ATAC+H3K27ac -> ATAC, then H3K27ac).
    """
    r = registry(genome)
    t = r[r.tf.str.upper() == tf.upper()]
    col = f"serve_given_{input}"
    if input in ("ATAC", "DNase", "H3K27ac") and col in t.columns:
        b = t[(t.a16_tf_pick == "yes") & (t[col] == "b") & (t.input != input)]
        if len(b):
            return b.iloc[0], "partial"
    hit = t[t.input == input]
    if len(hit):
        return hit.iloc[0], "native"
    for alt in {"DNase": ["ATAC"], "ATAC+H3K27ac": ["ATAC", "H3K27ac"]}.get(input, []):
        hit = t[t.input == alt]
        if len(hit):
            return hit.iloc[0], "subset"
    return None


def predict_tfbs(
    obj: CraftGRN,
    tfs: Sequence[str] | None = None,
    samples: Sequence[str] | None = None,
    models: dict[str, TFBSModel] | str | os.PathLike[str] | None = None,
    fasta: str | None = None,
    cache: str | os.PathLike[str] | None = None,
    model_dir: str | os.PathLike[str] | None = None,
    threads: int = 1,
    target_precision: float = 0.6,
    alphagenome_key: str | None = None,
    verbose: bool = True,
) -> CraftGRN:
    """Predict where transcription factors bind in your samples.

    For each sample, takes the open regions of DNA (the peaks in your ATAC-seq, DNase-seq or H3K27ac files) and scores
    how likely each transcription factor (TF) is to bind there. By default it uses the ready-made CraftGRN models, one
    per TF. For a TF without a model it uses a simpler score from the TF's DNA motif. You can also give your own models.

    With an AlphaGenome API key, some TFs are scored by AlphaGenome 2 instead: a Google DeepMind model that predicts TF
    binding from the DNA sequence alone. It is used for the TFs where it beat the CraftGRN model in testing, and for
    TFs without a CraftGRN model when AlphaGenome has data for them (:func:`list_models` does not list these; see the
    Module 1 guide). Without a key nothing changes. Privacy: with a key, the DNA coordinates of your regions (not your
    data files) are sent to Google's AlphaGenome service.

    Each region gets two values:

    * ``binding_score``: higher means more likely bound. Use it to rank the regions of one sample. It is not a
      probability.
    * ``binding_call``: ``"bound"`` or ``"unbound"``, from a cutoff on ``binding_score``. The cutoff is set so that
      about ``target_precision`` of the regions called bound were truly bound when the model was tested on cell types
      it had not seen. The real share on your data can differ. ``binding_call`` is empty (NA) when a model has no such
      cutoff; :func:`list_models` says which models have one.

    If a sample has more than one peak file, their regions are combined.

    Parameters
    ----------
    obj : CraftGRN
        Your CraftGRN object, made by :func:`create_craftgrn_object`.
    tfs : sequence of str or None, default None
        Which TFs to predict, for example ``["CTCF", "FOXA1"]``. None predicts every TF that has a model for your data
        type (this can take a while).
    samples : sequence of str or None, default None
        Which samples to predict, by sample_id, for example ``["A"]``. None uses all samples.
    models : dict of str to TFBSModel, folder path or None, default None
        Your own models, if you trained any. None uses the ready-made CraftGRN models. Give a dict with one model per
        TF, keyed by the TF, for example ``{"CTCF": my_model}``. Make models with :func:`train_tfbs_model`, or read
        saved ones with :func:`load_model`. Or give the folder written by ``train_tfbs_model(out_dir=...)`` to use
        every model in it, for example ``models="my_models"``.
    fasta : str or None, default None
        Path of the genome sequence (FASTA file), needed to score DNA motifs. None uses the FASTA listed in your
        metadata table.
    cache : str, os.PathLike or None, default None
        Folder where downloaded models are kept. None uses the standard place on your computer.
    model_dir : str, os.PathLike or None, default None
        Folder with a copy of the model files that you downloaded yourself. None downloads them automatically.
    threads : int, default 1
        Number of CPU cores to use, for example ``4``. More cores is faster; the results are the same.
    target_precision : float, default 0.6
        How strict ``binding_call`` is: 0.5, 0.6 or 0.7. With 0.7, about 7 in 10 of the regions called bound were
        truly bound in testing; fewer regions are called bound.
    alphagenome_key : str or None, default None
        Your AlphaGenome API key (free for non-commercial use, from https://deepmind.google.com/science/alphagenome).
        None reads the environment variable ``ALPHAGENOME_API_KEY``; if that is not set, AlphaGenome is not used.
        Needs ``pip install "craftgrn[alphagenome]"``. Downloaded AlphaGenome results are kept in the project folder
        (``alphagenome_cache``), so a second run does not ask again.
    verbose : bool, default True
        Show progress messages (True) or work quietly (False).

    Returns
    -------
    CraftGRN
        The same object with the predictions added as a table in ``obj.tfbs``, one row per sample, TF and region.
        Columns: sample_id, tf, chrom, start, end, binding_score, binding_call, model (which model made the prediction),
        input (the data type used) and source (``"model"``, ``"fallback"`` for the motif score, or ``"alphagenome"``).
        The table is also saved in the project folder as ``tfbs_predictions.tsv.gz``.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata.tsv", tempfile.mkdtemp())
    >>> model = cg.load_model(example_dir / "models" / "CTCF_ATAC")
    >>> obj = cg.predict_tfbs(obj, tfs=["CTCF"], models={"CTCF": model}, verbose=False)
    >>> list(obj.tfbs.columns)
    ['sample_id', 'tf', 'chrom', 'start', 'end', 'binding_score', 'binding_call', 'model', 'input', 'source']

    Shipped models (downloads the hg38 model bundle, about 352 MB, on first use):

    >>> obj = cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])  # doctest: +SKIP

    With an AlphaGenome API key set in your shell (``export ALPHAGENOME_API_KEY=...``), the same call also uses
    AlphaGenome 2:

    >>> obj = cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])  # doctest: +SKIP
    """
    ccol = cutoff_column(target_precision)
    md, g = obj.metadata, obj.genome
    fa = fasta or obj.fasta
    fa_obj = Fasta(fa) if fa else None
    ins = md[md.assay.isin(("ATAC", "DNase", "H3K27ac")) & (md.role == "input")]
    sids = list(dict.fromkeys(ins.sample_id)) if samples is None else list(samples)
    if not sids:
        raise ValueError("no input samples (ATAC / DNase / H3K27ac peak files with role 'input')")
    if isinstance(models, (str, os.PathLike)):
        models = load_model_dir(models, g)
    models = {k.upper(): v for k, v in (models or {}).items()}
    if tfs is not None:
        tfs = check_tf_names(list(tfs), g, extra=models, unknown="keep", verbose=verbose)
    ag_key = alphagenome_key if alphagenome_key is not None else os.environ.get("ALPHAGENOME_API_KEY", "")
    ag = alphagenome_lines(g)
    out = []
    loaded: dict[str, TFBSModel] = {}
    would: set[tuple[str, str]] = set()  # (TF, input) pairs that would use AlphaGenome with a key
    for sid in sids:
        sr = sample_regions(md, sid, g, fa_obj)
        reg = registry(g)
        a = ag[ag.input == sr.input]
        aline = {t.upper(): r for t, (_, r) in zip(a.tf, a.iterrows())}
        want = list(tfs) if tfs is not None else sorted(set(reg[reg.input == sr.input].tf) | set(models))
        if tfs is None:  # every TF: add the TFs that only AlphaGenome scores for this input
            have = {t.upper() for t in want}
            extra = {t for t in a.tf if t.upper() not in have}
            if ag_key:
                want = sorted(set(want) | extra)
            else:
                would |= {(t.upper(), sr.input) for t in extra}
        jobs: list[tuple[str, Any, str, str, float]] = []  # (tf, model or fallback line, how, label, cutoff)
        agjobs: list[tuple[str, pd.Series]] = []  # (tf, AlphaGenome line)
        for tf in want:
            local = models.get(tf.upper())
            if local is not None:
                if local.card["genome"] != g:
                    raise ValueError(f"model for {tf} is for {local.card['genome']}, object is {g}")
                check_local_model(local, tf, sr, fa_obj)
                jobs.append(
                    (
                        tf,
                        local,
                        "native",
                        "local model",
                        float(local.card.get(ccol, np.nan)),
                    )
                )
                continue
            al = aline.get(tf.upper())
            hit = resolve(g, tf, sr.input)
            if al is not None and (al.use == "default" or hit is None or hit[0].kind != "model"):
                if ag_key:
                    agjobs.append((tf, al))
                    continue
                would.add((tf.upper(), sr.input))
            if hit is None:
                if verbose:
                    print(f"[craftgrn] {sid}: no model or fallback for {tf} with input {sr.input}; skipped")
                continue
            e, how = hit
            if e.kind != "model":
                jobs.append((tf, e, "fallback", e.kind.replace("_", " "), float(e[ccol])))
                continue
            if e.archive not in loaded:
                loaded[e.archive] = load_model(fetch_model(e, cache, model_dir), genome=g)
            note = ", partial input; cutoff from native input)" if how == "partial" else ")"
            label = f"{e.input} model (tier {e.tier}{note}"
            jobs.append((tf, loaded[e.archive], "partial" if how == "partial" else "native", label, float(e[ccol])))
        # one threaded motif scan per sample for every TF (the region sequences are read once)
        req: dict[str, MotifSpec] = {}
        for _, mo, how, _, _ in jobs:
            for spec, key in _specs(mo, g) if how != "fallback" else [fallback_spec(mo.tf, g)]:
                if spec is not None:
                    req[key] = spec
        if req:
            sr.prefetch(req, threads)
        for tf, mo, how, label, cut in jobs:
            s = score_fallback(mo.kind, sr, mo.tf, g) if how == "fallback" else score_model(mo, sr, how, threads)
            call = None if np.isnan(cut) else np.where(s >= cut, "bound", "unbound")
            out.append(_frame(sid, tf, sr, s, call, label, "fallback" if how == "fallback" else "model"))
        if agjobs:
            out += _alphagenome(sid, sr, g, agjobs, ag_key, ccol, obj.project / "alphagenome_cache", verbose)
        if verbose:
            print(f"[craftgrn] {sid}: {len(sr)} regions ({sr.input}), {len(want)} TF(s) requested")
    if would and verbose:
        print(
            f"[craftgrn] {len({t for t, _ in would})} TF(s) would be scored by AlphaGenome 2 with an AlphaGenome "
            "API key (argument alphagenome_key or environment variable ALPHAGENOME_API_KEY)"
        )
    obj.tfbs = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=OUT_COLUMNS)
    obj.save()
    return obj


def _alphagenome(
    sid: str,
    sr: SampleRegions,
    genome: str,
    agjobs: list[tuple[str, pd.Series]],
    key: str,
    ccol: str,
    cache: Any,
    verbose: bool,
) -> list[pd.DataFrame]:
    """AlphaGenome 2 scores of one sample's regions for the listed TFs (one batched set of API calls)."""
    lines = [(tf, al.factors.split(";"), al.conditions.split(";")) for tf, al in agjobs]
    reg = sr.regions
    say = (lambda m: print(f"[craftgrn] {sid}: {m}")) if verbose else None
    sc = ag2.score_peaks(
        genome,
        reg.chrom.to_numpy(),
        reg.start.to_numpy(),
        reg.end.to_numpy(),
        lines,
        cache,
        api_key=key,
        threads=AG2_THREADS,
        progress=say,
    )
    out = []
    for k, (tf, al) in enumerate(agjobs):
        s, cut = sc[:, k], float(al[ccol])
        call = None if np.isnan(cut) else np.where(s >= cut, "bound", "unbound").astype(object)
        if call is not None:
            call[np.isnan(s)] = None
        out.append(_frame(sid, tf, sr, s, call, AG2_LABEL[al.use], "alphagenome"))
    return out


def _frame(
    sid: str, tf: str, sr: SampleRegions, s: np.ndarray, call: np.ndarray | None, label: str, source: str
) -> pd.DataFrame:
    d = sr.regions[["chrom", "start", "end"]].copy()
    d.insert(0, "tf", tf)
    d.insert(0, "sample_id", sid)
    d["binding_score"] = s
    d["binding_call"] = pd.Series(call if call is not None else [pd.NA] * len(d), dtype="string").to_numpy()
    d["model"] = label
    d["input"] = sr.input
    d["source"] = source
    return d

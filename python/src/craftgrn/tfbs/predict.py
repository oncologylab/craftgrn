"""predict_tfbs(): score every region of every input sample for the requested TFs with the picked (or chosen) models."""

from __future__ import annotations

import os
from collections.abc import Sequence
from typing import Any

import lightgbm as lgb
import numpy as np
import pandas as pd

from craftgrn.core.genome import Fasta
from craftgrn.core.object import LABEL_ASSAYS, CraftGRN
from craftgrn.tfbs import alphagenome as ag2
from craftgrn.tfbs import choose, store
from craftgrn.tfbs.features import DENOVO_KEY, MotifSpec, SampleRegions, feature_matrix, pct, sample_regions
from craftgrn.tfbs.motifs import motif_library
from craftgrn.tfbs.regions import region_ids
from craftgrn.tfbs.registry import (
    TFBSModel,
    alphagenome_lines,
    check_local_model,
    cutoff_column,
    fetch_model,
    read_model,
    registry,
)
from craftgrn.tfbs.tf_names import check_tf_names

OUT_COLUMNS = [
    "sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call",
    "model", "input", "source", "chosen_by",
]  # fmt: skip
AG2_LABEL = {"default": "AlphaGenome 2 (default with a key)", "fallback": "AlphaGenome 2 (fallback)"}
AG2_THREADS = 8  # parallel API requests


def _booster(text: str) -> lgb.Booster:
    return lgb.Booster(model_str=text)


def motif_spec(m: TFBSModel) -> tuple[MotifSpec | None, str]:
    """Motif matrices a model scores with, and their cache key.

    A model archive may carry its own matrices (motif.jaspar / denovo_motif.jaspar). When its card names matrices
    per part (`motif_parts`, e.g. {'K': ['MA0466.4']} for an H3K27ac model trained on JASPAR 2024 scores), each
    part of the sample is scanned with those; parts it does not name use the built-in library matrices."""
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


def score_model(m: TFBSModel, sr: SampleRegions, served_as: str = "native", threads: int = 1) -> np.ndarray:
    """Score one model on one sample's regions (start model, TF prior model, or their 50 / 50 percentile blend)."""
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
    models: dict[str, str] | str | os.PathLike[str] | None = None,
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
    how likely each transcription factor (TF) is to bind there.

    Each TF is scored by one model. Unless you choose, CraftGRN picks the best one for each TF and data type from:

    * ``"craftgrn"``: the ready-made CraftGRN model;
    * ``"alphagenome"``: AlphaGenome 2, a Google DeepMind model that predicts TF binding from the DNA sequence alone.
      Used only with an AlphaGenome API key. Privacy: with a key, the DNA coordinates of your regions (not your data
      files) are sent to Google's AlphaGenome service;
    * your own models, made with :func:`train_local_tfbs_model`.

    If your metadata table has ChIP peaks of the TF with role ``evaluation``, every candidate is tested on them and
    the one with the highest TF-specific AUPRC wins; a message names it. Otherwise the candidates' scores from their
    own tests decide (:func:`list_tfbs_models` shows them). A TF with no model gets a simple score from its DNA motif
    (``"fallback"``).

    Each region gets two values:

    * ``binding_score``: higher means more likely bound. Use it to rank the regions of one sample. It is not a
      probability.
    * ``binding_call``: ``"bound"`` or ``"unbound"``, from a cutoff on ``binding_score``. The cutoff is set so that
      about ``target_precision`` of the regions called bound were truly bound when the model was tested on cell types
      it had not seen. The real share on your data can differ. ``binding_call`` is empty (NA) when a model has no such
      cutoff; :func:`list_tfbs_models` says which models have one.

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
    models : dict, folder path or None, default None
        Choose the model of some TFs yourself. None lets CraftGRN pick for every TF. Give a dict keyed by TF, for
        example ``{"GATA1": "GATA1_nutrient", "TAL1": "craftgrn"}``: each value is ``"craftgrn"``, ``"alphagenome"``,
        the name of one of your models (see :func:`list_tfbs_models`) or the folder of a model. TFs you do not name
        are picked automatically. You can also give a folder that holds one model folder per TF. Rows of your
        metadata table with assay ``model`` (tf = the TF, path = the model name) choose models too; this argument
        wins over them. A model row holds for every data type, or only for the one its file_type names (``"ATAC"``,
        ``"DNase"``, ``"H3K27ac"`` or ``"ATAC+H3K27ac"``). A model is chosen per TF and data type, not per sample:
        the sample_id of a model row is ignored.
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
        Columns: sample_id, tf, chrom, start, end, binding_score, binding_call, model (a description of the model),
        input (the data type used), source (``"craftgrn"``, ``"alphagenome"``, ``"fallback"`` or the name of your
        model) and chosen_by (``"auto"`` or ``"user"``). The table is also saved in the project folder as
        ``tfbs_predictions.tsv.gz``.

    Examples
    --------
    >>> import tempfile
    >>> import craftgrn as cg
    >>> from craftgrn.core.resources import shared_path
    >>> example_dir = shared_path("example")
    >>> obj = cg.create_craftgrn_object(example_dir / "metadata.tsv", tempfile.mkdtemp())
    >>> my_model = example_dir / "models" / "CTCF_ATAC"
    >>> obj = cg.predict_tfbs(obj, tfs=["CTCF"], models={"CTCF": my_model}, verbose=False)
    >>> obj.tfbs[["tf", "source", "chosen_by"]].iloc[0].tolist()
    ['CTCF', 'CTCF_ATAC', 'user']

    Ready-made models (downloads the hg38 model bundle, about 352 MB, on first use):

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
    specs = choose.user_specs(md, models, g)
    mine = {str(c["tf"]).upper(): str(c["tf"]) for c in store.stored_cards(g).values()}
    for (k, _), v in specs.items():
        mine.setdefault(k, str(v.card["tf"]) if isinstance(v, TFBSModel) else k)
    if tfs is not None:
        tfs = check_tf_names(list(tfs), g, extra=list(mine), unknown="keep", verbose=verbose)
    ag_key = alphagenome_key if alphagenome_key is not None else os.environ.get("ALPHAGENOME_API_KEY", "")
    ag = alphagenome_lines(g)
    ctx = _Context(obj, fa_obj, cache, model_dir, bool(ag_key), ag_key, specs, verbose)
    out = []
    for sid in sids:
        sr = sample_regions(md, sid, g, fa_obj)
        reg = registry(g)
        a = ag[ag.input == sr.input]
        if tfs is not None:
            want = list(tfs)
        else:
            names = {t.upper(): t for t in reg[reg.input == sr.input].tf}
            for k, v in mine.items():
                names.setdefault(k, v)
            if ag_key:  # every TF: add the TFs that only AlphaGenome scores for this input
                for t in a.tf:
                    names.setdefault(t.upper(), t)
            else:
                ctx.would |= {(t.upper(), sr.input) for t in a.tf if t.upper() not in names}
            want = sorted(names.values())
        jobs: list[tuple[str, Any, str, str, float, str, str]] = []  # (tf, model or line, how, label, cut, source, by)
        agjobs: list[tuple[str, pd.Series, str]] = []  # (tf, AlphaGenome line, chosen_by)
        for tf in want:
            c, by = ctx.pick(tf, sr)
            if c is None:
                if verbose:
                    print(f"[craftgrn] {sid}: no model or fallback for {tf} with input {sr.input}; skipped")
                continue
            if c.kind == "alphagenome":
                assert c.line is not None
                agjobs.append((tf, c.line, by))
            elif c.kind == "fallback":
                assert c.line is not None
                jobs.append(
                    (tf, c.line, "fallback", c.line.kind.replace("_", " "), float(c.line[ccol]), "fallback", by)
                )
            elif c.kind == "craftgrn":
                e = c.line
                assert e is not None
                note = ", partial input; cutoff from native input)" if c.how == "partial" else ")"
                how = "partial" if c.how == "partial" else "native"
                jobs.append((tf, ctx.ready(e), how, f"{e.input} model (tier {e.tier}{note}", float(e[ccol]), "craftgrn",
                             by))  # fmt: skip
            else:
                m = choose.load(c, g)
                jobs.append((tf, m, "native", f"your model ({m.card['input']})", float(m.card.get(ccol, np.nan)),
                             c.name, by))  # fmt: skip
        # one threaded motif scan per sample for every TF (the region sequences are read once)
        req: dict[str, MotifSpec] = {}
        for _, mo, how, _, _, _, _ in jobs:
            spec, key = motif_spec(mo) if how != "fallback" else fallback_spec(mo.tf, g)
            if spec is not None:
                req[key] = spec
        if req:
            sr.prefetch(req, threads)
        for tf, mo, how, label, cut, source, by in jobs:
            s = score_fallback(mo.kind, sr, mo.tf, g) if how == "fallback" else score_model(mo, sr, how, threads)
            call = None if np.isnan(cut) else np.where(s >= cut, "bound", "unbound")
            out.append(_frame(sid, tf, sr, s, call, label, source, by))
        if agjobs:
            out += _alphagenome(sid, sr, g, agjobs, ag_key, ccol, obj.project / "alphagenome_cache", verbose)
        if verbose:
            print(f"[craftgrn] {sid}: {len(sr)} regions ({sr.input}), {len(want)} TF(s) requested")
    if ctx.would and verbose:
        print(
            f"[craftgrn] {len({t for t, _ in ctx.would})} TF(s) would be scored by AlphaGenome 2 with an AlphaGenome "
            "API key (argument alphagenome_key or environment variable ALPHAGENOME_API_KEY)"
        )
    obj.tfbs = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=OUT_COLUMNS)
    obj.save()
    return obj


def _fmt(x: float) -> str:
    return "no score" if np.isnan(x) else f"{x:.3f}"


class _Context:
    """State of one predict_tfbs() call: loaded models, your choices and the pick of each TF and input."""

    def __init__(
        self, obj: CraftGRN, fa: Fasta | None, cache: Any, model_dir: Any, with_key: bool, key: str,
        specs: dict[tuple[str, str], Any], verbose: bool,
    ) -> None:  # fmt: skip
        self.obj, self.g, self.fa, self.cache, self.model_dir = obj, obj.genome, fa, cache, model_dir
        self.with_key, self.key, self.specs, self.verbose = with_key, key, specs, verbose
        self.loaded: dict[str, TFBSModel] = {}
        self.picks: dict[tuple[str, str], tuple[choose.Candidate | None, str]] = {}
        self.would: set[tuple[str, str]] = set()  # (TF, input) pairs that would use AlphaGenome with a key
        self.eval_regions: dict[str, SampleRegions] = {}

    def ready(self, e: pd.Series) -> TFBSModel:
        if e.archive not in self.loaded:
            self.loaded[e.archive] = read_model(fetch_model(e, self.cache, self.model_dir), genome=self.g)
        return self.loaded[e.archive]

    def pick(self, tf: str, sr: SampleRegions) -> tuple[choose.Candidate | None, str]:
        spec = choose.spec_for(self.specs, tf, sr.input)
        if spec is not None:  # your choice: checked against every sample
            c = self._user(tf, sr, spec)
            return c, "user"
        k = (tf.upper(), sr.input)
        if k not in self.picks:
            self.picks[k] = (self._auto(tf, sr), "auto")
        return self.picks[k]

    def _user(self, tf: str, sr: SampleRegions, spec: Any) -> choose.Candidate | None:
        r = choose.resolve_user(spec, self.g)
        if r == store.READY_MADE:
            cands = [c for c in choose.ready_made(self.g, tf, sr.input, False, resolve) if c.kind != "alphagenome"]
            return cands[0] if cands else None
        if r == store.ALPHAGENOME:
            a = alphagenome_lines(self.g)
            a = a[(a.tf.str.upper() == tf.upper()) & (a.input == sr.input)]
            if a.empty:
                raise ValueError(f"AlphaGenome cannot score {tf} on {sr.input}; see list_tfbs_models('{self.g}')")
            if not self.with_key:
                raise ValueError(
                    f"you chose alphagenome for {tf}: give an AlphaGenome API key (argument alphagenome_key or "
                    "environment variable ALPHAGENOME_API_KEY)"
                )
            return choose.Candidate("alphagenome", "alphagenome", 0, line=a.iloc[0])
        assert isinstance(r, choose.Candidate)
        m = choose.load(r, self.g)
        if m.card["genome"] != self.g:
            raise ValueError(f"model for {tf} is for {m.card['genome']}, object is {self.g}")
        check_local_model(m, tf, sr, self.fa)
        return r

    def _auto(self, tf: str, sr: SampleRegions) -> choose.Candidate | None:
        cands = choose.ready_made(self.g, tf, sr.input, self.with_key, resolve)
        if not self.with_key:
            a = alphagenome_lines(self.g)
            a = a[(a.tf.str.upper() == tf.upper()) & (a.input == sr.input)]
            has_model = any(c.kind == "craftgrn" for c in cands)
            if len(a) and (a.use.iloc[0] == "default" or not has_model):
                self.would.add((tf.upper(), sr.input))
        cands += [u for u in choose.user_candidates(self.g, tf) if u.card and choose.fits(u.card, sr, self.fa)]
        models = [c for c in cands if c.kind != "fallback"]
        if not models:
            return cands[0] if cands else None
        if len(models) == 1:
            return models[0]
        ev = self._eval_samples(tf, sr.input)
        if ev:
            vals = {c.name: self._eval_auprc(c, tf, ev) for c in models}
            if not all(np.isnan(v) for v in vals.values()):
                best = choose.order([choose.Candidate(c.name, c.kind, c.priority, vals[c.name]) for c in models])[0]
                win = next(c for c in models if c.name == best.name)
                if self.verbose:
                    rest = ", ".join(f"{c.name} {_fmt(vals[c.name])}" for c in models if c is not win)
                    print(
                        f"[craftgrn] {tf} ({sr.input}): {win.name} picked, TF-specific AUPRC {_fmt(vals[win.name])} "
                        f"on your evaluation data (n = {len(ev)}; {rest})"
                    )
                return win
        ranked = choose.order(models)
        if self.verbose:
            rest = ", ".join(f"{c.name} {_fmt(c.auprc)}" for c in ranked[1:])
            # AlphaGenome over the ready-made model is the paired result, not these scores (choose.paired_place)
            why = (
                "picked: it beat the ready-made model on the same held-out cell lines; TF-specific AUPRC"
                if ranked[0].kind == "alphagenome" and any(c.kind == "craftgrn" for c in ranked)
                else "picked by held-out TF-specific AUPRC"
            )
            print(
                f"[craftgrn] {tf} ({sr.input}): {ranked[0].name} {why} "
                f"{_fmt(ranked[0].auprc)} ({rest}; different tests)"
            )
        return ranked[0]

    def _eval_samples(self, tf: str, input: str) -> list[str]:
        md = self.obj.metadata
        ev = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "evaluation") & (md.tf.str.upper() == tf.upper())]
        out = []
        for sid in sorted(set(ev.sample_id)):
            er = self._eval_region(sid)
            if er is not None and er.input == input:
                out.append(sid)
        return out

    def _eval_region(self, sid: str) -> SampleRegions | None:
        if sid not in self.eval_regions:
            md = self.obj.metadata
            if not (md.assay.isin(("ATAC", "DNase", "H3K27ac")) & (md.role == "input") & (md.sample_id == sid)).any():
                return None
            self.eval_regions[sid] = sample_regions(md, sid, self.g, self.fa)
        return self.eval_regions[sid]

    def _eval_auprc(self, c: choose.Candidate, tf: str, sids: list[str]) -> float:
        from craftgrn.tfbs.train import _metrics, chip_labels

        md = self.obj.metadata
        vals = []
        for sid in sids:
            er = self.eval_regions[sid]
            files = md[md.assay.isin(LABEL_ASSAYS) & (md.role == "evaluation") & (md.sample_id == sid)
                       & (md.tf.str.upper() == tf.upper())]  # fmt: skip
            bound = chip_labels(er, files, self.g, 50000)[1]
            if c.kind == "alphagenome":
                assert c.line is not None
                lines = [(tf, c.line.factors.split(";"), c.line.conditions.split(";"))]
                reg = er.regions
                s = ag2.score_peaks(self.g, reg.chrom.to_numpy(), reg.start.to_numpy(), reg.end.to_numpy(), lines,
                                    self.obj.project / "alphagenome_cache", api_key=self.key,
                                    threads=AG2_THREADS)[:, 0]  # fmt: skip
                if np.isnan(s).all():
                    vals.append(float("nan"))
                    continue
                s = np.where(np.isnan(s), np.nanmin(s) - 1, s)
            elif c.kind == "craftgrn":
                assert c.line is not None
                s = score_model(self.ready(c.line), er, "partial" if c.how == "partial" else "native")
            else:
                s = score_model(choose.load(c, self.g), er, "native")
            sig = er.atac if er.atac is not None else er.k27
            assert sig is not None
            vals.append(_metrics(bound, s, sig, region_ids(er.regions).to_numpy())["tf_specific_auprc"])
        v = np.asarray(vals, np.float64)
        return float(np.nanmedian(v)) if (~np.isnan(v)).any() else float("nan")


def _alphagenome(
    sid: str,
    sr: SampleRegions,
    genome: str,
    agjobs: list[tuple[str, pd.Series, str]],
    key: str,
    ccol: str,
    cache: Any,
    verbose: bool,
) -> list[pd.DataFrame]:
    """AlphaGenome 2 scores of one sample's regions for the listed TFs (one batched set of API calls)."""
    lines = [(tf, al.factors.split(";"), al.conditions.split(";")) for tf, al, _ in agjobs]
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
    for k, (tf, al, by) in enumerate(agjobs):
        s, cut = sc[:, k], float(al[ccol])
        call = None if np.isnan(cut) else np.where(s >= cut, "bound", "unbound").astype(object)
        if call is not None:
            call[np.isnan(s)] = None
        out.append(_frame(sid, tf, sr, s, call, AG2_LABEL[al.use], "alphagenome", by))
    return out


def _frame(
    sid: str, tf: str, sr: SampleRegions, s: np.ndarray, call: np.ndarray | None, label: str, source: str, by: str
) -> pd.DataFrame:
    d = sr.regions[["chrom", "start", "end"]].copy()
    d.insert(0, "tf", tf)
    d.insert(0, "sample_id", sid)
    d["binding_score"] = s
    d["binding_call"] = pd.Series(call if call is not None else [pd.NA] * len(d), dtype="string").to_numpy()
    d["model"] = label
    d["input"] = sr.input
    d["source"] = source
    d["chosen_by"] = by
    return d

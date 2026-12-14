"""The built-in list of TFs CraftGRN supports (ready-made models, motif fallbacks, AlphaGenome 2 lines), their other
names (aliases, previous symbols), and checking TF names against it. Same rules as R (R/tf_names.R)."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from functools import lru_cache
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from craftgrn.core.genome import check_genome
from craftgrn.core.resources import shared_path
from craftgrn.tfbs.registry import INPUT_KEYS, alphagenome_lines, registry

if TYPE_CHECKING:
    from craftgrn.core.object import CraftGRN

TIERS = {"A": 1, "B": 2, "C": 3}
ALTS = {
    "ATAC": ("ATAC",), "DNase": ("DNase", "ATAC"), "H3K27ac": ("H3K27ac",),
    "ATAC+H3K27ac": ("ATAC+H3K27ac", "ATAC", "H3K27ac"),
}  # fmt: skip


@lru_cache(maxsize=4)
def _aliases(genome: str) -> pd.DataFrame:
    return pd.read_csv(shared_path("models", f"aliases_{genome}.tsv"), sep="\t", dtype=str, keep_default_na=False)


@lru_cache(maxsize=4)
def _official(genome: str) -> dict[str, str]:
    """Upper-case name -> official spelling (mouse: the MGI spelling when the files have both, e.g. Ahr and AHR)."""
    out: dict[str, str] = {}
    for x in sorted(set(registry(genome).tf) | set(alphagenome_lines(genome).tf)):
        k = x.upper()
        if k not in out or (out[k] == out[k].upper() and x != x.upper()):
            out[k] = x
    return out


def _ord(v: Iterable[str]) -> str:
    s = set(v)
    return ";".join(k for k in INPUT_KEYS if k in s)


def _group(t: pd.DataFrame, col: str, keep: Any) -> dict[str, list[str]]:
    t = t[keep]
    out: dict[str, list[str]] = {}
    for tf, v in zip(t.tf.str.upper(), t[col]):
        out.setdefault(tf, []).append(v)
    return out


@lru_cache(maxsize=4)
def _build(genome: str) -> pd.DataFrame:
    off = _official(genome)
    reg = registry(genome)
    ag = alphagenome_lines(genome)
    ho = pd.read_csv(shared_path("models", f"heldout_{genome}.tsv"), sep="\t", dtype=str, keep_default_na=False)
    al = _aliases(genome)
    tl = {x.upper() for x in shared_path("models", f"tf_list_{genome}.txt").read_text().split()}
    mod = _group(reg, "input", reg.kind == "model")
    fb = _group(reg, "input", reg.kind != "model")
    tier = _group(reg, "tier", reg.kind == "model")
    agd = _group(ag, "input", ag.use == "default")
    agf = _group(ag, "input", ag.use == "fallback")
    perf = _group(ho, "performance_tier", ho.performance_tier != "")
    als = _group(al, "alias", np.ones(len(al), bool))
    rows = []
    for k, tf in off.items():
        m, f = mod.get(k, []), fb.get(k, [])
        t = [TIERS[x] for x in tier.get(k, []) if x in TIERS]
        p = [int(x) for x in perf.get(k, []) if x.isdigit()]
        rows.append({
            "tf": tf,
            "aliases": ";".join(sorted(set(als.get(k, [])))),
            "in_tf_list": "yes" if k in tl else "no",
            "source": "model" if m else ("fallback" if f else "alphagenome"),
            "model_inputs": _ord(m),
            "fallback_inputs": _ord(set(f) - set(m)),
            "alphagenome_default": _ord(agd.get(k, [])),
            "alphagenome_fallback": _ord(agf.get(k, [])),
            "training_tier": min(t) if t else 4,
            "performance_tier": min(p) if p else pd.NA,
        })  # fmt: skip
    out = pd.DataFrame(rows)
    out["performance_tier"] = out.performance_tier.astype("Int64")
    out = out.iloc[sorted(range(len(out)), key=lambda i: out.tf.iloc[i].upper())]
    return out.reset_index(drop=True)


def supported_tfs(x: CraftGRN | str, input: str | None = None) -> pd.DataFrame:
    """List the TFs CraftGRN supports.

    The built-in list of transcription factors (TFs) that :func:`predict_tfbs` can score for a genome, with the data
    types that have a ready-made model and the TF's other names. Nothing is downloaded.

    Parameters
    ----------
    x : CraftGRN or str
        A CraftGRN object (its genome is used), or ``"hg38"`` (human) or ``"mm10"`` (mouse).
    input : str, optional
        Show only TFs with a ready-made model or fallback for one data type: ``"ATAC"``, ``"DNase"``, ``"H3K27ac"``
        or ``"ATAC+H3K27ac"``. None shows all.

    Returns
    -------
    pandas.DataFrame
        One row per TF:

        * ``tf``: the official name (HGNC for human, MGI for mouse);
        * ``aliases``: other names you can use, such as old symbols, separated by ``;``;
        * ``in_tf_list``: ``"yes"`` for a TF on the CraftGRN TF list (about 1,600 human TFs, from HGNC with their
          DNA-binding domains; mouse = their orthologs), ``"no"`` for other DNA-associated factors that AlphaGenome 2
          or a model can still score (for example EP300 or POLR2A);
        * ``source``: what scores the TF without an AlphaGenome key: ``"model"`` (a ready-made model for at least
          one data type), ``"fallback"`` (only a simple score from the TF's DNA motif and the peak signal) or
          ``"alphagenome"`` (only AlphaGenome 2, which needs an API key);
        * ``model_inputs``: data types with a ready-made model;
        * ``fallback_inputs``: data types scored by the motif fallback;
        * ``alphagenome_default``: data types where AlphaGenome 2 is used instead of the model when you give a key
          (it scored better in tests);
        * ``alphagenome_fallback``: data types where AlphaGenome 2 scores the TF when you give a key and there is
          no model;
        * ``training_tier``: how much training data the best model had: 1 = 3 or more cell types, 2 = 2, 3 = 1,
          4 = no model;
        * ``performance_tier``: how well the best model found the TF's own binding sites on data it was not trained
          on (median TF-specific AUPRC): 1 = 0.65 or more and better than a random TF, 2 = 0.55 to 0.65,
          3 = below 0.55; missing = not tested.

    Examples
    --------
    >>> import craftgrn as cg
    >>> tfs = cg.supported_tfs("hg38")
    >>> tfs.loc[tfs.tf == "BMAL1", "aliases"].item()
    'ARNTL;ARNTL1;JAP3;MOP3;PASD3;bHLHe5'
    """
    genome = x if isinstance(x, str) else x.genome
    check_genome(genome)
    if input is not None and input not in INPUT_KEYS:
        raise ValueError(f"input must be one of {', '.join(INPUT_KEYS)}")
    out = _build(genome)
    if input is not None:
        keep = [input in f"{a};{b}".split(";") for a, b in zip(out.model_inputs, out.fallback_inputs)]
        out = out[keep]
    return out.reset_index(drop=True).copy()


def _lev(a: str, b: str) -> int:
    """Edit distance with swaps of two neighbouring letters (optimal string alignment), case-insensitive."""
    a, b = a.upper(), b.upper()
    n, m = len(a), len(b)
    d = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        d[i][0] = i
    for j in range(m + 1):
        d[0][j] = j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d[i][j] = min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] != b[j - 1]))
            if i > 1 and j > 1 and a[i - 1] == b[j - 2] and a[i - 2] == b[j - 1]:
                d[i][j] = min(d[i][j], d[i - 2][j - 2] + 1)
    return d[n][m]


def _close_matches(name: str, genome: str) -> list[str]:
    """Up to 3 supported names within edit distance 2, closest first, official names before aliases."""
    off = list(_official(genome).values())
    al = _aliases(genome)
    cand = off + list(al.alias)
    show = off + [f"{a} (= {t})" for a, t in zip(al.alias, al.tf)]
    is_alias = [0] * len(off) + [1] * len(al)
    hits = []
    for i, c in enumerate(cand):
        if abs(len(c) - len(name)) <= 2:
            d = _lev(c, name)
            if d <= 2:
                hits.append((d, is_alias[i], show[i].upper(), show[i]))
    out: list[str] = []
    for h in sorted(hits, key=lambda h: h[:3]):
        if h[3] not in out:
            out.append(h[3])
    return out[:3]


def check_tf_names(
    tfs: Sequence[str], genome: str, extra: Iterable[str] = (), unknown: str = "error", verbose: bool = True
) -> list[str]:
    """Official names (any case) and aliases become the official name; an alias of several TFs or an unknown name
    raises (unknown = 'error') or is kept as given with a message (unknown = 'keep'). ``extra`` names (e.g. your own
    models) are always accepted as given."""
    off = _official(genome)
    al = _aliases(genome)
    ext = {e.upper() for e in extra}
    au = al.alias.str.upper()
    out: list[str] = []
    bad: list[str] = []
    for x in tfs:
        if x.upper() in ext:
            out.append(x)
            continue
        if x.upper() in off:
            out.append(off[x.upper()])
            continue
        hit = list(dict.fromkeys(al.tf[au == x.upper()]))
        if len(hit) == 1:
            if verbose:
                print(f"[craftgrn] {x} is another name of {hit[0]}; using {hit[0]}")
            out.append(hit[0])
            continue
        if len(hit) > 1:
            why = f"{x} is another name of several TFs ({', '.join(hit)}); give one of them"
        else:
            cm = _close_matches(x, genome)
            why = (
                f"{x} is not in the CraftGRN TF list for {genome}"
                + (f"; did you mean {', '.join(cm)}?" if cm else ".")
                + f' See supported_tfs("{genome}").'
            )
        if unknown == "error":
            bad.append(why)
        else:
            if verbose:
                print(f"[craftgrn] {why}")
            out.append(x)
    if bad:
        raise ValueError("\n".join(bad))
    return out


def supported_counts(obj: CraftGRN) -> dict[str, Any]:
    """Data types (input keys) of the object's samples, and how many listed TFs can be scored on them."""
    from craftgrn.core.object import INPUT_ASSAYS
    from craftgrn.tfbs.features import input_key

    md = obj.metadata
    ins = md[md.assay.isin(INPUT_ASSAYS) & (md.role == "input")]
    have = {input_key(set(g.assay)) for _, g in ins.groupby("sample_id")}
    keys = [k for k in INPUT_KEYS if k in have]
    s = supported_tfs(obj)
    want = {w for k in keys for w in ALTS[k]}

    def ok(a: pd.Series, b: pd.Series, w: set[str]) -> np.ndarray:
        return np.array([bool(set(f"{x};{y}".split(";")) & w) for x, y in zip(a, b)], bool)

    own = ok(s.model_inputs, s.fallback_inputs, want)
    ag = ok(s.alphagenome_default, s.alphagenome_fallback, set(keys))
    mod = ok(s.model_inputs, s.model_inputs, want)
    return {"keys": keys, "total": len(s), "scored": int(own.sum()), "model": int((own & mod).sum()),
            "ag_more": int((ag & ~own).sum())}  # fmt: skip


def label_name(md: pd.DataFrame, tf: str, genome: str) -> str:
    """Metadata TF label used for training ``tf``: the same name (any case), else a label that is another name of
    the same TF. Raises with the TFs that have training ChIP when none fits."""
    from craftgrn.core.object import LABEL_ASSAYS

    labs = list(dict.fromkeys(md.tf[md.assay.isin(LABEL_ASSAYS) & (md.role == "training_label")]))
    if tf.upper() in {x.upper() for x in labs}:
        return tf
    want = check_tf_names([tf], genome, unknown="keep", verbose=False)[0]
    off = check_tf_names(labs, genome, unknown="keep", verbose=False)
    hit = [lab for lab, o in zip(labs, off) if o.upper() == want.upper()]
    if hit:
        print(f"[craftgrn] {tf} is another name of {hit[0]} in your metadata; using {hit[0]}")
        return hit[0]
    raise ValueError(
        f"no {tf} ChIP / CUT&Tag / CUT&RUN files with role 'training_label'"
        + (f"; TFs with training files: {', '.join(sorted(labs))}" if labs else "")
    )

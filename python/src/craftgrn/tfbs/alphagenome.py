"""AlphaGenome 2 (AG2) binding scores for craftgrn (used only with an AlphaGenome API key).

This one file serves both packages: the Python package imports it, and the R package runs the same file through
reticulate (a copy in R/inst/python/craftgrn_alphagenome.py, written by dev/sync_shared.sh). It needs only numpy and,
for the API calls, the ``alphagenome`` package.

Recipe (as the AG2 evaluation of the CraftGRN models): 1 Mb windows tiled so that their central halves cover the
peaks; per 128 bp bin log1p(max(CHIP_TF signal, 0)), max over the TF's tracks, stored as float16; per peak the max
over the bins it overlaps, then the max over the TF's panel of AG2 conditions. Peaks without a value (e.g. on
chromosomes outside chr1-22 / chr1-19 and chrX) get NaN.

Windows are cached on disk, one file per (genome, condition, chromosome, window): ``<cache>/<genome>/<condition>/
<chrom>/w<start>.npz`` with arrays ``tfs`` (track factor names) and ``vals`` (float16, factors x bins). A cached
window is reused when it holds every factor needed; otherwise it is fetched again and rewritten with the union.
Only DNA coordinates and public condition IDs go to the API; the key is never printed, logged or stored.
"""

from __future__ import annotations

import os
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike

WINDOW = 1_048_576
BIN = 128
KEEP = WINDOW // 2
OFFSET = (WINDOW - KEEP) // 2
NB = KEEP // BIN
CHROMS = {
    "hg38": {f"chr{i}" for i in range(1, 23)} | {"chrX"},
    "mm10": {f"chr{i}" for i in range(1, 20)} | {"chrX"},
}
ORGANISM = {"hg38": "HOMO_SAPIENS", "mm10": "MUS_MUSCULUS"}
RETRY = ("RESOURCE_EXHAUSTED", "UNAVAILABLE", "DEADLINE_EXCEEDED", "INTERNAL")


def call_with_backoff(fn: Callable, *args, tries: int = 8, sleep: Callable = time.sleep, **kw):
    """Call ``fn``; on rate limits / transient API errors wait 5 s, doubling up to 600 s, at most ``tries`` times."""
    delay = 5.0
    for k in range(tries):
        try:
            return fn(*args, **kw)
        except Exception as e:  # gRPC errors carry code(); the message never holds the key
            code = getattr(e, "code", lambda: None)
            code = code() if callable(code) else code
            name = getattr(code, "name", type(e).__name__)
            if k == tries - 1 or name not in RETRY:
                raise
            sleep(delay)
            delay = min(delay * 2, 600.0)
    raise RuntimeError("unreachable")


def make_client(api_key: str):
    """(dna_client module, client) of AlphaGenome 2."""
    try:
        from alphagenome.models.v2 import dna_client
    except ImportError as e:  # pragma: no cover - depends on the user's environment
        raise ImportError(
            "AlphaGenome scores need the 'alphagenome' Python package: pip install 'craftgrn[alphagenome]'"
        ) from e
    return dna_client, dna_client.create(api_key)


def bins_of(start: np.ndarray, end: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """First and one-past-last 128 bp bin of each region (at least one bin)."""
    b0 = np.asarray(start, np.int64) // BIN
    b1 = np.maximum(b0 + 1, -(-np.asarray(end, np.int64) // BIN))
    return b0, b1


def window_values(values: np.ndarray, factors: Sequence[str], track_factors: Sequence[str], ws: int) -> np.ndarray:
    """float16 (len(factors) x NB): per factor the max over its tracks of log1p(max(signal, 0)) in the central half.

    ``values`` = CHIP_TF values (bins x tracks) of the request starting at max(ws, 0); ``track_factors`` = the
    tracks' factor names (upper case). A factor without a track in the condition gets NaN."""
    tf = np.asarray([str(x).upper() for x in track_factors])
    shift = (max(ws, 0) - ws) // BIN  # window clipped at the chromosome start
    v = np.asarray(values, np.float32)[(OFFSET // BIN) - shift : ((OFFSET + KEEP) // BIN) - shift]
    out = np.full((len(factors), NB), np.nan, np.float16)
    for i, f in enumerate(factors):
        j = np.flatnonzero(tf == f)
        if len(j):
            out[i] = np.log1p(np.clip(v[:, j], 0, None)).max(axis=1).astype(np.float16)
    return out


def _cache_file(cache: Path, genome: str, cond: str, chrom: str, cs: int) -> Path:
    return cache / genome / cond.replace(":", "") / chrom / f"w{cs}.npz"


def _read(path: Path) -> tuple[list[str], np.ndarray] | None:
    if not path.exists():
        return None
    with np.load(path, allow_pickle=False) as z:
        return [str(x) for x in z["tfs"]], z["vals"]


def _write(path: Path, factors: list[str], vals: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.stem}.{os.getpid()}.tmp.npz")
    np.savez_compressed(tmp, tfs=np.array(factors), vals=vals)
    tmp.replace(path)


def score_peaks(
    genome: str,
    chrom: ArrayLike,
    start: ArrayLike,
    end: ArrayLike,
    lines: Sequence[tuple[str, Sequence[str], Sequence[str]]],
    cache: str | os.PathLike[str],
    api_key: str | None = None,
    threads: int = 4,
    progress: Callable[[str], None] | None = None,
    predict: Callable | None = None,
) -> np.ndarray:
    """AG2 score of every peak for every line; float64 array (peaks x lines), NaN where no value.

    ``lines`` = (TF, factor names, conditions) per output column. ``predict(chrom, ws, cond)`` -> (values, track
    factor names) replaces the API (tests); otherwise ``api_key`` is required."""
    chr_ = np.asarray(chrom, dtype=str)
    cache = Path(cache)
    out = np.full((len(chr_), len(lines)), np.nan)
    if not len(lines) or not len(chr_):
        return out
    need: dict[str, list[str]] = {}  # condition -> factor names
    for _, factors, conds in lines:
        for c in conds:
            need.setdefault(c, [])
            need[c] += [f.upper() for f in factors if f.upper() not in need[c]]
    ok = np.isin(chr_, sorted(CHROMS[genome]))
    b0, b1 = bins_of(np.asarray(start, np.int64), np.asarray(end, np.int64))
    # windows per chromosome: every KEEP tile holding a bin of a peak
    wins: dict[str, list[int]] = {}
    for ch in np.unique(chr_[ok]):
        i = ok & (chr_ == ch)
        t0, t1 = b0[i] * BIN // KEEP, (b1[i] - 1) * BIN // KEEP
        ws = np.unique(np.concatenate([np.arange(a, b + 1) for a, b in zip(t0, t1)]))
        wins[str(ch)] = [int(x) * KEEP for x in ws]
    todo = []
    for cond, factors in need.items():
        for ch, css in wins.items():
            for cs in css:
                got = _read(_cache_file(cache, genome, cond, ch, cs))
                if got is None or not set(factors) <= set(got[0]):
                    todo.append((cond, ch, cs, sorted(set(factors) | (set(got[0]) if got else set()))))
    n_all = sum(len(v) for v in wins.values()) * len(need)
    if todo:
        if predict is None:
            if not api_key:
                raise ValueError("an AlphaGenome API key is needed")
            dc, client = make_client(api_key)
            from alphagenome.data import genome as agg

            org = getattr(dc.Organism, ORGANISM[genome])

            def predict(ch: str, ws: int, cond: str):
                o = call_with_backoff(
                    client.predict_interval,
                    agg.Interval(ch, max(ws, 0), max(ws, 0) + WINDOW),
                    requested_outputs=[dc.OutputType.CHIP_TF],
                    condition=cond,
                    organism=org,
                )
                return o.chip_tf.values, o.chip_tf.metadata.transcription_factor.astype(str).tolist()

        def fetch(job):
            cond, ch, cs, factors = job
            ws = cs - OFFSET
            values, tf = predict(ch, ws, cond)
            _write(_cache_file(cache, genome, cond, ch, cs), factors, window_values(values, factors, tf, ws))
            return job

        if progress:
            progress(f"AlphaGenome: {len(todo)} of {n_all} windows to fetch ({n_all - len(todo)} cached)")
        step = max(1, len(todo) // 10)
        with ThreadPoolExecutor(max(1, int(threads))) as ex:
            for k, _ in enumerate(ex.map(fetch, todo), 1):
                if progress and (k % step == 0 or k == len(todo)):
                    progress(f"AlphaGenome: {k} / {len(todo)} windows fetched")
    # per (condition, chromosome): factor x bin vectors from the cached windows; per peak max over its bins
    for cond, factors in need.items():
        cols = [k for k, (_, f, c) in enumerate(lines) if cond in c]
        for ch, css in wins.items():
            i = np.flatnonzero(ok & (chr_ == ch))
            nbin = int(b1[i].max())
            dense = np.full((len(factors), nbin + NB), np.nan, np.float32)
            for cs in css:
                hit = _read(_cache_file(cache, genome, cond, ch, cs))
                assert hit is not None
                tfs, vals = hit
                ix = [tfs.index(f) for f in factors]
                w0 = cs // BIN
                dense[:, w0 : w0 + NB] = vals[ix].astype(np.float32)
            o = np.argsort(b0[i], kind="stable")
            idx = np.empty(2 * len(i), np.int64)
            idx[0::2], idx[1::2] = b0[i][o], b1[i][o]
            for k in cols:
                fset = [factors.index(f.upper()) for f in lines[k][1]]
                v = np.fmax.reduce(dense[fset], axis=0) if len(fset) > 1 else dense[fset[0]]  # type: ignore[call-overload]
                ext = np.append(v, np.float32(np.nan))
                peak = np.full(len(i), np.nan)
                peak[o] = np.fmax.reduceat(ext, idx)[0::2]
                out[i, k] = np.fmax(out[i, k], peak)
    return out

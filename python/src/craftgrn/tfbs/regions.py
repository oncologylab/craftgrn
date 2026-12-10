"""Region sets used as prediction units: peak unions, ATAC + H3K27ac merged regions and interval overlaps.

All intervals are 0-based, half-open; frames carry chrom, start, end (int64) and a float64 value column.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def region_ids(df: pd.DataFrame) -> pd.Series:
    return df.chrom.astype(str) + ":" + df.start.astype(str) + "-" + df.end.astype(str)


def peak_union(peaks: list[pd.DataFrame], chroms: list[str], agg: str = "max") -> pd.DataFrame:
    """Overlapping peaks fused into regions (book-ended peaks stay separate).

    signal = per file the max signal of its peaks in the region, then `agg` ('sum' or 'max') over files.
    Regions are ordered by chromosome (order of `chroms`) and start.
    """
    x = pd.concat([p.assign(exp=i) for i, p in enumerate(peaks)], ignore_index=True)
    order = {c: i for i, c in enumerate(chroms)}
    x = x[x.chrom.isin(order)]
    x = x.assign(ci=x.chrom.map(order)).sort_values(["ci", "start", "end"], kind="stable", ignore_index=True)
    out = []
    for _, g in x.groupby("ci", sort=True):
        ci = int(g.ci.iloc[0])
        s, e = g.start.to_numpy(), g.end.to_numpy()
        prev_end = np.maximum.accumulate(e)
        cid = np.cumsum(np.r_[True, s[1:] >= prev_end[:-1]]) - 1
        reg = pd.DataFrame({"cid": cid, "start": s, "end": e, "exp": g.exp.to_numpy(), "signal": g.signal.to_numpy()})
        span = reg.groupby("cid").agg(start=("start", "min"), end=("end", "max"))
        per = reg.groupby(["cid", "exp"]).signal.max().groupby("cid")
        sig = per.sum() if agg == "sum" else per.max()
        span["signal"] = sig.reindex(span.index).to_numpy(np.float64)
        span["chrom"] = chroms[int(ci)]
        out.append(span)
    cols = ["chrom", "start", "end", "signal"]
    if not out:
        return pd.DataFrame({c: pd.Series(dtype=t) for c, t in zip(cols, (str, np.int64, np.int64, np.float64))})
    return pd.concat(out, ignore_index=True)[cols]


def merge_ids(iv: pd.DataFrame) -> tuple[np.ndarray, pd.DataFrame]:
    """bedtools merge -d 0 (overlapping or book-ended intervals fused): region index per interval + the regions."""
    o = np.lexsort((iv.end.to_numpy(), iv.start.to_numpy(), iv.chrom.to_numpy()))
    ch, s, e = iv.chrom.to_numpy()[o], iv.start.to_numpy()[o], iv.end.to_numpy()[o]
    same = ch[1:] == ch[:-1]
    run = np.empty_like(e)
    starts = np.r_[0, np.flatnonzero(~same) + 1]
    for a, b in zip(starts, np.r_[starts[1:], len(o)]):
        run[a:b] = np.maximum.accumulate(e[a:b])
    new = np.ones(len(o), bool)
    new[1:] = (~same) | (s[1:] > run[:-1])
    rid_s = np.cumsum(new) - 1
    rid = np.empty(len(o), np.int64)
    rid[o] = rid_s
    reg = (
        pd.DataFrame({"rid": rid_s, "chrom": ch, "start": s, "end": e})
        .groupby("rid")
        .agg(chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"))
        .reset_index(drop=True)
    )
    return rid, reg


def reduce_by(rid: np.ndarray, n: int, v: np.ndarray, how: str, fill: float = np.nan) -> np.ndarray:
    s = pd.Series(np.asarray(v, np.float64)).groupby(rid)
    r = s.max() if how == "max" else s.sum()
    out = np.full(n, fill, np.float64)
    out[r.index.to_numpy()] = r.to_numpy()
    return out


def overlap_max(regions: pd.DataFrame, peaks: pd.DataFrame) -> np.ndarray:
    """Per region (disjoint, sorted by start within chromosome) the max signal of overlapping peaks; 0 when none."""
    out = np.zeros(len(regions))
    idx_all = np.arange(len(regions))
    for c, ix in regions.groupby("chrom", sort=False).indices.items():
        gp = peaks[peaks.chrom == c]
        if gp.empty:
            continue
        us, ue, idx = regions.start.to_numpy()[ix], regions.end.to_numpy()[ix], idx_all[ix]
        lo = np.searchsorted(ue, gp.start.to_numpy(), side="right")
        hi = np.searchsorted(us, gp.end.to_numpy(), side="left")
        n = np.maximum(hi - lo, 0)
        k = n > 0
        if not k.any():
            continue
        n, lo, sig = n[k], lo[k], gp.signal.to_numpy()[k]
        tgt = np.repeat(lo, n) + np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        np.maximum.at(out, idx[tgt], np.repeat(sig, n))
    return out

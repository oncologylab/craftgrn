"""Kernels against brute-force references."""

import numpy as np
import pandas as pd

from craftgrn.tfbs.metrics import auprc, auroc, match_pairs
from craftgrn.tfbs.motifs import log_odds
from craftgrn.tfbs.regions import merge_ids, overlap_max, peak_union


def _brute_auroc(y: np.ndarray, s: np.ndarray) -> float:
    pos, neg = s[y], s[~y]
    return float(np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg]))


def test_auroc_auprc() -> None:
    rng = np.random.default_rng(0)
    y = rng.random(300) < 0.3
    s = np.round(rng.random(300) + 0.3 * y, 2)
    assert abs(auroc(y, s) - _brute_auroc(y, s)) < 1e-12
    o = np.argsort(-s, kind="mergesort")
    ap, tp, prev = 0.0, 0, 0.0
    for t in np.unique(s)[::-1]:
        k = s >= t
        tp = int((y & k).sum())
        rec = tp / y.sum()
        ap += (rec - prev) * tp / k.sum()
        prev = rec
    assert abs(auprc(y, s) - ap) < 1e-12
    assert o.size == 300


def test_peak_union_and_merge() -> None:
    a = pd.DataFrame({"chrom": ["chr1"] * 3, "start": [0, 50, 100], "end": [60, 100, 150], "signal": [1.0, 2, 3]})
    b = pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [20], "signal": [5.0]})
    u = peak_union([a, b], ["chr1"], agg="sum")
    # [0,60) and [50,100) overlap; [100,150) is book-ended -> separate
    assert u[["start", "end"]].values.tolist() == [[0, 100], [100, 150]]
    assert u.signal.tolist() == [2 + 5, 3]
    rid, reg = merge_ids(a[["chrom", "start", "end"]])
    assert reg[["start", "end"]].values.tolist() == [[0, 150]] and set(rid) == {0}
    ov = overlap_max(u[["chrom", "start", "end"]], b)
    assert ov.tolist() == [5.0, 0.0]


def test_matching_takes_nearest_free_unbound() -> None:
    sig = np.array([10.0, 9.0, 1.0, 9.5, 2.0, 8.0])
    bound = np.array([0, 1])
    unbound = np.array([2, 3, 4, 5])
    b, u = match_pairs(sig, bound, unbound, np.arange(6))
    assert dict(zip(b.tolist(), u.tolist())) == {0: 3, 1: 5}


def test_log_odds() -> None:
    c = np.array([[10, 0, 0, 0], [0, 0, 0, 10]], float)
    lo = log_odds(c)
    assert lo.shape == (2, 4)
    assert np.allclose(lo[0], np.log2(np.array([10.2, 0.2, 0.2, 0.2]) / 10.8 / 0.25))

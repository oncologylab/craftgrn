"""AUROC / AUPRC (same values as scikit-learn roc_auc_score / average_precision_score) and the openness-matched
(TF-specific) set: each bound region paired with the unused unbound region of nearest openness signal."""

from __future__ import annotations

import numpy as np
import pandas as pd


def auroc(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y, bool)
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = pd.Series(np.asarray(s, np.float64)).rank(method="average").to_numpy()
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def auprc(y: np.ndarray, s: np.ndarray) -> float:
    """Average precision: sum over distinct thresholds of (recall step) x precision."""
    y = np.asarray(y, bool)
    if not y.any() or y.all():
        return float("nan")
    o = np.argsort(-np.asarray(s, np.float64), kind="mergesort")
    ys, ss = y[o], np.asarray(s, np.float64)[o]
    last = np.r_[np.flatnonzero(np.diff(ss) != 0), len(ss) - 1]
    tp = np.cumsum(ys)[last]
    prec = tp / (last + 1)
    rec = tp / y.sum()
    return float(np.sum(np.diff(np.r_[0.0, rec]) * prec))


def match_pairs(
    signal: np.ndarray, bound: np.ndarray, unbound: np.ndarray, tie: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Bound regions (highest signal first; ties by `tie`) each take the free unbound region with the nearest signal."""
    if not len(bound) or not len(unbound):
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    uo = unbound[np.lexsort((tie[unbound], signal[unbound]))]
    ua = signal[uo]
    bo = bound[np.lexsort((tie[bound], -signal[bound]))]
    ab = signal[bo]
    n = len(uo)
    pos = np.searchsorted(ua, ab).tolist()
    ual, abl = ua.tolist(), ab.tolist()
    right, left_p = list(range(n + 1)), list(range(n + 1))
    pb, pu = [], []
    for k in range(len(bo)):
        r = pos[k]
        while right[r] != r:
            right[r] = right[right[r]]
            r = right[r]
        j = pos[k]
        while left_p[j] != j:
            left_p[j] = left_p[left_p[j]]
            j = left_p[j]
        left = j - 1
        if r >= n and left < 0:
            break
        c = left if r >= n else r if left < 0 else (left if abl[k] - ual[left] < ual[r] - abl[k] else r)
        right[c] = c + 1
        left_p[c + 1] = c
        pb.append(k)
        pu.append(c)
    return bo[np.asarray(pb, np.int64)], uo[np.asarray(pu, np.int64)]


def tf_specific(y: np.ndarray, score: np.ndarray, signal: np.ndarray, tie: np.ndarray) -> tuple[float, float, int]:
    """TF-specific AUROC / AUPRC on the openness-matched set (0.5 AUROC = no better than openness) and n pairs."""
    y = np.asarray(y, bool)
    b, u = match_pairs(np.asarray(signal, np.float64), np.flatnonzero(y), np.flatnonzero(~y), np.asarray(tie))
    if len(b) == 0:
        return float("nan"), float("nan"), 0
    idx = np.r_[b, u]
    return auroc(y[idx], score[idx]), auprc(y[idx], score[idx]), len(b)

"""Live AlphaGenome 2 check: runs only with ALPHAGENOME_API_KEY set and the alphagenome package installed."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

from craftgrn.tfbs import alphagenome as ag2

pytest.importorskip("alphagenome")
KEY = os.environ.get("ALPHAGENOME_API_KEY", "")
pytestmark = pytest.mark.skipif(not KEY, reason="no AlphaGenome API key (ALPHAGENOME_API_KEY)")


def test_live_scores_are_finite_and_cached(tmp_path: Path) -> None:
    chrom, start, end = ["chr12"] * 3, [6_534_000, 6_600_000, 6_700_000], [6_534_400, 6_600_300, 6_700_200]
    lines = [("CTCF", ["CTCF"], ["EFO:0002067"])]
    s = ag2.score_peaks("hg38", chrom, start, end, lines, tmp_path, api_key=KEY)
    assert np.isfinite(s).all()
    calls: list[int] = []
    again = ag2.score_peaks("hg38", chrom, start, end, lines, tmp_path, predict=lambda *a: calls.append(1))
    assert not calls and np.array_equal(again, s)

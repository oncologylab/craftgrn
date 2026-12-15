"""AlphaGenome 2 support, with the API replaced by a fake (no key, no network). Live checks: test_alphagenome_live."""

from __future__ import annotations

import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import craftgrn as cg
import craftgrn.tfbs.predict as pr
from craftgrn.tfbs import alphagenome as ag2
from craftgrn.tfbs import choose

NB_WIN = ag2.WINDOW // ag2.BIN


class FakeAPI:
    """Deterministic CHIP_TF values per (chromosome, window, condition); tracks FAKE (2 tracks) and OTHER."""

    tracks = ["FAKE", "OTHER", "FAKE"]

    def __init__(self) -> None:
        self.calls = 0

    def __call__(self, ch: str, ws: int, cond: str):
        self.calls += 1
        rng = np.random.default_rng(zlib.crc32(f"{ch}|{cond}".encode()))
        full = rng.normal(1.0, 2.0, size=(3_000_000 // ag2.BIN + NB_WIN, 3)).astype(np.float32)
        b = max(ws, 0) // ag2.BIN
        return full[b : b + NB_WIN], self.tracks

    @staticmethod
    def truth(ch: str, start: int, end: int, conds: list[str]) -> float:
        """Expected score, computed directly: per bin log1p(max(x, 0)) of the FAKE tracks, as float16; max over bins
        and conditions."""
        best = -np.inf
        for cond in conds:
            rng = np.random.default_rng(zlib.crc32(f"{ch}|{cond}".encode()))
            full = rng.normal(1.0, 2.0, size=(3_000_000 // ag2.BIN + NB_WIN, 3)).astype(np.float32)
            b0, b1 = start // ag2.BIN, max(start // ag2.BIN + 1, -(-end // ag2.BIN))
            v = np.log1p(np.clip(full[b0:b1][:, [0, 2]], 0, None)).max(axis=1).astype(np.float16)
            best = max(best, float(v.astype(np.float32).max()))
        return best


def test_score_peaks_matches_direct_computation_and_uses_the_cache(tmp_path: Path) -> None:
    api = FakeAPI()
    chrom = ["chr1", "chr1", "chr2", "chr1", "chrM"]
    start = [100, 524_200, 600_000, 2_000_000, 10]
    end = [400, 524_400, 600_050, 2_000_900, 50]
    lines = [("TF1", ["FAKE"], ["EFO:0002067"]), ("TF2", ["fake"], ["EFO:0002067", "EFO:0001187"])]
    s = ag2.score_peaks("hg38", chrom, start, end, lines, tmp_path, predict=api)
    for i in range(4):
        assert s[i, 0] == FakeAPI.truth(chrom[i], start[i], end[i], ["EFO:0002067"])
        assert s[i, 1] == FakeAPI.truth(chrom[i], start[i], end[i], ["EFO:0002067", "EFO:0001187"])
    assert np.isnan(s[4]).all()  # chrM: no AlphaGenome value
    n = api.calls
    again = ag2.score_peaks("hg38", chrom, start, end, lines, tmp_path, predict=api)
    assert api.calls == n and np.array_equal(again, s, equal_nan=True)


def test_score_peaks_refetches_a_window_missing_a_factor(tmp_path: Path) -> None:
    api = FakeAPI()
    ag2.score_peaks("hg38", ["chr1"], [100], [400], [("X", ["OTHER"], ["c1"])], tmp_path, predict=api)
    assert api.calls == 1
    s = ag2.score_peaks("hg38", ["chr1"], [100], [400], [("TF1", ["FAKE"], ["c1"])], tmp_path, predict=api)
    assert api.calls == 2 and s[0, 0] == FakeAPI.truth("chr1", 100, 400, ["c1"])
    ag2.score_peaks("hg38", ["chr1"], [100], [400], [("X", ["OTHER"], ["c1"])], tmp_path, predict=api)
    assert api.calls == 2  # the rewritten window holds both factors


def test_backoff_retries_rate_limits_only() -> None:
    class Code:
        def __init__(self, name: str) -> None:
            self.name = name

    class ApiError(Exception):
        def __init__(self, name: str) -> None:
            self._c = Code(name)

        def code(self) -> Code:
            return self._c

    waits: list[float] = []
    seen = iter([ApiError("RESOURCE_EXHAUSTED"), ApiError("UNAVAILABLE")])

    def flaky() -> str:
        e = next(seen, None)
        if e is not None:
            raise e
        return "ok"

    assert ag2.call_with_backoff(flaky, sleep=waits.append) == "ok" and waits == [5.0, 10.0]
    with pytest.raises(ApiError):
        ag2.call_with_backoff(lambda: (_ for _ in ()).throw(ApiError("PERMISSION_DENIED")), sleep=waits.append)


@pytest.fixture()
def fake_lines(monkeypatch: pytest.MonkeyPatch) -> None:
    lines = pd.DataFrame(
        {
            "genome": "hg38",
            "tf": ["FAKETF", "FAKETF"],
            "input": ["ATAC", "ATAC+H3K27ac"],
            "use": ["fallback", "fallback"],
            "factors": ["FAKE", "FAKE"],
            "conditions": ["EFO:0002067", "EFO:0002067"],
            "n_tracks": "2",
            "cutoff_p50": [np.nan, 1.0],
            "cutoff_p60": [np.nan, 1.5],
            "cutoff_p70": [np.nan, 2.0],
            "cutoff_note": ["no AG2 score on training rows outside AG2 training", ""],
            "note": "",
        }
    )
    monkeypatch.setattr(pr, "alphagenome_lines", lambda g: lines)
    monkeypatch.setattr(choose, "alphagenome_lines", lambda g: lines)
    monkeypatch.delenv("ALPHAGENOME_API_KEY", raising=False)


def test_predict_tfbs_with_and_without_a_key(
    example: Path, tmp_path: Path, fake_lines: None, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    model = example / "models" / "CTCF_ATAC"
    obj = cg.create_craftgrn_object(example / "metadata.tsv", tmp_path / "proj")
    base = cg.predict_tfbs(obj, tfs=["CTCF"], models={"CTCF": model}, verbose=False).tfbs.copy()
    capsys.readouterr()
    nokey = cg.predict_tfbs(obj, tfs=["CTCF", "FAKETF"], models={"CTCF": model}, verbose=True).tfbs
    assert "1 TF(s) would be scored by AlphaGenome 2" in capsys.readouterr().out
    pd.testing.assert_frame_equal(nokey, base)
    assert set(nokey.source) == {"CTCF_ATAC"} and set(nokey.chosen_by) == {"user"}

    api = FakeAPI()
    real = ag2.score_peaks
    monkeypatch.setattr(pr.ag2, "score_peaks", lambda *a, **k: real(*a, **{**k, "predict": api}))
    t = cg.predict_tfbs(obj, tfs=["CTCF", "FAKETF"], models={"CTCF": model}, alphagenome_key="k", verbose=False).tfbs
    pd.testing.assert_frame_equal(t[t.tf == "CTCF"].reset_index(drop=True), base)
    a = t[t.tf == "FAKETF"]
    assert set(a.source) == {"alphagenome"} and set(a.model) == {"AlphaGenome 2 (fallback)"}
    assert set(a.chosen_by) == {"auto"}
    assert len(a) == (base.tf == "CTCF").sum() and np.isfinite(a.binding_score).all()
    for r in a.head(5).itertuples():
        assert r.binding_score == FakeAPI.truth(r.chrom, r.start, r.end, ["EFO:0002067"])
    assert a[a.input == "ATAC"].binding_call.isna().all()  # no cutoff for this line
    b = a[a.input == "ATAC+H3K27ac"]
    assert (b.binding_call == np.where(b.binding_score >= 1.5, "bound", "unbound")).all()
    assert (tmp_path / "proj" / "alphagenome_cache" / "hg38" / "EFO0002067").is_dir()

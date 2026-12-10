"""Peak file reading and checks (narrowPeak: signalValue, column 7; bed: score, column 5)."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import IO

import numpy as np
import pandas as pd

from craftgrn.core.genome import CHROMS, detect_hg19, normalize_chrom

SIGNAL_COLUMN = {"narrowPeak": 6, "bed": 4}  # 0-based


def _open(path: Path) -> IO[str]:
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def read_peaks(path: str | Path, file_type: str, genome: str) -> pd.DataFrame:
    """chrom, start, end, signal of a peak file, UCSC chromosome names; checks the genome build of hg38 files."""
    if file_type not in SIGNAL_COLUMN:
        raise ValueError(f"{path}: Module 1 reads peak files (narrowPeak or bed), got file_type '{file_type}'")
    col = SIGNAL_COLUMN[file_type]
    rows = []
    with _open(Path(path)) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) <= col:
                raise ValueError(
                    f"{path}: {file_type} needs >= {col + 1} tab-separated columns (signal in column {col + 1})"
                )
            rows.append((f[0], f[1], f[2], f[col]))
    if not rows:
        raise ValueError(f"{path}: no peaks")
    d = pd.DataFrame(rows, columns=["chrom", "start", "end", "signal"])
    try:
        d = d.astype({"start": np.int64, "end": np.int64, "signal": np.float64})
    except ValueError as e:
        raise ValueError(f"{path}: start / end / signal columns must be numeric ({e})") from None
    d["chrom"] = normalize_chrom(d.chrom)
    d = d[d.end > d.start]
    on = d.chrom.isin(CHROMS[genome]).mean()
    if on < 0.5:
        raise ValueError(
            f"{path}: only {on:.0%} of peaks are on {genome} chromosomes ({', '.join(CHROMS[genome][:3])} ...)"
        )
    if genome == "hg38" and detect_hg19(d):
        raise ValueError(f"{path}: peak positions match hg19 TSSs, not hg38; lift the file over to hg38 first")
    return d.reset_index(drop=True)

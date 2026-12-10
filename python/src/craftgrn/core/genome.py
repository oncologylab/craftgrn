"""Genome helpers: standard chromosomes, chromosome naming, indexed FASTA access, build check."""

from __future__ import annotations

import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd

from craftgrn.core.resources import shared_path

GENOMES = ("hg38", "mm10")
CHROMS: dict[str, list[str]] = {
    "hg38": [f"chr{i}" for i in range(1, 23)] + ["chrX"],
    "mm10": [f"chr{i}" for i in range(1, 20)] + ["chrX"],
}
# Chromosome index used by the TF site prior (chr1..chr22, chrX, chrY -> 0..23, both genomes).
PRIOR_CHROM_INDEX = {f"chr{c}": i for i, c in enumerate([str(x) for x in range(1, 23)] + ["X", "Y"])}


def check_genome(genome: str) -> str:
    if genome not in GENOMES:
        raise ValueError(f"genome must be one of {', '.join(GENOMES)}, got {genome!r}")
    return genome


def normalize_chrom(names: pd.Series) -> pd.Series:
    """Ensembl-style names ('1', 'X', 'MT') -> UCSC style ('chr1', 'chrX', 'chrM'); UCSC names unchanged."""
    s = names.astype(str)
    bare = ~s.str.startswith("chr")
    if bare.any():
        s = s.where(~bare, "chr" + s.str.replace(r"^MT$", "M", regex=True))
    return s


class Fasta:
    """Random access to an uncompressed FASTA file through its .fai index (built next to the file if absent)."""

    def __init__(self, path: str | os.PathLike[str]) -> None:
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"FASTA file not found: {self.path}")
        if self.path.suffix == ".gz":
            raise ValueError(f"compressed FASTA is not supported, decompress it first: {self.path}")
        fai = Path(str(self.path) + ".fai")
        if not fai.exists():
            build_fai(self.path, fai)
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with open(fai) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        self._fh = open(self.path, "rb")

    def close(self) -> None:
        self._fh.close()

    def __enter__(self) -> Fasta:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def fetch(self, chrom: str, start: int, end: int) -> bytes:
        """Bases [start, end) (0-based, half-open), clipped to the chromosome; b'' for an unknown chromosome."""
        if chrom not in self.index:
            return b""
        length, offset, lbases, lbytes = self.index[chrom]
        start, end = max(start, 0), min(end, length)
        if end <= start:
            return b""
        first = offset + (start // lbases) * lbytes + start % lbases
        last = offset + ((end - 1) // lbases) * lbytes + (end - 1) % lbases
        self._fh.seek(first)
        raw = self._fh.read(last - first + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"")


def build_fai(fasta: Path, fai: Path) -> None:
    """Write a samtools-compatible .fai index (equal line lengths within each sequence are required)."""
    rows = []
    name, length, offset, lbases, lbytes, pos = None, 0, 0, 0, 0, 0
    with open(fasta, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    rows.append(f"{name}\t{length}\t{offset}\t{lbases}\t{lbytes}\n")
                name = line[1:].split()[0].decode()
                length, lbases, lbytes = 0, 0, 0
                offset = pos + len(line)
            else:
                n = len(line.rstrip(b"\r\n"))
                if lbases == 0:
                    lbases, lbytes = n, len(line)
                length += n
            pos += len(line)
    if name is not None:
        rows.append(f"{name}\t{length}\t{offset}\t{lbases}\t{lbytes}\n")
    fai.write_text("".join(rows))


def tss_hit_share(peaks: pd.DataFrame, build: str) -> float:
    """Share of peaks within +-1 kb of a TSS specific to `build` (TSS 1-kb bins that differ between hg19 and hg38)."""
    path = shared_path("genome", f"tss_bins_{build}.tsv.gz")
    with gzip.open(path, "rt") as fh:
        t = pd.read_csv(fh, sep="\t")
    keys = set(zip(t.chrom, t.bin))
    mid = ((peaks.start.to_numpy() + peaks.end.to_numpy()) // 2) // 1000
    ch = peaks.chrom.to_numpy()
    hit = np.fromiter(((c, b + d) in keys for c, b in zip(ch, mid) for d in (-1, 0, 1)), bool, 3 * len(peaks))
    return float(hit.reshape(-1, 3).any(axis=1).mean()) if len(peaks) else 0.0


def detect_hg19(peaks: pd.DataFrame) -> bool:
    """True when hg38 peaks look like hg19 coordinates (many more hits on hg19-only TSS positions)."""
    if len(peaks) < 500:
        return False
    a, b = tss_hit_share(peaks, "hg38"), tss_hit_share(peaks, "hg19")
    return b > 2 * a and b >= 0.01

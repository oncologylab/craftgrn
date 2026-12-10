"""Motif score: max PWM log2-odds over both strands and all positions of a region.

Log-odds = log2(((count + 0.2) / (column total + 0.8)) / 0.25) (uniform background); N bases score -1000;
regions shorter than the motif get -inf. Sums are accumulated in float32, position by position, which the
R implementation reproduces bit for bit. De novo motifs (feature f_dn) were scored in training with the L2 block
scanner: positions summed in blocks of DENOVO_BLOCK, block sums then added (scan block = 5 here); that rounding is
reproduced too, so their scores match the training tables exactly.
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from craftgrn.core.genome import Fasta
from craftgrn.core.resources import shared_path

CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    CODE[ord(_b)] = CODE[ord(_b.lower())] = _i


def log_odds(counts: np.ndarray) -> np.ndarray:
    """counts: positions x 4 (A, C, G, T) -> positions x 4 log2-odds (float64)."""
    c = np.asarray(counts, np.float64)
    if c.ndim != 2 or c.shape[1] != 4:
        raise ValueError("a motif matrix must have 4 columns (A, C, G, T)")
    return np.log2(((c + 0.2) / (c.sum(axis=1, keepdims=True) + 0.8)) / 0.25)


class EncodedRegions:
    """Concatenated base codes of a region set (0-3 = ACGT, 4 = other) with region offsets."""

    def __init__(self, fasta: Fasta, regions: pd.DataFrame) -> None:
        chunks, offsets, pos = [], [0], 0
        for c, s, e in zip(regions.chrom.to_numpy(), regions.start.to_numpy(), regions.end.to_numpy()):
            b = fasta.fetch(str(c), int(s), int(e))
            chunks.append(CODE[np.frombuffer(b, dtype=np.uint8)])
            pos += len(b)
            offsets.append(pos)
        self.codes = np.concatenate(chunks) if chunks else np.zeros(0, np.uint8)
        self.offsets = np.asarray(offsets, dtype=np.int64)

    def __len__(self) -> int:
        return len(self.offsets) - 1


DENOVO_BLOCK = 5
CHUNK_BASES = 1 << 18  # bases per scanning task (fits the float32 work arrays in cache)


def _chunks(offsets: np.ndarray) -> list[tuple[int, int]]:
    """Contiguous region ranges [i0, i1) of about CHUNK_BASES bases each."""
    out, i0, n = [], 0, len(offsets) - 1
    while i0 < n:
        i1 = int(np.searchsorted(offsets, offsets[i0] + CHUNK_BASES, side="right")) - 1
        i1 = min(max(i1, i0 + 1), n)
        out.append((i0, i1))
        i0 = i1
    return out


def _strands(lo: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    lo5 = np.concatenate([lo, np.full((lo.shape[0], 1), -1e3)], axis=1)
    rc = lo5[::-1][:, [3, 2, 1, 0, 4]]
    return lo5.astype(np.float32), rc.astype(np.float32)


def _scan_chunk(
    seq: np.ndarray, offsets: np.ndarray, sets: list[list[tuple[np.ndarray, np.ndarray]]], blocks: Sequence[int]
) -> np.ndarray:
    """Max score of every matrix set in the regions of one chunk (offsets relative to seq)."""
    n = len(offsets) - 1
    out = np.full((n, len(sets)), -np.inf, dtype=np.float32)
    starts = offsets[:-1]
    buf = np.empty(len(seq), dtype=np.float32)
    blk = np.empty(len(seq), dtype=np.float32)
    for j, mats in enumerate(sets):
        bs = blocks[j]
        for fwd, rev in mats:
            w = fwd.shape[0]
            total = len(seq) - w + 1
            ends = offsets[1:] - w + 1
            idx = np.flatnonzero(ends > starts)
            if total <= 0 or not len(idx):
                continue
            bounds = np.empty(2 * len(idx), dtype=np.int64)
            bounds[0::2], bounds[1::2] = starts[idx], ends[idx]
            b = buf[:total]
            for mat in (fwd, rev):
                s = np.zeros(total + 1, dtype=np.float32)
                s[-1] = -np.inf
                if bs <= 1:
                    for k in range(w):
                        np.take(mat[k], seq[k : k + total], out=b)
                        s[:total] += b
                else:
                    t = blk[:total]
                    for k0 in range(0, w, bs):
                        np.take(mat[k0], seq[k0 : k0 + total], out=t)
                        for k in range(k0 + 1, min(k0 + bs, w)):
                            np.take(mat[k], seq[k : k + total], out=b)
                            t += b
                        s[:total] += t
                out[idx, j] = np.maximum(out[idx, j], np.maximum.reduceat(s, bounds)[0::2])
    return out


def scan_many(
    enc: EncodedRegions, sets: Sequence[Sequence[np.ndarray]], threads: int = 1, blocks: Sequence[int] | None = None
) -> np.ndarray:
    """Max log-odds per region for each matrix set (max over the set's matrices, strands and positions).
    `blocks`: per set, 1 = position-by-position float32 sums (default), DENOVO_BLOCK = de novo block sums.

    Returns regions x sets (float64 of a float32 sum). Regions are split into chunks scanned in `threads`
    threads; every region's value is computed within one chunk, so the result does not depend on `threads`."""
    prep = [[_strands(lo) for lo in mats] for mats in sets]
    bl = list(blocks) if blocks is not None else [1] * len(sets)
    n = len(enc)
    out = np.full((n, len(sets)), -np.inf, dtype=np.float32)
    if n == 0 or not sets:
        return out.astype(np.float64)
    off = enc.offsets

    def run(c: tuple[int, int]) -> None:
        i0, i1 = c
        o = off[i0 : i1 + 1]
        out[i0:i1] = _scan_chunk(enc.codes[o[0] : o[-1]], o - o[0], prep, bl)

    chunks = _chunks(off)
    if threads > 1 and len(chunks) > 1:
        with ThreadPoolExecutor(max_workers=threads) as ex:
            list(ex.map(run, chunks))
    else:
        for c in chunks:
            run(c)
    return out.astype(np.float64)


def scan_max(enc: EncodedRegions, mats: Sequence[np.ndarray], threads: int = 1) -> np.ndarray:
    """Max log-odds over matrices, strands and positions within each region (float64 of a float32 sum)."""
    return scan_many(enc, [mats], threads)[:, 0]


def read_jaspar(text: str) -> list[tuple[str, str, np.ndarray]]:
    """JASPAR count format ('>id<TAB>name' then rows 'A [ ... ]' .. 'T [ ... ]') -> (id, name, positions x 4 counts)."""
    out: list[tuple[str, str, np.ndarray]] = []
    head: list[str] | None = None
    rows: list[list[float]] = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if head is not None:
                out.append((head[0], head[-1], np.array(rows, np.float64).T))
            head, rows = line[1:].split(), []
        elif line:
            rows.append([float(x) for x in line.split("[")[1].split("]")[0].split()])
    if head is not None:
        out.append((head[0], head[-1], np.array(rows, np.float64).T))
    return out


def write_jaspar(mats: Sequence[tuple[str, str, np.ndarray]]) -> str:
    """Inverse of read_jaspar (counts written with full float precision)."""
    out = []
    for mid, tf, c in mats:
        out.append(f">{mid}\t{tf}\n")
        for b, col in zip("ACGT", np.asarray(c, np.float64).T):
            out.append(f"{b} [ " + " ".join(repr(float(v)) for v in col) + " ]\n")
    return "".join(out)


_LIB: dict[str, dict[str, list[tuple[str, np.ndarray]]]] = {}


def motif_library(genome: str) -> dict[str, list[tuple[str, np.ndarray]]]:
    """Built-in motifs: TF -> [(matrix id, positions x 4 counts)].

    HOCOMOCO v13 primary matrix where it exists, else all JASPAR 2024 matrices of the TF."""
    if genome not in _LIB:
        lib: dict[str, list[tuple[str, np.ndarray]]] = {}
        for mid, tf, c in read_jaspar(shared_path("motifs", f"{genome}.jaspar").read_text()):
            lib.setdefault(tf, []).append((mid, c))
        _LIB[genome] = lib
    return _LIB[genome]

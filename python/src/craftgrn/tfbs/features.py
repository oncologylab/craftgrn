"""Per-sample region sets and model features (within-sample percentile ranks).

Region set by input: ATAC / DNase = union of the sample's peak files (signal: per file max, summed over files);
H3K27ac = union (signal: max over files); ATAC + H3K27ac = the two unions merged (bedtools merge -d 0;
ATAC signal summed, H3K27ac max, absent = 0; motif score = max over the merged parts).
Features: f_atac / f_k27 = pct(signal), f_pwm / f_dn = pct(motif max log-odds, -inf when the region is shorter
than the motif), f_prior = TF prior (fraction of training experiments bound in the region's 200 bp bin).
pct(x) = average rank / n within the sample's regions.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from craftgrn.core.genome import CHROMS, PRIOR_CHROM_INDEX, Fasta
from craftgrn.core.io import read_peaks
from craftgrn.tfbs.motifs import DENOVO_BLOCK, EncodedRegions, log_odds, scan_many
from craftgrn.tfbs.regions import merge_ids, peak_union, reduce_by

ATAC_LIKE = ("ATAC", "DNase")


def pct(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, np.float64)
    return pd.Series(x).rank(method="average").to_numpy() / max(len(x), 1)


def input_key(assays: set[str]) -> str:
    """Input of a sample from the assays of its peak files."""
    open_ = "ATAC" if "ATAC" in assays else ("DNase" if "DNase" in assays else "")
    if open_ == "ATAC" and "H3K27ac" in assays:
        return "ATAC+H3K27ac"
    if open_:
        return open_
    if "H3K27ac" in assays:
        return "H3K27ac"
    raise ValueError("a sample needs ATAC, DNase or H3K27ac peaks")


MotifSpec = dict[str, list[np.ndarray]]
DENOVO_KEY = "|scan=denovo"  # motif cache keys ending in this are scanned with the de novo block sums


def as_spec(spec: MotifSpec | list[np.ndarray]) -> MotifSpec:
    return spec if isinstance(spec, dict) else {"*": list(spec)}


@dataclass
class SampleRegions:
    """Regions of one sample for one input, with signals and a motif-score cache."""

    sample_id: str
    input: str
    regions: pd.DataFrame  # chrom, start, end
    atac: np.ndarray | None
    k27: np.ndarray | None
    fasta: Fasta | None
    parts: list[tuple[pd.DataFrame, np.ndarray]] = field(default_factory=list)  # (part regions, merged index)
    part_units: list[str] = field(default_factory=list)  # 'A' (ATAC / DNase peaks) or 'K' (H3K27ac) per part
    _enc: list[EncodedRegions] = field(default_factory=list, repr=False)
    _pwm: dict[str, np.ndarray] = field(default_factory=dict, repr=False)

    def __len__(self) -> int:
        return len(self.regions)

    def part_spec(self, spec: MotifSpec) -> list[list[np.ndarray]]:
        """Count matrices scanned in each part: the spec's entry for the part's unit, else its '*' entry."""
        units = self.part_units or ["*"] * len(self.parts)
        return [spec.get(u, spec.get("*", [])) for u in units]

    def prefetch(self, requests: dict[str, MotifSpec], threads: int = 1) -> None:
        """Scan the motifs of many keys in one threaded pass per part (results cached by key)."""
        todo = {k: v for k, v in requests.items() if k not in self._pwm}
        if not todo:
            return
        if self.fasta is None:
            raise ValueError(
                "motif scores need a genome FASTA: add a metadata row with assay 'reference' and "
                "file_type 'fasta' (or pass fasta=)"
            )
        if not self._enc:
            self._enc = [EncodedRegions(self.fasta, p) for p, _ in self.parts]
        keys = list(todo)
        vals = {k: np.full(len(self), -np.inf) for k in keys}
        for pi, (enc, (_, ix)) in enumerate(zip(self._enc, self.parts)):
            sets = [[log_odds(c) for c in self.part_spec(todo[k])[pi]] for k in keys]
            sc = scan_many(enc, sets, threads, [DENOVO_BLOCK if k.endswith(DENOVO_KEY) else 1 for k in keys])
            for j, k in enumerate(keys):
                vals[k] = np.fmax(vals[k], reduce_by(ix, len(self), sc[:, j], "max", -np.inf))
        self._pwm.update(vals)

    def motif_max(self, key: str, spec: MotifSpec | list[np.ndarray], threads: int = 1) -> np.ndarray:
        """Max PWM log-odds of the matrices per region (cached by `key`). `spec`: count matrices (positions x 4)
        for every part, or a dict unit ('A' / 'K' / '*') -> matrices."""
        if key not in self._pwm:
            self.prefetch({key: as_spec(spec)}, threads)
        return self._pwm[key]

    def prior(self, table: pd.DataFrame, n_experiments: int) -> np.ndarray:
        ci = self.regions.chrom.map(PRIOR_CHROM_INDEX)
        ok = ci.notna().to_numpy()
        mid = (self.regions.start.to_numpy() + self.regions.end.to_numpy()) // 2
        b = np.full(len(self), -1, np.int64)
        b[ok] = ci[ok].to_numpy(np.int64) * 2_000_000 + mid[ok] // 200
        hit = pd.Series(table.n_experiments.to_numpy(np.float64), index=table.bin.to_numpy())
        return hit.reindex(b).fillna(0.0).to_numpy() / n_experiments


def _union(files: pd.DataFrame, genome: str, agg: str) -> pd.DataFrame:
    peaks = [read_peaks(p, t, genome) for p, t in zip(files.path, files.file_type)]
    return peak_union(peaks, CHROMS[genome], agg=agg)


def sample_regions(
    md: pd.DataFrame, sample_id: str, genome: str, fasta: Fasta | None, input: str | None = None
) -> SampleRegions:
    """Build the region set of a sample (input chosen from its peak files unless given)."""
    s = md[(md.sample_id == sample_id) & (md.role == "input") & md.assay.isin(("ATAC", "DNase", "H3K27ac"))]
    s = s[s.file_type.isin(("narrowPeak", "bed"))]
    key = input or input_key(set(s.assay))
    open_assay = "DNase" if key == "DNase" or ("ATAC" not in set(s.assay) and key != "H3K27ac") else "ATAC"
    a_files, k_files = s[s.assay == open_assay], s[s.assay == "H3K27ac"]
    need_a, need_k = key in ("ATAC", "DNase", "ATAC+H3K27ac"), key in ("H3K27ac", "ATAC+H3K27ac")
    if (need_a and a_files.empty) or (need_k and k_files.empty):
        raise ValueError(f"sample {sample_id}: input {key} needs peak files that the metadata does not list")
    a = _union(a_files, genome, "sum") if need_a else None
    k = _union(k_files, genome, "max") if need_k else None
    cols = ["chrom", "start", "end"]
    if a is not None and k is not None:
        iv = pd.concat([a[cols], k[cols]], ignore_index=True)
        rid, reg = merge_ids(iv)
        ra, rk = rid[: len(a)], rid[len(a) :]
        atac = reduce_by(ra, len(reg), a.signal.to_numpy(), "sum", 0.0)
        k27 = reduce_by(rk, len(reg), k.signal.to_numpy(), "max", 0.0)
        return SampleRegions(sample_id, key, reg, atac, k27, fasta, [(a[cols], ra), (k[cols], rk)], ["A", "K"])
    u = a if a is not None else k
    assert u is not None
    ix = np.arange(len(u))
    sig = u.signal.to_numpy(np.float64)
    return SampleRegions(
        sample_id,
        key,
        u[cols].reset_index(drop=True),
        sig if a is not None else None,
        sig if k is not None else None,
        fasta,
        [(u[cols], ix)],
        ["A" if a is not None else "K"],
    )


def feature_matrix(
    sr: SampleRegions,
    features: list[str],
    motif: MotifSpec | list[np.ndarray] | None,
    motif_key: str,
    prior: np.ndarray | None = None,
    served_as: str = "native",
) -> np.ndarray:
    """Columns in `features` order. served_as 'partial' maps a missing mark: an ATAC model given H3K27ac reads
    H3K27ac as f_atac and vice versa; an ATAC + H3K27ac model given one input sets the other column to 0."""
    two = {"f_atac", "f_k27"} <= set(features)
    cols = []
    for f in features:
        if f in ("f_atac", "f_k27"):
            own = sr.atac if f == "f_atac" else sr.k27
            other = sr.k27 if f == "f_atac" else sr.atac
            if own is not None:
                cols.append(pct(own))
            elif served_as == "partial" and not two and other is not None:
                cols.append(pct(other))
            elif served_as == "partial" and two:
                cols.append(np.zeros(len(sr)))
            else:
                raise ValueError(f"sample {sr.sample_id}: model needs {f} which input {sr.input} lacks")
        elif f in ("f_pwm", "f_dn"):
            if motif is None:
                raise ValueError("model needs a motif matrix")
            cols.append(pct(np.nan_to_num(sr.motif_max(motif_key, motif), nan=-np.inf)))
        elif f == "f_prior":
            if prior is None:
                raise ValueError("model needs a TF prior table")
            cols.append(prior)
        else:
            raise ValueError(f"unknown feature {f}")
    return np.column_stack(cols) if cols else np.zeros((len(sr), 0))

"""P0 parity: package feature engine vs the episcope training tables (dev only, not shipped).

Usage: python dev/p0_parity.py GENOME KEY TF
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python/src"))
from craftgrn.core.genome import CHROMS, Fasta  # noqa: E402
from craftgrn.tfbs.motifs import EncodedRegions, log_odds, scan_max  # noqa: E402
from craftgrn.tfbs.regions import peak_union, region_ids  # noqa: E402

ET = Path("/data/homes/yl814/episcope_test")
TS = ET / "tfbs_chip_catalogue/training_set"
FASTA = {"hg38": "/data/homes/cy232/genome/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta",
         "mm10": "/data/homes/cy232/genome/mm10_no_alt_analysis_set_ENCODE.fasta"}
H13 = "/data/homes/yl814/genome/H13CORE_jaspar_format.txt"


def read_peaks(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 6], comment="#")
    d.columns = ["chrom", "start", "end", "signal"]
    return d[d.end > d.start]


def find_bed(srx):
    for d in ["chip_atlas/crosscell", "chip_atlas/peaks", "chip_atlas/crosscell_mm10", "chip_atlas/peaks_mm10"]:
        for suf in (".05.bed", ".bed"):
            p = ET / "reference" / d / f"{srx}{suf}"
            if p.exists():
                return p
    return None


def pct(x):
    return pd.Series(x).rank(method="average").to_numpy() / len(x)


def main(g, key, tf, motif):
    a = pd.read_parquet(TS / "tables" / g / key / "A.parquet")
    srx = pd.read_csv(TS / "rows.csv", keep_default_na=False).set_index("key").loc[key, "atac_srx"]
    bed = find_bed(srx)
    u = peak_union([read_peaks(bed)], CHROMS[g], agg="sum")
    u["peak"] = region_ids(u)
    m = a.merge(u, on="peak", how="outer", indicator=True)
    print(f"[{key}] ATAC {srx}: regions stored {len(a)}, package {len(u)}, both {int((m._merge=='both').sum())}")
    both = m[m._merge == "both"]
    print("  atac max |d|", float(np.abs(both.atac - both.signal).max()))
    # motif
    mats = {}
    name = None
    for line in open(H13):
        if line.startswith(">"):
            name = line[1:].split()[0]; mats[name] = []
        elif line.strip():
            mats[name].append([float(v) for v in line.split()])
    lo = log_odds(np.array(mats[motif]).T)
    with Fasta(FASTA[g]) as fa:
        pp = a.peak.str.extract(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$").astype({"start": int, "end": int})
        pw = scan_max(EncodedRegions(fa, pp), [lo])
    st = a.pwm.to_numpy()
    ok = np.isfinite(st)
    print("  pwm max |d|", float(np.abs(pw[ok] - st[ok]).max()), "nonfinite equal", bool((~np.isfinite(pw) == ~ok).all()))
    f_atac, f_pwm = pct(a.atac.to_numpy()), pct(np.nan_to_num(pw, nan=-np.inf))
    mx = pd.read_parquet(TS / "matrices" / g / "A" / f"{tf}.parquet")
    mx = mx[mx.row == key]
    ref = set(zip(np.round(f_atac, 12), np.round(f_pwm, 12)))
    hit = sum((round(x, 12), round(y, 12)) in ref for x, y in zip(mx.f_atac, mx.f_pwm))
    print(f"  matrix rows {len(mx)}: (f_atac, f_pwm) pairs found in package features {hit}")


if __name__ == "__main__":
    main(*sys.argv[1:5])

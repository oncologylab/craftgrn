"""Add held-out scores of AlphaGenome 2 to shared/models/alphagenome_<genome>.tsv.

Source: the AlphaGenome 2 reference table of the shipped Step 2b build (one line per genome, TF, input and held-out
cell line; ag2_mauprc_own = AlphaGenome 2's TF-specific AUPRC on that cell line).

Rule (written before the values were read): per genome, TF and input, keep the lines with in_ag_training false and a
finite ag2_mauprc_own; held-out AUPRC = the median over those cell lines, n = how many cell lines. A combination with
no such line keeps no number (NA). Cell lines in AlphaGenome's own training are left out because AlphaGenome has seen
their data, so they would not be a held-out test.

The three columns are appended to the existing table; every other column and the row order stay as they are.
choose.py / choose.R show this score and rank AlphaGenome against the user's own models by it. They never let it
decide AlphaGenome against the ready-made model: that was decided on the SAME held-out cell lines (the 'use' column,
Step 2b addendum 15), while these medians come from different cell lines and often very few of them. Checked after
this table was written: the pick among ready-made / AlphaGenome / fallback is unchanged for every TF x input of both
registries (hg38 3,419 pairs, mm10 2,074; 0 changed picks, R and Python).

Usage: python dev/alphagenome_heldout.py [AG2_REFERENCE_CSV]
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(
    "/data/homes/yl814/episcope_test/tfbs_step4_per_tf_grid_2026-11-20/metrics/ag2_reference_aud_audpickallN19.csv"
)
TEST = "held-out cell lines (not in AlphaGenome training)"
NEW = ["heldout_auprc", "heldout_n", "heldout_test"]


def heldout(src: Path) -> pd.DataFrame:
    """Median TF-specific AUPRC over held-out cell lines per genome, TF (upper) and input."""
    t = pd.read_csv(src)
    t["in_ag_training"] = t.in_ag_training.astype(str).str.lower().isin(("true", "1"))
    t["ag2_mauprc_own"] = pd.to_numeric(t.ag2_mauprc_own, errors="coerce")
    t = t[~t.in_ag_training & t.ag2_mauprc_own.notna()].copy()
    t["input"] = t.input.astype(str).str.replace(" + ", "+", regex=False)
    t["tf"] = t.tf.astype(str).str.upper()
    g = t.groupby(["genome", "tf", "input"]).ag2_mauprc_own.agg(["median", "size"]).reset_index()
    return g.rename(columns={"median": "heldout_auprc", "size": "heldout_n"})


def main(src: Path) -> None:
    h = heldout(src)
    for g in ("hg38", "mm10"):
        p = ROOT / "shared" / "models" / f"alphagenome_{g}.tsv"
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        t = t.drop(columns=[c for c in NEW if c in t.columns])
        k = h[h.genome == g].set_index(["tf", "input"])
        keys = list(zip(t.tf.str.upper(), t.input))
        t["heldout_auprc"] = [f"{k.heldout_auprc[i]:.4f}" if i in k.index else "NA" for i in keys]
        t["heldout_n"] = [str(int(k.heldout_n[i])) if i in k.index else "NA" for i in keys]
        t["heldout_test"] = [TEST if i in k.index else "NA" for i in keys]
        t.to_csv(p, sep="\t", index=False)
        n = int((t.heldout_auprc != "NA").sum())
        print(f"{p.name}: {n} of {len(t)} lines have a held-out score")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else SRC)

"""Write the binding_call cutoff columns into shared/models/registry_<genome>.tsv. Maintainer tool (not shipped).

usage: python dev/apply_cutoffs.py [CUTOFFS.csv]
CUTOFFS.csv (calibration run output): genome, tf, input, cutoff_p50, cutoff_p60, cutoff_p70, cutoff_note.
Lines it does not list get NA cutoffs and note "not yet calibrated"; listed lines keep their own note (empty = calibrated at
every target precision). A legacy single "cutoff" column is dropped. Every other column is asserted unchanged.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
COLS = ["cutoff_p50", "cutoff_p60", "cutoff_p70"]
KEY = ["genome", "tf", "input"]


def main() -> None:
    cal = pd.read_csv(sys.argv[1], dtype=str, keep_default_na=False) if len(sys.argv) > 1 else None
    for g in ("hg38", "mm10"):
        p = REPO / "shared" / "models" / f"registry_{g}.tsv"
        r = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        keep = [c for c in r.columns if c not in COLS + ["cutoff", "cutoff_note"]]
        out = r[keep].copy()
        if cal is not None:
            c = cal[cal.genome == g][KEY + COLS + ["cutoff_note"]]
            assert not c.duplicated(KEY).any(), "duplicate calibration lines"
            out = out.merge(c.assign(_cal=True), on=KEY, how="left", validate="one_to_one")
        listed = out.pop("_cal").fillna(False).astype(bool) if "_cal" in out else pd.Series(False, index=out.index)
        for col in COLS:
            out[col] = out[col].fillna("NA").replace("", "NA") if col in out else "NA"
        note = out["cutoff_note"].fillna("") if "cutoff_note" in out else pd.Series("", index=out.index)
        out["cutoff_note"] = note.where(listed, "not yet calibrated")
        assert (out[keep] == r[keep]).all().all() and len(out) == len(r)
        out.to_csv(p, sep="\t", index=False)
        n = int((out.cutoff_p60 != "NA").sum())
        print(g, len(out), "lines;", n, "with a target-precision 0.6 cutoff")


if __name__ == "__main__":
    main()

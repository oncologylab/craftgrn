"""Build shared/models/heldout_<genome>.tsv: held-out scores of the ready-made models (one line per TF and input).

Source: the Step 2b tier table of the shipped model per genome x TF x input (all-rows view), the same values as the
performance tiers in MODEL_CARD.md. Only lines with a model in shared/models/registry_<genome>.tsv are kept.
train_tfbs_model(out_dir = ...) shows these next to a user's own model (check "compare to ready-made"); it never
chooses between them.

Usage: python dev/heldout_table.py [TIERS_CSV]
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TIERS = Path("/data/homes/yl814/episcope_test/tfbs_step4_per_tf_grid_2026-11-20/metrics/tiers_aud_audpickallN19.csv")
COLS = [
    "genome",
    "tf",
    "input",
    "evaluation",
    "n_held_out",
    "tf_specific_auroc",
    "tf_specific_auprc",
    "performance_tier",
]


def _evaluation(r: pd.Series) -> str:
    text = f"{r.source} {r.performance_tier_note}".lower()
    return "chromosome split" if ("chromosome" in text or "single training dataset" in text) else "held-out cell lines"


def main(src: Path) -> None:
    t = pd.read_csv(src)
    t = t[t.median_auprc.notna() & t.median_auroc.notna()].copy()
    t["input"] = t.input.str.replace(" + ", "+", regex=False)
    t["evaluation"] = t.apply(_evaluation, axis=1)
    t["n_held_out"] = t.n_folds.astype(int)
    t["tf_specific_auroc"] = t.median_auroc.round(4)
    t["tf_specific_auprc"] = t.median_auprc.round(4)
    t["performance_tier"] = t.performance_tier.astype("Int64")
    for g in ("hg38", "mm10"):
        reg = pd.read_csv(ROOT / "shared" / "models" / f"registry_{g}.tsv", sep="\t", dtype=str, keep_default_na=False)
        reg = reg[reg.kind == "model"][["tf", "input"]]
        reg["key"] = reg.tf.str.upper() + "|" + reg.input
        x = t[t.genome == g].copy()
        x["key"] = x.tf.str.upper() + "|" + x.input
        x = x[x.key.isin(set(reg.key))].drop_duplicates("key")
        x = x.merge(reg[["key", "tf"]].rename(columns={"tf": "tf_registry"}), on="key")
        x["tf"] = x.tf_registry
        x = x.sort_values(["tf", "input"], kind="stable")[COLS]
        out = ROOT / "shared" / "models" / f"heldout_{g}.tsv"
        x.to_csv(out, sep="\t", index=False)
        print(f"{out.name}: {len(x)} lines")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else TIERS)

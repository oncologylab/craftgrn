# CraftGRN Module 1 (CraftTFBS) models, version 0.2.3

Per-TF binding-site models for `predict_tfbs()` in the craftgrn R and Python packages. One model per TF and input
(ATAC, DNase, H3K27ac, ATAC + H3K27ac); never one model shared across TFs. Each model archive holds `model.json`
(the card: training experiments, features, motif matrices used, held-out evaluation), LightGBM text model(s), and
optionally a TF prior table and the motif matrices it was trained with.

## Contents

- Models: hg38 2,373, mm10 823 (registry lines `kind = model` in `shared/models/registry_<genome>.tsv`), plus
  untrained fallbacks (motif x signal, or motif alone) for TFs without a model. AlphaGenome 2 is not part of 0.2.3.
- Download: one uncompressed tar per genome (`craftgrn-models-0.2.3-hg38.tar`, about 352 MB;
  `craftgrn-models-0.2.3-mm10.tar`, about 92 MB). `MANIFEST.md5` lists md5 and SHA-256 of both bundles and of every
  model archive inside them; the packages verify both levels.

## Training data

Public TF ChIP-seq / CUT&RUN / CUT&Tag (ENCODE, ChIP-Atlas, GTRD, ReMap 2022, GEO reprocessed from raw reads), each
paired with open chromatin (ATAC or DNase) or H3K27ac of the same cells and condition. ChIP is only the training label,
never a model input. The label is the ranked ChIP signal of each region.

## Motif matrices

HOCOMOCO v13 primary matrices where a TF has one, otherwise JASPAR 2024 (see `dev/LICENSES_DATA.md` for licences
and citations); de novo motifs (learned from the TF's training ChIP) for TFs without a database matrix, flagged.
H3K27ac (K) model parts were trained with JASPAR 2024 matrices (682 of 697 hg38 and 264 of 281 mm10 K parts outside
the flagged-row sets); for 647 hg38 and 252 mm10 of them HOCOMOCO has a matrix for the TF. These models are served with the JASPAR matrix they were trained with (named in the
registry column `motif_K` and in each card's `motif_used`); registry note "K: trained with JASPAR matrix; HOCOMOCO
retrain planned for a later release".

## Evaluation and tiers

Held-out evaluation: leave one cell type out (models with >= 2 training cell types) or odd / even chromosome split
(1 cell type). Metric: TF-specific AUROC / AUPRC (bound vs unbound regions of equal openness; 0.5 = no better than
openness). Training-data tier: 1 = >= 3 training cell types, 2 = 2, 3 = 1. Performance tier from the median
TF-specific AUPRC of the shipped model over held-out cell lines: 1 = median >= 0.65 and better than random-TF labels
(paired exact Wilcoxon p < 0.05, >= 6 paired cell lines), 2 = 0.55-0.65 (or >= 0.65 without a significant test),
3 = < 0.55. A tier needs >= 3 held-out cell lines; otherwise it comes from an odd / even chromosome split, marked
with a star. A dagger marks TFs whose tier comes from AlphaGenome 2 (better of the shipped model and AG2, AG2 scored
on cell lines not in its training).

71 TFs (hg38 60, mm10 11) with flagged-row training-tier-3 models ship WITHOUT a performance tier: each chromosome
half has fewer than 50 bound regions, the minimum of the TF-specific metric (MIN_BOUND = 50, kept by user decision
2026-12-10). List: `dev/fx_tier3_no_performance_tier.csv`.

## Binding calls

`binding_call` (bound / unbound) uses a per-model score cutoff calibrated on held-out scores at a target precision
(default 0.6; registry columns cutoff_p50 / cutoff_p60 / cutoff_p70, with cutoff_note). Lines without a calibrated
cutoff give binding_call NA (binding_score only). In 0.2.3, 257 model lines (hg38 235, mm10 22) whose model changed
after the 2026-12-10 calibration have no cutoff yet (cutoff_note "not yet calibrated (model changed after the 2026-12-10
calibration)"); all other lines keep their 0.2.2 cutoffs.

## Leakage audit

No model was trained on an experiment of a benchmark it is evaluated on: leakage audit of 4,093 models, 0 violations
(after the 2026-12-11 shipped-model rule), and 4,087 models, 0 violations, after the 2026-12-12 data audit.

## Licence

Models: CC BY 4.0 (the model files and bundles). This is separate from the package code licence (GPL-3; R DESCRIPTION /
Python pyproject describe the code only). Creator: Yaoxiang Li.

## Citation

Manuscript in preparation.

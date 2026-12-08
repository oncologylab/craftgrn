_Persistent: definitions and conclusions we have discussed and agreed, each with the date agreed. They change only by a new agreement; the change log keeps the earlier version._

## 1. Training-data tier (agreed 2026-12-04)

| Tier | Meaning |
| --- | --- |
| 1 | Trained on ≥ 3 cell types |
| 2 | Trained on 2 cell types |
| 3 | Trained on 1 cell type |
| 4 | No training data found |

## 2. Performance tier (agreed 2026-12-04)

Based on the TF's best performing model using combined AUROC + AUPRC scores

| Tier | Meaning | Human TFs (total N of TFs = 1,639) | Mouse TFs (total N of TFs = 1,585) |
| --- | --- | --- | --- |
| 1 | Combined score median ≥ 0.65 and significantly better than random-TF (paired Wilcoxon p < 0.05) | 100 | 37 |
| 2 | Median 0.55–0.65, or ≥ 0.65 but not significant than random TF | 220 | 108 |
| 3 | Median < 0.55 | 58 | 16 |
| 4 | Not evaluated (single training dataset) | 326 | 136 |
| 5 | No training data found | 935 | 1,288 |

## 3. One model per TF (agreed 2026-11-12)

*   Every model is trained for one TF and one feature set; no model is shared across TFs.
*   TFs without a trained model get a fallback score (tiers 4–5).
*   Since 2026-11-27, TFs with 1 or 2 training cell types also get a model, marked by tier.

## 4. ChIP is the training label only (agreed 2026-11-04 and 2026-11-12)

*   ChIP / CUT&Tag is never a prediction input.
*   The label is ranked ChIP: within-row percentile of the ChIP fold enrichment.

## 5. Inputs and motif (agreed 2026-11-09, 2026-11-14 and 2026-11-16)

*   With ATAC, use ATAC + motif, also when H3K27ac exists (H3K27ac adds no TF-specific skill).
*   With H3K27ac only, use H3K27ac + motif.
*   Motif = HOCOMOCO v13 primary matrix where it exists, JASPAR 2024 otherwise.
*   AlphaGenome is not a model input; AlphaGenome 2 is a reference and an optional fallback.

## 6. Main metric (agreed 2026-11-14, 2026-11-19 and 2026-11-20)

*   The deciding metric is TF-specific AUROC: bound vs unbound peaks of equal openness (0.5 = no better than openness). AUPRC is shown next to it.
*   Every comparison includes a random-TF-label control.
*   All-peak AUROC / AUPRC are labelled "includes openness" and are never the headline.
*   Comparisons use paired exact Wilcoxon tests (raw p, median paired difference).
*   Every decision rule is written before the results are seen.

## 7. Training data (agreed 2026-11-16 to 2026-12-01)

*   One ChIP catalogue holds every experiment from every source. Problems are flags, not filters.
*   A new data group enters training only after a usability test written before the results.
*   ChIP and ATAC must come from the same cells; every non-exact pair is reviewed case by case and flagged.
*   One ATAC per ChIP, chosen from metadata only: same study and condition first, then baseline, then most peaks.
*   Treatment acting on the TF itself (knockout, knockdown, degradation, induced over-expression) keeps the experiment out of training.

## 8. Model choice per TF (agreed 2026-12-02)

*   Pick = best mean rank of median TF-specific AUROC and AUPRC among the trained models on leave-one-cell-type-out folds.
*   TF-prior models qualify only if new-site performance drops by no more than 0.02.
*   Fewer than 5 folds is flagged "low power".

## Change log

*   2026-12-04: region created. Tier definitions (1–2) moved here from to-do A; decisions 3–8 collected from the project notes (AGENTS.md).

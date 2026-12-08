_Last updated 2026-12-04: data freeze after batch 5. The Step 2b picks are being rescored on the frozen data; the counts below will be refreshed when that finishes. Source files:_ `episcope_test/tfbs_chip_catalogue/models/` _(one_ `model_manifest.csv` _per model set;_ `picks.csv` _= the chosen model for every TF × input)._

## 1. Overview (common to every trained model)

| Item | Description |
| --- | --- |
| Task | Score user-supplied input genomic regions from ATAC, H3K27ac, and/or merged for binding probabilities for all supported TFs |
| Learner | LightGBM gradient-boosted trees |
| Label | Ranked called peaks per training ChIP-seq dataset |
| Features | Ranked called peaks per training ATAC and/or H3K27ac ChIP-seq dataset, optional corresponding motif scores (best PWM log-odds over both strands), optional TF binding prior |
| Motif | HOCOMOCO v13; JASPAR 2024; de novo motifs for TFs not covered by the two databases |
| Hyperparameters | num_leaves 7 or 31 × n_estimators 100 or 300, learning rate 0.05; chosen by inner cross-validation grouped by cell type |
| Evaluation | Leave-one-out-cross-validation (LOOCV) either by per sample or cell type.  
Main metric: AUROC / AUPRC |
| Leakage control | A model never scores a dataset used for training |
| Output | One binding prob score and rank per region |

## 2. Model sets

| Model set | Features | Feature-Label Pairs | TFs (human / mouse) |
| --- | --- | --- | --- |
| ATAC +/- motif | ATAC +/- motif | ≥ 3 cell types (tier 1) | 258 / 121 |
| ATAC +/- motif, conservative | ATAC +/- motif | As above minus ChIPs with low confidence annotations | 249 / 107 |
| H3K27ac +/- motif | H3K27ac +/- motif | ≥ 3 cell types (tier 1) | 162 / 32 |
| H3K27ac +/- motif, conservative | H3K27ac +/- motif | As above minus ChIPs with low confidence annotations | 159 / 30 |
| ATAC + H3K27ac +/- motif | ATAC H3K27ac +/- motif in merged regions | ≥ 3 cell types (tier 1) | 119 / 29 |
| Tier 2 sets | As the base sets | TFs with 2 cell types | ATAC 111 / 41, H3K27ac 0 / 24, merged 102 / 25 |
| Tier 3 sets | As the base sets | TFs with 1 cell type | ATAC 251 / 138, H3K27ac 151 / 91, merged 150 / 84 |

## 3. Fallback scores (no per-TF training)

| Fallback | Score | Where used |
| --- | --- | --- |
| Untrained motif × signal (tier 4) | Motif percentile × signal percentile | Human ATAC, human H3K27ac (not C2H2 zinc fingers), mouse H3K27ac, for TFs without a trained model |
| Motif alone (tier 4) | Motif percentile | Mouse ATAC (the motif × signal score failed there) |

## 4. Accuracy

Leave-one-row-out, TF-specific AUROC, own TF vs random-TF labels:

| Model set | Human | Mouse |
| --- | --- | --- |
| ATAC + motif | 0.657 vs 0.531 | 0.701 vs 0.544 |
| H3K27ac + motif | 0.588 vs 0.526 | 0.586 vs 0.522 |

Per-TF values, with each TF's performance tier, are on the Step 2b pages (review folder 05).

## 5. Limits

*   Openness explains most of the all-peak AUROC; all-peak values include open vs closed regions and are never the headline number.
*   TF-specific skill is moderate and varies by TF; see each TF's performance tier.
*   Cell types far from the training cell types, and TFs without a motif, are predicted less well.
*   ENCODE rows are inside AlphaGenome's training data, so AlphaGenome comparisons use folds outside it.

## 6. How the model is chosen for each TF × input

*   Step 2b grid: every model set above is scored on the same leave-one-cell-type-out folds.
*   Pick = best mean rank of the median TF-specific AUROC and AUPRC among the trained models (rule addendum 8, written before the results).
*   TF-prior models qualify only if their loss on new sites (sites never bound in the training cell types) is no larger than 0.02.
*   Fewer than 5 folds = flagged "low power"; the pick still stands.

## 7. Coverage by training-data tier

AG2 how many supported ? we have to check?

GB trained (all data tiers) vs. AG2 covered Venn diagram is needed

Human, mouse, 2 separate pie charts, best picked methods, GB, AG2, Fall back (motif only). total number is what we cover with our system.

Result (2026-12-06, review folder 08, Module1_coverage_levers_AG2_venn_pies.pdf): 1,328 of 1,635 human TF-list TFs (81%) are covered: 700 by a GB model trained on ChIP (tier 1 / 2 / 3: 255 / 126 / 319), 530 by the fallback motif score, 98 only by AG2 (needs a key); 307 not covered. AG2 has a track for 602 TFs, 421 of which also have a GB model. Mouse: 931 of 1,335 orthologs covered (GB 295, fallback 636); AG2 tracks exist for 32, all also GB. On the same held-out folds our models beat AG2 on human TF-specific AUROC (0.680 vs 0.642, p 3e-4), equal on AUPRC; in mouse AG2 is higher on AUPRC (0.737 vs 0.665, p 0.005, 22 TFs). AG2 scores 0.57–0.61 with random-TF labels, so it is only partly TF-specific.

## 8. More detail (earlier canvas version, 2026-12-04)

_Details from the earlier, longer version of this canvas that are not in the tables above. Counts are as of 2026-12-04._

### Overview, detailed

| Item | Description |
| --- | --- |
| Task | Rank the regions of one sample (ATAC peaks, H3K27ac regions, or both merged) by how strongly the TF binds there |
| Learner | LightGBM gradient-boosted trees, regression |
| Label | Ranked ChIP: within-row percentile of the ChIP fold enrichment at the region; unbound regions = 0 |
| Features | Within-row percentiles of the signal (ATAC and / or H3K27ac) and of the motif score (best PWM log-odds over both strands); optional TF site prior |
| Motif | HOCOMOCO v13 primary matrix; JASPAR 2024 if HOCOMOCO has none; de novo motif for the de novo sets |
| Hyperparameters | Grid: num_leaves 7 or 31 × n_estimators 100 or 300, learning rate 0.05; chosen by inner cross-validation grouped by cell type, inside the training rows only |
| Evaluation | Leave-one-cell-type-out (Step 2b pages) and leave-one-row-out (CSV). Main metric: TF-specific AUROC / AUPRC (bound vs unbound regions of equal openness; 0.5 = no better than openness), always next to the same model fed random-TF labels |
| Leakage control | A model never scores a benchmark whose study is in its training rows; audit 0 violations |
| Output | One score per region; use it as a ranking within one sample and TF |

### Further model sets

| Model set | Inputs | Training rows | Models (human / mouse) |
| --- | --- | --- | --- |
| … + TF prior / blend | Above + TF site prior | Prior = share of training experiments with a peak in the region's 200 bp bin (± 1 bin); blend = mean of the percentiles with and without prior. Chosen only if it does not lose skill on new sites | ATAC 89 / 56, H3K27ac 59 / 16, merged 74 / 22 |
| … , no outliers | Same as the base set | All rows minus outlier / QC-fail rows | ATAC 64 / 29, H3K27ac 27 / 1, merged 14 / 0 |
| Without motif | Signal only (± TF prior) | All rows; chosen only where the motif does not help | ATAC 4 + 9 prior / 0 + 1, H3K27ac 6 + 6 / 1 + 0, merged 7 + 7 / 0 + 1 |
| ATAC + de novo motif | ATAC, de novo motif learned from the TF's own training ChIP | TFs without a database motif (tiers 2 / 3); most motifs carry a shared-consensus caution | 16 + 66 / 0 |

### Tier 2 / tier 3 notes

| Model set | Inputs | Training rows | Models (human / mouse) |
| --- | --- | --- | --- |
| Tier 2 sets | As the base sets | TFs with 2 cell types (low confidence); human H3K27ac tier 2 failed its test and is not shipped | ATAC 111 / 41, H3K27ac 0 / 24, merged 102 / 25 |
| Tier 3 sets | As the base sets | TFs with 1 cell type, motif TFs only; evaluated by chromosome split | ATAC 251 / 138, H3K27ac 151 / 91, merged 150 / 84 |

### AlphaGenome 2 fallback

| Fallback | Score | Where used |
| --- | --- | --- |
| AlphaGenome 2 (tier 5, optional) | Max over the TF's CHIP_TF tracks of K562 / HepG2 / GM12878 | Only when the user supplies an AlphaGenome key |

### TFs per training-data tier, earlier 6-level version (superseded by Agreed decision 1)

| Tier | Human | Mouse |
| --- | --- | --- |
| 1 (≥ 3 cell types) | 258 | 121 |
| 2 (2 cell types) | 127 | 41 |
| 3 (1 cell type) | 319 | 139 |
| 4 (untrained fallback only) | 530 | 810 |
| 5 (AlphaGenome 2 only) | 265 | 15 |
| 6 (nothing) | 2 | 0 |

## Change log

*   2026-12-04: first version, at the data freeze after batch 5 (one ATAC per ChIP).
*   2026-12-07: section 8 added - details from the earlier, longer canvas version (detailed overview, TF prior / no-outlier / without-motif / de novo model sets, tier notes, AlphaGenome 2 fallback, earlier 6-level tier counts).

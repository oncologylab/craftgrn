_Last updated 2026-12-04: Module 2 benchmark after fill rounds 3-9 (401 perturbation rows, 399 ranked, 181 TFs; AlphaGenome 1 removed); ARCHS4 TF x tissue coverage check added. Source files:_ `episcope_test/benchmark_tf_targets_module2/benchmark/README.md`_,_ `dev/benchmark/02_tf_target_v3_names.py` _(method definitions),_ `benchmark/rules/` _(decision and merge rules)._

## 1. Overview (common to every method)

| Item | Description |
| --- | --- |
| Task | Rank the genes that respond when a TF is perturbed (TF -> target links). |
| Unit | One perturbation row = TF x cell x perturbation study; every gene of the row gets a score. |
| Inputs | The TF's real ChIP-bound peaks (every method), plus method-specific inputs: distance, ChIP signal, motif, footprints, ATAC, histone marks, Hi-C, enhancer-gene predictions, RNA across project samples, AlphaGenome 2. |
| Learner / score | Fixed scoring rules, rank means (1:1 weights fixed before results), or trained models (L2 logistic regression, gradient boosting). |
| Training data | M29-M31 and R3: the original benchmark perturbation rows, hyperparameters by nested held-out tuning. E2G-style models (M26-M28, M32-M41): public K562 CRISPRi enhancer-gene pairs. All other methods are untrained. |
| Evaluation + main metric | Per row: AUROC and AUPRC of responders vs clearly unchanged genes, and balanced Spearman. Methods are ranked by the mean of the three percentile ranks; direct-effect sets count one value per TF. |
| Random-TF control | The same method run on the ChIP peaks of at least 3 peak-matched other TFs of the same cell. A gain is TF-specific only when own minus random AUROC is higher than M29's. |
| Leakage control | No study of a scored row enters training; trained models do not score rows whose TF x cell is among their training rows; RNA priors exclude the scored study. |
| Output | A score per gene for each TF; report values per row and method in `benchmark/tables/values.parquet`. |

## 2. Methods

| Method | Inputs | Training data | What it computes | Status |
| --- | --- | --- | --- | --- |
| M04 Gene body + promoter | ChIP peaks, gene annotation | – | Bound peaks within 1 kb of the TSS or inside the gene body | named; human / mouse |
| M10 ChIP-signal-weighted | ChIP peaks and their signal | – | Sum of ChIP peak signal x distance weight | named; human / mouse |
| M20 Peak-gene co-accessibility | ChIP peaks, ATAC and RNA across the project's samples | – | Sum of max(0, rho(peak ATAC, gene RNA)) x distance weight | named; human, sample-rich projects only |
| S01 TF-specific distance score | ChIP peaks | – | Distance score (M06) as a percentile, minus the gene's mean percentile over the row's other ChIP'd TFs | named; human / mouse |
| M29 Target model, logistic | M01-M25 scores | Original benchmark perturbation rows (nested held-out tuning) | L2 logistic regression over the M01-M25 features | named, trained; reference for TF-specificity |
| M30 Target model, boosted | M01-M25 scores | As M29 | Gradient boosting over the M01-M25 features | named, trained |
| M31 Learned kernel | Distance, promoter, ChIP signal | As M29 | Low-parameter scoring rule fitted on our perturbations | named, trained |
| M26-M28 rE2G_original / rE2G_full / GB_full | ChIP peaks, ATAC (+ histone marks, Hi-C) | Public K562 CRISPRi enhancer-gene pairs | Sum over bound peaks of the predicted enhancer -> gene probability | named (E2G family) |
| E07 ENCODE-rE2G | ChIP peaks, official ENCODE-rE2G predictions | – (published model) | Sum over ChIP peaks of the enhancer -> gene probability | named; human cells with predictions only |
| E13 AlphaGenome 2 | ChIP peaks, AG2-predicted TF ChIP | – (published model) | AG2 TF ChIP at the peaks x exp(-d / 25 kb); a panel of other cells where the own cell has no AG2 condition (flagged) | named; human / mouse |
| E01 / E04 / E05 / E09 / E10 | Published GRN tools (CraftGRN, Taiji, GRaNIE, CellOracle, SCENIC+) with ChIP peaks as TF sites | Tool defaults | Tool output scores (Data sources section 9) | named; few rows |
| W2 | E07, M10, M20 | – | Rank mean of the three | EXPERIMENTAL |
| W3 / W4 / W5 / W6 / W7 / W8 | M29 + E07 / M29 + E07 + M10 + M20 / E07 + S01 / M29 + M04 / E13 + E07 / E13 + M29 | – | Rank means (1:1 weights fixed before results) | EXPERIMENTAL, TF-agnostic gain |

## 3. EXPERIMENTAL RNA-data methods (R1-R4)

These methods add public or other-study RNA data. The R3 models are M29 / M30 retrained with two extra RNA features; they are not E2G models and not purely RNA models, because they still use the TF's ChIP-bound peaks.

| Method | Inputs | Training data | What it computes | Status |
| --- | --- | --- | --- | --- |
| R1a EXPERIMENTAL perturbation prior | Effect tables from OTHER perturbation studies of the same TF (never the scored study) | – | The gene's effect-size percentile, averaged over those studies; no ChIP | EXPERIMENTAL, passed, TF-agnostic |
| R1b EXPERIMENTAL | M29 + R1a | – (M29 itself is trained) | Rank mean of M29 and the R1a prior | EXPERIMENTAL, passed, TF-agnostic |
| R1c EXPERIMENTAL | E07 + R1a | – | Rank mean of E07 and the R1a prior | EXPERIMENTAL, passed, TF-agnostic |
| R1s EXPERIMENTAL | As R1b, studies in the same cell line removed | – (M29 itself is trained) | As R1b | EXPERIMENTAL, passed, TF-agnostic |
| R2a EXPERIMENTAL co-expression | ARCHS4 public bulk RNA-seq, 50,000 samples, all tissues | – | Absolute TF-gene co-expression rho; no ChIP | EXPERIMENTAL, passed, TF-agnostic |
| R2b EXPERIMENTAL | M29 + R2a | – (M29 itself is trained) | Rank mean of M29 and R2a | EXPERIMENTAL, passed, TF-agnostic |
| R2c EXPERIMENTAL | ChIP peaks + R2a | – | R2a on genes with a ChIP-bound peak within 100 kb, 0 elsewhere | EXPERIMENTAL, passed, TF-agnostic |
| R3a EXPERIMENTAL | M01-M25 scores + R1 prior + R2 co-expression | Original benchmark perturbation rows (as M29); scored on the truth-expansion rows | M29 (L2 logistic regression) retrained with the two RNA features | EXPERIMENTAL, passed, TF-specific (own minus random AUROC +0.018 above M29) |
| R3b EXPERIMENTAL | As R3a | As R3a | M30 (gradient boosting) retrained the same way | EXPERIMENTAL, passed, TF-specific (+0.011 above M29) |
| R4 EXPERIMENTAL | Baseline expression of the gene in the cell | – | Expression gate on M29 / E07 | EXPERIMENTAL, failed, not added |

Source of the R3 TF-specific gain: when the prior column is swapped for all other TFs' or random TFs' responders inside the same fitted models, the TF-specific part disappears. The gain therefore comes from the TF's own perturbation responses in other studies, and R3 helps only TFs that have been perturbed elsewhere. Evidence: `CraftGRN_review/24_Module2_diagnostics/Module2_diagnostics_RNA_methods_EXPERIMENTAL.pdf`.

## 4. Results

*   Like-for-like rank (R2: 20 methods scored on >= 80% of rows, same 343 rows, 2026-12-02): M29, M30, M10, M04, M31. After fill round 7, W6 ranks first in R2 among methods without RNA-reference data.
*   Learned models and rank means gain AUROC over M29, but own minus random AUROC is not higher: the gain is TF-agnostic. R3a / R3b are the only TF-specific gains, and they come from the TF's own perturbation prior.
*   Evidence: `CraftGRN_review/23_Module2_benchmark/Module2_benchmark.pdf`, per-TF HTML `Module2_benchmark_scatter_per_TF_{human,mouse}.html`, `CraftGRN_review/24_Module2_diagnostics/Module2_diagnostics_method_search_EXPERIMENTAL.pdf`.

## 5. Limits

*   Every method needs the TF's ChIP-bound peaks; ChIP-free binding is a separate follow-up.
*   Coverage differs: E07, E01-E10, M20, W2-W5 and W7 score human rows only, many only in cells with project data or published predictions. Ranks over all rows are not like-for-like; the R2 rank uses the same rows for every method.
*   Mouse rows use models trained on human data (E2G family, cross-species transfer labelled).
*   Perturb-seq and knockdown truth sets include indirect effects; direct-effect sets are few (15 sets, 10 TFs).

## Change log

*   2026-12-04: first version in this format. RNA-data methods card moved here from the to-do part; W3-W8 (fill 7) and R1-R3 (fill 9) added as EXPERIMENTAL; AlphaGenome 1 methods (E06, AG-KO) removed; E02 rebuilt on AlphaGenome 2 (fill 8).

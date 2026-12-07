*Last updated 2026-12-04: data freeze after batch 5. The Step 2b picks are being rescored on the frozen data; the counts below will be refreshed when that finishes. Source files: `episcope_test/tfbs_chip_catalogue/models/` (one `model_manifest.csv` per model set; `picks.csv` = the chosen model for every TF × input).*

## 1. Overview (common to every trained model)

|Item|Description|
|  ---  |  ---  |
|Task|Score user-supplied input genomic regions from ATAC, H3K27ac, and/or merged for binding probabilities for all supported TFs|
|Learner|LightGBM gradient-boosted trees|
|Label|Ranked called peaks per training ChIP-seq dataset|
|Features|Ranked called peaks per training ATAC and/or H3K27ac ChIP-seq dataset,  optional corresponding motif scores (best PWM log-odds over both strands), optional TF binding prior|
|Motif|HOCOMOCO v13; JASPAR 2024; de novo motifs for TFs not covered by the two databases|
|Hyperparameters|num_leaves 7 or 31 × n_estimators 100 or 300, learning rate 0.05; chosen by inner cross-validation grouped by cell type|
|Evaluation|Leave-one-out-cross-validation (LOOCV) either by per sample or cell type. <br>Main metric: AUROC / AUPRC|
|Leakage control|A model never scores a dataset used for training|
|Output|One binding prob score and rank per region|


## 2. Model sets

|Model set|Features|Feature-Label Pairs|TFs (human / mouse)|
|  ---  |  ---  |  ---  |  ---  |
|ATAC +/-  motif|ATAC +/- motif|≥ 3 cell types (tier 1)|258 / 121|
|ATAC +/-  motif, conservative|ATAC +/- motif|As above minus ChIPs with low confidence annotations|249 / 107|
|H3K27ac +/-  motif|H3K27ac +/- motif|≥ 3 cell types (tier 1)|162 / 32|
|H3K27ac +/-  motif, conservative|H3K27ac +/-  motif|As above minus ChIPs with low confidence annotations|159 / 30|
|ATAC + H3K27ac +/- motif|ATAC H3K27ac +/- motif in merged regions|≥ 3 cell types (tier 1)|119 / 29|
|Tier 2 sets|As the base sets|TFs with 2 cell types|ATAC 111 / 41, H3K27ac 0 / 24, merged 102 / 25|
|Tier 3 sets|As the base sets|TFs with 1 cell type|ATAC 251 / 138, H3K27ac 151 / 91, merged 150 / 84|


## 3. Fallback scores (no per-TF training)

|Fallback|Score|Where used|
|  ---  |  ---  |  ---  |
|Untrained motif × signal (tier 4)|Motif percentile × signal percentile|Human ATAC, human H3K27ac (not C2H2 zinc fingers), mouse H3K27ac, for TFs without a trained model|
|Motif alone (tier 4)|Motif percentile|Mouse ATAC (the motif × signal score failed there)|


## 4. Accuracy

Leave-one-row-out, TF-specific AUROC, own TF vs random-TF labels:

|Model set|Human|Mouse|
|  ---  |  ---  |  ---  |
|ATAC + motif|0.657 vs 0.531|0.701 vs 0.544|
|H3K27ac + motif|0.588 vs 0.526|0.586 vs 0.522|


Per-TF values, with each TF's performance tier, are on the Step 2b pages (review folder 05).

## 5. Limits

* Openness explains most of the all-peak AUROC; all-peak values include open vs closed regions and are never the headline number.
* TF-specific skill is moderate and varies by TF; see each TF's performance tier.
* Cell types far from the training cell types, and TFs without a motif, are predicted less well.
* ENCODE rows are inside AlphaGenome's training data, so AlphaGenome comparisons use folds outside it.

## 6. How the model is chosen for each TF × input

* Step 2b grid: every model set above is scored on the same leave-one-cell-type-out folds.
* Pick = best mean rank of the median TF-specific AUROC and AUPRC among the trained models (rule addendum 8, written before the results).
* TF-prior models qualify only if their loss on new sites (sites never bound in the training cell types) is no larger than 0.02.
* Fewer than 5 folds = flagged "low power"; the pick still stands.

## 7. Coverage by training-data tier

AG2 how many supported ? we have to check?


GB trained (all data tiers) vs. AG2 covered Venn diagram is needed


Human, mouse, 2 separate pie charts, best picked methods, GB, AG2, Fall back (motif only). total number is what we cover with our system.

Result (2026-12-06, review folder 08, Module1_coverage_levers_AG2_venn_pies.pdf): 1,328 of 1,635 human TF-list TFs (81%) are covered: 700 by a GB model trained on ChIP (tier 1 / 2 / 3: 255 / 126 / 319), 530 by the fallback motif score, 98 only by AG2 (needs a key); 307 not covered. AG2 has a track for 602 TFs, 421 of which also have a GB model. Mouse: 931 of 1,335 orthologs covered (GB 295, fallback 636); AG2 tracks exist for 32, all also GB. On the same held-out folds our models beat AG2 on human TF-specific AUROC (0.680 vs 0.642, p 3e-4), equal on AUPRC; in mouse AG2 is higher on AUPRC (0.737 vs 0.665, p 0.005, 22 TFs). AG2 scores 0.57–0.61 with random-TF labels, so it is only partly TF-specific.

## Change log

* 2026-12-04: first version, at the data freeze after batch 5 (one ATAC per ChIP).

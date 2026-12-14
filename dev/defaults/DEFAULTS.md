# CraftGRN defaults (generated)

Built by `dev/defaults_table.py` from the code of R craftgrn 0.2.2 and Python craftgrn 0.2.2. Do not edit by hand. R-Python mismatches / undocumented arguments: 0.

## Public functions

| function_r | function_python | argument | default_r | default_python | allowed_values | description | parity |
|---|---|---|---|---|---|---|---|
| create_craftgrn_object | create_craftgrn_object | metadata | (none) | (required) |  | Path to a TSV / CSV metadata table, or a data frame. | same |
| create_craftgrn_object | create_craftgrn_object | output_dir | (none) | (required) |  | Project folder to create. | same |
| create_craftgrn_object | create_craftgrn_object | base_dir | NULL | None |  | Folder that relative paths of a data-frame `metadata` refer to (default: working directory). | same |
| load_craftgrn_object | load_craftgrn_object | project | (none) | (required) |  | Project folder written by [create_craftgrn_object()]. | same |
| list_models | list_models | genome | (none) | (required) | hg38, mm10 | `"hg38"` or `"mm10"`. | same |
| list_models | list_models | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Optional input filter: `"ATAC"`, `"DNase"`, `"H3K27ac"` or `"ATAC+H3K27ac"`. | same |
| download_models | download_models | genome | (none) | (required) | hg38, mm10 | `"hg38"` or `"mm10"`. | same |
| download_models | download_models | tfs | NULL | None |  | Optional character vector of TF symbols (default: all). | same |
| download_models | download_models | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Optional input filter: `"ATAC"`, `"DNase"`, `"H3K27ac"` or `"ATAC+H3K27ac"`. | same |
| download_models | download_models | cache | NULL | None |  | Cache folder (default `tools::R_user_dir("craftgrn", "cache")` or `CRAFTGRN_CACHE`). | same |
| load_model | load_model | path | (none) | (required) |  | Model folder. | same |
| load_model | load_model | genome | NULL | None | hg38, mm10 | Optional expected genome and input. | same |
| load_model | load_model | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Optional expected genome and input. | same |
| save_model | TFBSModel.save | model | (none) | (required) |  | A `craftgrn_tfbs_model`. | same |
| save_model | TFBSModel.save | path | (none) | (required) |  | Model folder. | same |
| predict_tfbs | predict_tfbs | obj | (none) | (required) |  | A `craftgrn` object from [create_craftgrn_object()]. | same |
| predict_tfbs | predict_tfbs | tfs | NULL | None |  | TF symbols (default: every TF with a model or fallback for the sample's input, plus the TFs of `models`; give `tfs` with `models` to score only the local models). | same |
| predict_tfbs | predict_tfbs | samples | NULL | None |  | Sample ids (default: all input samples). | same |
| predict_tfbs | predict_tfbs | models | NULL | None |  | Named list of local models (from [train_tfbs_model()] or [combine_with_pretrained()]), names = TF symbols; used instead of shipped models. | same |
| predict_tfbs | predict_tfbs | fasta | NULL | None |  | Genome FASTA path (default: the object's `reference` row). | same |
| predict_tfbs | predict_tfbs | cache | NULL | None |  | Model cache folder and optional local model bundle (see [download_models()]). | same |
| predict_tfbs | predict_tfbs | model_dir | NULL | None |  | Model cache folder and optional local model bundle (see [download_models()]). | same |
| predict_tfbs | predict_tfbs | threads | 1L | 1 |  | Threads for motif scanning (OpenMP, when available) and LightGBM; results do not depend on it. | same |
| predict_tfbs | predict_tfbs | target_precision | 0.6 | 0.6 | 0.5, 0.6, 0.7 | Target precision of `binding_call`: 0.5, 0.6 (default) or 0.7. | same |
| predict_tfbs | predict_tfbs | verbose | TRUE | True | TRUE / FALSE | Print progress messages. | same |
| train_tfbs_model | train_tfbs_model | obj | (none) | (required) |  | A `craftgrn` object. | same |
| train_tfbs_model | train_tfbs_model | tf | (none) | (required) |  | TF symbol. | same |
| train_tfbs_model | train_tfbs_model | config | training_config() | None |  | Settings from [training_config()]. | form: R default training_config(); Python None -> TrainingConfig() (same settings) |
| train_tfbs_model | train_tfbs_model | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Input to train on (default: from the first training sample's peak files). | same |
| train_tfbs_model | train_tfbs_model | motif | NULL | None |  | Optional motif: list of list(id, counts = positions x 4 count matrix); default the built-in motif. | same |
| train_tfbs_model | train_tfbs_model | evaluate | TRUE | True | TRUE / FALSE | Add held-out metrics to the model card: leave-one-cell-type-out with >= 2 cell types, else a chromosome split (even chromosomes held out). | same |
| train_tfbs_model | train_tfbs_model | fasta | NULL | None |  | Genome FASTA path (default: the object's `reference` row). | same |
| training_config | TrainingConfig | grid | NULL | default_grid() (4 settings) |  | Hyperparameter search space: a list of lists with `num_leaves`, `learning_rate`, `n_estimators`. Chosen by 2-fold cross-validation over training samples (median per-sample AUROC). | same |
| training_config | TrainingConfig | default_params | list(num_leaves = 15, learning_rate = 0.05, n_estimators = 300) | {"num_leaves": 15, "learning_rate": 0.05, "n_estimators": 300} |  | Parameters used when fewer than 2 training samples exist (no tuning possible). | same |
| training_config | TrainingConfig | n_bound | 1500L | 1500 |  | Regions drawn per training sample. | same |
| training_config | TrainingConfig | n_unbound | 3000L | 3000 |  | Regions drawn per training sample. | same |
| training_config | TrainingConfig | chip_top | 50000L | 50000 |  | ChIP / CUT&Tag / CUT&RUN peaks used per sample (strongest first). | same |
| training_config | TrainingConfig | min_data_in_leaf | 50L | 50 |  | LightGBM `min_data_in_leaf`. | same |
| training_config | TrainingConfig | use_motif | TRUE | True | TRUE / FALSE | Include the motif feature (needs a motif for the TF and a genome FASTA). | same |
| training_config | TrainingConfig | threads | 1L | 1 |  | LightGBM threads. | same |
| training_config | TrainingConfig | seed | 0L | 0 |  | LightGBM seed. | same |
| evaluate_tfbs | evaluate_tfbs | obj | (none) | (required) |  | A `craftgrn` object from [create_craftgrn_object()]. | same |
| evaluate_tfbs | evaluate_tfbs | tfs | NULL | None |  | TF symbols (default: every TF with a model or fallback for the sample's input, plus the TFs of `models`; give `tfs` with `models` to score only the local models). | same |
| evaluate_tfbs | evaluate_tfbs | models | NULL | None |  | Named list of local models (from [train_tfbs_model()] or [combine_with_pretrained()]), names = TF symbols; used instead of shipped models. | same |
| evaluate_tfbs | evaluate_tfbs | cache | NULL | None |  | Model cache folder and optional local model bundle (see [download_models()]). | same |
| evaluate_tfbs | evaluate_tfbs | model_dir | NULL | None |  | Model cache folder and optional local model bundle (see [download_models()]). | same |
| evaluate_tfbs | evaluate_tfbs | random_tf | TRUE | True | TRUE / FALSE | Add the random-TF control. | same |
| evaluate_tfbs | evaluate_tfbs | fasta | NULL | None |  | Genome FASTA path (default: the object's `reference` row). | same |
| evaluate_tfbs | evaluate_tfbs | chip_top | 50000L | 50000 |  | ChIP peaks used per sample (strongest first). | same |
| combine_with_pretrained | combine_with_pretrained | local | (none) | (required) |  | A local model from [train_tfbs_model()]. | same |
| combine_with_pretrained | combine_with_pretrained | cache | NULL | None |  | Cache folder (default `tools::R_user_dir("craftgrn", "cache")` or `CRAFTGRN_CACHE`). | same |
| combine_with_pretrained | combine_with_pretrained | model_dir | NULL | None |  | Optional local copy of the model bundle. | same |
| export_tfbs | export_tfbs | obj | (none) | (required) |  | A `craftgrn` object with predictions from [predict_tfbs()]. | same |
| export_tfbs | export_tfbs | path | (none) | (required) |  | Output folder. | same |
| export_tfbs | export_tfbs | format | c("narrowPeak", "bed") | narrowPeak | narrowPeak, bed | `"narrowPeak"` or `"bed"`. | same |
| export_tfbs | export_tfbs | bound_only | FALSE | False | TRUE / FALSE | Write only regions called bound. | same |
| summary.craftgrn | summarize_object | object | (none) | (required) |  | A `craftgrn` object. | same |
| summary.craftgrn | summarize_object | ... | (none) | (none) |  | Unused. | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |
| summary.craftgrn | summarize_object | print_out | (none) | True | TRUE / FALSE | Print the summary. | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |
| print.craftgrn | (repr / print) | x | (none) |  |  | A `craftgrn` object. | form: R print method; Python repr(CraftGRN) gives the same summary text |
| print.craftgrn | (repr / print) | ... | (none) |  |  | Unused. | form: R print method; Python repr(CraftGRN) gives the same summary text |
| print.summary.craftgrn | (repr / print) | x | (none) |  |  | A `craftgrn` object. | form: R print method of summary(); Python summarize_object() prints |
| print.summary.craftgrn | (repr / print) | ... | (none) |  |  | Unused. | form: R print method of summary(); Python summarize_object() prints |
| print.craftgrn_tfbs_model | (repr / print) | x | (none) |  |  | A `craftgrn_tfbs_model`. | form: R print method; Python dataclass repr of TFBSModel |
| print.craftgrn_tfbs_model | (repr / print) | ... | (none) |  |  | Unused. | form: R print method; Python dataclass repr of TFBSModel |
| (CLI) | craftgrn init | --metadata/-m |  | (required) |  | Metadata table (TSV / CSV), one row per file. | CLI (Python package) |
| (CLI) | craftgrn init | --output/-o |  | (required) |  | Project folder to create. | CLI (Python package) |
| (CLI) | craftgrn models list | --genome |  | (required) | hg38, mm10 | hg38 or mm10 | CLI (Python package) |
| (CLI) | craftgrn models list | --input |  | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all) | CLI (Python package) |
| (CLI) | craftgrn models download | --genome |  | (required) | hg38, mm10 | hg38 or mm10 | CLI (Python package) |
| (CLI) | craftgrn models download | --tfs |  | None |  | Comma-separated TFs (default: all) | CLI (Python package) |
| (CLI) | craftgrn models download | --input |  | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all) | CLI (Python package) |
| (CLI) | craftgrn models download | --cache-dir |  | None |  | Model cache folder (default: CRAFTGRN_CACHE or the user cache folder) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --project/-p |  | (required) |  | Project folder made by 'craftgrn init'. | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --tfs |  | None |  | Comma-separated TFs (default: all) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --threads |  | 1 |  | Threads (results do not depend on it) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --cache-dir |  | None |  | Model cache folder (default: CRAFTGRN_CACHE or the user cache folder) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --model-dir |  | None |  | Local copy of the model bundle | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --target-precision |  | 0.6 | 0.5, 0.6, 0.7 | binding_call cutoff: 0.5, 0.6 or 0.7 | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --project/-p |  | (required) |  | Project folder made by 'craftgrn init'. | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --tf |  | (required) |  | TF symbol | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --out |  | None |  | Model folder (default: <project>/models/<tf>) | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --threads |  | 1 |  | Threads (results do not depend on it) | CLI (Python package) |
| (CLI) | craftgrn tfbs combine | --project/-p |  | (required) |  | Project folder made by 'craftgrn init'. | CLI (Python package) |
| (CLI) | craftgrn tfbs combine | --tf |  | (required) |  | TF symbol (local model in <project>/models/<tf>) | CLI (Python package) |
| (CLI) | craftgrn tfbs combine | --cache-dir |  | None |  | Model cache folder (default: CRAFTGRN_CACHE or the user cache folder) | CLI (Python package) |
| (CLI) | craftgrn tfbs combine | --model-dir |  | None |  | Local copy of the model bundle | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --project/-p |  | (required) |  | Project folder made by 'craftgrn init'. | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --tfs |  | None |  | Comma-separated TFs (default: all) | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --cache-dir |  | None |  | Model cache folder (default: CRAFTGRN_CACHE or the user cache folder) | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --model-dir |  | None |  | Local copy of the model bundle | CLI (Python package) |

## Model-side defaults

| section | item | value | user_setting | source |
|---|---|---|---|---|
| Input | Region set | union of the sample's peak files per assay (bedtools-merge -d 0 semantics); ATAC + H3K27ac input = merge of the two unions |  | R/R/features.R; python/src/craftgrn/tfbs/features.py |
| Input | Peak signal column | narrowPeak column 7 (signalValue); bed column 5 (score) |  | python/src/craftgrn/core/io.py SIGNAL_COLUMN |
| Input | Signal of a region | ATAC / DNase: sum over overlapping peaks; H3K27ac: max |  | python/src/craftgrn/tfbs/features.py |
| Features | Feature transform | within-sample percentile = average rank / n |  | python/src/craftgrn/tfbs/features.py pct |
| Features | Features per input | ATAC: f_atac, f_pwm; DNase: f_atac, f_pwm; H3K27ac: f_k27, f_pwm; ATAC+H3K27ac: f_atac, f_k27, f_pwm |  | R/R/train.R .features; python/src/craftgrn/tfbs/train.py FEATURES |
| Features | Motif score (f_pwm) | max log-odds over positions, both strands and the TF's matrices; log-odds = log2(((count + 0.2) / (column total + 0.8)) / 0.25); N bases -1000 |  | R/R/motifs.R; python/src/craftgrn/tfbs/motifs.py |
| Features | De novo motif feature (f_dn) | de novo matrix scored in blocks of 5 positions |  | R/R/features.R .denovo_block; python/src/craftgrn/tfbs/motifs.py DENOVO_BLOCK |
| Features | TF prior feature (f_prior) | number of training experiments bound in the region's 200 bp bin (bin = chromosome index x 2e6 + midpoint %/% 200), shipped prior / blend models only |  | R/R/features.R; python/src/craftgrn/tfbs/features.py |
| Label | Training label | within-sample percentile of the ChIP signal among bound regions; 0 for unbound (ranked ChIP label) |  | python/src/craftgrn/tfbs/train.py |
| Label | ChIP peaks used (chip_top) | 50,000 strongest per sample | train_tfbs_model, evaluate_tfbs | TrainingConfig.chip_top |
| Sampling | Regions per training sample | 1,500 bound + 3,000 unbound, drawn in sha256('sample_id\|region') order |  | TrainingConfig.n_bound / n_unbound |
| LightGBM | Fixed parameters | objective = regression; deterministic = True; force_row_wise = True; num_threads = 1; seed = 0; verbose = -1; min_data_in_leaf = 50 |  | R/R/train.R .fit; python/src/craftgrn/tfbs/train.py _params |
| LightGBM | Search grid | num_leaves 7 / 31 x learning_rate 0.05 x n_estimators 100 / 300 (4 settings; the grid the shipped models were tuned on) |  | TrainingConfig.grid |
| LightGBM | Shipped-model search grid | num_leaves 7 / 31 x n_estimators 100 / 300, learning_rate 0.05 (4 settings), same inner CV; equal to the local default grid since 0.2.2 |  | benchmark recipe (Step 1c / Step 2b DESIGN.md); verified with --bundle-dir |
| LightGBM | Parameters without tuning | num_leaves = 15, learning_rate = 0.05, n_estimators = 300 (fewer than 2 training samples) |  | TrainingConfig.default_params |
| Tuning | Inner cross-validation | 2 folds over training samples (fold order = sha256 of sample_id); score = mean over folds of the median per-sample AUROC; highest score wins |  | python/src/craftgrn/tfbs/train.py _tune |
| Evaluation | Held-out scheme | leave-one-cell-type-out with >= 2 training cell types, else chromosome split (train odd, test even chromosomes) | train_tfbs_model(evaluate = TRUE) | python/src/craftgrn/tfbs/train.py _heldout |
| Evaluation | Metrics | TF-specific AUROC / AUPRC (bound vs unbound regions of equal openness; 0.5 AUROC = no better than openness), all-region AUROC / AUPRC, random-TF control | evaluate_tfbs | python/src/craftgrn/tfbs/metrics.py |
| Calls | binding_call cutoff | lowest score with precision >= target and >= 50 called peaks on pooled held-out (leave-one-cell-type-out) scores of the model's training rows; partial input reuses the native cutoff | predict_tfbs(target_precision = 0.6); 0.5 / 0.7 also shipped | dev/SPEC.md; dev/apply_cutoffs.py |
| Blend | combine_with_pretrained | binding_score = 0.5 x percentile(local) + 0.5 x percentile(shipped) |  | R/R/train.R; python/src/craftgrn/tfbs/train.py |
| Tiers | Training data tier | registry tier A = >= 3 training cell types (tier 1), B = 2 (tier 2), C = 1 (tier 3, chromosome split), F = fallback (no per-TF model) | list_models() | shared/models/registry_*.tsv |
| Tiers | Performance tier | median TF-specific AUPRC of the shipped model on held-out cell lines: tier 1 >= 0.65 and better than random TF (exact Wilcoxon p < 0.05, >= 6 paired cell lines), tier 2 0.55-0.65 (or >= 0.65 without the test), tier 3 < 0.55; needs >= 3 held-out cell lines, else chromosome-split value (starred) |  | benchmark rule (Step 2b addenda 17-19) |
| Tiers | MIN_BOUND | 50 bound regions per held-out unit for a performance value; 71 flagged tier-3 TFs ship without a performance tier |  | dev/MODEL_CARD.md; dev/fx_tier3_no_performance_tier.csv |
| Motifs | Motif collection | HOCOMOCO v13 primary matrix where a TF has HOCOMOCO and JASPAR; JASPAR 2024 otherwise; de novo matrix (learned from training ChIP) for TFs without a database motif; some H3K27ac models keep the JASPAR matrix they were trained with |  | shared/motifs; dev/k_jaspar_trained_lines.tsv |
| Licence | Model files / code | models CC BY 4.0 (doi:10.5281/zenodo.25076872); code GPL (>= 3) |  | dev/MODEL_CARD.md |
| Registry | hg38 lines | 2,930; kind: model 2,375; fallback_motif_x_signal 555 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 training data tier | C 1,128; A 738; F 555; B 509 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 scoring (models) | model 1,845; prior 494; blend 36 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 input | ATAC 1,469; H3K27ac 917; ATAC+H3K27ac 393; DNase 151 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 motif collection (models) | motif_A HOCOMOCO 1,328; motif_A de novo 288; motif_A JASPAR 48; motif_K JASPAR 689; motif_K de novo 116; motif_K HOCOMOCO 104 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 lines with a binding_call cutoff | target 0.5: 2,930; target 0.6: 2,930; target 0.7: 2,930 |  | shared/models/registry_hg38.tsv |
| Registry | mm10 lines | 2,066; kind: model 826; fallback_motif_x_signal 778; fallback_motif 462 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 training data tier | F 1,240; C 446; A 228; B 152 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 scoring (models) | model 666; prior 146; blend 14 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 input | ATAC 989; H3K27ac 937; ATAC+H3K27ac 138; DNase 2 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 motif collection (models) | motif_A HOCOMOCO 573; motif_A de novo 41; motif_A JASPAR 32; motif_K JASPAR 268; motif_K HOCOMOCO 29; motif_K de novo 1 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 lines with a binding_call cutoff | target 0.5: 2,066; target 0.6: 2,066; target 0.7: 2,066 |  | shared/models/registry_mm10.tsv |
| Shipped models | hg38 chosen LightGBM settings (2,905 model files) | num_leaves 7, learning_rate 0.05, trees 100: 2,252; num_leaves 7, learning_rate 0.05, trees 300: 258; num_leaves 31, learning_rate 0.05, trees 100: 227; num_leaves 31, learning_rate 0.05, trees 300: 168 | min_data_in_leaf / objective: [('50', 'regression')] | model bundle start_model.txt / prior_model.txt |
| Shipped models | mm10 chosen LightGBM settings (986 model files) | num_leaves 7, learning_rate 0.05, trees 100: 753; num_leaves 7, learning_rate 0.05, trees 300: 96; num_leaves 31, learning_rate 0.05, trees 100: 82; num_leaves 31, learning_rate 0.05, trees 300: 55 | min_data_in_leaf / objective: [('50', 'regression')] | model bundle start_model.txt / prior_model.txt |

## R vs Python parity (non-identical items)

| item | r | python | status |
|---|---|---|---|
| train_tfbs_model(config) | training_config() | None | form: R default training_config(); Python None -> TrainingConfig() (same settings) |
| summary.craftgrn(...) |  |  | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |
| summary.craftgrn(print_out) |  | True | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |

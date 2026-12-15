# CraftGRN defaults (generated)

Built by `dev/defaults_table.py` from the code of R craftgrn 0.3.0 and Python craftgrn 0.3.0. Do not edit by hand. R-Python mismatches / undocumented arguments: 0.

## Public functions

| function_r | function_python | argument | default_r | default_python | allowed_values | description | parity |
|---|---|---|---|---|---|---|---|
| create_craftgrn_object | create_craftgrn_object | metadata | (none) | (required) |  | Your file table: the path of a TSV or CSV file, or a data frame already in R. File paths in the table may be relative to the table's own folder. | same |
| create_craftgrn_object | create_craftgrn_object | output_dir | (none) | (required) |  | Folder for the project's results, for example "my_project". It is created if needed. | same |
| create_craftgrn_object | create_craftgrn_object | base_dir | NULL | None |  | Only used when metadata is a data frame: the folder that relative file paths start from. Leave empty to use the current working folder. | same |
| load_craftgrn_object | load_craftgrn_object | project | (none) | (required) |  | The project folder, the same one you gave to create_craftgrn_object(). | same |
| list_tfbs_models | list_tfbs_models | genome | (none) | (required) | hg38, mm10 | "hg38" (human) or "mm10" (mouse). | same |
| list_tfbs_models | list_tfbs_models | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Show only one data type: "ATAC", "DNase", "H3K27ac" or "ATAC+H3K27ac". Leave empty to show all. | same |
| list_tfbs_models | list_tfbs_models | tfs | NULL | None |  | Show only these TFs, for example c("CTCF", "GATA1"). Leave empty to show all. | same |
| download_tfbs_models | download_tfbs_models | genome | (none) | (required) | hg38, mm10 | "hg38" (human) or "mm10" (mouse). | same |
| download_tfbs_models | download_tfbs_models | tfs | NULL | None |  | Which TFs to get, for example c("CTCF", "FOXA1"). Leave empty to get all. | same |
| download_tfbs_models | download_tfbs_models | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Get only the models for one data type: "ATAC", "DNase", "H3K27ac" or "ATAC+H3K27ac". Leave empty to get all. | same |
| download_tfbs_models | download_tfbs_models | cache | NULL | None |  | Folder to keep the models in. Leave empty to use the standard place on your computer (or the folder in the environment variable CRAFTGRN_CACHE). | same |
| remove_tfbs_model | remove_tfbs_model | name | (none) | (required) |  | The model's name, as list_tfbs_models() shows it: the TF and the name you gave when training, for example "GATA1_nutrient". | same |
| remove_tfbs_model | remove_tfbs_model | genome | NULL | None | hg38, mm10 | "hg38" (human) or "mm10" (mouse). Needed only when both genomes have a model with this name. Leave empty to look in both. | same |
| predict_tfbs | predict_tfbs | obj | (none) | (required) |  | Your CraftGRN object, made by create_craftgrn_object(). | same |
| predict_tfbs | predict_tfbs | tfs | NULL | None |  | Which TFs to predict, for example c("CTCF", "FOXA1"). Leave empty to predict every TF that has a model for your data type (this can take a while). | same |
| predict_tfbs | predict_tfbs | samples | NULL | None |  | Which samples to predict, by sample_id, for example "A". Leave empty to use all samples. | same |
| predict_tfbs | predict_tfbs | models | NULL | None |  | Choose the model of some TFs yourself. Leave empty to let CraftGRN pick for every TF. Give a named vector or list, one entry per TF, for example c(GATA1 = "GATA1_nutrient", TAL1 = "craftgrn"): each value is "craftgrn", "alphagenome", the name of one of your models (see list_tfbs_models()) or the folder of a model. TFs you do not name are picked automatically. You can also give a folder that holds one model folder per TF. Rows of your metadata table with assay = model (tf = the TF, path = the model name) choose models too; this argument wins over them. A model row holds for every data type, or only for the one its file_type names ("ATAC", "DNase", "H3K27ac" or "ATAC+H3K27ac"). A model is chosen per TF and data type, not per sample: the sample_id of a model row is ignored. | same |
| predict_tfbs | predict_tfbs | fasta | NULL | None |  | Path of the genome sequence (FASTA file), needed to score DNA motifs. Leave empty to use the FASTA listed in your metadata table. | same |
| predict_tfbs | predict_tfbs | cache | NULL | None |  | Folder where downloaded models are kept. Leave empty to use the standard place on your computer. | same |
| predict_tfbs | predict_tfbs | model_dir | NULL | None |  | Folder with a copy of the model files that you downloaded yourself. Leave empty to download them automatically. | same |
| predict_tfbs | predict_tfbs | threads | 1L | 1 |  | Number of CPU cores to use, for example 4. More cores is faster; the results are the same. | same |
| predict_tfbs | predict_tfbs | target_precision | 0.6 | 0.6 | 0.5, 0.6, 0.7 | How strict binding_call is: 0.5, 0.6 (default) or 0.7. With 0.7, about 7 in 10 of the regions called bound were truly bound in testing; fewer regions are called bound. | same |
| predict_tfbs | predict_tfbs | alphagenome_key | Sys.getenv("ALPHAGENOME_API_KEY", "") | None |  | Your AlphaGenome API key (free for non-commercial use from https://deepmind.google.com/science/alphagenome). Leave it as is to read the environment variable ALPHAGENOME_API_KEY; with no key, AlphaGenome 2 is not used. Fetched AlphaGenome 2 results are kept in the folder alphagenome_cache of the project, so a second run does not fetch them again. The key itself is never printed or saved. | form: R default Sys.getenv("ALPHAGENOME_API_KEY", ""); Python None -> the same environment variable (same behaviour) |
| predict_tfbs | predict_tfbs | verbose | TRUE | True | TRUE / FALSE | Show progress messages (TRUE, default) or work quietly (FALSE). | same |
| train_local_tfbs_model | train_local_tfbs_model | table | (none) | (required) |  | Your training table: the path of a TSV or CSV file, or a data frame, with the same columns as the metadata table of create_craftgrn_object(). It needs, for each training sample, the TF's peak files with role training_label and the sample's open-chromatin peaks (ATAC-seq, DNase-seq or H3K27ac, role input) under the same sample_id. Add the genome FASTA row to use the DNA motif. | same |
| train_local_tfbs_model | train_local_tfbs_model | tf | (none) | (required) |  | The TF to train, for example "GATA1", or several, for example c("GATA1", "TAL1") (one model per TF). | same |
| train_local_tfbs_model | train_local_tfbs_model | name | (none) | (required) |  | A short name for the model, for example "nutrient". The TF is put in front: GATA1_nutrient. Use letters, digits, ., - or _. craftgrn, alphagenome and fallback are taken. | same |
| train_local_tfbs_model | train_local_tfbs_model | config | training_config() | None |  | Training settings from training_config(). The default works for most data. | form: R default training_config(); Python None -> TrainingConfig() (same settings) |
| train_local_tfbs_model | train_local_tfbs_model | input | NULL | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | The data type to train on: "ATAC", "DNase", "H3K27ac" or "ATAC+H3K27ac". Leave empty to use the data type of your first training sample. | same |
| train_local_tfbs_model | train_local_tfbs_model | motif | NULL | None |  | Your own DNA motif for the TF, if you have one. Leave empty to use the TF's motif that comes with CraftGRN. Give a list of motifs, each list(id = "name", counts = m), where m is a matrix with one row per motif position and 4 columns of counts for A, C, G and T. With several TFs, give a list named by TF, for example list(GATA1 = ...). | same |
| train_local_tfbs_model | train_local_tfbs_model | evaluate | TRUE | True | TRUE / FALSE | Test the model on data it did not train on (TRUE, default). With 2 or more cell types, each cell type is left out in turn; with 1, half of the chromosomes are left out. The result (held-out TF-specific AUPRC) helps predict_tfbs() pick between models. | same |
| train_local_tfbs_model | train_local_tfbs_model | fasta | NULL | None |  | Path of the genome sequence (FASTA file). Leave empty to use the FASTA row of your table. | same |
| train_local_tfbs_model | train_local_tfbs_model | overwrite | FALSE | False |  | Replace a model of the same name (TRUE). With FALSE (default), an existing name stops with an error before any training. | same |
| train_local_tfbs_model | train_local_tfbs_model | base_dir | NULL | None |  | Only used when table is a data frame: the folder that relative file paths start from. Leave empty to use the current working folder. | same |
| training_config | TrainingConfig | grid | NULL | default_grid() (4 settings) |  | The model settings to try. The best one is picked by testing on your training samples. Give a list of settings, each a list with num_leaves, learning_rate and n_estimators, for example list(list(num_leaves = 7, learning_rate = 0.05, n_estimators = 100)). Leave empty for the default: 4 settings (num_leaves 7 or 31, learning_rate 0.05, n_estimators 100 or 300). | same |
| training_config | TrainingConfig | default_params | list(num_leaves = 15, learning_rate = 0.05, n_estimators = 300) | {"num_leaves": 15, "learning_rate": 0.05, "n_estimators": 300} |  | The settings used when you have only 1 training sample, so nothing can be tested. | same |
| training_config | TrainingConfig | n_bound | 1500L | 1500 |  | How many bound and unbound regions to use from each training sample (defaults 1500 and 3000). More is slower and rarely better. | same |
| training_config | TrainingConfig | n_unbound | 3000L | 3000 |  | How many bound and unbound regions to use from each training sample (defaults 1500 and 3000). More is slower and rarely better. | same |
| training_config | TrainingConfig | chip_top | 50000L | 50000 |  | How many of the strongest ChIP peaks of each sample count as bound (default 50000). | same |
| training_config | TrainingConfig | min_data_in_leaf | 50L | 50 |  | Smallest group of regions the model may split off (default 50). Larger values give a simpler model. | same |
| training_config | TrainingConfig | use_motif | TRUE | True | TRUE / FALSE | Use the TF's DNA motif (TRUE, default). This needs a genome FASTA in your project. Set FALSE to train on peak signal alone. | same |
| training_config | TrainingConfig | threads | 1L | 1 |  | Number of CPU cores to use. | same |
| training_config | TrainingConfig | seed | 0L | 0 |  | Random seed. The same seed gives the same model. | same |
| evaluate_tfbs | evaluate_tfbs | obj | (none) | (required) |  | Your CraftGRN object, made by create_craftgrn_object(). | same |
| evaluate_tfbs | evaluate_tfbs | tfs | NULL | None |  | Which TFs to test, for example "CTCF". Leave empty to test every TF with evaluation peaks. | same |
| evaluate_tfbs | evaluate_tfbs | models | NULL | None |  | Which model to test for each TF, as a named vector or list, for example c(CTCF = "CTCF_nutrient"): each value is "craftgrn" (the ready-made model), the name of one of your models (see list_tfbs_models()) or the folder of a model. A folder that holds one model folder per TF also works. TFs you do not name, and an empty models, use the ready-made CraftGRN models. | same |
| evaluate_tfbs | evaluate_tfbs | cache | NULL | None |  | Folder where downloaded models are kept. Leave empty to use the standard place on your computer. | same |
| evaluate_tfbs | evaluate_tfbs | model_dir | NULL | None |  | Folder with a copy of the model files that you downloaded yourself. Leave empty to download them automatically. | same |
| evaluate_tfbs | evaluate_tfbs | random_tf | TRUE | True | TRUE / FALSE | Add the random-TF check (TRUE, default). It needs peaks of a second TF in the same sample. | same |
| evaluate_tfbs | evaluate_tfbs | fasta | NULL | None |  | Path of the genome sequence (FASTA file), needed to score DNA motifs. Leave empty to use the FASTA listed in your metadata table. | same |
| evaluate_tfbs | evaluate_tfbs | chip_top | 50000L | 50000 |  | How many of the strongest ChIP peaks of each sample count as bound (default 50000). | same |
| export_tfbs | export_tfbs | obj | (none) | (required) |  | Your CraftGRN object, after predict_tfbs(). | same |
| export_tfbs | export_tfbs | path | (none) | (required) |  | Folder to write the files to. It is created if needed. | same |
| export_tfbs | export_tfbs | format | c("narrowPeak", "bed") | narrowPeak | narrowPeak, bed | File type: "narrowPeak" (default) or "bed". | same |
| export_tfbs | export_tfbs | bound_only | FALSE | False | TRUE / FALSE | FALSE (default) writes every region. TRUE writes only regions called bound. | same |
| summary.craftgrn | summarize_object | object | (none) | (required) |  | A CraftGRN object, made by create_craftgrn_object(). | same |
| summary.craftgrn | summarize_object | ... | (none) | (none) |  | Not used. | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |
| summary.craftgrn | summarize_object | print_out | (none) | True | TRUE / FALSE | Print the summary (True) or only return it (False). | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |
| print.craftgrn | (repr / print) | x | (none) |  |  | A CraftGRN object, made by create_craftgrn_object(). | form: R print method; Python repr(CraftGRN) gives the same summary text |
| print.craftgrn | (repr / print) | ... | (none) |  |  | Not used. | form: R print method; Python repr(CraftGRN) gives the same summary text |
| print.summary.craftgrn | (repr / print) | x | (none) |  |  | A CraftGRN object, made by create_craftgrn_object(). | form: R print method of summary(); Python summarize_object() prints |
| print.summary.craftgrn | (repr / print) | ... | (none) |  |  | Not used. | form: R print method of summary(); Python summarize_object() prints |
| print.craftgrn_tfbs_model | (repr / print) | x | (none) |  |  | A model. | form: R print method; Python dataclass repr of TFBSModel |
| print.craftgrn_tfbs_model | (repr / print) | ... | (none) |  |  | Not used. | form: R print method; Python dataclass repr of TFBSModel |
| (CLI) | craftgrn init | --metadata/-m |  | (required) |  | Your file table (TSV or CSV), one row per file. | CLI (Python package) |
| (CLI) | craftgrn init | --output/-o |  | (required) |  | Folder for the project's results (created if needed). | CLI (Python package) |
| (CLI) | craftgrn models list | --genome |  | (required) | hg38, mm10 | Genome: hg38 (human) or mm10 (mouse) | CLI (Python package) |
| (CLI) | craftgrn models list | --input |  | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Data type: ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all) | CLI (Python package) |
| (CLI) | craftgrn models download | --genome |  | (required) | hg38, mm10 | Genome: hg38 (human) or mm10 (mouse) | CLI (Python package) |
| (CLI) | craftgrn models download | --tfs |  | None |  | TFs, separated by commas, for example CTCF,FOXA1 (default: all) | CLI (Python package) |
| (CLI) | craftgrn models download | --input |  | None | ATAC, DNase, H3K27ac, ATAC+H3K27ac | Data type: ATAC, DNase, H3K27ac or ATAC+H3K27ac (default: all) | CLI (Python package) |
| (CLI) | craftgrn models download | --cache-dir |  | None |  | Folder to keep downloaded models in (default: the standard place on your computer) | CLI (Python package) |
| (CLI) | craftgrn models remove | --name |  | (required) |  | Name of your model, for example GATA1_nutrient | CLI (Python package) |
| (CLI) | craftgrn models remove | --genome |  | None | hg38, mm10 | hg38 or mm10; needed only when both genomes have this name | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --project/-p |  | (required) |  | Your project folder, made by 'craftgrn init'. | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --tfs |  | None |  | TFs, separated by commas, for example CTCF,FOXA1 (default: all) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --threads |  | 1 |  | CPU cores to use; more is faster, results are the same | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --cache-dir |  | None |  | Folder to keep downloaded models in (default: the standard place on your computer) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --model-dir |  | None |  | Folder with model files you downloaded yourself (default: download them) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --target-precision |  | 0.6 | 0.5, 0.6, 0.7 | How strict the bound / unbound call is: 0.5, 0.6 or 0.7 (higher = fewer, surer calls) | CLI (Python package) |
| (CLI) | craftgrn tfbs predict | --models |  | None |  | Choose models yourself, as TF=MODEL pairs, for example GATA1=GATA1_nutrient,TAL1=craftgrn (default: picked automatically) | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --table/-t |  | (required) |  | Your training table (TSV or CSV), one row per file | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --tfs |  | (required) |  | TFs to train, separated by commas, for example GATA1,TAL1 | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --name |  | (required) |  | Short name for the models, for example nutrient (kept as GATA1_nutrient) | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --overwrite |  | False |  | Replace models that already have this name | CLI (Python package) |
| (CLI) | craftgrn tfbs train | --threads |  | 1 |  | CPU cores to use; more is faster, results are the same | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --project/-p |  | (required) |  | Your project folder, made by 'craftgrn init'. | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --tfs |  | None |  | TFs, separated by commas, for example CTCF,FOXA1 (default: all) | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --cache-dir |  | None |  | Folder to keep downloaded models in (default: the standard place on your computer) | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --model-dir |  | None |  | Folder with model files you downloaded yourself (default: download them) | CLI (Python package) |
| (CLI) | craftgrn tfbs evaluate | --models |  | None |  | Models to test, as TF=MODEL pairs, for example GATA1=GATA1_nutrient (default: ready-made) | CLI (Python package) |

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
| Label | ChIP peaks used (chip_top) | 50,000 strongest per sample | train_local_tfbs_model, evaluate_tfbs | TrainingConfig.chip_top |
| Sampling | Regions per training sample | 1,500 bound + 3,000 unbound, drawn in sha256('sample_id\|region') order |  | TrainingConfig.n_bound / n_unbound |
| LightGBM | Fixed parameters | objective = regression; deterministic = True; force_row_wise = True; num_threads = 1; seed = 0; verbose = -1; min_data_in_leaf = 50 |  | R/R/train.R .fit; python/src/craftgrn/tfbs/train.py _params |
| LightGBM | Search grid | num_leaves 7 / 31 x learning_rate 0.05 x n_estimators 100 / 300 (4 settings; the grid the shipped models were tuned on) |  | TrainingConfig.grid |
| LightGBM | Shipped-model search grid | num_leaves 7 / 31 x n_estimators 100 / 300, learning_rate 0.05 (4 settings), same inner CV; equal to the local default grid since 0.2.2 |  | benchmark recipe (Step 1c / Step 2b DESIGN.md); verified with --bundle-dir |
| LightGBM | Parameters without tuning | num_leaves = 15, learning_rate = 0.05, n_estimators = 300 (fewer than 2 training samples) |  | TrainingConfig.default_params |
| Tuning | Inner cross-validation | 2 folds over training samples (fold order = sha256 of sample_id); score = mean over folds of the median per-sample AUROC; highest score wins |  | python/src/craftgrn/tfbs/train.py _tune |
| Evaluation | Held-out scheme | leave-one-cell-type-out with >= 2 training cell types, else chromosome split (train odd, test even chromosomes) | train_local_tfbs_model(evaluate = TRUE) | python/src/craftgrn/tfbs/train.py _heldout |
| Evaluation | Metrics | TF-specific AUROC / AUPRC (bound vs unbound regions of equal openness; 0.5 AUROC = no better than openness), all-region AUROC / AUPRC, random-TF control | evaluate_tfbs | python/src/craftgrn/tfbs/metrics.py |
| Calls | binding_call cutoff | lowest score with precision >= target and >= 50 called peaks on pooled held-out (leave-one-cell-type-out) scores of the model's training rows; partial input reuses the native cutoff | predict_tfbs(target_precision = 0.6); 0.5 / 0.7 also shipped | dev/SPEC.md; dev/apply_cutoffs.py |
| Model choice | Auto pick in predict_tfbs | per TF and input: with evaluation rows every candidate (craftgrn, alphagenome with a key, your models) is scored on them, highest TF-specific AUPRC wins; otherwise highest stored held-out TF-specific AUPRC ('different tests'); models argument > metadata assay = model rows > auto | predict_tfbs(models = NULL) | R/R/choose.R; python/src/craftgrn/tfbs/choose.py |
| Model store | Where your models are kept | tools::R_user_dir('craftgrn', 'data')/models (same folder in Python; CRAFTGRN_MODEL_STORE moves it); names <TF>_<name>; craftgrn / alphagenome / fallback reserved | train_local_tfbs_model(overwrite = FALSE) | R/R/store.R; python/src/craftgrn/tfbs/store.py |
| Tiers | Training data tier | registry tier A = >= 3 training cell types (tier 1), B = 2 (tier 2), C = 1 (tier 3, chromosome split), F = fallback (no per-TF model) | list_tfbs_models() | shared/models/registry_*.tsv |
| Tiers | Performance tier | median TF-specific AUPRC of the shipped model on held-out cell lines: tier 1 >= 0.65 and better than random TF (exact Wilcoxon p < 0.05, >= 6 paired cell lines), tier 2 0.55-0.65 (or >= 0.65 without the test), tier 3 < 0.55; needs >= 3 held-out cell lines, else chromosome-split value (starred) |  | benchmark rule (Step 2b addenda 17-19) |
| Tiers | MIN_BOUND | 50 bound regions per held-out unit for a performance value; 71 flagged tier-3 TFs ship without a performance tier |  | dev/MODEL_CARD.md; dev/fx_tier3_no_performance_tier.csv |
| Motifs | Motif collection | HOCOMOCO v13 primary matrix where a TF has HOCOMOCO and JASPAR; JASPAR 2024 otherwise; de novo matrix (learned from training ChIP) for TFs without a database motif; some H3K27ac models keep the JASPAR matrix they were trained with |  | shared/motifs; dev/k_jaspar_trained_lines.tsv |
| Licence | Model files / code | models CC BY 4.0 (doi:10.5281/zenodo.25209877); code GPL (>= 3) |  | dev/MODEL_CARD.md |
| Registry | hg38 lines | 2,932; kind: model 2,373; fallback_motif_x_signal 559 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 training data tier | C 1,128; A 737; F 559; B 508 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 scoring (models) | model 1,840; prior 492; blend 41 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 input | ATAC 1,471; H3K27ac 917; ATAC+H3K27ac 393; DNase 151 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 motif collection (models) | motif_A HOCOMOCO 1,317; motif_A de novo 290; motif_A JASPAR 48; motif_K JASPAR 684; motif_K de novo 114; motif_K HOCOMOCO 103 |  | shared/models/registry_hg38.tsv |
| Registry | hg38 lines with a binding_call cutoff | target 0.5: 1,325; target 0.6: 1,154; target 0.7: 991 |  | shared/models/registry_hg38.tsv |
| Registry | mm10 lines | 2,066; kind: model 823; fallback_motif_x_signal 778; fallback_motif 465 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 training data tier | F 1,243; C 447; A 228; B 148 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 scoring (models) | model 660; prior 149; blend 14 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 input | ATAC 989; H3K27ac 937; ATAC+H3K27ac 138; DNase 2 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 motif collection (models) | motif_A HOCOMOCO 568; motif_A de novo 42; motif_A JASPAR 32; motif_K JASPAR 264; motif_K HOCOMOCO 29; motif_K de novo 1 |  | shared/models/registry_mm10.tsv |
| Registry | mm10 lines with a binding_call cutoff | target 0.5: 538; target 0.6: 455; target 0.7: 366 |  | shared/models/registry_mm10.tsv |

## R vs Python parity (non-identical items)

| item | r | python | status |
|---|---|---|---|
| predict_tfbs(alphagenome_key) | Sys.getenv("ALPHAGENOME_API_KEY", "") | None | form: R default Sys.getenv("ALPHAGENOME_API_KEY", ""); Python None -> the same environment variable (same behaviour) |
| train_local_tfbs_model(config) | training_config() | None | form: R default training_config(); Python None -> TrainingConfig() (same settings) |
| summary.craftgrn(...) |  |  | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |
| summary.craftgrn(print_out) |  | True | form: R S3 summary(obj) / print; Python summarize_object(obj, print_out=True) |

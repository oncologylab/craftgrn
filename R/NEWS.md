# craftgrn 0.3.2

* `binding_call` now works for 67 more models: their bound / unbound
  cutoffs were calibrated on held-out cell lines (target precision 0.5, 0.6
  and 0.7; 0.6 is the default). Models whose held-out scores never reach the
  target precision keep an empty cutoff, and their note says why. Only the
  cutoff columns of the model list changed; model files are unchanged.

# craftgrn 0.3.1

* AlphaGenome lines now carry a stored held-out TF-specific AUPRC (the median
  over held-out cell lines that are not in AlphaGenome training), so
  `list_tfbs_models()` and the pick message show a number for them and your
  own models can be ranked against it. The choice between AlphaGenome and the
  ready-made model is unchanged.
* Metadata rows with `assay = model` may name one data type and then apply to
  that type only. Two rows that choose different models for the same TF and
  data type stop with an error.
* Shorter text about the model download in the README and tutorials (the
  Install page keeps the full description). Model files unchanged.

# craftgrn 0.3.0

Breaking changes (renamed or removed functions; the old names are gone):

* `train_tfbs_model()` is now `train_local_tfbs_model(table, tf, name)`.
  It takes its own training table (a file path or a data frame) instead of a
  craftgrn object, and keeps each model in your model store under the name
  `<TF>_<name>` (for example `GATA1_nutrient`). `out_dir` is gone.
* `list_models()` is now `list_tfbs_models()`: one row per TF, data type and
  model (ready-made `craftgrn`, `alphagenome`, your own models), best first,
  with `held_out_auprc`, `held_out_test` and `auto_pick`.
* `download_models()` is now `download_tfbs_models()`.
* `combine_with_pretrained()`, `save_model()` and `load_model()` are removed
  (and the command `craftgrn tfbs combine`).

New:

* Model store: one folder per user (`tools::R_user_dir("craftgrn", "data")`
  in R, the same folder in Python; `CRAFTGRN_MODEL_STORE` moves it). A name
  that exists stops with an error unless `overwrite = TRUE`;
  `remove_tfbs_model()` deletes a model. The names `craftgrn`, `alphagenome`
  and `fallback` are kept for CraftGRN.
* Automatic model choice in `predict_tfbs()`: with `evaluation` rows for a TF,
  every model of the TF is tested on them and the highest TF-specific AUPRC
  wins (a message names it); otherwise the best stored held-out AUPRC decides
  (labelled "different tests").
* Choose models yourself with `models = c(GATA1 = "GATA1_nutrient")` or with
  file-table rows `assay = model`; the argument wins. A folder path still works.
* Output column `source` names the model used (`craftgrn`, `alphagenome`,
  `fallback` or your model's name); new column `chosen_by` (`auto` / `user`).
* In an interactive session the first `library(craftgrn)` asks once whether to
  download the human (352 MB) and mouse (92 MB) models; the answer is
  remembered. Never asked in scripts, tests or R CMD check.
* Model files unchanged (same Zenodo bundles as 0.2.3).

# craftgrn 0.2.6

* SMAD2 (human and mouse) and mouse LRRFIP1 are supported TFs again: they are
  on the supported TF list, can be named in `predict_tfbs()` and
  `train_tfbs_model()`, and human SMAD2 with H3K27ac uses AlphaGenome 2 by
  default when a key is given (as in 0.2.4). Supported TFs: 1,471 human, 989
  mouse.

# craftgrn 0.2.5

* Only TFs on the CraftGRN TF list (TFs with a DNA-binding domain; mouse =
  their orthologs) are supported: AlphaGenome 2 lines of 167 human and 15
  mouse other factors (for example EP300, POLR2A) are removed, and asking for
  one gives the message "<name> is not in the CraftGRN TF list". Ready-made
  models are unchanged (models of SMAD2, and mouse LRRFIP1, are kept).
* Model files unchanged (same Zenodo bundles as 0.2.3).
* `train_tfbs_model()` trains several TFs in one call: give a vector of TFs and
  `out_dir`. Each TF gets its own folder (model, `checks.tsv`,
  `held_out.tsv`); `summary.tsv` has one row per TF. One TF without `out_dir`
  still returns a model.
* Checks on each user-trained model, saved in `checks.tsv` and the summary:
  * enough data: at least 50 bound and 50 unbound regions
    (otherwise no model);
  * beats a random TF: held-out TF-specific AUPRC of the own TF vs another TF
    in the same samples, exact two-sided Wilcoxon signed-rank test
    ("n too small" below 6 pairs, "not possible" with one TF);
  * same genome and data type: checked when a folder is loaded and before
    predicting, with a clear error on a mismatch;
  * the ready-made model's held-out score is shown next to yours
    (not compared).

  A model that fails a check is flagged and still saved.
* `predict_tfbs(obj, models = "my_models")` loads a whole model folder.
* Command line: `craftgrn tfbs train --tfs GATA1,TAL1 --out my_models`.
* New `supported_tfs()`: every TF CraftGRN supports, one row per TF, with its
  other names, the data types with a model or fallback, AlphaGenome 2 use,
  and training and performance tiers.
  `summary()` of the object reports the supported count for its data types.
* TF names are checked: another name of a TF (for example SCL for TAL1) is
  turned into its official name with a message; an unknown name gets a
  message with close matches (an error in `train_tfbs_model()` when the
  metadata has no such TF).

# craftgrn 0.2.4

* Model files unchanged (same Zenodo bundles as 0.2.3).

* `predict_tfbs()` can use AlphaGenome 2 with an AlphaGenome API key
  (argument `alphagenome_key` or environment variable `ALPHAGENOME_API_KEY`):
  by default for 150 human / 23 mouse TF and data-type pairs where it did better
  than the trained model on held-out cell lines, and as the fallback for
  1,052 / 60 pairs without a trained model. Without a key the results are
  unchanged; one message says how many TFs AlphaGenome 2 would score.
  The R package runs the same Python scorer through `reticulate` (Suggests).
* New output column `source` (`model`, `fallback` or `alphagenome`).
* `export_tfbs()` writes regions without a score (NA) with rank 0 and
  `signalValue` -1.

# craftgrn 0.2.3

* New model release (Zenodo version 0.2.3, new bundles `craftgrn-models-0.2.3-<genome>.tar`). The registry is rebuilt from the current per-TF model
  choices: each TF and input ships the model with the highest median TF-specific
  AUPRC on held-out cell lines, after the 2026-12-12 training-data audit. 2,923
  model archives are unchanged from 0.2.0, 194 were retrained and 79 are new.
* hg38 ZNF202 and ZNF783 (ATAC) gain a model. Seven models are retired and served by
  the untrained fallback instead (hg38 FOXL2 H3K27ac, HOXA1 / PAX2 / PRDM16 ATAC;
  mm10 HOXC9 / Pbx3 / SNAI1 ATAC). hg38 ASCL1, CEBPA, RELA and TCF7L2 now serve
  H3K27ac input with their ATAC model, as chosen by the cross-input test.
* Binding cutoffs: lines whose model is unchanged keep their 0.2.2 cutoffs exactly.
  257 changed or new model lines (hg38 235, mm10 22) have no cutoff yet
  (`binding_call` NA, `cutoff_note` "not yet calibrated (model changed after the
  2026-12-10 calibration)"); use `binding_score` for them. Calibration follows in a
  later release.
* H3K27ac model parts trained with a JASPAR matrix while HOCOMOCO has one: hg38 647,
  mm10 252 lines (were 653 / 254); they are served with the JASPAR matrix they were
  trained with.

# craftgrn 0.2.2

* `train_tfbs_model()`: the default tuning grid of `training_config()` is now the
  grid the shipped models were tuned on: `num_leaves` 7 / 31 x `learning_rate`
  0.05 x `n_estimators` 100 / 300 (4 settings; was 12). Local models now follow
  the shipped recipe and tune with 3x fewer fits. Pass `grid` to search more settings.
* Documentation: examples for every exported function, fuller return values, and
  a defaults table generated from the code (`dev/defaults_table.py`).

# craftgrn 0.2.1

* Model registry rebuilt from the updated cross-input serving decisions. The model
  files are unchanged (same Zenodo record, [doi:10.5281/zenodo.25076872](https://doi.org/10.5281/zenodo.25076872), same
  checksums); only the choice of which model serves a given input changed.
* DNase input can now be served by a TF's best ATAC model when the cross-input
  test chose it (registry column `serve_given_DNase`), and ATAC input by a TF's
  best DNase model. Registries without the column are read as before.

# craftgrn 0.2.0

* Rewritten package: per-TF binding-site prediction (CraftTFBS, module 1 of
  CraftGRN) from one metadata table, with pre-trained per-TF models downloaded
  from Zenodo, local training, evaluation and export. Identical results to the
  'craftgrn' Python package.

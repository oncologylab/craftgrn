# craftgrn (R)

craftgrn predicts transcription factor (TF) binding sites from ATAC-seq, DNase-seq and H3K27ac peaks and the DNA
sequence. Each TF has its own pre-trained gradient boosting model. This is Module 1 of CraftGRN (CraftTFBS). The
Python package `craftgrn` has the same functions, project object and outputs.

## Install

```r
install.packages("craftgrn")
```

## Use

Every analysis starts from one metadata table with one row per file. The columns are `sample_id`, `condition`,
`cell_type`, `replicate`, `genome`, `assay`, `tf`, `file_type`, `path` and `role`.

```r
library(craftgrn)
obj <- create_craftgrn_object("metadata.tsv", "my_project")
summary(obj)
obj <- predict_tfbs(obj, tfs = c("CTCF", "FOXA1"))
head(obj$tfbs)
export_tfbs(obj, "my_project/bed")
```

- `binding_score` ranks the regions within a sample.
- `binding_call` (`bound` / `unbound`) uses the model's calibrated cutoff for `target_precision` (0.5, 0.6 or 0.7;
  default 0.6).

If you have your own TF ChIP, CUT&Tag or CUT&RUN peaks:

- `train_tfbs_model()` trains a local per-TF model.
- `combine_with_pretrained()` blends it with the shipped model.
- `evaluate_tfbs()` reports a TF-specific AUROC / AUPRC: bound regions against unbound regions of equal openness.

`vignette("craftgrn")` walks through every step on the bundled example. It downloads nothing.

## Models

The shipped models are on Zenodo ([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877)).

- They are downloaded on first use, checked by SHA-256 and cached in `tools::R_user_dir("craftgrn", "cache")`.
- `CRAFTGRN_CACHE` sets another cache folder; `CRAFTGRN_MODEL_DIR` reads the models from a local copy.

## Citation

Manuscript in preparation.

## Licence

- Package code: GPL (>= 3).
- Model files: CC BY 4.0.

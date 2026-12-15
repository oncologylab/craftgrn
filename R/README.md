# craftgrn (R)

craftgrn predicts transcription factor (TF) binding sites from ATAC-seq,
DNase-seq and H3K27ac peaks and the DNA sequence.
Each TF has its own pre-trained gradient boosting model.
This is Module 1 of CraftGRN (CraftTFBS).
The Python package `craftgrn` has the same functions,
project object and outputs.

## Install

```r
install.packages("craftgrn")
```

## Use

Every analysis starts from one metadata table with one row per file.
The columns are `sample_id`, `condition`, `cell_type`, `replicate`, `genome`,
`assay`, `tf`, `file_type`, `path` and `role`.

```r
library(craftgrn)
obj <- create_craftgrn_object("metadata.tsv", "my_project")
summary(obj)
obj <- predict_tfbs(obj, tfs = c("CTCF", "FOXA1"))
head(obj$tfbs)
export_tfbs(obj, "my_project/bed")
```

- `binding_score`: higher means more likely bound;
  use it to rank the regions of a sample.
- `binding_call`: `bound` or `unbound`, from a cutoff on the score.
  `target_precision` sets how strict it is (0.5, 0.6 or 0.7;
  default 0.6: about 6 in 10 regions called bound were truly bound in testing).

If you have your own TF ChIP, CUT&Tag or CUT&RUN peaks:

- `train_local_tfbs_model()` trains your own model for a TF and keeps it under
  a name, for example `GATA1_nutrient`.
- `predict_tfbs()` then picks the best model for each TF by itself;
  `models = c(GATA1 = "GATA1_nutrient")` chooses one yourself.
- `evaluate_tfbs()` tests how well models find your peaks.
  Its TF-specific AUROC / AUPRC compares bound and unbound regions that are
  equally open: 0.5 = no better than openness alone, higher is better.

With an AlphaGenome API key (`ALPHAGENOME_API_KEY`), `predict_tfbs()` also
uses AlphaGenome 2 (Google DeepMind): by default for 108 human and 13 mouse TFs
where it did better in testing, and for TFs without a trained model.
This needs the `reticulate` package and a Python with `alphagenome`.
Only genome coordinates and public cell-type IDs are sent to the API.
The `source` column says what scored each region.

`vignette("craftgrn")` walks through every step on the bundled example.
It downloads nothing.

## Models

The ready-made models are on Zenodo
([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877)).

- They are downloaded on first use, checked by SHA-256 and cached in
  `tools::R_user_dir("craftgrn", "cache")`.
- `CRAFTGRN_CACHE` sets another cache folder; `CRAFTGRN_MODEL_DIR` reads the
  models from a local copy.

## Citation

Manuscript in preparation.

## Licence

- Package code: GPL (>= 3).
- Model files: CC BY 4.0.

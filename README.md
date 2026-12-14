# craftgrn

CraftGRN Module 1 (CraftTFBS) predicts transcription factor (TF) binding sites from ATAC-seq, DNase-seq and
H3K27ac peaks and the DNA sequence. Each TF has its own pre-trained gradient boosting model (LightGBM).
The package is available in R and in Python. Both versions have the same functions and the same project object,
and they give identical outputs.

- R package: `R/` (CRAN name `craftgrn`)
- Python package: `python/` (PyPI name `craftgrn`, with the `craftgrn` command line tool)
- Shared data: `shared/`, which holds the metadata schema, the model registry, the motifs, TSS bins and a small example

Gene regulatory network modules (CraftTFregulon, CraftDiffNet) will follow in later releases.

## Install

R (>= 4.1):

```r
install.packages("craftgrn")
# development version
# remotes::install_github("oncologylab/craftgrn", subdir = "R")
```

Python (>= 3.11):

```sh
pip install craftgrn
```

On macOS, LightGBM needs the OpenMP runtime (`brew install libomp`).

## Input: one metadata table

Every analysis starts from one table (TSV or CSV) with one row per file:

| column | meaning |
|---|---|
| `sample_id` | sample the file belongs to |
| `condition`, `cell_type` | sample annotation; `replicate` is optional |
| `genome` | `hg38` or `mm10` (one genome per project) |
| `assay` | `ATAC`, `DNase`, `H3K27ac`, `TF_ChIP`, `CUT&Tag`, `CUT&RUN` or `reference` |
| `tf` | TF symbol (only for TF ChIP / CUT&Tag / CUT&RUN rows) |
| `file_type` | `narrowPeak` (signal = column 7), `bed` (signal = column 5) or `fasta` |
| `path` | file path, absolute or relative to the table |
| `role` | `input` (peaks to score; the default), `training_label` (TF peaks for a local model) or `evaluation` (TF peaks for scoring) |

A row with `assay = reference`, `file_type = fasta` gives the genome FASTA. The FASTA is needed for motif features.
Without it, only models that do not use a motif can be applied.

A small hg38 example ships with both packages (`shared/example/`). It has two samples with ATAC peaks, one H3K27ac
peak file and CTCF ChIP peaks for each sample.

## Quick start

R:

```r
library(craftgrn)
obj <- create_craftgrn_object("metadata.tsv", "my_project")
summary(obj)
obj <- predict_tfbs(obj, tfs = c("CTCF", "FOXA1"))
head(obj$tfbs)
export_tfbs(obj, "my_project/bed")
```

Python:

```python
import craftgrn as cg

obj = cg.create_craftgrn_object("metadata.tsv", "my_project")
cg.summarize_object(obj)
obj = cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])
obj.tfbs.head()
cg.export_tfbs(obj, "my_project/bed")
```

Command line (installed with the Python package):

```sh
craftgrn init --metadata metadata.tsv --output my_project
craftgrn models list --genome hg38 --input ATAC
craftgrn tfbs predict --project my_project --tfs CTCF,FOXA1
```

`predict_tfbs()` adds one row per TF, sample and region:

- `binding_score` ranks the regions within a sample; a higher score means more likely bound.
- `binding_call` is `bound` or `unbound`. It is set by the model's calibrated cutoff for `target_precision`
  (0.5, 0.6 or 0.7; the default is 0.6). It is empty when a model has no calibrated cutoff at that precision.
- `model` and `input` name the model that scored the row.

## Your own TF ChIP

If you have TF ChIP-seq, CUT&Tag or CUT&RUN peaks, you can do more:

- Rows with `role = training_label` let `train_tfbs_model()` train a local per-TF model.
- `combine_with_pretrained()` blends that local model with the shipped model.
- Rows with `role = evaluation` let `evaluate_tfbs()` score any model on your peaks. It reports a TF-specific
  AUROC / AUPRC (bound regions against unbound regions of equal openness) next to the all-region values.

| R | Python | CLI |
|---|---|---|
| `train_tfbs_model(obj, "CTCF")` | `cg.train_tfbs_model(obj, "CTCF")` | `craftgrn tfbs train --project p --tf CTCF` |
| `combine_with_pretrained(local)` | `cg.combine_with_pretrained(local)` | `craftgrn tfbs combine --project p --tf CTCF` |
| `evaluate_tfbs(obj, "CTCF")` | `cg.evaluate_tfbs(obj, ["CTCF"])` | `craftgrn tfbs evaluate --project p --tfs CTCF` |
| `save_model()` / `load_model()` | `TFBSModel.save()` / `cg.load_model()` | |

Tutorials: the R vignette (`vignette("craftgrn", package = "craftgrn")`) and the Python tutorial
[`python/docs/tutorial.md`](python/docs/tutorial.md). Both run on the bundled example and download nothing.

## Pre-trained models

The shipped models are hosted on Zenodo: [doi:10.5281/zenodo.25076872](https://doi.org/10.5281/zenodo.25076872).
There is one archive per genome (hg38 about 354 MB, mm10 about 91 MB).

- An archive is downloaded the first time one of its models is used, checked against its SHA-256 and kept in a cache.
- The cache is `tools::R_user_dir("craftgrn", "cache")` in R and the user cache folder in Python. Set
  `CRAFTGRN_CACHE` to use another folder.
- `CRAFTGRN_MODEL_DIR` reads the models from a local copy instead.
- `list_models()` shows the model or fallback for each TF and input. `download_models()` fetches the models ahead of time.

## Citation

A manuscript describing CraftGRN is in preparation. Until it is published, please cite the model archive:

> Li Y. CraftGRN Module 1 (CraftTFBS) pre-trained per-TF binding models. Zenodo (2026).
> doi:10.5281/zenodo.25076872

## Licence

- Package code (R and Python): GPL (>= 3).
- Pre-trained model files (Zenodo archives): CC BY 4.0.

# craftgrn

CraftGRN Module 1 (CraftTFBS) predicts transcription factor (TF) binding sites from ATAC-seq, DNase-seq and
H3K27ac peaks and the DNA sequence. Each TF has its own pre-trained gradient boosting model (LightGBM).
craftgrn is available as an R package and as a Python package with a command line tool. Both have the same
functions and the same project object, and they give identical outputs.

| | R | Python |
|---|---|---|
| Install | `install.packages("craftgrn")` | `pip install craftgrn` |
| Tutorial | [Get started (R)](articles/craftgrn.html) | [Python tutorial](articles/python.html) |
| Function reference | [R reference](reference/index.html) | [Python API reference](python/api/craftgrn.html) |

R needs R >= 4.1; Python needs Python >= 3.11. On macOS, LightGBM needs the OpenMP runtime (`brew install libomp`).
The R development version installs with `remotes::install_github("oncologylab/craftgrn", subdir = "R")`.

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

A row with `assay = reference`, `file_type = fasta` gives the genome FASTA, which is needed for motif features.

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
craftgrn tfbs train --project my_project --tf CTCF
craftgrn tfbs evaluate --project my_project --tfs CTCF
```

`predict_tfbs()` adds one row per TF, sample and region: `binding_score` ranks the regions within a sample, and
`binding_call` (`bound` / `unbound`) uses the model's calibrated cutoff for `target_precision` (0.5, 0.6 default,
0.7). With your own TF ChIP, CUT&Tag or CUT&RUN peaks, `train_tfbs_model()` trains a local per-TF model,
`combine_with_pretrained()` blends it with the shipped model and `evaluate_tfbs()` reports a TF-specific
AUROC / AUPRC.

## Pre-trained models

The shipped models are downloaded from Zenodo ([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877))
the first time one of them is used, checked against their SHA-256 and kept in a cache (`CRAFTGRN_CACHE`).
`CRAFTGRN_MODEL_DIR` reads them from a local copy instead.

## Citation

Manuscript in preparation.

## Licence

Package code (R and Python): GPL (>= 3). Pre-trained model files: CC BY 4.0.

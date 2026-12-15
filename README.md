# craftgrn

CraftGRN Module 1 (CraftTFBS) predicts transcription factor (TF) binding sites
from ATAC-seq, DNase-seq and H3K27ac peaks and the DNA sequence.
Each TF has its own pre-trained gradient boosting model (LightGBM).
The package is available in R and in Python.
Both versions have the same functions and the same project object,
and they give identical outputs.

- R package: `R/` (CRAN name `craftgrn`)
- Python package: `python/` (PyPI name `craftgrn`, with the `craftgrn` command
  line tool)
- Shared data: `shared/`, which holds the metadata schema,
  the model registry, the motifs, TSS bins and a small example

Gene regulatory network modules (CraftTFregulon,
CraftDiffNet) will follow in later releases.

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

A row with `assay = reference`, `file_type = fasta` gives the genome FASTA.
The FASTA is needed for motif features.
Without it, only models that do not use a motif can be applied.

A small hg38 example comes with both packages (`shared/example/`).
It has two samples with ATAC peaks, one H3K27ac peak file and CTCF ChIP peaks
for each sample.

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

- `binding_score` ranks the regions within a sample;
  a higher score means more likely bound.
- `binding_call` is `bound` or `unbound`, from a cutoff on the score.
  `target_precision` sets how strict it is (0.5, 0.6 or 0.7;
  default 0.6: about 6 in 10 regions called bound were truly bound in testing).
  It is empty when a model has no tested cutoff,
  for example a model you trained yourself.
- `model` and `input` name the model that scored the row.

## Your own TF ChIP

If you have TF ChIP-seq, CUT&Tag or CUT&RUN peaks, you can do more:

- `train_local_tfbs_model()` trains your own model for a TF from a training
  table (rows with `role = training_label`).
  The model is kept on your computer under a name, for example
  `GATA1_nutrient`, and every later session can use it by that name.
- `predict_tfbs()` picks the best model for each TF by itself:
  with `role = evaluation` rows it tests every model of the TF on them,
  otherwise it uses the stored test scores.
  `models = c(GATA1 = "GATA1_nutrient")` chooses a model yourself.
- Rows with `role = evaluation` let `evaluate_tfbs()` test any model on your
  peaks.
  Its main result, the TF-specific AUROC / AUPRC,
  compares bound and unbound regions that are equally open: 0.5 = no better than
  openness alone, higher is better.

| R | Python | CLI |
|---|---|---|
| `train_local_tfbs_model("train.tsv", "GATA1", "nutrient")` | `cg.train_local_tfbs_model("train.tsv", ["GATA1"], "nutrient")` | `craftgrn tfbs train --table train.tsv --tfs GATA1 --name nutrient` |
| `list_tfbs_models("hg38")` | `cg.list_tfbs_models("hg38")` | `craftgrn models list --genome hg38` |
| `evaluate_tfbs(obj, "GATA1")` | `cg.evaluate_tfbs(obj, ["GATA1"])` | `craftgrn tfbs evaluate --project p --tfs GATA1` |
| `remove_tfbs_model("GATA1_nutrient")` | `cg.remove_tfbs_model("GATA1_nutrient")` | `craftgrn models remove GATA1_nutrient` |

Tutorials: the R vignette (`vignette("craftgrn", package = "craftgrn")`) and the
Python tutorial [`python/docs/tutorial.md`](python/docs/tutorial.md).
Both run on the bundled example and download nothing.

## Pre-trained models

The ready-made models are downloaded from Zenodo:
[doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877).
There is one archive per genome (hg38 about 352 MB, mm10 about 92 MB).

- An archive is downloaded the first time one of its models is used,
  checked against its SHA-256 and kept in a cache.
- The cache is `tools::R_user_dir("craftgrn", "cache")` in R and the user cache
  folder in Python.
  Set `CRAFTGRN_CACHE` to use another folder.
- `CRAFTGRN_MODEL_DIR` reads the models from a local copy instead.
- `list_tfbs_models()` shows the models for each TF and input, best first.
- In an interactive session, the first `library(craftgrn)` /
  `import craftgrn` asks once whether to download the human and the mouse
  models now; the answer is remembered.

## Citation

Manuscript in preparation.

## Licence

- Package code (R and Python): GPL (>= 3).
- Pre-trained model files (Zenodo archives): CC BY 4.0.

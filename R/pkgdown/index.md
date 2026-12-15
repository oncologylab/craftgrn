# CraftGRN

## Introduction

CraftGRN predicts where transcription factors (TFs) bind from ATAC-seq,
DNase-seq or H3K27ac data.
It then links those binding sites to target genes and compares the resulting
regulatory networks across conditions.
It is available as both an R package and a Python package (craftgrn in both).
The two share the same functions, arguments, metadata table and output files,
and they give identical results, which cross-language tests check.

CraftGRN has one best pre-trained model per TF (per genome),
shared by both languages, and lets you train your own models,
which it picks automatically when they do better.
If your input type differs from the model's and the best model loses accuracy on
it, CraftGRN uses the TF's model trained on that input.
This makes it offline-capable, reproducible and HPC-friendly.
Every analysis starts the same way, in every module: one metadata table -> one
CraftGRN object containing paths to all input files.
The object is then passed to prediction, local training,
target linking and network comparison.

<img src="pipeline.svg" alt="The three CraftGRN modules" class="img-fluid">

## Modules

| Module | Task | Input | Output | Status |
|---|---|---|---|---|
| [Module 1 - CraftTFBS](articles/module1.html) | Predict binding sites, one model per TF | ATAC-seq, DNase-seq or H3K27ac peaks; genome FASTA | Binding score and call per TF and region | Available |
| [Module 2 - CraftTFregulon](articles/module2.html) | Link binding sites to target genes | Binding sites (Module 1 or TF ChIP); gene annotation; RNA-seq (optional) | TF -> target genes per condition | In development |
| [Module 3 - CraftDiffNet](articles/module3.html) | Compare networks between conditions | TF -> target genes per condition (Module 2 or your own) | Network modules, pathways, HTML report | In development |

## Run modules alone or together

Every analysis starts from one metadata table (one row per file).
It becomes one CraftGRN object, which lists your input files.

Module 1 works today: `predict_tfbs()` adds its binding predictions to the
object, as a table in `obj$tfbs`.

How Modules 2 and 3 will take their input and where they keep their results
(in the object or in separate files) is still being decided.
The plan is that each module can run on its own, or one after the other:

- Module 1 output becomes Module 2 input.
- Module 2 output becomes Module 3 input.
- Module 2 can also start from your own TF ChIP, CUT&Tag or CUT&RUN peaks.
- Module 3 can also start from your own table of TF -> target genes.

```r
library(craftgrn)
obj <- create_craftgrn_object("metadata.tsv", "my_project")
obj <- predict_tfbs(obj)                 # Module 1
```

## Install

|                    | R                                         | Python                                           |
| ------------------ | ----------------------------------------- | ------------------------------------------------ |
| Install            | `install.packages("craftgrn")`            | `pip install craftgrn`                           |
| Tutorial           | [Get started (R)](articles/craftgrn.html) | [Python tutorial](articles/python.html)          |
| Function reference | [R reference](reference/index.html)       | [Python API reference](python/api/craftgrn.html) |

Requires R >= 4.1 or Python >= 3.11.
The [Install](articles/install.html) page also covers the model download,
where your own models are kept and the optional AlphaGenome 2 setup.
On macOS, install OpenMP first (`brew install libomp`).
R development version:
`remotes::install_github("oncologylab/craftgrn", subdir = "R")`.

## Metadata table

One TSV or CSV file, one row per input file:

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

Add the genome FASTA as a row with `assay = reference`, `file_type = fasta`.
Modules 2 and 3 will add RNA-seq and gene annotation rows.

## Quick start (Module 1)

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

Outputs, local training and evaluation: [Module 1 -
CraftTFBS](articles/module1.html).

## Pre-trained models

Models download from Zenodo
([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877)) on
first use, are checked by SHA-256 and cached (`CRAFTGRN_CACHE`).
Set `CRAFTGRN_MODEL_DIR` to use a local copy.

## Citation

Manuscript in preparation.

## Licence

Code: GPL (>= 3).
Model files: CC BY 4.0.

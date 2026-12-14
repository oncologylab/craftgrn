# CraftGRN

CraftGRN builds gene regulatory networks from chromatin and expression data in three modules. It predicts where
transcription factors (TFs) bind, links the bound sites to target genes, and compares the resulting networks across
conditions. CraftGRN is available as an R package and as a Python package with a command line tool (`craftgrn` in
both). R and Python have the same functions, the same project object and the same outputs, and they give identical
results.

![The three CraftGRN modules](pipeline.svg)

## The three modules

| Module | What it does | Main input | Output | Status |
|---|---|---|---|---|
| [**Module 1 - CraftTFBS**](articles/module1.html) | Predicts genome-wide TF binding sites with one pre-trained model per TF | ATAC-seq, DNase-seq or H3K27ac peaks and a genome FASTA | Binding score and bound / unbound call per TF and region | Available |
| [**Module 2 - CraftTFregulon**](articles/module2.html) | Links TF binding sites to target genes and builds condition-specific regulons | Module 1 binding sites or your own TF ChIP; gene annotation; RNA-seq (optional) | TF -> target gene links per condition | In development |
| [**Module 3 - CraftDiffNet**](articles/module3.html) | Compares condition networks and finds shared and condition-specific modules | Condition networks from Module 2 or your own TF -> target links | Network modules, their pathways and an interactive report | In development |

## One table, one object: run modules alone or together

Every analysis starts the same way: one metadata table (one row per input file) becomes one CraftGRN object.
Each module adds its results to that object.

- **One module on its own.** List the files a module needs in the table and call that module's functions.
  Module 1 needs only chromatin peaks and a genome FASTA. Module 2 can start from your own TF ChIP, CUT&Tag or
  CUT&RUN peaks instead of predicted binding sites, and Module 3 from your own TF -> target links.
- **Modules together.** Pass the same object on: Module 1 binding sites become the input of Module 2, and the
  Module 2 condition networks become the input of Module 3.

```r
library(craftgrn)
obj <- create_craftgrn_object("metadata.tsv", "my_project")
obj <- predict_tfbs(obj)                 # Module 1
# obj <- infer_regulons(obj)             # Module 2 (planned)
# obj <- find_consensus_clusters(obj)    # Module 3 (planned)
```

Functions marked "planned" are not in the package yet; they arrive with the Module 2 and Module 3 releases.

## Install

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
Modules 2 and 3 will add RNA-seq rows and a gene annotation row to the same table.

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

More on Module 1 (outputs, local training, evaluation): [Module 1 - CraftTFBS](articles/module1.html).

## Pre-trained models

The shipped models are downloaded from Zenodo ([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877))
the first time one of them is used, checked against their SHA-256 and kept in a cache (`CRAFTGRN_CACHE`).
`CRAFTGRN_MODEL_DIR` reads them from a local copy instead.

## Citation

Manuscript in preparation.

## Licence

Package code (R and Python): GPL (>= 3). Pre-trained model files: CC BY 4.0.

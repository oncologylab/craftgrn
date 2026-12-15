# craftgrn (Python)

CraftGRN Module 1 (CraftTFBS) predicts where transcription factors (TFs) bind,
from ATAC-seq, DNase-seq or H3K27ac peaks and the DNA sequence.
Each TF has its own ready-made model.
The R package `craftgrn` has the same functions, object and outputs.

## Install

    pip install craftgrn

On macOS, LightGBM needs the OpenMP runtime: `brew install libomp`.

## Use

One metadata table describes every file (one row per file):
`sample_id, condition, cell_type, replicate, genome, assay, tf, file_type, path, role`.

```python
import craftgrn as cg

obj = cg.create_craftgrn_object("metadata.tsv", "my_project")
obj = cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])
cg.export_tfbs(obj, "my_project/bed")
```

Command line:

    craftgrn init --metadata metadata.tsv --output my_project
    craftgrn tfbs predict --project my_project --tfs CTCF,FOXA1

The ready-made models are downloaded the first time you use them,
checked and kept in a cache folder (`CRAFTGRN_CACHE` sets another folder;
`CRAFTGRN_MODEL_DIR` reads a copy you downloaded yourself).
With your own TF ChIP peaks (`role = training_label`),
`train_local_tfbs_model()` trains your own model for a TF and keeps it under a
name, for example `GATA1_nutrient`.
`predict_tfbs()` picks the best model for each TF by itself;
`models={"GATA1": "GATA1_nutrient"}` chooses one yourself.

`binding_score`: higher means more likely bound;
use it to rank the regions of a sample.
`binding_call`: bound or unbound, from a cutoff on the score; `target_precision`
sets how strict it is (0.5, 0.6 default, 0.7).
It is empty when a model has no tested cutoff, for example a model you trained
yourself.

With an AlphaGenome API key (`ALPHAGENOME_API_KEY`), `predict_tfbs()` also
uses AlphaGenome 2 (Google DeepMind): by default for 108 human and 13 mouse TFs
where it did better in testing, and for TFs without a trained model.
Install `pip install 'craftgrn[alphagenome]'`.
Only genome coordinates and public cell-type IDs are sent to the API.
The `source` column says what scored each region.

Tutorial (runs offline on the bundled example):
[docs/tutorial.md](https://github.com/oncologylab/craftgrn/blob/main/python/docs/tutorial.md).
Model download source:
[doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877).

Citation: Manuscript in preparation.

License: package code GPL-3.0-or-later; models: CC BY 4.0 (downloaded model
files, separate from the code).

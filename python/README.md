# craftgrn (Python)

CraftGRN Module 1 (CraftTFBS): per-TF binding-site prediction from ATAC / DNase / H3K27ac peaks and DNA sequence.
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

Shipped models are downloaded on first use into a cache (`CRAFTGRN_CACHE`), checked against their SHA-256,
and can be read from a local copy instead (`CRAFTGRN_MODEL_DIR`). With your own TF ChIP
(`role = training_label`), `train_tfbs_model()` trains a local per-TF model and
`combine_with_pretrained()` blends it with the shipped one.

`binding_score` ranks regions within a sample; `binding_call` (bound / unbound) uses the model's calibrated
cutoff for `target_precision` (0.5, 0.6 default, 0.7) and is empty where a model has no calibrated cutoff.

Tutorial (runs offline on the bundled example): [docs/tutorial.md](https://github.com/oncologylab/craftgrn/blob/main/python/docs/tutorial.md).
Model download source: [doi:10.5281/zenodo.25076872](https://doi.org/10.5281/zenodo.25076872).

Citation: Manuscript in preparation.

License: package code GPL-3.0-or-later; models: CC BY 4.0 (downloaded model files, separate from the code).

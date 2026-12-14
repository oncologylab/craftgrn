# Predicting TF binding sites with craftgrn (Python)

craftgrn predicts where a transcription factor (TF) binds in your samples.
It uses the open regions of DNA (ATAC-seq, DNase-seq or H3K27ac peaks) and the
DNA sequence.
Each TF has its own ready-made model.
This tutorial runs on a small human (hg38) example that comes with the package,
and downloads nothing.
The R vignette shows the same steps, and both give identical results.

## 1. The metadata table

Every analysis starts from one table that lists your files, one row per file.
Each row says which sample the file belongs to, what kind of data it is
(`assay`) and what it is used for (`role`).

```python
>>> import tempfile
>>> from pathlib import Path
>>> import pandas as pd
>>> import craftgrn as cg
>>> from craftgrn.core.resources import shared_path
>>> ex = shared_path("example")
>>> md = pd.read_csv(ex / "metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
>>> md[["sample_id", "assay", "tf", "role"]]
  sample_id    assay    tf        role
0         A     ATAC             input
1         B     ATAC             input
2         B  H3K27ac             input
3         A  TF_ChIP  CTCF  evaluation
4         B  TF_ChIP  CTCF  evaluation

```

Sample A has ATAC peaks.
Sample B has ATAC and H3K27ac peaks.
Both samples also have CTCF ChIP peaks, which show where CTCF really binds;
their `role` is `evaluation`, so they are used to test the models.
Here we change sample A's CTCF peaks to `training_label`,
so that we can train a small model of our own on them.

```python
>>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"

```

## 2. The craftgrn object

`create_craftgrn_object()` checks the table, finds the files and makes a project
folder for the results.
`summarize_object()` shows what the object holds and which steps it can run.

```python
>>> project = Path(tempfile.mkdtemp()) / "craftgrn_tutorial"
>>> obj = cg.create_craftgrn_object(md, project, base_dir=ex)
>>> obj.genome
'hg38'
>>> print(cg.summarize_object(obj, print_out=False))  # doctest: +ELLIPSIS
CraftGRN object (hg38), project ...
  samples: 2; cell types: 2; conditions: 1
  Module 1 inputs: ATAC 2, H3K27ac 1
  TF ChIP / CUT&Tag / CUT&RUN files: 2 (1 TFs; training 1, evaluation 1)
  genome FASTA: not given (needed for motif scores)
  can run: predict_tfbs yes; train_tfbs_model yes; evaluate_tfbs yes
  supported TFs: 1471 of 1637 for ATAC / ATAC+H3K27ac; see supported_tfs(obj)
    1304 with a ready-made model; 166 more with an AlphaGenome key

```

The example has no genome sequence (FASTA file),
so the models cannot use the TF's DNA motif here.
In a real project, add the genome FASTA as a row with `assay = reference` and
`file_type = fasta`.

## 3. Ready-made models

`list_models()` shows which ready-made model each TF uses for each data type.
It only reads a table inside the package and downloads nothing.

```python
>>> m = cg.list_models("hg38", "ATAC")
>>> list(m.columns[:4])
['tf', 'input', 'kind', 'tier']

```

`cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])` would predict CTCF and FOXA1 with
these models.
The first time, it downloads the human models (about 352 MB) from Zenodo
([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877)),
checks the download and keeps it on your computer.
To keep the models elsewhere, set `CRAFTGRN_CACHE`;
to use a copy you downloaded yourself, set `CRAFTGRN_MODEL_DIR`.
To stay offline, this tutorial uses a small model of its own instead.

`supported_tfs()` lists every TF CraftGRN supports, with its other names,
the data types it has a model for and its tiers.
`predict_tfbs()` and `train_tfbs_model()` accept the other names too
(for example SCL for TAL1).

```python
>>> tfs = cg.supported_tfs(obj)
>>> tal1 = tfs[tfs.tf == "TAL1"].iloc[0]
>>> tal1.aliases, tal1.model_inputs, int(tal1.training_tier)
('SCL;TCL5;bHLHa17', 'ATAC;H3K27ac;ATAC+H3K27ac', 1)

```

## 4. Train your own model

`train_tfbs_model()` trains a model for one TF on the peaks marked
`training_label`.
Here a few fixed settings keep it fast.
Without them, `TrainingConfig()` tries the same settings that were tried for the
ready-made models and keeps the best.

```python
>>> cfg = cg.TrainingConfig(default_params=dict(num_leaves=7, learning_rate=0.1, n_estimators=20), use_motif=False)
>>> ctcf = cg.train_tfbs_model(obj, "CTCF", config=cfg, input="ATAC", evaluate=False)
>>> ctcf.card["tf"], ctcf.card["input"]
('CTCF', 'ATAC')

```

## 5. Predict

```python
>>> obj = cg.predict_tfbs(obj, tfs=["CTCF"], models={"CTCF": ctcf}, verbose=False)
>>> list(obj.tfbs.columns)
['sample_id', 'tf', 'chrom', 'start', 'end', 'binding_score', 'binding_call', 'model', 'input', 'source']
>>> obj.tfbs.groupby("sample_id").size().to_dict()
{'A': 369, 'B': 529}

```

`binding_score`: higher means more likely bound;
use it to rank the regions of a sample.
`binding_call` says `bound` or `unbound`, using a cutoff on the score.
`target_precision` sets how strict that cutoff is (0.6 by default: about 6 in 10
regions called bound were truly bound when the model was tested).
The ready-made models have cutoffs for 0.5, 0.6 and 0.7.
A model you train yourself has no tested cutoff, so its calls are empty.

## 6. Evaluate

`evaluate_tfbs()` tests a model against the peaks marked `evaluation`.
Open regions are bound more often by every TF, so the main result,
the TF-specific AUROC / AUPRC, compares bound and unbound regions that are
equally open.
It shows whether the model knows where this TF binds: 0.5 = no better than
openness alone, 1 = perfect.
The all-region values also count open versus closed regions.

```python
>>> ev = cg.evaluate_tfbs(obj, ["CTCF"], models={"CTCF": ctcf})
>>> ev[["sample_id", "tf", "tf_specific_auroc", "n_bound", "n_regions"]]
  sample_id    tf  tf_specific_auroc  n_bound  n_regions
0         B  CTCF                0.5       32        529

```

This tiny model only sees ATAC (how open each region is),
so it cannot tell this TF's sites apart (0.5).
The ready-made models also use the TF's DNA motif and, where it helps,
the sites where the TF binds in public ChIP data.

## 7. Save, reload and export

```python
>>> path = ctcf.save(project / "models" / "CTCF")
>>> cg.load_model(path, genome="hg38", input="ATAC").card["tf"]
'CTCF'
>>> sorted(f.name for f in cg.export_tfbs(obj, project / "bed"))
['A.CTCF.narrowPeak', 'B.CTCF.narrowPeak']

```

`cg.combine_with_pretrained(ctcf)` mixes your model with the ready-made model of
the same TF and data type.
`cg.load_craftgrn_object(project)` re-opens a saved project.

## 8. Several TFs at once

Give several TFs and a folder.
Each TF gets its own subfolder with its model and `checks.tsv`;
`summary.tsv` has one row per TF.
The checks:

- **enough data**: at least 50 bound and 50 unbound regions.
- **beats a random TF**: the model finds its own TF's sites better than those
  of another TF in the same samples
  (needs at least 6 held-out comparisons; this tiny example has 2).
- **same genome and data type** in every training sample.
- **ready-made model**: its held-out score is shown next to yours.

A TF that fails a check is flagged, and its model is still saved.
Here CTCF has too few bound regions, so it gets no model.

```python
>>> obj2 = cg.create_craftgrn_object(ex / "metadata_training.tsv", Path(tempfile.mkdtemp()))
>>> my_models = project / "my_models"
>>> s = cg.train_tfbs_model(obj2, ["GATA1", "TAL1", "CTCF"], config=cfg, out_dir=my_models)
>>> s[["tf", "status", "n_bound", "enough_data", "beats_random_tf"]]
      tf    status  n_bound enough_data               beats_random_tf
0  GATA1   trained      202         yes  n too small (n = 2; needs 6)
1   TAL1   trained      195         yes  n too small (n = 2; needs 6)
2   CTCF  no model       18          no                           NaN
>>> obj2 = cg.predict_tfbs(obj2, tfs=["GATA1", "TAL1"], models=my_models, verbose=False)
>>> obj2.tfbs.tf.value_counts().sort_index().to_dict()
{'GATA1': 898, 'TAL1': 898}

```

## Command line

The same steps from a shell:

```sh
craftgrn init --metadata metadata.tsv --output my_project
craftgrn models list --genome hg38 --input ATAC
craftgrn tfbs predict --project my_project --tfs CTCF,FOXA1
craftgrn tfbs train --project my_project --tf CTCF
craftgrn tfbs train --project my_project --tfs GATA1,TAL1 --out my_models
craftgrn tfbs combine --project my_project --tf CTCF
craftgrn tfbs evaluate --project my_project --tfs CTCF
```

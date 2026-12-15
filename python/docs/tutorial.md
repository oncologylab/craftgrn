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
  TF ChIP / CUT&Tag / CUT&RUN files: 2 (1 TFs; training 0, evaluation 2)
  genome FASTA: not given (needed for motif scores)
  can run: predict_tfbs yes; evaluate_tfbs yes
  supported TFs: 1471 of 1471 for ATAC / ATAC+H3K27ac; see supported_tfs(obj)
    1304 with a ready-made model

```

The example has no genome sequence (FASTA file),
so the models cannot use the TF's DNA motif here.
In a real project, add the genome FASTA as a row with `assay = reference` and
`file_type = fasta`.

## 3. Ready-made models

`list_tfbs_models()` lists the models for each TF and data type:
the ready-made CraftGRN model (`craftgrn`), AlphaGenome 2 (`alphagenome`,
used only with an AlphaGenome key) and the models you trained yourself.
It reads tables inside the package and downloads nothing.
Within each TF and data type the best model comes first;
`auto_pick` marks the model that `predict_tfbs()` uses when you do not choose.

```python
>>> m = cg.list_tfbs_models("hg38", "ATAC", tfs=["CTCF"])
>>> m[["tf", "input", "model", "training_tier", "auto_pick"]]
     tf input     model  training_tier  auto_pick
0  CTCF  ATAC  craftgrn              1       True

```

`cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])` would predict CTCF and FOXA1 with
these models.
The first time, it downloads the human models (about 352 MB) from Zenodo
([doi:10.5281/zenodo.25209877](https://doi.org/10.5281/zenodo.25209877)),
checks the download and keeps it on your computer.
To keep the models elsewhere, set `CRAFTGRN_CACHE`;
to use a copy you downloaded yourself, set `CRAFTGRN_MODEL_DIR`.
To stay offline, this tutorial trains small models of its own instead.

`supported_tfs()` lists every TF CraftGRN supports, with its other names,
the data types it has a model for and its tiers.
`predict_tfbs()` and `train_local_tfbs_model()` accept the other names too
(for example SCL for TAL1).

```python
>>> tfs = cg.supported_tfs(obj)
>>> tal1 = tfs[tfs.tf == "TAL1"].iloc[0]
>>> tal1.aliases, tal1.model_inputs, int(tal1.training_tier)
('SCL;TCL5;bHLHa17', 'ATAC;H3K27ac;ATAC+H3K27ac', 1)

```

## 4. Train your own models

`train_local_tfbs_model()` trains one model per TF from its own metadata table.
That table lists the TF's ChIP / CUT&Tag / CUT&RUN peaks with
`role = training_label` and the open-chromatin peaks of the same samples.
Here sample B's GATA1 peaks are kept apart (`role = evaluation`) to test the
model later.

```python
>>> train = pd.read_csv(ex / "metadata_training.tsv", sep="\t", dtype=str, keep_default_na=False)
>>> train.loc[(train.tf == "GATA1") & (train.sample_id == "B"), "role"] = "evaluation"
>>> train[["sample_id", "assay", "tf", "role"]]
  sample_id    assay     tf            role
0         A     ATAC                  input
1         B     ATAC                  input
2         B  H3K27ac                  input
3         A  TF_ChIP   CTCF  training_label
4         B  TF_ChIP   CTCF      evaluation
5         A  TF_ChIP  GATA1  training_label
6         A  TF_ChIP   TAL1  training_label
7         B  TF_ChIP  GATA1      evaluation
8         B  TF_ChIP   TAL1  training_label

```

Each model is saved under a name: the TF plus the word you give
(`name="tutorial"` gives `GATA1_tutorial`).
A few fixed settings keep this example fast.
Without them, `TrainingConfig()` tries the same settings that were tried for the
ready-made models and keeps the best.

```python
>>> cfg = cg.TrainingConfig(default_params=dict(num_leaves=7, learning_rate=0.1, n_estimators=20), use_motif=False)
>>> s = cg.train_local_tfbs_model(train, ["GATA1", "TAL1", "CTCF"], "tutorial", config=cfg, base_dir=ex)
>>> s[["tf", "model", "status", "n_bound"]]
      tf           model    status  n_bound
0  GATA1  GATA1_tutorial   trained      101
1   TAL1   TAL1_tutorial   trained      195
2   CTCF                  no model       18

```

The summary has one row per TF and these checks:

- **enough data**: at least 50 bound and 50 unbound regions.
  Here CTCF has too few bound regions, so it gets no model.
- **beats a random TF**: the model finds its own TF's sites better than those
  of another TF in the same samples
  (needs at least 6 held-out comparisons; this tiny example has 1).
- **same genome and data type** in every training sample.
- **ready-made model**: its held-out score is shown next to yours.

A TF that fails a check is flagged, and its model is still saved.
Your models are kept in one folder on your computer, so every later session
can use them by name; set `CRAFTGRN_MODEL_STORE` to keep them elsewhere.
Training again under a name that exists stops with an error,
unless you give `overwrite=True`.

```python
>>> mine = cg.list_tfbs_models("hg38", "ATAC", tfs=["GATA1"])
>>> mine[mine.model == "GATA1_tutorial"][["tf", "input", "model", "training_tier"]]
      tf input           model  training_tier
1  GATA1  ATAC  GATA1_tutorial              3

```

## 5. Predict

`models=` says which model to use for which TF.
TFs you leave out get the best model automatically (the `auto_pick` row above).

```python
>>> obj2 = cg.create_craftgrn_object(train, project / "with_gata1", base_dir=ex)
>>> obj2 = cg.predict_tfbs(obj2, tfs=["GATA1"], models={"GATA1": "GATA1_tutorial"}, verbose=False)
>>> list(obj2.tfbs.columns)
['sample_id', 'tf', 'chrom', 'start', 'end', 'binding_score', 'binding_call', 'model', 'input', 'source', 'chosen_by']
>>> obj2.tfbs[["source", "chosen_by"]].drop_duplicates()
           source chosen_by
0  GATA1_tutorial      user

```

`binding_score`: higher means more likely bound;
use it to rank the regions of a sample.
`binding_call` says `bound` or `unbound`, using a cutoff on the score.
`target_precision` sets how strict that cutoff is (0.6 by default: about 6 in 10
regions called bound were truly bound when the model was tested).
The ready-made models have cutoffs for 0.5, 0.6 and 0.7.
A model you train yourself has no tested cutoff, so its calls are empty.
`source` names the model used and `chosen_by` says whether you chose it
(`user`) or `predict_tfbs()` did (`auto`).

You can also choose models in the metadata table:
a row with `assay = model`, `tf = GATA1`, `file_type = model` and
`path = GATA1_tutorial`.
The row holds for every data type; to use it for one data type only, put that
data type in `file_type` (`ATAC`, `DNase`, `H3K27ac` or `ATAC+H3K27ac`) instead
of `model`.
A model is chosen per TF and data type, not per sample: the `sample_id` of a
model row is ignored.
If both are given, `models=` wins.

When you do not choose and the table has `evaluation` rows for a TF,
`predict_tfbs()` tests every model of that TF on them and uses the one with the
highest TF-specific AUPRC (see below).
Otherwise it uses the model with the best stored test score;
those scores come from different tests, and the message says so.
AlphaGenome 2 is the exception: whether it or the ready-made model is used was
decided on the same cell lines for both, so its stored score never changes that
choice; it only ranks AlphaGenome 2 against your own models.

## 6. Evaluate

`evaluate_tfbs()` tests a model against the peaks marked `evaluation`.
Open regions are bound more often by every TF, so the main result,
the TF-specific AUROC / AUPRC, compares bound and unbound regions that are
equally open.
It shows whether the model knows where this TF binds: 0.5 = no better than
openness alone, 1 = perfect.
The all-region values also count open versus closed regions.

```python
>>> ev = cg.evaluate_tfbs(obj2, ["GATA1"], models={"GATA1": "GATA1_tutorial"})
>>> ev[["sample_id", "tf", "model", "tf_specific_auroc", "n_bound"]].round(2)
  sample_id     tf           model  tf_specific_auroc  n_bound
0         B  GATA1  GATA1_tutorial                0.5      101

```

This tiny model only sees ATAC (how open each region is),
so it can hardly tell this TF's sites apart.
The ready-made models also use the TF's DNA motif and, where it helps,
the sites where the TF binds in public ChIP data.

## 7. Export, reopen and remove

```python
>>> sorted(f.name for f in cg.export_tfbs(obj2, project / "bed"))
['A.GATA1.narrowPeak', 'B.GATA1.narrowPeak']
>>> again = cg.load_craftgrn_object(project / "with_gata1")
>>> for name in s.model[s.model != ""]:
...     _ = cg.remove_tfbs_model(name)

```

`export_tfbs()` writes one BED-like file per sample and TF.
`load_craftgrn_object()` re-opens a saved project.
`remove_tfbs_model()` deletes one of your models.

## Command line

The same steps from a shell:

```sh
craftgrn init --metadata metadata.tsv --output my_project
craftgrn models list --genome hg38 --input ATAC
craftgrn tfbs predict --project my_project --tfs CTCF,FOXA1
craftgrn tfbs train --table training.tsv --tfs GATA1,TAL1 --name nutrient
craftgrn tfbs predict --project my_project --tfs GATA1 --models GATA1=GATA1_nutrient
craftgrn tfbs evaluate --project my_project --tfs GATA1 --models GATA1=GATA1_nutrient
craftgrn models remove GATA1_nutrient
```

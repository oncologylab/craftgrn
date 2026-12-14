# Predicting TF binding sites with craftgrn (Python)

craftgrn predicts where a transcription factor (TF) binds, using ATAC-seq, DNase-seq or H3K27ac peaks and the DNA
sequence. Each TF has its own pre-trained gradient boosting model. This tutorial runs on the small hg38 example that
ships with the package and downloads nothing. The R vignette shows the same steps, and both give identical results.

## 1. The metadata table

Every analysis starts from one table with one row per file.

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

Sample A has ATAC peaks. Sample B has ATAC and H3K27ac peaks. Both samples have CTCF ChIP peaks for evaluation.
Here we mark sample A's CTCF peaks as `training_label` so that we can train a small local model.

```python
>>> md.loc[(md.assay == "TF_ChIP") & (md.sample_id == "A"), "role"] = "training_label"

```

## 2. The craftgrn object

`create_craftgrn_object()` checks the table, resolves the file paths and writes a project folder.
`summarize_object()` lists the analyses the object supports.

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

```

The example has no genome FASTA, so motif features are not available. A real project adds a row with
`assay = reference` and `file_type = fasta`.

## 3. Shipped models

`list_models()` shows the model, or the fallback, that serves each TF and input type. It reads the registry shipped
with the package and does not download anything.

```python
>>> m = cg.list_models("hg38", "ATAC")
>>> list(m.columns[:4])
['tf', 'input', 'kind', 'tier']

```

`cg.predict_tfbs(obj, tfs=["CTCF", "FOXA1"])` scores the requested TFs with these models. The first call downloads
the hg38 archive (about 354 MB) from Zenodo ([doi:10.5281/zenodo.25076872](https://doi.org/10.5281/zenodo.25076872)), checks its SHA-256 and caches it
(`CRAFTGRN_CACHE` overrides the cache folder; `CRAFTGRN_MODEL_DIR` reads a local copy). To keep this tutorial offline,
the next steps use a local model.

## 4. Train a local model

`train_tfbs_model()` trains a per-TF model on the `training_label` rows. A small fixed parameter set keeps this
example fast. The default `TrainingConfig()` tunes over the grid the shipped models were tuned on.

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
['sample_id', 'tf', 'chrom', 'start', 'end', 'binding_score', 'binding_call', 'model', 'input']
>>> obj.tfbs.groupby("sample_id").size().to_dict()
{'A': 369, 'B': 529}

```

`binding_score` ranks the regions within a sample. `binding_call` (`bound` / `unbound`) uses a model's calibrated
cutoff for `target_precision` (0.6 by default). A local model has no calibrated cutoff, so its calls are empty. The
shipped models carry cutoffs for precision 0.5, 0.6 and 0.7.

## 6. Evaluate

`evaluate_tfbs()` scores a model on the `evaluation` rows. Its TF-specific AUROC / AUPRC compare bound regions with
unbound regions of equal openness: 0.5 means the model ranks no better than openness alone. The all-region values
include open versus closed regions.

```python
>>> ev = cg.evaluate_tfbs(obj, ["CTCF"], models={"CTCF": ctcf})
>>> ev[["sample_id", "tf", "tf_specific_auroc", "n_bound", "n_regions"]]
  sample_id    tf  tf_specific_auroc  n_bound  n_regions
0         B  CTCF                0.5       32        529

```

This tiny model uses ATAC alone, so it has no TF-specific skill (0.5). The shipped models add the TF's motif and,
where it helps, a TF prior from public ChIP.

## 7. Save, reload and export

```python
>>> path = ctcf.save(project / "models" / "CTCF")
>>> cg.load_model(path, genome="hg38", input="ATAC").card["tf"]
'CTCF'
>>> sorted(f.name for f in cg.export_tfbs(obj, project / "bed"))
['A.CTCF.narrowPeak', 'B.CTCF.narrowPeak']

```

`cg.combine_with_pretrained(ctcf)` blends a local model with the shipped model of the same TF and input.
`cg.load_craftgrn_object(project)` reopens a saved project.

## Command line

The same steps from a shell:

```sh
craftgrn init --metadata metadata.tsv --output my_project
craftgrn models list --genome hg38 --input ATAC
craftgrn tfbs predict --project my_project --tfs CTCF,FOXA1
craftgrn tfbs train --project my_project --tf CTCF
craftgrn tfbs combine --project my_project --tf CTCF
craftgrn tfbs evaluate --project my_project --tfs CTCF
```

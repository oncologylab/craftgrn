# craftgrn 0.2.2

* `train_tfbs_model()`: the default tuning grid of `training_config()` is now the
  grid the shipped models were tuned on: `num_leaves` 7 / 31 x `learning_rate`
  0.05 x `n_estimators` 100 / 300 (4 settings; was 12). Local models now follow
  the shipped recipe and tune with 3x fewer fits. Pass `grid` to search more settings.
* Documentation: examples for every exported function, fuller return values, and
  a defaults table generated from the code (`dev/defaults_table.py`).

# craftgrn 0.2.1

* Model registry rebuilt from the updated cross-input serving decisions. The model
  files are unchanged (same Zenodo record, [doi:10.5281/zenodo.25076872](https://doi.org/10.5281/zenodo.25076872), same
  checksums); only the choice of which model serves a given input changed.
* DNase input can now be served by a TF's best ATAC model when the cross-input
  test chose it (registry column `serve_given_DNase`), and ATAC input by a TF's
  best DNase model. Registries without the column are read as before.

# craftgrn 0.2.0

* Rewritten package: per-TF binding-site prediction (CraftTFBS, module 1 of
  CraftGRN) from one metadata table, with pre-trained per-TF models downloaded
  from Zenodo, local training, evaluation and export. Identical results to the
  'craftgrn' Python package.

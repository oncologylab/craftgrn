# Changelog

## 0.2.2

- `train_tfbs_model()`: the default tuning grid of `TrainingConfig` is now the grid the shipped models were tuned on:
  `num_leaves` 7 / 31 x `learning_rate` 0.05 x `n_estimators` 100 / 300 (4 settings; was 12). Local models now follow
  the shipped recipe and tune with 3x fewer fits. Pass `grid` to search more settings.
- Documentation: doctested examples for every public function, help text for every CLI option, and a defaults table
  generated from the code (`dev/defaults_table.py`).

## 0.2.1

- Model registry rebuilt from the updated cross-input serving decisions. The model files are unchanged (same Zenodo
  record, doi:10.5281/zenodo.25076872, same checksums); only the choice of which model serves a given input changed.
- DNase input can now be served by a TF's best ATAC model when the cross-input test chose it (registry column
  `serve_given_DNase`), and ATAC input by a TF's best DNase model. Registries without the column are read as before.

## 0.2.0

- First release of the rewritten package: per-TF binding-site prediction (CraftTFBS, module 1 of CraftGRN) from one
  metadata table, with pre-trained per-TF models downloaded from Zenodo, local training, evaluation and export.
  Identical results to the craftgrn R package.

# Example model

`CTCF_ATAC/` is a tiny CTCF model (ATAC input, no motif, 20 trees) used only by
the function examples and tutorials.
It is not a ready-made CraftGRN model and is not meant for real predictions.
Give its folder path to `predict_tfbs()` or `evaluate_tfbs()`, for example
`models = c(CTCF = file.path(example_dir, "models", "CTCF_ATAC"))`.

It was trained with craftgrn 0.2.3 on sample A of `metadata_training.tsv`
(ATAC input, `num_leaves = 7`, `learning_rate = 0.1`, `n_estimators = 20`,
no motif, no held-out test).
That version's `train_tfbs_model()` and `save_model()` are gone since 0.3.0;
the folder has the same layout as a model in your model store.

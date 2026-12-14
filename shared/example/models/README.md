# Example model

`CTCF_ATAC/` is a tiny CTCF model (ATAC input, no motif, 20 trees) used only by the function examples and
tutorials. It is not a shipped model and is not meant for real predictions.

It was trained with craftgrn 0.2.3 on the example data in this folder:

```r
example_dir <- system.file("shared", "example", package = "craftgrn")
obj <- create_craftgrn_object(file.path(example_dir, "metadata_training.tsv"), tempfile())
params <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 20)
config <- training_config(default_params = params, use_motif = FALSE)
model <- train_tfbs_model(obj, "CTCF", config = config, input = "ATAC", evaluate = FALSE)
save_model(model, "CTCF_ATAC")
```

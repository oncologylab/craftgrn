multi_config <- function() {
  p <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 30)
  training_config(grid = list(p), default_params = p, use_motif = FALSE)
}

test_that("several TFs give one folder per TF, checks and a summary", {
  obj <- create_craftgrn_object(file.path(example_dir(), "metadata_training.tsv"), tempfile())
  out <- tempfile()
  s <- suppressMessages(train_tfbs_model(obj, c("GATA1", "SCL", "CTCF", "NOPE"), multi_config(), out_dir = out))
  expect_equal(s$tf, c("GATA1", "TAL1", "CTCF", "NOPE"))
  expect_equal(s$status, c("trained", "trained", "no model", "error"))
  expect_equal(s$beats_random_tf[1:2], rep("n too small (n = 2; needs 6)", 2))
  expect_match(s$reason[3], "not enough data")
  expect_match(s$reason[4], "TFs with training files: CTCF, GATA1, TAL1")
  expect_true(file.exists(file.path(out, "summary.tsv")))
  expect_true(all(file.exists(file.path(out, c("GATA1", "TAL1"), "model.json"))))
  expect_false(file.exists(file.path(out, "CTCF", "model.json")))
  ck <- utils::read.delim(file.path(out, "GATA1", "checks.tsv"))
  expect_equal(ck$check, c("enough data", "beats random TF", "same genome and data type", "ready-made model"))
  expect_equal(ck$result[c(1, 3, 4)], c("yes", "yes", "shown"))
  ms <- craftgrn:::.load_model_dir(out, "hg38")
  expect_equal(names(ms), c("GATA1", "TAL1"))
  pr <- predict_tfbs(obj, models = out, tfs = c("GATA1", "TAL1"), verbose = FALSE)
  expect_setequal(unique(pr$tfbs$tf), c("GATA1", "TAL1"))
  expect_error(craftgrn:::.load_model_dir(out, "mm10"), "hg38")
})

test_that("one TF still returns a model", {
  obj <- create_craftgrn_object(file.path(example_dir(), "metadata_training.tsv"), tempfile())
  m <- train_tfbs_model(obj, "GATA1", multi_config(), evaluate = FALSE)
  expect_s3_class(m, "craftgrn_tfbs_model")
})

test_that("the exact Wilcoxon test matches stats::wilcox.test", {
  d <- c(1.5, -0.3, 2.1, 2.2, 0.7, 0.1, -1)
  expect_equal(craftgrn:::.wilcox_exact(d), stats::wilcox.test(d, exact = TRUE)$p.value)
})

test_that("supported_tfs lists TFs with aliases and tiers", {
  s <- supported_tfs("hg38")
  expect_named(s, c("tf", "aliases", "source", "model_inputs", "fallback_inputs",
                    "alphagenome_default", "alphagenome_fallback", "training_tier", "performance_tier"))
  expect_false(anyDuplicated(toupper(s$tf)) > 0)
  expect_match(s$aliases[s$tf == "BMAL1"], "ARNTL")
  expect_true(all(s$training_tier %in% 1:4))
  expect_true(all(grepl("ATAC", supported_tfs("hg38", input = "ATAC")$model_inputs) |
                  grepl("ATAC", supported_tfs("hg38", input = "ATAC")$fallback_inputs)))
  expect_equal(supported_tfs("mm10")$tf[toupper(supported_tfs("mm10")$tf) == "AHR"], "Ahr")
  expect_error(supported_tfs("hg38", input = "RNA"), "input")
})

test_that("TF names: aliases resolve, unknown names suggest close matches", {
  expect_message(x <- craftgrn:::.check_tf_names(c("ARNTL", "ctcf"), "hg38"), "ARNTL is another name of BMAL1")
  expect_equal(x, c("BMAL1", "CTCF"))
  expect_error(craftgrn:::.check_tf_names("CTFC", "hg38"), "did you mean CTCF")
  expect_equal(craftgrn:::.check_tf_names("MYTF", "hg38", extra = "MYTF"), "MYTF")
  obj <- create_craftgrn_object(file.path(example_dir(), "metadata.tsv"), tempfile())
  expect_message(y <- craftgrn:::.check_tf_names("CTFC", "hg38", unknown = "keep"), "not in the CraftGRN TF list")
  expect_equal(y, "CTFC")
  expect_false("EP300" %in% supported_tfs("hg38")$tf)
  expect_error(craftgrn:::.check_tf_names("EP300", "hg38"), "EP300 is not in the CraftGRN TF list")
  expect_match(paste(summary(obj), collapse = "\n"), "supported TFs: \\d+ of \\d+ for ATAC / ATAC\\+H3K27ac")
})

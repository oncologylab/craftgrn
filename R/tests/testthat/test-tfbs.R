test_that("train, save, predict, reload and export work end to end", {
  skip_on_cran()
  md <- training_metadata()
  out <- tempfile()
  obj <- create_craftgrn_object(md, out)
  m <- train_tfbs_model(obj, "CTCF", small_config())
  expect_s3_class(m, "craftgrn_tfbs_model")
  expect_equal(unlist(m$card$features), c("f_atac", "f_pwm"))
  p <- save_model(m, tempfile())
  m2 <- load_model(p)
  expect_identical(m2$start_model, m$start_model)
  obj <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = m2), verbose = FALSE)
  t <- obj$tfbs
  expect_named(t, c("sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call", "model", "input",
                   "source"))
  expect_setequal(t$source, "model")
  expect_setequal(t$input, c("ATAC", "ATAC+H3K27ac"))
  expect_true(all(is.na(t$binding_call)))
  expect_true(all(is.finite(t$binding_score)))
  again <- load_craftgrn_object(out)
  expect_equal(again$tfbs$binding_score, t$binding_score, tolerance = 1e-12)
  files <- export_tfbs(obj, tempfile())
  expect_length(files, 2)
  m2$card$cutoff_p70 <- stats::median(t$binding_score)
  t7 <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = m2), target_precision = 0.7, verbose = FALSE)$tfbs
  expect_identical(t7$binding_call, ifelse(t7$binding_score >= m2$card$cutoff_p70, "bound", "unbound"))
  expect_error(predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = m2), target_precision = 0.65), "target_precision")
})

test_that("training is deterministic", {
  skip_on_cran()
  obj <- create_craftgrn_object(training_metadata(), tempfile())
  a <- train_tfbs_model(obj, "CTCF", small_config(), evaluate = FALSE)
  b <- train_tfbs_model(obj, "CTCF", small_config(), evaluate = FALSE)
  expect_identical(a$start_model, b$start_model)
})

test_that("training needs ChIP labels", {
  obj <- create_craftgrn_object(file.path(example_dir(), "metadata.tsv"), tempfile())
  expect_error(train_tfbs_model(obj, "CTCF", small_config()), "training_label")
})

test_that("model bundles resolve to the Zenodo record unless CRAFTGRN_MODEL_URL is set", {
  old <- Sys.getenv("CRAFTGRN_MODEL_URL", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("CRAFTGRN_MODEL_URL") else Sys.setenv(CRAFTGRN_MODEL_URL = old))
  Sys.unsetenv("CRAFTGRN_MODEL_URL")
  expect_equal(.bundle_url("b.tar"), "https://zenodo.org/records/25209877/files/b.tar?download=1")
  Sys.setenv(CRAFTGRN_MODEL_URL = "https://example.org/m/")
  expect_equal(.bundle_url("b.tar"), "https://example.org/m/b.tar")
})

test_that("a corrupted model bundle is deleted and gives an actionable error", {
  srv <- tempfile()
  dir.create(srv)
  writeLines("not a bundle", file.path(srv, "b.tar"))
  cache <- tempfile()
  dir.create(cache)
  local_bundles <- data.frame(file = "b.tar", genome = "gx", sha256 = strrep("0", 64), bytes = "1")
  testthat::local_mocked_bindings(.bundles = function() local_bundles)
  expect_error(.fetch_bundle("gx", cache, src = paste0("file://", file.path(srv, "b.tar"))),
               "checksum mismatch for model bundle b.tar.*run the call again")
  expect_length(list.files(cache, recursive = TRUE), 0)
})

test_that("DNase input follows the cross-input serving order", {
  hit <- .resolve("hg38", "MAZ", "DNase") # serve_given_DNase = b: the ATAC pick model given DNase
  expect_equal(c(hit$entry$input, hit$how), c("ATAC", "partial"))
  hit <- .resolve("hg38", "E2F6", "DNase") # serve_given_DNase = c: the line trained on DNase
  expect_equal(c(hit$entry$input, hit$how), c("DNase", "native"))
  hit <- .resolve("hg38", "ATF3", "ATAC") # serve_given_ATAC = b on a DNase pick
  expect_equal(c(hit$entry$input, hit$how), c("DNase", "partial"))
  old <- .registry("hg38")
  old$serve_given_DNase <- NULL # a registry from before 0.2.1
  testthat::local_mocked_bindings(.registry = function(genome) old)
  hit <- .resolve("hg38", "MAZ", "DNase")
  expect_equal(c(hit$entry$input, hit$how), c("DNase", "native"))
})

test_that("an ATAC model scores DNase input with the same features", {
  skip_on_cran()
  md_path <- training_metadata()
  obj <- create_craftgrn_object(md_path, tempfile())
  m <- train_tfbs_model(obj, "CTCF", small_config(), evaluate = FALSE)
  a <- predict_tfbs(obj, tfs = "CTCF", samples = "A", models = list(CTCF = m), verbose = FALSE)$tfbs
  md <- utils::read.delim(md_path, colClasses = "character", na.strings = character())
  md$assay[md$sample_id == "A" & md$assay == "ATAC"] <- "DNase"
  dn_path <- file.path(dirname(md_path), "dn.tsv")
  utils::write.table(md, dn_path, sep = "\t", quote = FALSE, row.names = FALSE)
  dn <- create_craftgrn_object(dn_path, tempfile())
  d <- predict_tfbs(dn, tfs = "CTCF", samples = "A", models = list(CTCF = m), verbose = FALSE)$tfbs
  expect_equal(unique(a$input), "ATAC")
  expect_equal(unique(d$input), "DNase")
  expect_identical(d$binding_score, a$binding_score)
})

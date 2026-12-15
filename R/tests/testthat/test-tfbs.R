test_that("train into the store, predict, evaluate and export work end to end", {
  skip_on_cran()
  fresh_store()
  md <- training_metadata()
  s <- train_local_tfbs_model(md, "GATA1", "t1", small_config())
  expect_equal(s$model, "GATA1_t1")
  expect_equal(s$status, "trained")
  d <- stored_model("GATA1_t1")
  card <- jsonlite::read_json(file.path(d, "model.json"))
  expect_equal(c(card$source, card$name), c("local", "GATA1_t1"))
  expect_equal(unlist(card$features), c("f_atac", "f_pwm"))
  expect_length(card$held_out, 2)
  expect_false(is.null(card$held_out_auprc))
  expect_true(all(c("checks.tsv", "held_out.tsv", "summary.tsv", "start_model.txt") %in% list.files(d)))
  m <- list_tfbs_models("hg38", tfs = "GATA1")
  mine <- m[m$model == "GATA1_t1", , drop = FALSE]
  expect_equal(nrow(mine), 1)
  expect_equal(mine$training_tier, 2)
  expect_equal(mine$held_out_auprc, card$held_out_auprc)
  out <- tempfile()
  obj <- create_craftgrn_object(md, out)
  obj <- predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = "GATA1_t1"), verbose = FALSE)
  t <- obj$tfbs
  expect_named(t, c("sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call", "model", "input",
                   "source", "chosen_by"))
  expect_setequal(t$source, "GATA1_t1")
  expect_setequal(t$chosen_by, "user")
  expect_setequal(t$sample_id, c("A", "B"))
  expect_setequal(t$input, c("ATAC", "ATAC+H3K27ac"))
  expect_true(all(is.na(t$binding_call)))
  expect_true(all(is.finite(t$binding_score)))
  again <- load_craftgrn_object(out)
  expect_equal(again$tfbs$binding_score, t$binding_score, tolerance = 1e-12)
  expect_length(export_tfbs(obj, tempfile()), 2)
  by_path <- predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = d), verbose = FALSE)$tfbs
  expect_identical(by_path$binding_score, t$binding_score)
  card$cutoff_p70 <- stats::median(t$binding_score)
  jsonlite::write_json(card, file.path(d, "model.json"), auto_unbox = TRUE, digits = NA, null = "null")
  t7 <- predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = "gata1_T1"), target_precision = 0.7, verbose = FALSE)$tfbs
  expect_identical(t7$binding_call, ifelse(t7$binding_score >= card$cutoff_p70, "bound", "unbound"))
  expect_error(predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = "GATA1_t1"), target_precision = 0.65),
               "target_precision")
  expect_error(predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = "GATA1_nope"), verbose = FALSE), "GATA1_t1")
})

test_that("names, overwrite and remove", {
  skip_on_cran()
  fresh_store()
  md <- training_metadata()
  a <- train_local_tfbs_model(md, "GATA1", "dup", small_config(), evaluate = FALSE)
  first <- readLines(file.path(stored_model("GATA1_dup"), "start_model.txt"))
  expect_error(train_local_tfbs_model(md, "GATA1", "dup", small_config(), evaluate = FALSE), "GATA1_dup already exists")
  b <- train_local_tfbs_model(md, "GATA1", "dup", small_config(), evaluate = FALSE, overwrite = TRUE)
  expect_equal(c(a$model, b$model), c("GATA1_dup", "GATA1_dup"))
  expect_identical(readLines(file.path(stored_model("GATA1_dup"), "start_model.txt")), first)  # deterministic
  expect_length(list.files(dirname(stored_model("GATA1_dup")), pattern = "^\\.tmp_", all.files = TRUE), 0)
  for (bad in c("craftgrn", "AlphaGenome", "fallback", "has space", "", "_x"))
    expect_error(train_local_tfbs_model(md, "GATA1", bad, small_config(), evaluate = FALSE), "name")
  expect_error(remove_tfbs_model("craftgrn"), "cannot be deleted")
  expect_equal(remove_tfbs_model("gata1_dup"), stored_model("GATA1_dup"))
  expect_false(dir.exists(stored_model("GATA1_dup")))
  expect_error(remove_tfbs_model("GATA1_dup"), "no model named GATA1_dup")
})

test_that("the training table can be a data frame", {
  skip_on_cran()
  fresh_store()
  path <- training_metadata()
  md <- utils::read.delim(path, colClasses = "character", na.strings = character())
  s <- train_local_tfbs_model(md, "GATA1", "df", small_config(), evaluate = FALSE, base_dir = dirname(path))
  expect_equal(s$model, "GATA1_df")
  expect_true(dir.exists(stored_model("GATA1_df")))
})

test_that("evaluate_tfbs tests your model by name", {
  skip_on_cran()
  fresh_store()
  path <- training_metadata()
  train_local_tfbs_model(path, "GATA1", "ev", small_config(), evaluate = FALSE)
  md <- utils::read.delim(path, colClasses = "character", na.strings = character())
  md$role[md$assay == "TF_ChIP"] <- "evaluation"
  ev_path <- file.path(dirname(path), "ev.tsv")
  utils::write.table(md, ev_path, sep = "\t", quote = FALSE, row.names = FALSE)
  ev <- create_craftgrn_object(ev_path, tempfile())
  r <- evaluate_tfbs(ev, "GATA1", models = c(GATA1 = "GATA1_ev"))
  expect_equal(nrow(r), 2)
  expect_true(all(r$tf_specific_auroc >= 0 & r$tf_specific_auroc <= 1))
  expect_setequal(r$model, "GATA1_ev")
})

test_that("training needs ChIP labels", {
  fresh_store()
  expect_error(train_local_tfbs_model(file.path(example_dir(), "metadata.tsv"), "CTCF", "x", small_config()),
               "training_label")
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
  fresh_store()
  md_path <- training_metadata()
  train_local_tfbs_model(md_path, "GATA1", "dn", small_config(), evaluate = FALSE)
  obj <- create_craftgrn_object(md_path, tempfile())
  a <- predict_tfbs(obj, tfs = "GATA1", samples = "A", models = c(GATA1 = "GATA1_dn"), verbose = FALSE)$tfbs
  md <- utils::read.delim(md_path, colClasses = "character", na.strings = character())
  md$assay[md$sample_id == "A" & md$assay == "ATAC"] <- "DNase"
  dn_path <- file.path(dirname(md_path), "dn.tsv")
  utils::write.table(md, dn_path, sep = "\t", quote = FALSE, row.names = FALSE)
  dn <- create_craftgrn_object(dn_path, tempfile())
  d <- predict_tfbs(dn, tfs = "GATA1", samples = "A", models = c(GATA1 = "GATA1_dn"), verbose = FALSE)$tfbs
  expect_equal(unique(a$input), "ATAC")
  expect_equal(unique(d$input), "DNase")
  expect_identical(d$binding_score, a$binding_score)
})

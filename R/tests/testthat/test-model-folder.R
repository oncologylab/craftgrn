other_config <- function() {
  p <- list(num_leaves = 3, learning_rate = 0.05, n_estimators = 5)
  training_config(grid = list(p), default_params = p, use_motif = FALSE)
}
# Offline: only your models are candidates (the ready-made ones would need the model download).
no_ready_made <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(.ready_made_cands = function(...) list(), .package = "craftgrn", .env = env)
}
store_names <- function() sort(list.files(file.path(Sys.getenv("CRAFTGRN_MODEL_STORE"), "hg38")))

test_that("several TFs go into the store, with checks and a summary", {
  fresh_store()
  no_ready_made()
  table <- file.path(example_dir(), "metadata_training.tsv")
  s <- suppressMessages(train_local_tfbs_model(table, c("GATA1", "SCL", "CTCF", "NOPE"), "two",
                                               config = multi_config()))
  expect_equal(s$tf, c("GATA1", "TAL1", "CTCF", "NOPE"))
  expect_equal(s$model, c("GATA1_two", "TAL1_two", "", ""))
  expect_equal(s$status, c("trained", "trained", "no model", "error"))
  expect_equal(s$beats_random_tf[1:2], rep("n too small (n = 2; needs 6)", 2))
  expect_match(s$reason[3], "not enough data.*nothing stored")
  expect_match(s$reason[4], "TFs with training files: CTCF, GATA1, TAL1")
  expect_equal(store_names(), c("GATA1_two", "TAL1_two"))
  ck <- utils::read.delim(file.path(stored_model("GATA1_two"), "checks.tsv"))
  expect_equal(ck$check, c("enough data", "beats random TF", "same genome and data type", "ready-made model"))
  expect_equal(ck$result[c(1, 3, 4)], c("yes", "yes", "shown"))
  one <- utils::read.delim(file.path(stored_model("GATA1_two"), "summary.tsv"), na.strings = character())
  expect_equal(one$model, "GATA1_two")
  obj <- create_craftgrn_object(table, tempfile())
  pr <- suppressMessages(predict_tfbs(obj, tfs = c("GATA1", "TAL1"), verbose = FALSE))$tfbs
  expect_setequal(pr$tf, c("GATA1", "TAL1"))
  expect_setequal(pr$source, c("GATA1_two", "TAL1_two"))
  expect_setequal(pr$chosen_by, "auto")
  expect_error(train_local_tfbs_model(table, c("TAL1", "GATA1"), "two", config = multi_config()), "already exists")
})

test_that("one TF raises its error and stores nothing", {
  fresh_store()
  expect_error(train_local_tfbs_model(file.path(example_dir(), "metadata_training.tsv"), "CTCF", "one",
                                      config = multi_config()), "not enough data")
  expect_length(store_names(), 0)
})

two_models <- function() {
  table <- file.path(example_dir(), "metadata_training.tsv")
  train_local_tfbs_model(table, "GATA1", "a", config = multi_config())
  train_local_tfbs_model(table, "GATA1", "b", config = other_config())
  vapply(c("GATA1_a", "GATA1_b"), function(n) jsonlite::read_json(file.path(stored_model(n), "model.json"))$held_out_auprc,
         numeric(1))
}

test_that("auto pick by the stored held-out score", {
  fresh_store()
  no_ready_made()
  ho <- two_models()
  best <- names(ho)[which.max(ho)]
  m <- list_tfbs_models("hg38", tfs = "GATA1")
  expect_true(all(tapply(m$auto_pick, m$input, sum) == 1))
  mine <- m[m$input == "ATAC" & startsWith(m$model, "GATA1_"), , drop = FALSE]
  expect_equal(mine$model, names(sort(-ho)))
  obj <- create_craftgrn_object(file.path(example_dir(), "metadata_training.tsv"), tempfile())
  msg <- testthat::capture_messages(t <- predict_tfbs(obj, tfs = "GATA1")$tfbs)
  expect_match(paste(msg, collapse = ""), paste0(best, " picked by held-out TF-specific AUPRC.*different tests"))
  expect_setequal(t$source, best)
  expect_setequal(t$chosen_by, "auto")
})

test_that("auto pick on evaluation rows", {
  fresh_store()
  no_ready_made()
  two_models()
  ex <- example_dir()
  md <- utils::read.delim(file.path(ex, "metadata_training.tsv"), colClasses = "character", na.strings = character())
  md$role[md$tf == "GATA1" & md$sample_id == "B"] <- "evaluation"
  obj <- create_craftgrn_object(md, tempfile(), base_dir = ex)
  auprc <- vapply(c("GATA1_a", "GATA1_b"), function(n) {
    r <- evaluate_tfbs(obj, "GATA1", models = c(GATA1 = n), random_tf = FALSE)
    r$tf_specific_auprc[r$sample_id == "B"]
  }, numeric(1))
  best <- names(auprc)[which.max(auprc)]
  msg <- paste(testthat::capture_messages(t <- predict_tfbs(obj, tfs = "GATA1")$tfbs), collapse = "")
  expect_match(msg, paste0("GATA1 (ATAC+H3K27ac): ", best, " picked, TF-specific AUPRC"), fixed = TRUE)
  expect_match(msg, "on your evaluation data (n = 1", fixed = TRUE)
  expect_setequal(t$source[t$sample_id == "B"], best)
  expect_setequal(t$chosen_by, "auto")
})

test_that("models argument, then metadata model rows, then auto", {
  fresh_store()
  no_ready_made()
  two_models()
  ex <- example_dir()
  md <- utils::read.delim(file.path(ex, "metadata_training.tsv"), colClasses = "character", na.strings = character())
  md <- rbind(md, data.frame(sample_id = "models", condition = "", cell_type = "", replicate = "", genome = "hg38",
                             assay = "model", tf = "GATA1", file_type = "model", path = "GATA1_a", role = ""))
  obj <- create_craftgrn_object(md, tempfile(), base_dir = ex)
  expect_match(paste(summary(obj), collapse = "\n"), "samples: 2;")
  row <- predict_tfbs(obj, tfs = "GATA1", verbose = FALSE)$tfbs
  expect_setequal(row$source, "GATA1_a")
  expect_setequal(row$chosen_by, "user")
  arg <- predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = "GATA1_b"), verbose = FALSE)$tfbs
  expect_setequal(arg$source, "GATA1_b")
  expect_setequal(arg$chosen_by, "user")
  expect_error(predict_tfbs(obj, tfs = "GATA1", models = c(GATA1 = "alphagenome"), verbose = FALSE), "AlphaGenome")
  expect_error(predict_tfbs(obj, tfs = "GATA1", models = "GATA1_a", verbose = FALSE), "give them by TF")
  expect_error(predict_tfbs(obj, tfs = "GATA1", models = c("GATA1_a", "GATA1_b"), verbose = FALSE), "named by TF")
  bad <- md
  bad$file_type[nrow(bad)] <- "bed"
  expect_error(create_craftgrn_object(bad, tempfile(), base_dir = ex), "a model row's file_type")
})

test_that("a model row can hold for one data type only", {
  fresh_store()
  no_ready_made()
  ho <- two_models()
  auto <- names(ho)[which.max(ho)]
  ex <- example_dir()
  md <- utils::read.delim(file.path(ex, "metadata_training.tsv"), colClasses = "character", na.strings = character())
  md <- rbind(md, data.frame(sample_id = "models", condition = "", cell_type = "", replicate = "", genome = "hg38",
                             assay = "model", tf = "GATA1", file_type = "ATAC", path = "GATA1_a", role = ""))
  obj <- create_craftgrn_object(md, tempfile(), base_dir = ex)
  t <- predict_tfbs(obj, tfs = "GATA1", verbose = FALSE)$tfbs
  expect_setequal(t$source[t$sample_id == "A"], "GATA1_a")   # ATAC: the row applies
  expect_setequal(t$chosen_by[t$sample_id == "A"], "user")
  expect_setequal(t$source[t$sample_id == "B"], auto)        # ATAC+H3K27ac: picked automatically
  expect_setequal(t$chosen_by[t$sample_id == "B"], "auto")
})

test_that("model rows may not choose per sample", {
  fresh_store()
  no_ready_made()
  two_models()
  ex <- example_dir()
  md <- utils::read.delim(file.path(ex, "metadata_training.tsv"), colClasses = "character", na.strings = character())
  row <- function(sid, ft, name) data.frame(sample_id = sid, condition = "", cell_type = "", replicate = "",
                                            genome = "hg38", assay = "model", tf = "GATA1", file_type = ft,
                                            path = name, role = "")
  bad <- rbind(md, row("A", "model", "GATA1_a"), row("B", "model", "GATA1_b"))
  expect_error(create_craftgrn_object(bad, tempfile(), base_dir = ex), "not per sample")
  ok <- rbind(md, row("A", "ATAC", "GATA1_a"), row("B", "ATAC+H3K27ac", "GATA1_b"))
  obj <- create_craftgrn_object(ok, tempfile(), base_dir = ex)
  t <- predict_tfbs(obj, tfs = "GATA1", verbose = FALSE)$tfbs
  expect_setequal(t$source[t$sample_id == "A"], "GATA1_a")
  expect_setequal(t$source[t$sample_id == "B"], "GATA1_b")
  expect_setequal(t$chosen_by, "user")
})

test_that("the load question is silent in tests and asked once", {
  expect_length(.ask_download(ask = function(q) stop("asked")), 0)
  old <- Sys.getenv(c("R_USER_DATA_DIR", "CRAFTGRN_CACHE"), unset = NA)
  on.exit(for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, as.list(old[k])))
  Sys.setenv(R_USER_DATA_DIR = tempfile(), CRAFTGRN_CACHE = tempfile())
  got <- character()
  testthat::local_mocked_bindings(download_tfbs_models = function(genome, ...) got <<- c(got, genome))
  asked <- character()
  answers <- c("y", "")
  ask <- function(q) {
    asked <<- c(asked, q)
    answers[length(asked)]
  }
  expect_equal(suppressMessages(.ask_download(ask = ask, force = TRUE)), c(hg38 = "yes", mm10 = "no"))
  expect_match(asked[1], "human models (352 MB)", fixed = TRUE)
  expect_match(asked[2], "mouse models (92 MB)", fixed = TRUE)
  expect_equal(got, "hg38")
  expect_length(.ask_download(ask = ask, force = TRUE), 0)
  expect_length(asked, 2)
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

test_that("held-out records with different fields make one table", {
  recs <- list(list(evaluation = "LOCO", tf_specific_auprc = 0.6, random_tf = "TAL1"),
               list(evaluation = "LOCO", tf_specific_auprc = 0.5))
  t <- craftgrn:::.records_table(recs)
  expect_equal(nrow(t), 2L)
  expect_equal(t$random_tf, c("TAL1", NA))
  expect_null(craftgrn:::.records_table(list()))
})

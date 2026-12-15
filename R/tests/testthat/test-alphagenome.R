# AlphaGenome 2 support, with the API replaced by a fake (no key, no network).

fake_ag2_lines <- function(genome) {
  data.frame(genome = "hg38", tf = "FAKETF", input = c("ATAC", "ATAC+H3K27ac"), use = "fallback", factors = "FAKE",
             conditions = "EFO:0002067", n_tracks = "2", cutoff_p50 = c(NA, 1), cutoff_p60 = c(NA, 1.5),
             cutoff_p70 = c(NA, 2), cutoff_note = c("no AG2 score on training rows outside AG2 training", ""),
             note = "", stringsAsFactors = FALSE)
}

test_that("without a key the output is unchanged and one message counts the AlphaGenome TFs", {
  local_mocked_bindings(.alphagenome_lines = fake_ag2_lines)
  ex <- example_dir()
  model <- file.path(ex, "models", "CTCF_ATAC")
  obj <- create_craftgrn_object(file.path(ex, "metadata.tsv"), tempfile())
  base <- predict_tfbs(obj, tfs = "CTCF", models = c(CTCF = model), alphagenome_key = "", verbose = FALSE)$tfbs
  expect_message(
    t <- predict_tfbs(obj, tfs = c("CTCF", "FAKETF"), models = c(CTCF = model), alphagenome_key = "")$tfbs,
    "1 TF\\(s\\) would be scored by AlphaGenome 2"
  )
  expect_identical(t, base)
  expect_setequal(t$source, "CTCF_ATAC")
  expect_setequal(t$chosen_by, "user")
})

test_that("with a key AlphaGenome scores come from the shared Python scorer", {
  skip_on_cran()
  skip_if_not_installed("reticulate")
  skip_if_not(reticulate::py_module_available("numpy"), "numpy not available to reticulate")
  path <- system.file("python", package = "craftgrn")
  skip_if(!nzchar(path), "inst/python not installed")
  mod <- reticulate::import_from_path("craftgrn_alphagenome", path, convert = TRUE)
  fake <- reticulate::py_run_string(paste(
    "import zlib, numpy as np",
    "def fake(ch, ws, cond):",
    "    rng = np.random.default_rng(zlib.crc32(f'{ch}|{cond}'.encode()))",
    "    nb = 1048576 // 128",
    "    full = rng.normal(1.0, 2.0, size=(3000000 // 128 + nb, 3)).astype(np.float32)",
    "    b = max(ws, 0) // 128",
    "    return full[b : b + nb], ['FAKE', 'OTHER', 'FAKE']",
    sep = "\n"), convert = FALSE)$fake
  wrapper <- list(score_peaks = function(...) mod$score_peaks(..., predict = fake))
  local_mocked_bindings(.alphagenome_lines = fake_ag2_lines, .ag2_module = function() wrapper)
  ex <- example_dir()
  model <- file.path(ex, "models", "CTCF_ATAC")
  obj <- create_craftgrn_object(file.path(ex, "metadata.tsv"), tempfile())
  base <- predict_tfbs(obj, tfs = "CTCF", models = c(CTCF = model), alphagenome_key = "", verbose = FALSE)$tfbs
  t <- predict_tfbs(obj, tfs = c("CTCF", "FAKETF"), models = c(CTCF = model), alphagenome_key = "k",
                    verbose = FALSE)$tfbs
  ctcf <- t[t$tf == "CTCF", , drop = FALSE]
  rownames(ctcf) <- NULL
  expect_identical(ctcf, base)
  a <- t[t$tf == "FAKETF", , drop = FALSE]
  expect_setequal(a$source, "alphagenome")
  expect_setequal(a$model, "AlphaGenome 2 (fallback)")
  expect_setequal(a$chosen_by, "auto")
  expect_equal(nrow(a), nrow(base))
  expect_true(all(is.finite(a$binding_score)))
  # same values as the scorer called directly (fresh cache)
  direct <- mod$score_peaks("hg38", reticulate::np_array(a$chrom), reticulate::np_array(as.numeric(a$start), dtype = "int64"),
                            reticulate::np_array(as.numeric(a$end), dtype = "int64"),
                            list(list("FAKETF", list("FAKE"), list("EFO:0002067"))), tempfile(), predict = fake)
  expect_identical(a$binding_score, as.numeric(direct))
  expect_true(all(is.na(a$binding_call[a$input == "ATAC"])))
  b <- a[a$input == "ATAC+H3K27ac", , drop = FALSE]
  expect_identical(b$binding_call, ifelse(b$binding_score >= 1.5, "bound", "unbound"))
  expect_true(dir.exists(file.path(obj$project, "alphagenome_cache", "hg38", "EFO0002067")))
})

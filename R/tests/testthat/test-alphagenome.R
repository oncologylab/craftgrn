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

test_that("AlphaGenome shows its stored held-out score", {
  fresh_store()
  m <- list_tfbs_models("hg38", "ATAC", tfs = "AHR")  # AlphaGenome 0.6251 (n = 2) vs the model 0.5173
  ag <- m[m$model == "alphagenome", , drop = FALSE]
  expect_equal(round(ag$held_out_auprc[1], 4), 0.6251)
  expect_equal(ag$held_out_test[1], paste0("held-out cell lines (not in AlphaGenome training) (n = 2; ",
                                           "not the cell lines the ready-made model was tested on)"))
  expect_equal(m$model[1], "alphagenome")  # a "default" line: it beat the model on the same cell lines
  ranked <- craftgrn:::.order_cands(craftgrn:::.ready_made_cands("hg38", "AHR", "ATAC", TRUE))
  expect_equal(vapply(ranked, function(c) c$name, "")[1:2], c("alphagenome", "craftgrn"))
})

test_that("a lower stored score does not move AlphaGenome past the ready-made model", {
  # BCL6 H3K27ac: AlphaGenome 0.5707 (n = 6) is below the model's 0.5714, but the "default" flag was decided on
  # the same held-out cell lines, so AlphaGenome keeps its place above the model.
  fresh_store()
  m <- list_tfbs_models("hg38", "H3K27ac", tfs = "BCL6")
  expect_equal(round(m$held_out_auprc[m$model == "alphagenome"][1], 4), 0.5707)
  expect_equal(m$model[1:2], c("alphagenome", "craftgrn"))
  ranked <- craftgrn:::.order_cands(craftgrn:::.ready_made_cands("hg38", "BCL6", "H3K27ac", TRUE))
  expect_equal(vapply(ranked, function(c) c$name, "")[1:2], c("alphagenome", "craftgrn"))
})

# The pick among craftgrn / alphagenome / fallback follows the paired decision only: every TF and data type with an
# AlphaGenome line (elsewhere AlphaGenome is not a candidate and nothing changed).
test_that("the ready-made picks are unchanged by the stored scores", {
  fresh_store()
  for (g in c("hg38", "mm10")) {
    ag <- craftgrn:::.alphagenome_lines(g)
    use <- stats::setNames(ag$use, paste0(toupper(ag$tf), "|", ag$input))
    changed <- character()
    for (k in seq_len(nrow(ag))) {
      tf <- ag$tf[k]
      inp <- ag$input[k]
      cands <- craftgrn:::.ready_made_cands(g, tf, inp, TRUE)
      kinds <- vapply(cands, function(c) c$kind, "")
      got <- craftgrn:::.order_cands(cands)[[1L]]$name
      # what the rules said before any AlphaGenome score was stored
      want <- if ("alphagenome" %in% kinds && use[[paste0(toupper(tf), "|", inp)]] == "default" &&
                  "craftgrn" %in% kinds) "alphagenome"
        else if ("craftgrn" %in% kinds) "craftgrn"
        else if ("alphagenome" %in% kinds) "alphagenome"
        else "fallback"
      if (!identical(got, want)) changed <- c(changed, paste(g, tf, inp, got, want))
    }
    expect_equal(changed, character())
    expect_gte(nrow(ag), 38L)
  }
})

test_that("AlphaGenome without a stored score keeps its place by kind", {
  fresh_store()
  m <- list_tfbs_models("hg38", "ATAC+H3K27ac", tfs = "ADNP")
  ag <- m[m$model == "alphagenome", , drop = FALSE]
  expect_true(is.na(ag$held_out_auprc[1]))
  expect_equal(ag$held_out_test[1], "no stored score")
  line <- data.frame(use = "default", stringsAsFactors = FALSE)
  expect_equal(craftgrn:::.ag_score(line, 0.61, TRUE),
               list(auprc = 0.61, test = "beat the ready-made model (no stored score)"))
  expect_equal(craftgrn:::.ag_score(data.frame(use = "fallback"), 0.61, FALSE)$test, "no stored score")
})

test_that("the stored score orders AlphaGenome against your own models", {
  # Your models have no paired test against AlphaGenome, so its stored score decides there.
  ag <- function(use, auprc) {
    prio <- craftgrn:::.priority[[if (use == "default") "alphagenome default" else "alphagenome fallback"]]
    craftgrn:::.cand("alphagenome", "alphagenome", prio, auprc, line = data.frame(use = use))
  }
  mine <- craftgrn:::.cand("mine", "user", craftgrn:::.priority[["user"]], 0.60)
  nm <- function(cands) vapply(craftgrn:::.order_cands(cands), function(c) c$name, "")
  expect_equal(nm(list(ag("fallback", 0.65), mine)), c("alphagenome", "mine"))
  expect_equal(nm(list(ag("fallback", 0.55), mine)), c("mine", "alphagenome"))
  # with a ready-made model the paired decision wins, even over a user model in between
  cg <- craftgrn:::.cand("craftgrn", "craftgrn", craftgrn:::.priority[["craftgrn"]], 0.70)
  expect_equal(nm(list(ag("default", 0.55), cg, mine)), c("alphagenome", "craftgrn", "mine"))
})

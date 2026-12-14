# Several TFs in one call: one folder per TF (model + checks), a summary table, and loading such a folder.
# Checks: (a) enough data, (b) beats a random TF, (c) same genome / data type, (d) ready-made model's held-out score.

.min_regions <- 50L
.min_paired <- 6L  # with 5 paired units the smallest exact two-sided p is 0.0625

.summary_cols <- c("tf", "status", "input", "training_samples", "training_cell_types", "n_bound", "n_unbound",
                   "evaluation", "n_held_out", "tf_specific_auroc", "tf_specific_auprc", "random_tf",
                   "random_tf_specific_auroc", "random_tf_specific_auprc", "enough_data", "beats_random_tf",
                   "beats_random_tf_p", "same_genome_input", "ready_made_evaluation", "ready_made_n_held_out",
                   "ready_made_tf_specific_auroc", "ready_made_tf_specific_auprc", "reason")

# Exact two-sided Wilcoxon signed-rank p (zeros dropped, mid-ranks for ties); same algorithm in Python.
.wilcox_exact <- function(d) {
  d <- d[!is.na(d) & d != 0]
  n <- length(d)
  if (!n) return(NA_real_)
  r2 <- as.integer(round(2 * rank(abs(d), ties.method = "average")))
  w <- sum(r2[d > 0])
  dp <- c(1, numeric(sum(r2)))
  for (k in r2) {
    sh <- c(numeric(k), dp[seq_len(length(dp) - k)])
    dp <- 0.5 * dp + 0.5 * sh
  }
  lo <- sum(dp[seq_len(w + 1L)])
  hi <- sum(dp[(w + 1L):length(dp)])
  min(1, 2 * min(lo, hi))
}

# Partner TF per training sample of `tf`: another TF with training_label peaks in the same sample (sha256 order).
.partners <- function(md, tf) {
  lab <- md[md$assay %in% .label_assays & md$role == "training_label", , drop = FALSE]
  sids <- sort(unique(lab$sample_id[toupper(lab$tf) == toupper(tf)]), method = "radix")
  vapply(sids, function(sid) {
    o <- sort(unique(lab$tf[lab$sample_id == sid & toupper(lab$tf) != toupper(tf)]), method = "radix")
    if (!length(o)) NA_character_ else o[.hash_order(paste0(sid, "|", tf, "|", o))[1L]]
  }, "")
}

.ready_made <- function(genome, tf, input) {
  t <- utils::read.delim(.shared("models", paste0("heldout_", genome, ".tsv")), colClasses = "character",
                         na.strings = "")
  t[toupper(t$tf) == toupper(tf) & t$input == input, , drop = FALSE]
}

.med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)

.check_random <- function(ho, n_tfs) {
  if (!"random_tf" %in% names(ho) || all(is.na(ho$random_tf))) {
    why <- if (n_tfs < 2L) "only one TF in the training data" else "no other TF in the same samples"
    return(list(result = paste0("not possible (", why, ")"), p = NA_real_))
  }
  d <- ho$tf_specific_auprc - ho$random_tf_specific_auprc
  d <- d[!is.na(d)]
  if (length(d) < .min_paired)
    return(list(result = sprintf("n too small (n = %d; needs %d)", length(d), .min_paired), p = NA_real_))
  p <- .wilcox_exact(d)
  ok <- !is.na(p) && p < 0.05 && stats::median(d) > 0
  list(result = if (ok) "yes" else "no", p = p)
}

# Numbers to 6 significant digits, so R and Python write the same text.
.write_tsv <- function(x, path) {
  for (j in seq_along(x)) if (is.double(x[[j]])) x[[j]] <- signif(x[[j]], 6)
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

.train_many <- function(obj, tfs, cfg, input, motif, evaluate, fasta, out_dir) {
  if (is.null(out_dir)) stop("give out_dir to train several TFs (one folder per TF is written there)", call. = FALSE)
  tfs <- unique(as.character(tfs))
  if (!is.null(motif) && length(tfs) > 1L && is.null(names(motif)))
    stop("with several TFs, give motif as a list named by TF, for example list(GATA1 = ...)", call. = FALSE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  md <- obj$metadata
  lab <- md[md$assay %in% .label_assays & md$role == "training_label", , drop = FALSE]
  n_tfs <- length(unique(toupper(lab$tf)))
  rows <- lapply(tfs, function(tf) {
    given <- tf
    lab <- tryCatch(.label_name(md, tf, obj$genome), error = function(e) NULL)
    if (!is.null(lab)) tf <- lab  # the TF's name in your metadata (when you gave another name of it)
    s <- stats::setNames(as.list(rep(NA, length(.summary_cols))), .summary_cols)
    s$tf <- tf
    dir <- file.path(out_dir, tf)
    dir.create(dir, showWarnings = FALSE)
    mot <- if (length(tfs) > 1L || !is.null(names(motif))) motif[[given]] else motif
    checks <- data.frame(check = c("enough data", "beats random TF", "same genome and data type",
                                   "ready-made model"), result = NA_character_, detail = "")
    res <- tryCatch(.train_one(obj, tf, cfg, input, mot, evaluate, fasta, .partners(md, tf), .min_regions),
                    error = function(e) e)
    if (inherits(res, "error")) {
      s$status <- "error"
      s$reason <- conditionMessage(res)
      checks$result <- "not run"
      .write_tsv(checks, file.path(dir, "checks.tsv"))
      return(s)
    }
    s$input <- res$input
    s$training_samples <- length(res$rows)
    s$training_cell_types <- length(unique(vapply(res$rows, `[[`, "", "cell_type")))
    s$n_bound <- res$n_bound
    s$n_unbound <- res$n_unbound
    enough <- res$n_bound >= .min_regions && res$n_unbound >= .min_regions
    s$enough_data <- if (enough) "yes" else "no"
    checks$result[1L] <- s$enough_data
    checks$detail[1L] <- sprintf("%d bound and %d unbound regions (needs %d of each)", res$n_bound, res$n_unbound,
                                 .min_regions)
    rm <- .ready_made(obj$genome, tf, res$input)
    if (nrow(rm)) {
      s$ready_made_evaluation <- rm$evaluation[1L]
      s$ready_made_n_held_out <- as.integer(rm$n_held_out[1L])
      s$ready_made_tf_specific_auroc <- as.numeric(rm$tf_specific_auroc[1L])
      s$ready_made_tf_specific_auprc <- as.numeric(rm$tf_specific_auprc[1L])
      checks$result[4L] <- "shown"
      checks$detail[4L] <- sprintf("ready-made %s model: TF-specific AUPRC %s, AUROC %s (%s, n = %s); not compared",
                                   res$input, rm$tf_specific_auprc[1L], rm$tf_specific_auroc[1L],
                                   rm$evaluation[1L], rm$n_held_out[1L])
    } else {
      checks$result[4L] <- "none"
      checks$detail[4L] <- paste("no ready-made model for this TF and data type")
    }
    if (!enough) {
      s$status <- "no model"
      s$reason <- paste("not enough data:", checks$detail[1L])
      checks$result[2:3] <- "not run"
      .write_tsv(checks, file.path(dir, "checks.tsv"))
      return(s)
    }
    save_model(res$model, dir)
    back <- tryCatch(load_model(dir, genome = obj$genome, input = res$input), error = function(e) e)
    s$same_genome_input <- if (inherits(back, "error")) "no" else "yes"
    checks$result[3L] <- s$same_genome_input
    checks$detail[3L] <- if (inherits(back, "error")) conditionMessage(back) else
      paste0(obj$genome, ", ", res$input, "; every training sample has this data type")
    ho <- res$model$card$held_out
    if (length(ho)) {
      ho <- do.call(rbind, lapply(ho, as.data.frame, stringsAsFactors = FALSE))
      .write_tsv(ho, file.path(dir, "held_out.tsv"))
      s$evaluation <- ho$evaluation[1L]
      s$n_held_out <- nrow(ho)
      s$tf_specific_auroc <- .med(ho$tf_specific_auroc)
      s$tf_specific_auprc <- .med(ho$tf_specific_auprc)
      if ("random_tf" %in% names(ho)) {
        s$random_tf <- paste(sort(unique(stats::na.omit(ho$random_tf)), method = "radix"), collapse = ",")
        s$random_tf_specific_auroc <- .med(ho$random_tf_specific_auroc)
        s$random_tf_specific_auprc <- .med(ho$random_tf_specific_auprc)
      }
      cr <- .check_random(ho, n_tfs)
      s$beats_random_tf <- cr$result
      s$beats_random_tf_p <- cr$p
      checks$result[2L] <- cr$result
      checks$detail[2L] <- paste0("TF-specific AUPRC on held-out data, own TF vs random TF (",
                                  if (is.na(s$random_tf)) "none" else s$random_tf,
                                  "); exact two-sided Wilcoxon signed-rank",
                                  if (!is.na(cr$p)) sprintf(", p = %.3g", cr$p) else "")
    } else {
      s$beats_random_tf <- "not run (evaluate = FALSE)"
      checks$result[2L] <- s$beats_random_tf
    }
    s$status <- "trained"
    flags <- c(if (s$beats_random_tf == "no") "does not beat the random TF")
    s$reason <- if (length(flags)) paste("check failed:", paste(flags, collapse = "; ")) else NA_character_
    .write_tsv(checks, file.path(dir, "checks.tsv"))
    s
  })
  out <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  rownames(out) <- NULL
  .write_tsv(out, file.path(out_dir, "summary.tsv"))
  out
}

# Every model in a folder written by train_tfbs_model(out_dir = ...): subfolders with a model.json.
.load_model_dir <- function(path, genome) {
  if (!dir.exists(path)) stop("model folder not found: ", path, call. = FALSE)
  subs <- sort(list.dirs(path, recursive = FALSE), method = "radix")
  subs <- subs[file.exists(file.path(subs, "model.json"))]
  if (!length(subs)) stop("no models in ", path, " (no subfolder with a model.json)", call. = FALSE)
  ms <- lapply(subs, function(d) {
    m <- load_model(d, genome = genome)
    if (toupper(m$card$tf) != toupper(basename(d)))
      stop("model folder ", d, " holds a model for ", m$card$tf, "; the folder name must be the TF", call. = FALSE)
    m
  })
  stats::setNames(ms, toupper(vapply(ms, function(m) m$card$tf, "")))
}

# A user's model must fit the sample: same data type(s), and a FASTA when it uses the motif.
.check_local_model <- function(m, tf, sr, fasta) {
  need <- intersect(c("f_atac", "f_k27"), m$card$features)
  have <- c(if (!is.null(sr$atac)) "f_atac", if (!is.null(sr$k27)) "f_k27")
  if (!all(need %in% have))
    stop("your model for ", tf, " was trained on ", m$card$input, " but sample ", sr$sample_id, " has ", sr$input,
         "; train a model on ", sr$input, " or leave this TF to the ready-made models", call. = FALSE)
  if (any(c("f_pwm", "f_dn") %in% m$card$features) && is.null(fasta))
    stop("your model for ", tf, " uses the DNA motif; give the genome FASTA (fasta = ...)", call. = FALSE)
  invisible(TRUE)
}

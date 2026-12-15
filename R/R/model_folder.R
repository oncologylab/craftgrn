# Training one or several TFs into your model store (one model folder per TF: model + checks + held-out scores),
# a summary table, and loading a folder of model folders (same as Python model_folder.py).
# Checks: (a) enough data, (b) beats a random TF, (c) same genome / data type, (d) ready-made model's held-out score.

.min_regions <- 50L
.min_paired <- 6L  # with 5 paired units the smallest exact two-sided p is 0.0625

.summary_cols <- c("tf", "model", "status", "input", "training_samples", "training_cell_types", "n_bound", "n_unbound",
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

.int_cols <- c("training_samples", "training_cell_types", "n_bound", "n_unbound", "n_held_out",
               "ready_made_n_held_out")

.summary_frame <- function(rows) {
  out <- do.call(rbind, lapply(rows, function(s) as.data.frame(s[.summary_cols], stringsAsFactors = FALSE)))
  for (c in .int_cols) out[[c]] <- as.integer(out[[c]])
  for (c in setdiff(.summary_cols, c(.int_cols, "tf_specific_auroc", "tf_specific_auprc", "random_tf_specific_auroc",
                                     "random_tf_specific_auprc", "beats_random_tf_p", "ready_made_tf_specific_auroc",
                                     "ready_made_tf_specific_auprc")))
    out[[c]] <- as.character(out[[c]])
  for (c in c("tf_specific_auroc", "tf_specific_auprc", "random_tf_specific_auroc", "random_tf_specific_auprc",
              "beats_random_tf_p", "ready_made_tf_specific_auroc", "ready_made_tf_specific_auprc"))
    out[[c]] <- as.numeric(out[[c]])
  rownames(out) <- NULL
  out
}

# Held-out records can differ in fields (random_tf is missing where no other TF
# was scored); fill the missing fields with NA before binding.
.records_table <- function(recs) {
  if (!length(recs)) return(NULL)
  cols <- unique(unlist(lapply(recs, names)))
  do.call(rbind, lapply(recs, function(r) {
    r[setdiff(cols, names(r))] <- NA
    as.data.frame(r[cols], stringsAsFactors = FALSE)
  }))
}

.train_store_one <- function(obj, tf, name, cfg, input, motif, evaluate, fasta, overwrite, n_tfs, single) {
  md <- obj$metadata
  lab <- tryCatch(.label_name(md, tf, obj$genome), error = function(e) NULL)
  if (!is.null(lab)) tf <- lab  # the TF's name in your metadata (when you gave another name of it)
  s <- stats::setNames(as.list(rep(NA, length(.summary_cols))), .summary_cols)
  s$tf <- tf
  s$model <- ""
  checks <- data.frame(check = c("enough data", "beats random TF", "same genome and data type", "ready-made model"),
                       result = NA_character_, detail = "")
  res <- tryCatch(.train_one(obj, tf, cfg, input, motif, evaluate, fasta, .partners(md, tf), .min_regions),
                  error = function(e) e)
  if (inherits(res, "error")) {
    if (single) stop(res)
    s$status <- "error"
    s$reason <- conditionMessage(res)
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
    checks$detail[4L] <- "no ready-made model for this TF and data type"
  }
  if (!enough || is.null(res$model)) {
    s$status <- "no model"
    s$reason <- paste0("not enough data: ", checks$detail[1L], "; nothing stored")
    if (single) stop(tf, ": ", s$reason, call. = FALSE)
    return(s)
  }
  full <- .full_name(tf, name)
  model <- res$model
  ho <- model$card$held_out
  ho <- .records_table(ho)
  if (!is.null(ho)) {
    s$evaluation <- ho$evaluation[1L]
    s$n_held_out <- nrow(ho)
    s$tf_specific_auroc <- .med(ho$tf_specific_auroc)
    s$tf_specific_auprc <- .med(ho$tf_specific_auprc)
    if ("random_tf" %in% names(ho)) {
      r <- sort(unique(stats::na.omit(ho$random_tf)), method = "radix")
      s$random_tf <- if (length(r)) paste(r, collapse = ",") else NA_character_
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
  model$card$name <- full
  model$card$held_out_auprc <- if (!is.null(ho)) signif(s$tf_specific_auprc, 6) else NA
  s$model <- full
  s$status <- "trained"
  if (identical(s$beats_random_tf, "no")) s$reason <- "check failed: does not beat the random TF"
  save <- function(d) {
    .write_model(model, d)
    back <- tryCatch(.read_model(d, genome = obj$genome, input = res$input), error = function(e) e)
    s$same_genome_input <<- if (inherits(back, "error")) "no" else "yes"
    checks$result[3L] <<- s$same_genome_input
    checks$detail[3L] <<- if (inherits(back, "error")) conditionMessage(back) else
      paste0(obj$genome, ", ", res$input, "; every training sample has this data type")
    .write_tsv(checks, file.path(d, "checks.tsv"))
    if (!is.null(ho)) .write_tsv(ho, file.path(d, "held_out.tsv"))
    .write_tsv(.summary_frame(list(s)), file.path(d, "summary.tsv"))
  }
  .store_write(save, obj$genome, full, overwrite)
  s
}

# Train TFs into the model store under `<TF>_<name>`; returns the summary table (one row per TF).
.train_store <- function(obj, tfs, name, cfg, input, motif, evaluate, fasta, overwrite) {
  .check_name(name)
  tfs <- unique(as.character(tfs))
  if (!is.null(motif) && length(tfs) > 1L && is.null(names(motif)))
    stop("with several TFs, give motif as a list named by TF, for example list(GATA1 = ...)", call. = FALSE)
  md <- obj$metadata
  if (!overwrite) {  # stop before any training when a name is taken
    for (tf in tfs) {
      lab <- tryCatch(.label_name(md, tf, obj$genome), error = function(e) NULL)
      old <- .store_find(obj$genome, .full_name(if (is.null(lab)) tf else lab, name))
      if (!is.null(old))
        stop("a model named ", basename(old), " already exists; choose another name or set overwrite = TRUE",
             call. = FALSE)
    }
  }
  lab <- md[md$assay %in% .label_assays & md$role == "training_label", , drop = FALSE]
  n_tfs <- length(unique(toupper(lab$tf)))
  rows <- lapply(tfs, function(tf) {
    mot <- if (!is.null(names(motif))) motif[[tf]] else motif
    .train_store_one(obj, tf, name, cfg, input, mot, evaluate, fasta, overwrite, n_tfs, length(tfs) == 1L)
  })
  .summary_frame(rows)
}

# Every model in a folder (subfolders with a model.json), keyed by TF; one model per TF.
.load_model_dir <- function(path, genome) {
  if (!dir.exists(path))
    stop("model folder not found: ", path, " (to choose models by name, give them by TF, for example ",
         "c(GATA1 = \"GATA1_nutrient\"))", call. = FALSE)
  subs <- list.dirs(path, recursive = FALSE)
  subs <- subs[file.exists(file.path(subs, "model.json"))]
  subs <- subs[order(basename(subs), method = "radix")]
  if (!length(subs)) stop("no models in ", path, " (no subfolder with a model.json)", call. = FALSE)
  out <- list()
  for (d in subs) {
    m <- .read_model(d, genome = genome)
    k <- toupper(m$card$tf)
    if (!is.null(out[[k]]))
      stop("folder ", path, " holds two models for ", m$card$tf, "; keep one model per TF in the folder", call. = FALSE)
    if (is.null(m$card$name)) m$card$name <- basename(d)
    out[[k]] <- m
  }
  out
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

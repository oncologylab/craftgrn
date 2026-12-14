.out_columns <- c("sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call", "model", "input")

.booster <- function(text) lightgbm::lgb.load(model_str = text)

.lgb_predict <- function(text, X, threads) {
  as.numeric(stats::predict(.booster(text), X, params = list(num_threads = threads)))
}

# Motif matrices a model scores with, and their cache key. A model archive may carry its own matrices; when its card
# names matrices per part (`motif_parts`, e.g. list(K = "MA0466.4") for an H3K27ac model trained on JASPAR 2024
# scores), each part of the sample is scanned with those and other parts use the built-in library matrices.
.motif_spec <- function(m) {
  if (!is.null(m$parts)) return(list(spec = NULL, key = ""))
  tf <- m$card$tf
  if (!any(c("f_pwm", "f_dn") %in% c(m$card$features, m$card$prior_features))) return(list(spec = NULL, key = ""))
  lib <- .motif_library(m$card$genome)[[tf]]
  mp <- m$card$motif_parts
  if (!is.null(m$motif) && length(mp)) {
    own <- stats::setNames(m$motif, vapply(m$motif, `[[`, "", "id"))
    units <- sort(names(mp), method = "radix")
    named <- lapply(units, function(u) own[as.character(unlist(mp[[u]]))])
    names(named) <- units
    if (!is.null(lib)) named[["*"]] <- lib else if (is.null(named[["*"]])) named[["*"]] <- named[[1L]]
  } else if (!is.null(m$motif)) {
    named <- list("*" = m$motif)
  } else if (!is.null(lib)) {
    named <- list("*" = lib)
  } else {
    stop("no built-in motif for ", tf, " (", m$card$genome, ")", call. = FALSE)
  }
  key <- paste0(tf, "|", paste0(names(named), "=", vapply(named, function(x)
    paste(vapply(x, `[[`, "", "id"), collapse = ","), ""), collapse = ";"))
  if ("f_dn" %in% c(m$card$features, m$card$prior_features)) key <- paste0(key, .denovo_key)
  list(spec = lapply(named, function(x) lapply(x, `[[`, "counts")), key = key)
}

.model_specs <- function(m) {
  if (!is.null(m$parts)) return(c(.model_specs(m$parts[[1L]]), .model_specs(m$parts[[2L]])))
  list(.motif_spec(m))
}

.fallback_spec <- function(tf, genome) {
  mats <- .motif_library(genome)[[tf]]
  list(spec = list("*" = lapply(mats, `[[`, "counts")),
       key = paste0(tf, "|*=", paste(vapply(mats, `[[`, "", "id"), collapse = ",")))
}

# Score one model on one sample's regions (start model, TF prior model, their blend, or a local + shipped blend).
.score_model <- function(m, sr, served_as = "native", threads = 1L) {
  if (!is.null(m$parts))
    return(0.5 * .pct(.score_model(m$parts[[1L]], sr, served_as, threads)) +
             0.5 * .pct(.score_model(m$parts[[2L]], sr, served_as, threads)))
  mo <- .motif_spec(m)
  start <- .lgb_predict(m$start_model, .feature_matrix(sr, m$card$features, mo$spec, mo$key,
                                                       served_as = served_as), threads)
  scoring <- if (is.null(m$card$scoring)) "model" else m$card$scoring
  if (scoring == "model") return(start)
  prior <- .prior_values(sr, m$prior_table, m$card$prior_experiments)
  pv <- .lgb_predict(m$prior_model, .feature_matrix(sr, m$card$prior_features, mo$spec, mo$key, prior,
                                                    served_as = served_as), threads)
  if (scoring == "prior") return(pv)
  0.5 * .pct(start) + 0.5 * .pct(pv)
}

.score_fallback <- function(kind, sr, tf, genome) {
  fs <- .fallback_spec(tf, genome)
  v <- .motif_max(sr, fs$key, fs$spec)
  v[is.na(v)] <- -Inf
  m <- .pct(v)
  if (kind == "fallback_motif") return(m)
  m * .pct(if (!is.null(sr$atac)) sr$atac else sr$k27)
}

# Registry row serving `tf` for `input`, and how ("native", "partial" or "subset"). Order: the TF's best model
# (a16 pick) given `input` when the cross-input test chose it (serve_given_<input> = "b"; ATAC, DNase or H3K27ac;
# a column missing from an older registry counts as empty), else the line trained on `input`, else a subset input
# (DNase -> ATAC; ATAC+H3K27ac -> ATAC, then H3K27ac).
.resolve <- function(genome, tf, input) {
  r <- .registry(genome)
  t <- r[toupper(r$tf) == toupper(tf), , drop = FALSE]
  col <- paste0("serve_given_", input)
  if (input %in% c("ATAC", "DNase", "H3K27ac") && col %in% names(t)) {
    b <- t[t$a16_tf_pick == "yes" & t[[col]] == "b" & t$input != input, , drop = FALSE]
    if (nrow(b)) return(list(entry = b[1L, ], how = "partial"))
  }
  hit <- t[t$input == input, , drop = FALSE]
  if (nrow(hit)) return(list(entry = hit[1L, ], how = "native"))
  alts <- switch(input, DNase = "ATAC", "ATAC+H3K27ac" = c("ATAC", "H3K27ac"), character())
  for (alt in alts) {
    hit <- t[t$input == alt, , drop = FALSE]
    if (nrow(hit)) return(list(entry = hit[1L, ], how = "subset"))
  }
  NULL
}

#' Predict TF binding sites
#'
#' Scores every region of every input sample (ATAC, DNase and / or H3K27ac peaks with role `input`) for the
#' requested TFs with the shipped per-TF model (or a fallback where no model exists), or with local models.
#'
#' The region set of a sample is the union of its peak files; with ATAC and H3K27ac peaks the two unions are
#' merged. `binding_score` ranks regions within a sample (not a probability). `binding_call` is `"bound"` where
#' `binding_score` is at least the line's cutoff for `target_precision`: the lowest score whose precision reached that
#' value on held-out (leave-one-cell-type-out) scores of the model's training rows. The realised precision depends on
#' the share of bound regions in your peaks. `binding_call` is `NA` where the line has no calibrated cutoff (see
#' [list_models()]).
#'
#' @param obj A `craftgrn` object from [create_craftgrn_object()].
#' @param tfs TF symbols (default: every TF with a model or fallback for the sample's input, plus the TFs of
#'   `models`; give `tfs` with `models` to score only the local models).
#' @param samples Sample ids (default: all input samples).
#' @param models Named list of local models (from [train_tfbs_model()] or [combine_with_pretrained()]), names =
#'   TF symbols; used instead of shipped models.
#' @param fasta Genome FASTA path (default: the object's `reference` row).
#' @param cache,model_dir Model cache folder and optional local model bundle (see [download_models()]).
#' @param threads Threads for motif scanning (OpenMP, when available) and LightGBM; results do not depend on it.
#' @param target_precision Target precision of `binding_call`: 0.5, 0.6 (default) or 0.7.
#' @param verbose Print progress messages.
#' @return The object with `obj$tfbs` (sample_id, tf, chrom, start, end, binding_score, binding_call, model,
#'   input); also written to `<project>/tfbs_predictions.tsv.gz`.
#' @examples
#' ex <- system.file("shared", "example", package = "craftgrn")
#' md <- utils::read.delim(file.path(ex, "metadata.tsv"), colClasses = "character")
#' md$role[md$assay == "TF_ChIP" & md$sample_id == "A"] <- "training_label"
#' obj <- create_craftgrn_object(md, file.path(tempdir(), "craftgrn_ex"), base_dir = ex)
#' params <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 20)
#' cfg <- training_config(default_params = params, use_motif = FALSE)
#' m <- train_tfbs_model(obj, "CTCF", config = cfg, input = "ATAC", evaluate = FALSE)
#' obj <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = m), verbose = FALSE)
#' head(obj$tfbs)
#' \dontrun{
#' # shipped models: downloads the hg38 model bundle (about 352 MB) on first use
#' obj <- predict_tfbs(obj, tfs = c("CTCF", "FOXA1"))
#' }
#' @export
predict_tfbs <- function(obj, tfs = NULL, samples = NULL, models = NULL, fasta = NULL, cache = NULL,
                         model_dir = NULL, threads = 1L, target_precision = 0.6, verbose = TRUE) {
  .check_object(obj)
  ccol <- .cutoff_col(target_precision)
  md <- obj$metadata
  g <- obj$genome
  fa <- if (!is.null(fasta)) fasta else obj$fasta
  fa_obj <- if (!is.null(fa) && !is.na(fa)) .fasta_open(fa)
  ins <- md[md$assay %in% c("ATAC", "DNase", "H3K27ac") & md$role == "input", , drop = FALSE]
  sids <- if (is.null(samples)) unique(ins$sample_id) else samples
  if (!length(sids)) stop("no input samples (ATAC / DNase / H3K27ac peak files with role 'input')", call. = FALSE)
  if (!is.null(models)) names(models) <- toupper(names(models))
  out <- list()
  loaded <- list()
  for (sid in sids) {
    sr <- .sample_regions(md, sid, g, fa_obj)
    reg <- .registry(g)
    want <- if (is.null(tfs)) sort(unique(c(reg$tf[reg$input == sr$input], names(models))), method = "radix") else tfs
    jobs <- list()
    for (tf in want) {
      local <- models[[toupper(tf)]]
      if (!is.null(local)) {
        if (local$card$genome != g) stop("model for ", tf, " is for ", local$card$genome, ", object is ", g,
                                         call. = FALSE)
        need <- intersect(c("f_atac", "f_k27"), local$card$features)
        have <- c(if (!is.null(sr$atac)) "f_atac", if (!is.null(sr$k27)) "f_k27")
        jobs[[length(jobs) + 1L]] <- list(tf = tf, m = local, how = if (all(need %in% have)) "native" else "partial",
                                          label = "local model",
                                          cut = if (is.null(local$card[[ccol]])) NA_real_ else as.numeric(local$card[[ccol]]))
        next
      }
      hit <- .resolve(g, tf, sr$input)
      if (is.null(hit)) {
        if (verbose) message(sid, ": no model or fallback for ", tf, " with input ", sr$input, "; skipped")
        next
      }
      e <- hit$entry
      if (e$kind != "model") {
        jobs[[length(jobs) + 1L]] <- list(tf = tf, e = e, how = "fallback", label = gsub("_", " ", e$kind),
                                          cut = e[[ccol]])
        next
      }
      if (is.null(loaded[[e$archive]])) loaded[[e$archive]] <- load_model(.fetch_model(e, cache, model_dir), genome = g)
      jobs[[length(jobs) + 1L]] <- list(
        tf = tf, m = loaded[[e$archive]], how = if (hit$how == "partial") "partial" else "native", cut = e[[ccol]],
        label = paste0(e$input, " model (tier ", e$tier, if (hit$how == "partial") ", partial input; cutoff from native input)" else ")"))
    }
    # one threaded motif scan per sample for every TF (region sequences are read once)
    req <- list()
    for (j in jobs) {
      sp <- if (j$how == "fallback") list(.fallback_spec(j$e$tf, g)) else .model_specs(j$m)
      for (x in sp) if (!is.null(x$spec)) req[[x$key]] <- x$spec
    }
    if (length(req)) .motif_prefetch(sr, req, threads)
    for (j in jobs) {
      s <- if (j$how == "fallback") .score_fallback(j$e$kind, sr, j$e$tf, g) else .score_model(j$m, sr, j$how, threads)
      call <- if (is.na(j$cut)) rep(NA_character_, length(s)) else ifelse(s >= j$cut, "bound", "unbound")
      out[[length(out) + 1L]] <- data.frame(sample_id = sid, tf = j$tf, sr$regions[c("chrom", "start", "end")],
                                            binding_score = s, binding_call = call, model = j$label,
                                            input = sr$input, stringsAsFactors = FALSE)
    }
    if (verbose) message(sid, ": ", nrow(sr$regions), " regions (", sr$input, "), ", length(want), " TF(s) requested")
  }
  obj$tfbs <- if (length(out)) do.call(rbind, out) else
    stats::setNames(data.frame(matrix(nrow = 0L, ncol = length(.out_columns))), .out_columns)
  rownames(obj$tfbs) <- NULL
  .save_object(obj)
  obj
}

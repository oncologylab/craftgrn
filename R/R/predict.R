.out_columns <- c("sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call", "model", "input",
                  "source")
.ag2_label <- c(default = "AlphaGenome 2 (default with a key)", fallback = "AlphaGenome 2 (fallback)")
.ag2_threads <- 8L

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

#' Predict where transcription factors bind in your samples
#'
#' For each sample, takes the open regions of DNA (the peaks in your ATAC-seq, DNase-seq or H3K27ac files) and
#' scores how likely each transcription factor (TF) is to bind there. By default it uses the ready-made CraftGRN
#' models, one per TF. For a TF without a model it uses a simpler score from the TF's DNA motif. You can also give
#' your own models.
#'
#' Each region gets two values:
#' * `binding_score`: higher means more likely bound. Use it to rank the regions of one sample. It is not a
#'   probability.
#' * `binding_call`: `"bound"` or `"unbound"`, from a cutoff on `binding_score`. The cutoff is set so that about
#'   `target_precision` of the regions called bound were truly bound when the model was tested on cell types it
#'   had not seen. The real share on your data can differ. `binding_call` is empty (`NA`) when a model has no such
#'   cutoff; [list_models()] says which models have one.
#'
#' If a sample has more than one peak file, their regions are combined.
#'
#' **AlphaGenome 2.** With an AlphaGenome API key, some TFs are scored by Google DeepMind's AlphaGenome 2 model
#' instead: the TFs for which AlphaGenome 2 predicted binding better than the CraftGRN model in testing (it is then
#' the default), and TFs that have no CraftGRN model for your data type. Without a key nothing changes, and a
#' message says how many TFs would use AlphaGenome 2. AlphaGenome 2 reads only the DNA sequence, not your data
#' files. Privacy: with a key, the DNA coordinates of your regions (not your data files) are sent to Google's
#' AlphaGenome service. Using it needs the Python package `alphagenome`, run through the R package reticulate.
#'
#' @param obj Your CraftGRN object, made by [create_craftgrn_object()].
#' @param tfs Which TFs to predict, for example `c("CTCF", "FOXA1")`. Leave empty to predict every TF that has a
#'   model for your data type (this can take a while).
#' @param samples Which samples to predict, by `sample_id`, for example `"A"`. Leave empty to use all samples.
#' @param models Your own models, if you trained any. Leave empty to use the ready-made CraftGRN models. Give a
#'   list with one model per TF, named by the TF, for example `list(CTCF = my_model)`. Make models with
#'   [train_tfbs_model()], or read saved ones with [load_model()]. Or give the folder written by
#'   `train_tfbs_model(out_dir = ...)` to use every model in it, for example `models = "my_models"`.
#' @param fasta Path of the genome sequence (FASTA file), needed to score DNA motifs. Leave empty to use the FASTA
#'   listed in your metadata table.
#' @param cache Folder where downloaded models are kept. Leave empty to use the standard place on your computer.
#' @param model_dir Folder with a copy of the model files that you downloaded yourself. Leave empty to download
#'   them automatically.
#' @param threads Number of CPU cores to use, for example `4`. More cores is faster; the results are the same.
#' @param target_precision How strict `binding_call` is: `0.5`, `0.6` (default) or `0.7`. With `0.7`, about 7 in 10
#'   of the regions called bound were truly bound in testing; fewer regions are called bound.
#' @param alphagenome_key Your AlphaGenome API key (free for non-commercial use from
#'   <https://deepmind.google.com/science/alphagenome>). Leave it as is to read the environment variable
#'   `ALPHAGENOME_API_KEY`; with no key, AlphaGenome 2 is not used. Fetched AlphaGenome 2 results are kept in the
#'   folder `alphagenome_cache` of the project, so a second run does not fetch them again. The key itself is never
#'   printed or saved.
#' @param verbose Show progress messages (`TRUE`, default) or work quietly (`FALSE`).
#' @return The same object with the predictions added as a table in `obj$tfbs`, one row per sample, TF and region.
#'   Columns: `sample_id`, `tf`, `chrom`, `start`, `end`, `binding_score`, `binding_call`, `model` (which model
#'   made the prediction), `input` (the data type used) and `source` (`"model"`, `"fallback"` for the simpler motif
#'   score, or `"alphagenome"`). The table is also saved in the project folder as
#'   `tfbs_predictions.tsv.gz`.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' model <- load_model(file.path(example_dir, "models", "CTCF_ATAC"))
#' obj <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = model))
#' head(obj$tfbs)
#' \dontrun{
#' # shipped models (downloads the hg38 model bundle, about 352 MB, on first use)
#' obj <- predict_tfbs(obj, tfs = c("CTCF", "FOXA1"))
#' # with an AlphaGenome API key in your shell (export ALPHAGENOME_API_KEY=...),
#' # the same call also uses AlphaGenome 2
#' }
#' @export
predict_tfbs <- function(obj, tfs = NULL, samples = NULL, models = NULL, fasta = NULL, cache = NULL,
                         model_dir = NULL, threads = 1L, target_precision = 0.6,
                         alphagenome_key = Sys.getenv("ALPHAGENOME_API_KEY", ""), verbose = TRUE) {
  .check_object(obj)
  ccol <- .cutoff_col(target_precision)
  md <- obj$metadata
  g <- obj$genome
  fa <- if (!is.null(fasta)) fasta else obj$fasta
  fa_obj <- if (!is.null(fa) && !is.na(fa)) .fasta_open(fa)
  ins <- md[md$assay %in% c("ATAC", "DNase", "H3K27ac") & md$role == "input", , drop = FALSE]
  sids <- if (is.null(samples)) unique(ins$sample_id) else samples
  if (!length(sids)) stop("no input samples (ATAC / DNase / H3K27ac peak files with role 'input')", call. = FALSE)
  if (is.character(models)) models <- .load_model_dir(models, g)
  if (!is.null(models)) names(models) <- toupper(names(models))
  if (!is.null(tfs)) tfs <- .check_tf_names(tfs, g, extra = names(models), unknown = "keep", verbose = verbose)
  ag_key <- if (is.null(alphagenome_key) || is.na(alphagenome_key)) "" else alphagenome_key
  ag <- .alphagenome_lines(g)
  out <- list()
  loaded <- list()
  would <- character()  # "TF|input" pairs that would use AlphaGenome 2 with a key
  for (sid in sids) {
    sr <- .sample_regions(md, sid, g, fa_obj)
    reg <- .registry(g)
    a <- ag[ag$input == sr$input, , drop = FALSE]
    want <- if (is.null(tfs)) sort(unique(c(reg$tf[reg$input == sr$input], names(models))), method = "radix") else tfs
    if (is.null(tfs)) {  # every TF: add the TFs that only AlphaGenome scores for this input
      extra <- a$tf[!toupper(a$tf) %in% toupper(want)]
      if (nzchar(ag_key)) {
        want <- sort(unique(c(want, extra)), method = "radix")
      } else {
        would <- union(would, paste0(toupper(extra), "|", sr$input))
      }
    }
    jobs <- list()
    agjobs <- list()
    for (tf in want) {
      local <- models[[toupper(tf)]]
      if (!is.null(local)) {
        if (local$card$genome != g) stop("model for ", tf, " is for ", local$card$genome, ", object is ", g,
                                         call. = FALSE)
        .check_local_model(local, tf, sr, fa_obj)
        jobs[[length(jobs) + 1L]] <- list(tf = tf, m = local, how = "native",
                                          label = "local model",
                                          cut = if (is.null(local$card[[ccol]])) NA_real_ else as.numeric(local$card[[ccol]]))
        next
      }
      hit <- .resolve(g, tf, sr$input)
      al <- a[toupper(a$tf) == toupper(tf), , drop = FALSE]
      if (nrow(al) && (al$use[1L] == "default" || is.null(hit) || hit$entry$kind != "model")) {
        if (nzchar(ag_key)) {
          agjobs[[length(agjobs) + 1L]] <- list(tf = tf, al = al[1L, ])
          next
        }
        would <- union(would, paste0(toupper(tf), "|", sr$input))
      }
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
                                            input = sr$input, source = if (j$how == "fallback") "fallback" else "model",
                                            stringsAsFactors = FALSE)
    }
    if (length(agjobs)) out <- c(out, .alphagenome_scores(sid, sr, g, agjobs, ag_key, ccol,
                                                          file.path(obj$project, "alphagenome_cache"), verbose))
    if (verbose) message(sid, ": ", nrow(sr$regions), " regions (", sr$input, "), ", length(want), " TF(s) requested")
  }
  if (length(would) && verbose) {
    message(length(unique(sub("[|].*$", "", would))), " TF(s) would be scored by AlphaGenome 2 with an AlphaGenome ",
            "API key (argument alphagenome_key or environment variable ALPHAGENOME_API_KEY)")
  }
  obj$tfbs <- if (length(out)) do.call(rbind, out) else
    stats::setNames(data.frame(matrix(nrow = 0L, ncol = length(.out_columns))), .out_columns)
  rownames(obj$tfbs) <- NULL
  .save_object(obj)
  obj
}

# AlphaGenome 2 scores of one sample's regions for the listed TFs (one batched set of API calls). The scoring code
# is the Python package's file craftgrn/tfbs/alphagenome.py (a copy in inst/python), run through reticulate, so R
# and Python give the same values.
.alphagenome_scores <- function(sid, sr, genome, agjobs, key, ccol, cache, verbose) {
  ag2 <- .ag2_module()
  lines <- lapply(agjobs, function(j) list(j$tf, as.list(strsplit(j$al$factors, ";", fixed = TRUE)[[1L]]),
                                           as.list(strsplit(j$al$conditions, ";", fixed = TRUE)[[1L]])))
  reg <- sr$regions
  say <- if (verbose) function(m) message(sid, ": ", m) else NULL
  sc <- ag2$score_peaks(genome, reticulate::np_array(as.character(reg$chrom)),
                        reticulate::np_array(as.numeric(reg$start), dtype = "int64"),
                        reticulate::np_array(as.numeric(reg$end), dtype = "int64"), lines, cache,
                        api_key = key, threads = .ag2_threads, progress = say)
  sc <- matrix(as.numeric(sc), nrow = nrow(reg))
  lapply(seq_along(agjobs), function(k) {
    j <- agjobs[[k]]
    s <- sc[, k]
    cut <- j$al[[ccol]]
    call <- if (is.na(cut)) rep(NA_character_, length(s)) else ifelse(s >= cut, "bound", "unbound")
    data.frame(sample_id = sid, tf = j$tf, reg[c("chrom", "start", "end")], binding_score = s, binding_call = call,
               model = unname(.ag2_label[j$al$use]), input = sr$input, source = "alphagenome",
               stringsAsFactors = FALSE)
  })
}

.ag2_module <- function() {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("AlphaGenome 2 scores need the R package reticulate: install.packages(\"reticulate\")", call. = FALSE)
  }
  if (!reticulate::py_module_available("alphagenome")) {
    stop("AlphaGenome 2 scores need the Python package alphagenome in the Python that reticulate uses: ",
         "reticulate::py_install(\"alphagenome\")", call. = FALSE)
  }
  reticulate::import_from_path("craftgrn_alphagenome", system.file("python", package = "craftgrn"),
                               convert = TRUE, delay_load = FALSE)
}

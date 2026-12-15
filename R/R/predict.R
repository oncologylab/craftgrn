.out_columns <- c("sample_id", "tf", "chrom", "start", "end", "binding_score", "binding_call", "model", "input",
                  "source", "chosen_by")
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

.fallback_spec <- function(tf, genome) {
  mats <- .motif_library(genome)[[tf]]
  list(spec = list("*" = lapply(mats, `[[`, "counts")),
       key = paste0(tf, "|*=", paste(vapply(mats, `[[`, "", "id"), collapse = ",")))
}

# Score one model on one sample's regions (start model, TF prior model, or their 50 / 50 percentile blend).
.score_model <- function(m, sr, served_as = "native", threads = 1L) {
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
#' scores how likely each transcription factor (TF) is to bind there.
#'
#' Each TF is scored by one model. Unless you choose, CraftGRN picks the best one for each TF and data type from:
#' * `"craftgrn"`: the ready-made CraftGRN model;
#' * `"alphagenome"`: AlphaGenome 2, a Google DeepMind model that predicts TF binding from the DNA sequence alone.
#'   Used only with an AlphaGenome API key. Privacy: with a key, the DNA coordinates of your regions (not your data
#'   files) are sent to Google's AlphaGenome service. It needs the Python package `alphagenome`, run through the R
#'   package reticulate;
#' * your own models, made with [train_local_tfbs_model()].
#'
#' If your metadata table has ChIP peaks of the TF with role `evaluation`, every candidate is tested on them and the
#' one with the highest TF-specific AUPRC wins; a message names it. Otherwise the candidates' scores from their own
#' tests decide ([list_tfbs_models()] shows them). A TF with no model gets a simple score from its DNA motif
#' (`"fallback"`).
#'
#' Each region gets two values:
#' * `binding_score`: higher means more likely bound. Use it to rank the regions of one sample. It is not a
#'   probability.
#' * `binding_call`: `"bound"` or `"unbound"`, from a cutoff on `binding_score`. The cutoff is set so that about
#'   `target_precision` of the regions called bound were truly bound when the model was tested on cell types it
#'   had not seen. The real share on your data can differ. `binding_call` is empty (`NA`) when a model has no such
#'   cutoff; [list_tfbs_models()] says which models have one.
#'
#' If a sample has more than one peak file, their regions are combined.
#'
#' @param obj Your CraftGRN object, made by [create_craftgrn_object()].
#' @param tfs Which TFs to predict, for example `c("CTCF", "FOXA1")`. Leave empty to predict every TF that has a
#'   model for your data type (this can take a while).
#' @param samples Which samples to predict, by `sample_id`, for example `"A"`. Leave empty to use all samples.
#' @param models Choose the model of some TFs yourself. Leave empty to let CraftGRN pick for every TF. Give a named
#'   vector or list, one entry per TF, for example `c(GATA1 = "GATA1_nutrient", TAL1 = "craftgrn")`: each value is
#'   `"craftgrn"`, `"alphagenome"`, the name of one of your models (see [list_tfbs_models()]) or the folder of a
#'   model. TFs you do not name are picked automatically. You can also give a folder that holds one model folder per
#'   TF. Rows of your metadata table with `assay = model` (`tf` = the TF, `path` = the model name) choose models too;
#'   this argument wins over them. A model row holds for every data type, or only for the one its `file_type` names
#'   (`"ATAC"`, `"DNase"`, `"H3K27ac"` or `"ATAC+H3K27ac"`). A model is chosen per TF and data type, not per sample:
#'   the `sample_id` of a model row is ignored.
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
#'   Columns: `sample_id`, `tf`, `chrom`, `start`, `end`, `binding_score`, `binding_call`, `model` (a description of
#'   the model), `input` (the data type used), `source` (`"craftgrn"`, `"alphagenome"`, `"fallback"` or the name of
#'   your model) and `chosen_by` (`"auto"` or `"user"`). The table is also saved in the project folder as
#'   `tfbs_predictions.tsv.gz`.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' my_model <- file.path(example_dir, "models", "CTCF_ATAC")
#' obj <- predict_tfbs(obj, tfs = "CTCF", models = c(CTCF = my_model), verbose = FALSE)
#' head(obj$tfbs[c("tf", "binding_score", "source", "chosen_by")])
#' \dontrun{
#' # ready-made models (downloads the hg38 model bundle, about 352 MB, on first use)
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
  specs <- .user_specs(md, models, g)
  mine <- list()  # TF upper -> TF name, for your stored models and your choices
  for (card in .stored_cards(g)) {
    k <- toupper(as.character(card$tf))
    if (is.null(mine[[k]])) mine[[k]] <- as.character(card$tf)
  }
  for (k in names(specs)) {
    tfk <- .spec_tf(k)
    if (is.null(mine[[tfk]]))
      mine[[tfk]] <- if (inherits(specs[[k]], "craftgrn_tfbs_model")) as.character(specs[[k]]$card$tf) else tfk
  }
  if (!is.null(tfs)) tfs <- .check_tf_names(tfs, g, extra = names(mine), unknown = "keep", verbose = verbose)
  ag_key <- if (is.null(alphagenome_key) || is.na(alphagenome_key)) "" else alphagenome_key
  ag <- .alphagenome_lines(g)
  ctx <- .pick_context(obj, fa_obj, cache, model_dir, ag_key, specs, verbose)
  out <- list()
  for (sid in sids) {
    sr <- .sample_regions(md, sid, g, fa_obj)
    reg <- .registry(g)
    a <- ag[ag$input == sr$input, , drop = FALSE]
    if (!is.null(tfs)) {
      want <- tfs
    } else {
      rt <- reg$tf[reg$input == sr$input]
      names_ <- stats::setNames(as.list(rt), toupper(rt))
      names_ <- names_[!duplicated(names(names_))]
      for (k in names(mine)) if (is.null(names_[[k]])) names_[[k]] <- mine[[k]]
      if (nzchar(ag_key)) {  # every TF: add the TFs that only AlphaGenome scores for this input
        for (t in a$tf) if (is.null(names_[[toupper(t)]])) names_[[toupper(t)]] <- t
      } else {
        extra <- a$tf[!toupper(a$tf) %in% names(names_)]
        ctx$add_would(paste0(toupper(extra), "|", sr$input))
      }
      want <- sort(unlist(names_, use.names = FALSE), method = "radix")
    }
    jobs <- list()
    agjobs <- list()
    for (tf in want) {
      p <- ctx$pick(tf, sr)
      c <- p$cand
      if (is.null(c)) {
        if (verbose) message(sid, ": no model or fallback for ", tf, " with input ", sr$input, "; skipped")
        next
      }
      if (c$kind == "alphagenome") {
        agjobs[[length(agjobs) + 1L]] <- list(tf = tf, al = c$line, by = p$by)
      } else if (c$kind == "fallback") {
        e <- c$line
        jobs[[length(jobs) + 1L]] <- list(tf = tf, e = e, how = "fallback", label = gsub("_", " ", e$kind),
                                          cut = e[[ccol]], source = "fallback", by = p$by)
      } else if (c$kind == "craftgrn") {
        e <- c$line
        part <- c$how == "partial"
        jobs[[length(jobs) + 1L]] <- list(
          tf = tf, m = ctx$ready(e), how = if (part) "partial" else "native", cut = e[[ccol]],
          label = paste0(e$input, " model (tier ", e$tier, if (part) ", partial input; cutoff from native input)" else ")"),
          source = "craftgrn", by = p$by)
      } else {
        m <- .load_cand(c, g)
        jobs[[length(jobs) + 1L]] <- list(tf = tf, m = m, how = "native", label = paste0("your model (", m$card$input, ")"),
                                          cut = .num(m$card[[ccol]]), source = c$name, by = p$by)
      }
    }
    # one threaded motif scan per sample for every TF (region sequences are read once)
    req <- list()
    for (j in jobs) {
      x <- if (j$how == "fallback") .fallback_spec(j$e$tf, g) else .motif_spec(j$m)
      if (!is.null(x$spec)) req[[x$key]] <- x$spec
    }
    if (length(req)) .motif_prefetch(sr, req, threads)
    for (j in jobs) {
      s <- if (j$how == "fallback") .score_fallback(j$e$kind, sr, j$e$tf, g) else .score_model(j$m, sr, j$how, threads)
      call <- if (is.na(j$cut)) rep(NA_character_, length(s)) else ifelse(s >= j$cut, "bound", "unbound")
      out[[length(out) + 1L]] <- data.frame(sample_id = sid, tf = j$tf, sr$regions[c("chrom", "start", "end")],
                                            binding_score = s, binding_call = call, model = j$label,
                                            input = sr$input, source = j$source, chosen_by = j$by,
                                            stringsAsFactors = FALSE)
    }
    if (length(agjobs)) out <- c(out, .alphagenome_scores(sid, sr, g, agjobs, ag_key, ccol,
                                                          file.path(obj$project, "alphagenome_cache"), verbose))
    if (verbose) message(sid, ": ", nrow(sr$regions), " regions (", sr$input, "), ", length(want), " TF(s) requested")
  }
  would <- ctx$would()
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

.fmt3 <- function(x) if (is.na(x)) "no score" else sprintf("%.3f", x)

# State of one predict_tfbs() call: loaded models, your choices and the pick of each TF and input (Python _Context).
.pick_context <- function(obj, fa, cache, model_dir, key, specs, verbose) {
  g <- obj$genome
  md <- obj$metadata
  with_key <- nzchar(key)
  env <- new.env(parent = emptyenv())
  env$loaded <- list()
  env$picks <- list()
  env$would <- character()
  env$eval_regions <- list()
  ready <- function(e) {
    if (is.null(env$loaded[[e$archive]]))
      env$loaded[[e$archive]] <- .read_model(.fetch_model(e, cache, model_dir), genome = g)
    env$loaded[[e$archive]]
  }
  ag_line <- function(tf, input) {
    a <- .alphagenome_lines(g)
    a[toupper(a$tf) == toupper(tf) & a$input == input, , drop = FALSE]
  }
  user <- function(tf, sr, spec) {
    r <- .resolve_user(spec, g)
    if (identical(r, "craftgrn")) {
      cands <- Filter(function(c) c$kind != "alphagenome", .ready_made_cands(g, tf, sr$input, FALSE))
      return(if (length(cands)) cands[[1L]])
    }
    if (identical(r, "alphagenome")) {
      a <- ag_line(tf, sr$input)
      if (!nrow(a)) stop("AlphaGenome cannot score ", tf, " on ", sr$input, "; see list_tfbs_models('", g, "')",
                         call. = FALSE)
      if (!with_key) stop("you chose alphagenome for ", tf, ": give an AlphaGenome API key (argument ",
                          "alphagenome_key or environment variable ALPHAGENOME_API_KEY)", call. = FALSE)
      return(.cand("alphagenome", "alphagenome", 0L, line = a[1L, ]))
    }
    m <- .load_cand(r, g)
    if (m$card$genome != g) stop("model for ", tf, " is for ", m$card$genome, ", object is ", g, call. = FALSE)
    .check_local_model(m, tf, sr, fa)
    r$model <- m
    r
  }
  eval_region <- function(sid) {
    if (is.null(env$eval_regions[[sid]])) {
      if (!any(md$assay %in% c("ATAC", "DNase", "H3K27ac") & md$role == "input" & md$sample_id == sid)) return(NULL)
      env$eval_regions[[sid]] <- .sample_regions(md, sid, g, fa)
    }
    env$eval_regions[[sid]]
  }
  eval_samples <- function(tf, input) {
    ev <- md[md$assay %in% .label_assays & md$role == "evaluation" & toupper(md$tf) == toupper(tf), , drop = FALSE]
    out <- character()
    for (sid in sort(unique(ev$sample_id), method = "radix")) {
      er <- eval_region(sid)
      if (!is.null(er) && er$input == input) out <- c(out, sid)
    }
    out
  }
  eval_auprc <- function(c, tf, sids) {
    vals <- vapply(sids, function(sid) {
      er <- env$eval_regions[[sid]]
      files <- md[md$assay %in% .label_assays & md$role == "evaluation" & md$sample_id == sid &
                    toupper(md$tf) == toupper(tf), , drop = FALSE]
      bound <- .chip_labels(er, files, g, 50000L)$bound
      if (c$kind == "alphagenome") {
        ag2 <- .ag2_module()
        lines <- list(list(tf, as.list(strsplit(c$line$factors, ";", fixed = TRUE)[[1L]]),
                           as.list(strsplit(c$line$conditions, ";", fixed = TRUE)[[1L]])))
        reg <- er$regions
        s <- ag2$score_peaks(g, reticulate::np_array(as.character(reg$chrom)),
                             reticulate::np_array(as.numeric(reg$start), dtype = "int64"),
                             reticulate::np_array(as.numeric(reg$end), dtype = "int64"), lines,
                             file.path(obj$project, "alphagenome_cache"), api_key = key, threads = .ag2_threads)
        s <- matrix(as.numeric(s), nrow = nrow(reg))[, 1L]
        if (all(is.na(s))) return(NA_real_)
        s[is.na(s)] <- min(s, na.rm = TRUE) - 1
      } else if (c$kind == "craftgrn") {
        s <- .score_model(ready(c$line), er, if (c$how == "partial") "partial" else "native")
      } else {
        s <- .score_model(.load_cand(c, g), er, "native")
      }
      sig <- if (!is.null(er$atac)) er$atac else er$k27
      .metrics(bound, s, sig, .region_ids(er$regions))$tf_specific_auprc
    }, 0)
    if (all(is.na(vals))) NA_real_ else stats::median(vals, na.rm = TRUE)
  }
  auto <- function(tf, sr) {
    cands <- .ready_made_cands(g, tf, sr$input, with_key)
    if (!with_key) {
      a <- ag_line(tf, sr$input)
      has_model <- any(vapply(cands, function(c) c$kind == "craftgrn", TRUE))
      if (nrow(a) && (a$use[1L] == "default" || !has_model))
        env$would <- union(env$would, paste0(toupper(tf), "|", sr$input))
    }
    for (u in .user_cands(g, tf)) if (.fits(u$card, sr, fa)) cands[[length(cands) + 1L]] <- u
    models <- Filter(function(c) c$kind != "fallback", cands)
    if (!length(models)) return(if (length(cands)) cands[[1L]])
    if (length(models) == 1L) return(models[[1L]])
    ev <- eval_samples(tf, sr$input)
    if (length(ev)) {
      vals <- vapply(models, function(c) eval_auprc(c, tf, ev), 0)
      if (!all(is.na(vals))) {
        scored <- Map(function(c, v) .cand(c$name, c$kind, c$priority, v), models, vals)
        best <- .order_cands(scored)[[1L]]$name
        wi <- match(best, vapply(models, `[[`, "", "name"))
        if (verbose) {
          rest <- paste(vapply(seq_along(models)[-wi], function(i) paste(models[[i]]$name, .fmt3(vals[i])), ""),
                        collapse = ", ")
          message(tf, " (", sr$input, "): ", best, " picked, TF-specific AUPRC ", .fmt3(vals[wi]),
                  " on your evaluation data (n = ", length(ev), "; ", rest, ")")
        }
        return(models[[wi]])
      }
    }
    ranked <- .order_cands(models)
    if (verbose) {
      rest <- paste(vapply(ranked[-1L], function(c) paste(c$name, .fmt3(c$auprc)), ""), collapse = ", ")
      # AlphaGenome over the ready-made model is the paired result, not these scores (.paired_place)
      why <- if (ranked[[1L]]$kind == "alphagenome" && any(vapply(ranked, function(c) c$kind, "") == "craftgrn"))
        "picked: it beat the ready-made model on the same held-out cell lines; TF-specific AUPRC"
      else "picked by held-out TF-specific AUPRC"
      message(tf, " (", sr$input, "): ", ranked[[1L]]$name, " ", why, " ",
              .fmt3(ranked[[1L]]$auprc), " (", rest, "; different tests)")
    }
    ranked[[1L]]
  }
  list(
    ready = ready,
    would = function() env$would,
    add_would = function(x) env$would <- union(env$would, x),
    pick = function(tf, sr) {
      spec <- .spec_for(specs, tf, sr$input)
      if (!is.null(spec)) return(list(cand = user(tf, sr, spec), by = "user"))
      k <- paste0(toupper(tf), "|", sr$input)
      if (!k %in% names(env$picks)) env$picks[k] <- list(list(cand = auto(tf, sr), by = "auto"))
      env$picks[[k]]
    }
  )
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
               model = unname(.ag2_label[j$al$use]), input = sr$input, source = "alphagenome", chosen_by = j$by,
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

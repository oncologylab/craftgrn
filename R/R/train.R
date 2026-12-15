# Local training (per-TF LightGBM on within-sample percentile features), evaluation; your models go into the model store.
# Same recipe and region draw as the Python package (sha256 order of 'sample_id|region id'), so R and Python train
# the same model from the same data.

.features <- list(ATAC = c("f_atac", "f_pwm"), DNase = c("f_atac", "f_pwm"), H3K27ac = c("f_k27", "f_pwm"),
                  "ATAC+H3K27ac" = c("f_atac", "f_k27", "f_pwm"))

#' Settings for training your own models
#'
#' Makes the settings used by [train_local_tfbs_model()]. The defaults are the settings the ready-made models were built
#' with, so most users can call `training_config()` with no arguments.
#'
#' @param grid The model settings to try. The best one is picked by testing on your training samples. Give a list
#'   of settings, each a list with `num_leaves`, `learning_rate` and `n_estimators`, for example
#'   `list(list(num_leaves = 7, learning_rate = 0.05, n_estimators = 100))`. Leave empty for the default: 4
#'   settings (`num_leaves` 7 or 31, `learning_rate` 0.05, `n_estimators` 100 or 300).
#' @param default_params The settings used when you have only 1 training sample, so nothing can be tested.
#' @param n_bound,n_unbound How many bound and unbound regions to use from each training sample (defaults 1500 and
#'   3000). More is slower and rarely better.
#' @param chip_top How many of the strongest ChIP peaks of each sample count as bound (default 50000).
#' @param min_data_in_leaf Smallest group of regions the model may split off (default 50). Larger values give a
#'   simpler model.
#' @param use_motif Use the TF's DNA motif (`TRUE`, default). This needs a genome FASTA in your project. Set
#'   `FALSE` to train on peak signal alone.
#' @param threads Number of CPU cores to use.
#' @param seed Random seed. The same seed gives the same model.
#' @return The settings, to pass to [train_local_tfbs_model()] as `config`.
#' @details Python uses the same settings, names and defaults in `craftgrn.TrainingConfig`. The models are
#'   gradient boosting models made with LightGBM.
#' @examples
#' config <- training_config()
#' length(config$grid)
#' quick <- training_config(grid = list(list(num_leaves = 7, learning_rate = 0.1, n_estimators = 50)))
#' @export
training_config <- function(grid = NULL, default_params = list(num_leaves = 15, learning_rate = 0.05,
                                                               n_estimators = 300),
                            n_bound = 1500L, n_unbound = 3000L, chip_top = 50000L, min_data_in_leaf = 50L,
                            use_motif = TRUE, threads = 1L, seed = 0L) {
  if (is.null(grid)) {
    g <- expand.grid(n_estimators = c(100, 300), learning_rate = 0.05, num_leaves = c(7, 31))
    grid <- lapply(seq_len(nrow(g)), function(i) list(num_leaves = g$num_leaves[i], learning_rate = g$learning_rate[i],
                                                      n_estimators = g$n_estimators[i]))
  }
  structure(list(grid = grid, default_params = default_params, n_bound = as.integer(n_bound),
                 n_unbound = as.integer(n_unbound), chip_top = as.integer(chip_top),
                 min_data_in_leaf = as.integer(min_data_in_leaf), use_motif = use_motif, threads = as.integer(threads),
                 seed = as.integer(seed)), class = "craftgrn_training_config")
}

.fit <- function(p, X, y, cfg) {
  params <- list(objective = "regression", deterministic = TRUE, force_row_wise = TRUE, num_threads = cfg$threads,
                 seed = cfg$seed, verbose = -1L, min_data_in_leaf = cfg$min_data_in_leaf,
                 num_leaves = as.integer(p$num_leaves), learning_rate = as.numeric(p$learning_rate))
  lightgbm::lgb.train(params, lightgbm::lgb.Dataset(X, label = y), nrounds = as.integer(p$n_estimators),
                      verbose = -1L)
}

.hash_order <- function(keys) {
  h <- digest::getVDigest(algo = "sha256")(keys, serialize = FALSE)
  order(h, method = "radix")
}

.tie <- function(ids) {
  r <- integer(length(ids))
  r[order(ids, method = "radix")] <- seq_along(ids)
  r
}

# (label, bound) per region: bound = overlaps one of the `top` strongest peaks; label = within-sample percentile of
# the overlapping peak signal among bound regions (0 for unbound).
.chip_labels <- function(sr, files, genome, top) {
  peaks <- do.call(rbind, Map(.read_peaks, files$path, files$file_type, MoreArgs = list(genome = genome)))
  peaks <- peaks[peaks$chrom %in% .chroms(genome), , drop = FALSE]
  peaks <- peaks[order(-peaks$signal, method = "radix"), , drop = FALSE]
  peaks <- utils::head(peaks, top)
  peaks$signal <- pmax(peaks$signal, 1e-12)
  sig <- .overlap_max(sr$regions, peaks)
  bound <- sig > 0
  lab <- numeric(length(sig))
  if (any(bound)) lab[bound] <- .pct(sig[bound])
  list(label = lab, bound = bound)
}

.select <- function(r, cfg, mask = NULL) {
  o <- .hash_order(paste0(r$sample_id, "|", r$ids))
  if (!is.null(mask)) o <- o[mask[o]]
  pos <- o[r$bound[o]]
  neg <- o[!r$bound[o]]
  sort(c(utils::head(pos, cfg$n_bound), utils::head(neg, cfg$n_unbound)))
}

.stack <- function(rows, cfg, masks = NULL) {
  ix <- lapply(seq_along(rows), function(i) .select(rows[[i]], cfg, masks[[i]]))
  list(X = do.call(rbind, Map(function(r, k) r$X[k, , drop = FALSE], rows, ix)),
       y = unlist(Map(function(r, k) r$label[k], rows, ix)),
       b = unlist(Map(function(r, k) r$bound[k], rows, ix)),
       g = rep(seq_along(rows), lengths(ix)))
}

.tune <- function(rows, cfg, masks = NULL) {
  if (length(rows) < 2L) return(list(params = cfg$default_params, score = NA_real_))
  s <- .stack(rows, cfg, masks)
  fold_of <- integer(length(rows))
  fold_of[.hash_order(vapply(rows, `[[`, "", "sample_id"))] <- (seq_along(rows) - 1L) %% 2L
  fold <- fold_of[s$g]
  best <- NULL
  for (p in cfg$grid) {
    sc <- vapply(0:1, function(k) {
      m <- .fit(p, s$X[fold != k, , drop = FALSE], s$y[fold != k], cfg)
      pv <- stats::predict(m, s$X[fold == k, , drop = FALSE], params = list(num_threads = cfg$threads))
      gk <- s$g[fold == k]; bk <- s$b[fold == k]
      stats::median(vapply(sort(unique(gk)), function(i) .auroc(bk[gk == i], pv[gk == i]), 0), na.rm = TRUE)
    }, 0)
    v <- mean(sc, na.rm = TRUE)
    if (is.null(best) || v > best$score + 1e-12) best <- list(params = p, score = v)
  }
  best
}

.train <- function(rows, cfg, masks = NULL) {
  t <- .tune(rows, cfg, masks)
  s <- .stack(rows, cfg, masks)
  list(model = .fit(t$params, s$X, s$y, cfg), params = t$params, inner = t$score)
}

# rand: optional named character vector sample_id -> partner TF (random-TF control of the multi-TF checks).
.rows <- function(obj, tf, role, fa, input, features, motif, top, rand = NULL) {
  md <- obj$metadata
  chip <- md[md$assay %in% .label_assays & md$role == role & toupper(md$tf) == toupper(tf), , drop = FALSE]
  if (!nrow(chip)) stop("no ", tf, " ChIP / CUT&Tag / CUT&RUN files with role '", role, "'", call. = FALSE)
  lapply(sort(unique(chip$sample_id), method = "radix"), function(sid) {
    sr <- .sample_regions(md, sid, obj$genome, fa, input)
    lab <- .chip_labels(sr, chip[chip$sample_id == sid, , drop = FALSE], obj$genome, top)
    r <- list(sample_id = sid, cell_type = md$cell_type[md$sample_id == sid][1L],
              X = .feature_matrix(sr, features, motif, paste0("train:", tf)), label = lab$label, bound = lab$bound,
              ids = .region_ids(sr$regions), signal = if (!is.null(sr$atac)) sr$atac else sr$k27,
              chrom = sr$regions$chrom)
    p <- if (!is.null(rand)) unname(rand[sid])
    if (length(p) && !is.na(p)) {
      pf <- md[md$assay %in% .label_assays & md$role == role & md$sample_id == sid & md$tf == p, , drop = FALSE]
      r$rand_tf <- p
      r$rand_bound <- .chip_labels(sr, pf, obj$genome, top)$bound
    }
    r
  })
}

.even <- function(chrom) {
  n <- suppressWarnings(as.numeric(sub("chr", "", chrom, fixed = TRUE)))
  !is.na(n) & n %% 2 == 0
}

#' Train your own model for a TF and keep it under a name
#'
#' If you have ChIP-seq, CUT&Tag or CUT&RUN peaks of a transcription factor (TF) in your own cells, you can train a
#' model for that TF that learns from your cells. The model learns which regions are bound from how open each region
#' is (peak signal) and, if a genome FASTA is given, how well the region matches the TF's DNA motif.
#'
#' The model is saved in your model store (a folder on your computer, see "Your model store") as `<TF>_<name>`, for
#' example `GATA1_nutrient`. After that, [predict_tfbs()] can use it like the ready-made models, and
#' [list_tfbs_models()] lists it.
#'
#' @param table Your training table: the path of a TSV or CSV file, or a data frame, with the same columns as the
#'   metadata table of [create_craftgrn_object()]. It needs, for each training sample, the TF's peak files with role
#'   `training_label` and the sample's open-chromatin peaks (ATAC-seq, DNase-seq or H3K27ac, role `input`) under the
#'   same `sample_id`. Add the genome FASTA row to use the DNA motif.
#' @param tf The TF to train, for example `"GATA1"`, or several, for example `c("GATA1", "TAL1")` (one model per TF).
#' @param name A short name for the model, for example `"nutrient"`. The TF is put in front: `GATA1_nutrient`. Use
#'   letters, digits, `.`, `-` or `_`. `craftgrn`, `alphagenome` and `fallback` are taken.
#' @param config Training settings from [training_config()]. The default works for most data.
#' @param input The data type to train on: `"ATAC"`, `"DNase"`, `"H3K27ac"` or `"ATAC+H3K27ac"`. Leave empty to use
#'   the data type of your first training sample.
#' @param motif Your own DNA motif for the TF, if you have one. Leave empty to use the TF's motif that comes with
#'   CraftGRN. Give a list of motifs, each `list(id = "name", counts = m)`, where `m` is a matrix with one row per
#'   motif position and 4 columns of counts for A, C, G and T. With several TFs, give a list named by TF, for example
#'   `list(GATA1 = ...)`.
#' @param evaluate Test the model on data it did not train on (`TRUE`, default). With 2 or more cell types, each
#'   cell type is left out in turn; with 1, half of the chromosomes are left out. The result (held-out TF-specific
#'   AUPRC) helps [predict_tfbs()] pick between models.
#' @param fasta Path of the genome sequence (FASTA file). Leave empty to use the FASTA row of your table.
#' @param overwrite Replace a model of the same name (`TRUE`). With `FALSE` (default), an existing name stops with an
#'   error before any training.
#' @param base_dir Only used when `table` is a data frame: the folder that relative file paths start from. Leave
#'   empty to use the current working folder.
#' @return A table with one row per TF. `model` is the name the model is kept under (empty when none was made);
#'   `status` is `trained`, `no model` or `error`; then the check results, the test results and `reason`.
#' @section Your model store:
#' Your model store is the folder `models` in CraftGRN's data folder on your computer
#' (`tools::R_user_dir("craftgrn", "data")`, shared by R and Python). Set the environment variable
#' `CRAFTGRN_MODEL_STORE` to use another folder. Each model has its own subfolder with the model, `checks.tsv`,
#' `held_out.tsv` and `summary.tsv`. Delete a model with [remove_tfbs_model()].
#'
#' Each TF is checked:
#' * Enough data: at least 50 bound and 50 unbound regions over your training samples. Otherwise no model is kept.
#' * Beats a random TF: on the test data, the model should find this TF's peaks better than the peaks of another TF
#'   from your training samples (TF-specific AUPRC; exact Wilcoxon signed-rank test, needs 6 or more tests). With
#'   only one TF in your data this check is not possible. A model that fails is still kept, and flagged.
#' * Same genome and data type: the saved model opens for your genome and data type.
#' * Ready-made model: the test result of the ready-made CraftGRN model for the same TF and data type is shown next
#'   to yours (`ready_made_*` columns). The two come from different tests.
#' @examples
#' \dontshow{old_store <- Sys.getenv("CRAFTGRN_MODEL_STORE")
#' Sys.setenv(CRAFTGRN_MODEL_STORE = tempfile())}
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' # the example table has GATA1 peaks in two samples (A and B)
#' table <- file.path(example_dir, "metadata_training.tsv")
#' params <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 20)
#' config <- training_config(default_params = params, use_motif = FALSE)
#' summary <- train_local_tfbs_model(table, "GATA1", "example", config = config, overwrite = TRUE)
#' summary[, c("model", "status")]
#' remove_tfbs_model("GATA1_example")
#' \dontshow{Sys.setenv(CRAFTGRN_MODEL_STORE = old_store)}
#' @export
train_local_tfbs_model <- function(table, tf, name, config = training_config(), input = NULL, motif = NULL,
                                   evaluate = TRUE, fasta = NULL, overwrite = FALSE, base_dir = NULL) {
  obj <- .training_object(table, base_dir)
  .train_store(obj, tf, name, config, input, motif, evaluate, fasta, overwrite)
}

# An in-memory CraftGRN object from a training table (nothing is saved).
.training_object <- function(table, base_dir = NULL) {
  md <- .read_metadata(table, base_dir)
  genome <- .check_genome(md$genome[1L])
  ref <- md[md$assay == "reference" & md$file_type == "fasta", , drop = FALSE]
  if (nrow(ref) > 1L) stop("give at most one genome FASTA (assay 'reference', file_type 'fasta')", call. = FALSE)
  if (!any(md$assay %in% .label_assays & md$role == "training_label"))
    stop("the training table has no ChIP / CUT&Tag / CUT&RUN rows with role 'training_label'", call. = FALSE)
  md <- md[!md$assay %in% c("reference", "model"), , drop = FALSE]
  rownames(md) <- NULL
  structure(list(metadata = md, project = getwd(), genome = genome, fasta = if (nrow(ref)) ref$path else NULL,
                 tfbs = NULL), class = "craftgrn")
}

# One TF: training rows, then (unless fewer than min_regions bound or unbound regions) the model.
.train_one <- function(obj, tf, cfg, input, motif, evaluate, fasta, rand = NULL, min_regions = 0L) {
  fa <- if (!is.null(fasta)) fasta else obj$fasta
  md <- obj$metadata
  tf <- .label_name(md, tf, obj$genome)
  mats <- if (isTRUE(cfg$use_motif)) {
    lib <- .motif_library(obj$genome)
    if (!is.null(motif)) motif else if (!is.null(lib[[tf]])) lib[[tf]] else
      lib[[.check_tf_names(tf, obj$genome, unknown = "keep", verbose = FALSE)]]
  }
  probe <- md[md$assay %in% .label_assays & md$role == "training_label" & toupper(md$tf) == toupper(tf), ,
              drop = FALSE]
  if (!nrow(probe)) stop("no ", tf, " ChIP / CUT&Tag / CUT&RUN files with role 'training_label'", call. = FALSE)
  key <- if (!is.null(input)) input else
    .input_key(md$assay[md$sample_id == probe$sample_id[1L] & md$role == "input"])
  feats <- if (length(mats)) .features[[key]] else setdiff(.features[[key]], "f_pwm")
  rows <- .rows(obj, tf, "training_label", if (!is.null(fa)) .fasta_open(fa), key, feats,
                if (length(mats)) lapply(mats, `[[`, "counts"), cfg$chip_top, rand)
  nb <- sum(vapply(rows, function(r) sum(r$bound), 0))
  nu <- sum(vapply(rows, function(r) sum(!r$bound), 0))
  res <- list(model = NULL, input = key, rows = rows, n_bound = nb, n_unbound = nu)
  if (nb < min_regions || nu < min_regions) return(res)
  fit <- .train(rows, cfg)
  card <- list(genome = obj$genome, tf = tf, input = key, features = feats, prior_features = character(),
               prior_experiments = 0L, scoring = "model", source = "local",
               craftgrn_version = as.character(utils::packageVersion("craftgrn")), params = fit$params,
               inner_cv_auroc = fit$inner, config = unclass(cfg),
               training_rows = vapply(rows, `[[`, "", "sample_id"),
               training_cell_types = sort(unique(vapply(rows, `[[`, "", "cell_type")), method = "radix"),
               motif_ids = if (length(mats)) vapply(mats, `[[`, "", "id") else character())
  if (evaluate) card$held_out <- .heldout(rows, cfg)
  res$model <- .new_model(card, fit$model$save_model_to_string(), motif = if (length(mats)) mats)
  res
}

.heldout <- function(rows, cfg) {
  cells <- sort(unique(vapply(rows, `[[`, "", "cell_type")), method = "radix")
  out <- list()
  if (length(cells) >= 2L) {
    for (c in cells) {
      m <- .train(Filter(function(r) r$cell_type != c, rows), cfg)$model
      for (r in Filter(function(r) r$cell_type == c, rows)) {
        s <- stats::predict(m, r$X, params = list(num_threads = cfg$threads))
        out[[length(out) + 1L]] <- c(list(evaluation = "leave-one-cell-type-out", held_out = c,
                                          sample_id = r$sample_id), .metrics(r$bound, s, r$signal, r$ids),
                                     .rand_metrics(r, s, rep(TRUE, length(s))))
      }
    }
  } else {
    m <- .train(rows, cfg, lapply(rows, function(r) !.even(r$chrom)))$model
    for (r in rows) {
      t <- .even(r$chrom)
      s <- stats::predict(m, r$X[t, , drop = FALSE], params = list(num_threads = cfg$threads))
      out[[length(out) + 1L]] <- c(list(evaluation = "chromosome split", held_out = "even chromosomes",
                                        sample_id = r$sample_id),
                                   .metrics(r$bound[t], s, r$signal[t], r$ids[t]), .rand_metrics(r, s, t))
    }
  }
  out
}

.rand_metrics <- function(r, s, t) {
  if (is.null(r$rand_bound)) return(list())
  m <- .metrics(r$rand_bound[t], s, r$signal[t], r$ids[t])
  list(random_tf = r$rand_tf, random_tf_specific_auroc = m$tf_specific_auroc,
       random_tf_specific_auprc = m$tf_specific_auprc)
}

.metrics <- function(bound, s, signal, ids) {
  ts <- .tf_specific(bound, s, signal, .tie(ids))
  list(tf_specific_auroc = ts$auroc, tf_specific_auprc = ts$auprc, matched_pairs = ts$n,
       auroc_all_regions = .auroc(bound, s), auprc_all_regions = .auprc(bound, s), n_bound = sum(bound),
       n_regions = length(bound))
}

#' Test how well models find the real binding sites
#'
#' Compares the predictions with ChIP-seq, CUT&Tag or CUT&RUN peaks that you marked with `role = evaluation` in the
#' metadata table. Regions with a ChIP peak count as truly bound.
#'
#' The main results are the TF-specific AUROC and AUPRC. They compare bound and unbound regions that are equally
#' open, so they show whether a model knows where this TF binds, beyond finding open DNA. 0.5 means no better than
#' openness alone; higher is better. The same values over all regions are given too, but these are high for any
#' model that finds open DNA. As a check, the same predictions are also scored against another TF's peaks (the
#' "random TF" control): a good model scores lower there.
#'
#' @inheritParams predict_tfbs
#' @param tfs Which TFs to test, for example `"CTCF"`. Leave empty to test every TF with evaluation peaks.
#' @param models Which model to test for each TF, as a named vector or list, for example
#'   `c(CTCF = "CTCF_nutrient")`: each value is `"craftgrn"` (the ready-made model), the name of one of your models
#'   (see [list_tfbs_models()]) or the folder of a model. A folder that holds one model folder per TF also works. TFs
#'   you do not name, and an empty `models`, use the ready-made CraftGRN models.
#' @param random_tf Add the random-TF check (`TRUE`, default). It needs peaks of a second TF in the same sample.
#' @param chip_top How many of the strongest ChIP peaks of each sample count as bound (default 50000).
#' @return A table with one row per sample and TF. `model` names the model tested (`"craftgrn"` or your model's
#'   name). `tf_specific_auroc` and `tf_specific_auprc` are the main
#'   results; `auroc_all_regions` and `auprc_all_regions` use all regions; `matched_pairs`, `n_bound` and
#'   `n_regions` give the numbers of regions used. With the random-TF check: `random_tf` (the other TF),
#'   `random_tf_specific_auroc` and `random_tf_specific_auprc`.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' # the example model was trained on sample A; sample B is held out
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata_training.tsv"), tempfile())
#' my_model <- file.path(example_dir, "models", "CTCF_ATAC")
#' metrics <- evaluate_tfbs(obj, tfs = "CTCF", models = c(CTCF = my_model))
#' metrics[, c("sample_id", "model", "tf_specific_auprc")]
#' @export
evaluate_tfbs <- function(obj, tfs = NULL, models = NULL, cache = NULL, model_dir = NULL, random_tf = TRUE,
                          fasta = NULL, chip_top = 50000L) {
  .check_object(obj)
  md <- obj$metadata
  ev <- md[md$assay %in% .label_assays & md$role == "evaluation", , drop = FALSE]
  if (!nrow(ev)) stop("no evaluation rows (TF ChIP / CUT&Tag / CUT&RUN with role 'evaluation')", call. = FALSE)
  fa <- if (!is.null(fasta)) fasta else obj$fasta
  fa_obj <- if (!is.null(fa)) .fasta_open(fa)
  specs <- .user_specs(md[0L, , drop = FALSE], models, obj$genome)
  named <- list()
  for (k in names(specs)) {
    r <- .resolve_user(specs[[k]], obj$genome)
    if (identical(r, "alphagenome"))
      stop("evaluate_tfbs() tests trained models; predict_tfbs() tests AlphaGenome on evaluation rows", call. = FALSE)
    if (is.list(r)) named[[.spec_tf(k)]] <- list(m = .load_cand(r, obj$genome), label = r$name)
  }
  want <- if (!is.null(tfs)) toupper(tfs)
  recs <- list()
  for (sid in sort(unique(ev$sample_id), method = "radix")) {
    sm <- ev[ev$sample_id == sid, , drop = FALSE]
    sr <- .sample_regions(md, sid, obj$genome, fa_obj)
    tl <- sort(unique(sm$tf), method = "radix")
    labs <- stats::setNames(lapply(tl, function(t) .chip_labels(sr, sm[sm$tf == t, , drop = FALSE], obj$genome,
                                                                chip_top)$bound), tl)
    ids <- .region_ids(sr$regions)
    sig <- if (!is.null(sr$atac)) sr$atac else sr$k27
    for (t in tl) {
      if (!is.null(want) && !toupper(t) %in% want) next
      how <- "native"
      if (!is.null(named[[toupper(t)]])) {
        m <- named[[toupper(t)]]$m
        label <- named[[toupper(t)]]$label
      } else {
        hit <- .resolve(obj$genome, t, sr$input)
        if (is.null(hit) || hit$entry$kind != "model") next
        m <- .read_model(.fetch_model(hit$entry, cache, model_dir), genome = obj$genome)
        label <- "craftgrn"
        how <- if (hit$how == "partial") "partial" else "native"
      }
      s <- .score_model(m, sr, how)
      rec <- c(list(sample_id = sid, tf = t, input = sr$input,
                    model = label),
               .metrics(labs[[t]], s, sig, ids))
      others <- setdiff(tl, t)
      if (random_tf && length(others)) {
        r <- others[.hash_order(paste0(sid, "|", t, "|", others))[1L]]
        rm <- .metrics(labs[[r]], s, sig, ids)
        rec <- c(rec, list(random_tf = r, random_tf_specific_auroc = rm$tf_specific_auroc,
                           random_tf_specific_auprc = rm$tf_specific_auprc))
      }
      recs[[length(recs) + 1L]] <- rec
    }
  }
  cols <- unique(unlist(lapply(recs, names)))
  out <- do.call(rbind, lapply(recs, function(r) {
    r[setdiff(cols, names(r))] <- NA
    as.data.frame(r[cols], stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

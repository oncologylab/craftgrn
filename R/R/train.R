# Local training (per-TF LightGBM on within-sample percentile features), evaluation, blending with shipped models.
# Same recipe and region draw as the Python package (sha256 order of 'sample_id|region id'), so R and Python train
# the same model from the same data.

.features <- list(ATAC = c("f_atac", "f_pwm"), DNase = c("f_atac", "f_pwm"), H3K27ac = c("f_k27", "f_pwm"),
                  "ATAC+H3K27ac" = c("f_atac", "f_k27", "f_pwm"))

#' Training settings for local TFBS models
#'
#' @param grid Hyperparameter search space: a list of lists with `num_leaves`, `learning_rate`, `n_estimators`.
#'   Chosen by 2-fold cross-validation over training samples (median per-sample AUROC).
#' @param default_params Parameters used when fewer than 2 training samples exist (no tuning possible).
#' @param n_bound,n_unbound Regions drawn per training sample.
#' @param chip_top ChIP / CUT&Tag / CUT&RUN peaks used per sample (strongest first).
#' @param min_data_in_leaf LightGBM `min_data_in_leaf`.
#' @param use_motif Include the motif feature (needs a motif for the TF and a genome FASTA).
#' @param threads LightGBM threads.
#' @param seed LightGBM seed.
#' @return A `craftgrn_training_config` list.
#' @details The Python package exposes the same settings as the dataclass `craftgrn.TrainingConfig` (same field
#'   names and defaults); R uses a constructor function, the idiomatic form in R. The default grid is
#'   `num_leaves` 7 / 31 x `learning_rate` 0.05 x `n_estimators` 100 / 300 (4 settings, the grid the shipped models
#'   were tuned on).
#' @examples
#' cfg <- training_config()
#' length(cfg$grid)
#' small <- training_config(grid = list(list(num_leaves = 7, learning_rate = 0.1, n_estimators = 50)))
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

.rows <- function(obj, tf, role, fa, input, features, motif, top) {
  md <- obj$metadata
  chip <- md[md$assay %in% .label_assays & md$role == role & toupper(md$tf) == toupper(tf), , drop = FALSE]
  if (!nrow(chip)) stop("no ", tf, " ChIP / CUT&Tag / CUT&RUN files with role '", role, "'", call. = FALSE)
  lapply(sort(unique(chip$sample_id), method = "radix"), function(sid) {
    sr <- .sample_regions(md, sid, obj$genome, fa, input)
    lab <- .chip_labels(sr, chip[chip$sample_id == sid, , drop = FALSE], obj$genome, top)
    list(sample_id = sid, cell_type = md$cell_type[md$sample_id == sid][1L],
         X = .feature_matrix(sr, features, motif, paste0("train:", tf)), label = lab$label, bound = lab$bound,
         ids = .region_ids(sr$regions), signal = if (!is.null(sr$atac)) sr$atac else sr$k27,
         chrom = sr$regions$chrom)
  })
}

.even <- function(chrom) {
  n <- suppressWarnings(as.numeric(sub("chr", "", chrom, fixed = TRUE)))
  !is.na(n) & n %% 2 == 0
}

#' Train a local per-TF TFBS model
#'
#' Trains on the object's TF ChIP / CUT&Tag / CUT&RUN rows of `tf` with role `training_label`; each such sample
#' needs input peak files under the same `sample_id`. Features are within-sample percentiles of the input signal(s)
#' and the TF's motif score; label = within-sample percentile of the ChIP signal among bound regions.
#'
#' @param obj A `craftgrn` object.
#' @param tf TF symbol.
#' @param config Settings from [training_config()].
#' @param input Input to train on (default: from the first training sample's peak files).
#' @param motif Optional motif: list of list(id, counts = positions x 4 count matrix); default the built-in motif.
#' @param evaluate Add held-out metrics to the model card: leave-one-cell-type-out with >= 2 cell types, else a
#'   chromosome split (even chromosomes held out).
#' @param fasta Genome FASTA path (default: the object's `reference` row).
#' @return A `craftgrn_tfbs_model` (card: training samples and cell types, chosen parameters, inner CV AUROC and,
#'   with `evaluate = TRUE`, held-out metrics in `card$held_out`).
#' @examples
#' ex <- system.file("shared", "example", package = "craftgrn")
#' md <- utils::read.delim(file.path(ex, "metadata.tsv"), colClasses = "character")
#' md$role[md$assay == "TF_ChIP" & md$sample_id == "A"] <- "training_label"
#' obj <- create_craftgrn_object(md, file.path(tempdir(), "craftgrn_ex"), base_dir = ex)
#' params <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 20)
#' cfg <- training_config(default_params = params, use_motif = FALSE)
#' m <- train_tfbs_model(obj, "CTCF", config = cfg, input = "ATAC", evaluate = FALSE)
#' m
#' m$card$params
#' @export
train_tfbs_model <- function(obj, tf, config = training_config(), input = NULL, motif = NULL, evaluate = TRUE,
                             fasta = NULL) {
  .check_object(obj)
  cfg <- config
  fa <- if (!is.null(fasta)) fasta else obj$fasta
  mats <- if (isTRUE(cfg$use_motif)) {
    if (!is.null(motif)) motif else .motif_library(obj$genome)[[tf]]
  }
  md <- obj$metadata
  probe <- md[md$assay %in% .label_assays & md$role == "training_label" & toupper(md$tf) == toupper(tf), ,
              drop = FALSE]
  if (!nrow(probe)) stop("no ", tf, " ChIP / CUT&Tag / CUT&RUN files with role 'training_label'", call. = FALSE)
  key <- if (!is.null(input)) input else
    .input_key(md$assay[md$sample_id == probe$sample_id[1L] & md$role == "input"])
  feats <- if (length(mats)) .features[[key]] else setdiff(.features[[key]], "f_pwm")
  rows <- .rows(obj, tf, "training_label", if (!is.null(fa)) .fasta_open(fa), key, feats,
                if (length(mats)) lapply(mats, `[[`, "counts"), cfg$chip_top)
  fit <- .train(rows, cfg)
  card <- list(genome = obj$genome, tf = tf, input = key, features = feats, prior_features = character(),
               prior_experiments = 0L, scoring = "model", source = "local",
               craftgrn_version = as.character(utils::packageVersion("craftgrn")), params = fit$params,
               inner_cv_auroc = fit$inner, config = unclass(cfg),
               training_rows = vapply(rows, `[[`, "", "sample_id"),
               training_cell_types = sort(unique(vapply(rows, `[[`, "", "cell_type")), method = "radix"),
               motif_ids = if (length(mats)) vapply(mats, `[[`, "", "id") else character())
  if (evaluate) card$held_out <- .heldout(rows, cfg)
  .new_model(card, fit$model$save_model_to_string(), motif = if (length(mats)) mats)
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
                                          sample_id = r$sample_id), .metrics(r$bound, s, r$signal, r$ids))
      }
    }
  } else {
    m <- .train(rows, cfg, lapply(rows, function(r) !.even(r$chrom)))$model
    for (r in rows) {
      t <- .even(r$chrom)
      s <- stats::predict(m, r$X[t, , drop = FALSE], params = list(num_threads = cfg$threads))
      out[[length(out) + 1L]] <- c(list(evaluation = "chromosome split", held_out = "even chromosomes",
                                        sample_id = r$sample_id),
                                   .metrics(r$bound[t], s, r$signal[t], r$ids[t]))
    }
  }
  out
}

.metrics <- function(bound, s, signal, ids) {
  ts <- .tf_specific(bound, s, signal, .tie(ids))
  list(tf_specific_auroc = ts$auroc, tf_specific_auprc = ts$auprc, matched_pairs = ts$n,
       auroc_all_regions = .auroc(bound, s), auprc_all_regions = .auprc(bound, s), n_bound = sum(bound),
       n_regions = length(bound))
}

#' Evaluate TFBS models on held-out ChIP
#'
#' Scores the object's TF ChIP / CUT&Tag / CUT&RUN rows with role `evaluation`: TF-specific AUROC / AUPRC (bound vs
#' unbound regions of equal openness; 0.5 AUROC = no better than openness), all-region AUROC / AUPRC, and the same
#' model scored on another evaluation TF's labels of the same sample (random-TF control).
#'
#' @inheritParams predict_tfbs
#' @param random_tf Add the random-TF control.
#' @param chip_top ChIP peaks used per sample (strongest first).
#' @return A data frame, one row per sample and TF: `tf_specific_auroc`, `tf_specific_auprc`, `matched_pairs`,
#'   `auroc_all_regions`, `auprc_all_regions`, `n_bound`, `n_regions` and, with `random_tf`, the random-TF control
#'   (`random_tf`, `random_tf_specific_auroc`, `random_tf_specific_auprc`; needs a second evaluation TF in the sample).
#' @examples
#' ex <- system.file("shared", "example", package = "craftgrn")
#' md <- utils::read.delim(file.path(ex, "metadata.tsv"), colClasses = "character")
#' md$role[md$assay == "TF_ChIP" & md$sample_id == "A"] <- "training_label"
#' obj <- create_craftgrn_object(md, file.path(tempdir(), "craftgrn_ex"), base_dir = ex)
#' params <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 20)
#' cfg <- training_config(default_params = params, use_motif = FALSE)
#' m <- train_tfbs_model(obj, "CTCF", config = cfg, input = "ATAC", evaluate = FALSE)
#' evaluate_tfbs(obj, tfs = "CTCF", models = list(CTCF = m))
#' @export
evaluate_tfbs <- function(obj, tfs = NULL, models = NULL, cache = NULL, model_dir = NULL, random_tf = TRUE,
                          fasta = NULL, chip_top = 50000L) {
  .check_object(obj)
  md <- obj$metadata
  ev <- md[md$assay %in% .label_assays & md$role == "evaluation", , drop = FALSE]
  if (!nrow(ev)) stop("no evaluation rows (TF ChIP / CUT&Tag / CUT&RUN with role 'evaluation')", call. = FALSE)
  fa <- if (!is.null(fasta)) fasta else obj$fasta
  fa_obj <- if (!is.null(fa)) .fasta_open(fa)
  if (!is.null(models)) names(models) <- toupper(names(models))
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
      m <- models[[toupper(t)]]
      how <- "native"
      if (is.null(m)) {
        hit <- .resolve(obj$genome, t, sr$input)
        if (is.null(hit) || hit$entry$kind != "model") next
        m <- load_model(.fetch_model(hit$entry, cache, model_dir), genome = obj$genome)
        how <- if (hit$how == "partial") "partial" else "native"
      }
      s <- .score_model(m, sr, how)
      rec <- c(list(sample_id = sid, tf = t, input = sr$input,
                    model = if (is.null(m$card$source)) "shipped" else m$card$source),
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

#' Blend a local model with the shipped model of the same TF and input
#'
#' `binding_score` = 0.5 x percentile(local) + 0.5 x percentile(shipped).
#'
#' @param local A local model from [train_tfbs_model()].
#' @inheritParams download_models
#' @param model_dir Optional local copy of the model bundle.
#' @return A `craftgrn_tfbs_model` with `scoring = "combine"`.
#' @examples
#' \dontrun{
#' # needs the shipped hg38 CTCF ATAC model (downloads the hg38 model bundle, about 354 MB)
#' ex <- system.file("shared", "example", package = "craftgrn")
#' md <- utils::read.delim(file.path(ex, "metadata.tsv"), colClasses = "character")
#' md$role[md$assay == "TF_ChIP"] <- "training_label"
#' obj <- create_craftgrn_object(md, file.path(tempdir(), "craftgrn_ex"), base_dir = ex)
#' local <- train_tfbs_model(obj, "CTCF", config = training_config(use_motif = FALSE), input = "ATAC")
#' both <- combine_with_pretrained(local)
#' obj <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = both))
#' }
#' @export
combine_with_pretrained <- function(local, cache = NULL, model_dir = NULL) {
  r <- .registry(local$card$genome)
  hit <- r[toupper(r$tf) == toupper(local$card$tf) & r$input == local$card$input & r$kind == "model", , drop = FALSE]
  if (!nrow(hit))
    stop("no shipped ", local$card$input, " model for ", local$card$tf, " to combine with", call. = FALSE)
  shipped <- load_model(.fetch_model(hit[1L, ], cache, model_dir), genome = local$card$genome)
  card <- local$card
  card$scoring <- "combine"
  card$source <- "local + shipped (0.5 / 0.5 percentile blend)"
  card$shipped_model <- hit$archive[1L]
  .new_model(card, local$start_model, parts = list(local, shipped))
}

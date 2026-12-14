# Shipped model registry, model download / cache, model bundles (model.json card + LightGBM text models).

# Models ship as one uncompressed tar per genome holding the per-model .tar.gz archives (shared/models/bundles.tsv).
# .model_url is the Zenodo record (doi:10.5281/zenodo.25209877); CRAFTGRN_MODEL_URL replaces it ("{file}" is
# filled with the bundle name, otherwise "/<bundle name>" is appended); CRAFTGRN_MODEL_DIR points at a local bundle.
.model_url <- "https://zenodo.org/records/25209877/files/{file}?download=1"
.input_keys <- c("ATAC", "DNase", "H3K27ac", "ATAC+H3K27ac")
.kinds <- c(model = "per-TF model", fallback_motif_x_signal = "fallback: untrained motif x signal",
            fallback_motif = "fallback: motif alone (no model)")

.cache_dir <- function(path = NULL) {
  if (!is.null(path)) return(path)
  env <- Sys.getenv("CRAFTGRN_CACHE")
  if (nzchar(env)) return(env)
  tools::R_user_dir("craftgrn", "cache")
}

# binding_call cutoffs per target precision (held-out LOCO scores of the line's training rows; NA = not calibrated)
.cutoff_cols <- c("0.5" = "cutoff_p50", "0.6" = "cutoff_p60", "0.7" = "cutoff_p70")

.cutoff_col <- function(target_precision) {
  if (!is.numeric(target_precision) || length(target_precision) != 1L ||
      !any(abs(target_precision - as.numeric(names(.cutoff_cols))) < 1e-9))
    stop("target_precision must be one of 0.5, 0.6, 0.7", call. = FALSE)
  unname(.cutoff_cols[abs(target_precision - as.numeric(names(.cutoff_cols))) < 1e-9])
}

.reg_env <- new.env(parent = emptyenv())

.registry <- function(genome) {
  .check_genome(genome)
  if (is.null(.reg_env[[genome]])) {
    r <- utils::read.delim(.shared("models", paste0("registry_", genome, ".tsv")), colClasses = "character",
                           na.strings = character(), quote = "", comment.char = "")
    r$bytes <- as.numeric(r$bytes)
    r$prior_experiments <- as.numeric(r$prior_experiments)
    for (c in .cutoff_cols) r[[c]] <- suppressWarnings(as.numeric(r[[c]]))
    .reg_env[[genome]] <- r
  }
  .reg_env[[genome]]
}

# (TF, input) pairs that use AlphaGenome 2 when an API key is given (use = "default" or "fallback").
.alphagenome_lines <- function(genome) {
  .check_genome(genome)
  key <- paste0("ag2_", genome)
  if (is.null(.reg_env[[key]])) {
    r <- utils::read.delim(.shared("models", paste0("alphagenome_", genome, ".tsv")), colClasses = "character",
                           na.strings = character(), quote = "", comment.char = "")
    for (c in .cutoff_cols) r[[c]] <- suppressWarnings(as.numeric(r[[c]]))
    .reg_env[[key]] <- r
  }
  .reg_env[[key]]
}

#' List the ready-made models
#'
#' Shows, for each transcription factor (TF) and data type, which ready-made CraftGRN model will be used and how
#' it was built. Nothing is downloaded.
#'
#' @param genome `"hg38"` (human) or `"mm10"` (mouse).
#' @param input Show only one data type: `"ATAC"`, `"DNase"`, `"H3K27ac"` or `"ATAC+H3K27ac"`. Leave empty to show
#'   all.
#' @return A table with one row per TF and data type. The main columns:
#' * `tf`, `input`: the TF and the data type;
#' * `kind`: `"per-TF model"` (a model trained for this TF) or a `"fallback"` (no model; a simple score from the
#'   TF's DNA motif and the peak signal);
#' * `tier`: how much training data the model had: `A` = 3 or more cell types, `B` = 2, `C` = 1, `F` = fallback;
#' * `features`: what the model looks at (`f_atac` / `f_k27` = peak signal, `f_pwm` = known DNA motif, `f_dn` =
#'   motif learned from the data);
#' * `cutoff_p50`, `cutoff_p60`, `cutoff_p70`: the `binding_score` cutoffs that [predict_tfbs()] uses for
#'   `target_precision` 0.5, 0.6 and 0.7. `NA` means no cutoff; `cutoff_note` says why;
#' * also `scoring`, `motif_A` and `motif_K` (the motif used on ATAC / DNase and on H3K27ac), `motif_flags` (notes
#'   on the motif) and `bytes` (download size).
#' @examples
#' head(list_models("hg38", "ATAC"))
#' @export
list_models <- function(genome, input = NULL) {
  r <- .registry(genome)
  if (!is.null(input)) {
    if (!input %in% .input_keys) stop("input must be one of ", paste(.input_keys, collapse = ", "), call. = FALSE)
    r <- r[r$input == input, , drop = FALSE]
  }
  out <- r[c("tf", "input", "kind", "tier", "scoring", "features", "motif_A", "motif_K", "motif_flags",
              unname(.cutoff_cols), "cutoff_note", "bytes")]
  out$kind <- unname(.kinds[out$kind])
  rownames(out) <- NULL
  out
}

.archive_dir <- function(archive) sub("\\.tar\\.gz$", "", archive)

.sha256 <- function(path) digest::digest(file = path, algo = "sha256")

.unpack <- function(tgz, entry, cache) {
  got <- .sha256(tgz)
  if (!identical(got, entry$sha256))
    stop("checksum mismatch for ", entry$archive, ": expected ", entry$sha256, ", got ", got, call. = FALSE)
  d <- file.path(cache, "models", .archive_dir(entry$archive))
  dir.create(dirname(d), recursive = TRUE, showWarnings = FALSE)
  files <- utils::untar(tgz, list = TRUE)
  if (any(startsWith(files, "/") | grepl("(^|/)\\.\\.(/|$)", files))) stop("unsafe path in ", tgz, call. = FALSE)
  # unpack beside the target and move the finished folder into place: an interrupted unpack leaves no partial model
  tmp <- tempfile(tmpdir = dirname(d))
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  utils::untar(tgz, exdir = tmp)
  if (!file.exists(file.path(d, "model.json"))) {
    unlink(d, recursive = TRUE)
    if (!file.rename(file.path(tmp, basename(d)), d)) stop("could not move model into ", d, call. = FALSE)
  }
  d
}

# Folder of one model: a local bundle (`model_dir` / CRAFTGRN_MODEL_DIR) or the cache. Without a local bundle the
# genome's model bundle is downloaded once (when a model of that genome is first needed), checked and kept in the
# cache; each model is unpacked from it on first use and checked against its own SHA-256.
.fetch_model <- function(entry, cache = NULL, model_dir = NULL) {
  local <- if (!is.null(model_dir)) model_dir else Sys.getenv("CRAFTGRN_MODEL_DIR")
  if (nzchar(local)) {
    d <- file.path(local, .archive_dir(entry$archive))
    if (file.exists(file.path(d, "model.json"))) return(d)
    tgz <- file.path(local, entry$archive)
    if (!file.exists(tgz)) stop("model ", entry$archive, " not found under ", local, call. = FALSE)
    return(.unpack(tgz, entry, .cache_dir(cache)))
  }
  c <- .cache_dir(cache)
  d <- file.path(c, "models", .archive_dir(entry$archive))
  if (file.exists(file.path(d, "model.json"))) return(d)
  bundle <- .fetch_bundle(sub("/.*$", "", entry$archive), c)
  tmp <- tempfile(tmpdir = c)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  utils::untar(bundle, files = entry$archive, exdir = tmp)
  tgz <- file.path(tmp, entry$archive)
  if (!file.exists(tgz)) stop("model ", entry$archive, " is missing from ", bundle, call. = FALSE)
  .unpack(tgz, entry, c)
}

.bundles <- function() {
  utils::read.delim(.shared("models", "bundles.tsv"), colClasses = "character", na.strings = character())
}

.bundle_url <- function(name) {
  base <- Sys.getenv("CRAFTGRN_MODEL_URL", .model_url)
  if (grepl("{file}", base, fixed = TRUE)) gsub("{file}", name, base, fixed = TRUE)
  else paste0(sub("/+$", "", base), "/", name)
}

# The genome's model bundle in the cache, verified. A failed or interrupted download leaves no file behind: it is
# written to a .part file and renamed only after its SHA-256 matches, so a new call simply retries.
.fetch_bundle <- function(genome, cache, src = NULL) {
  b <- .bundles()
  row <- b[b$genome == genome, , drop = FALSE]
  if (!nrow(row)) stop("no model bundle is listed for genome ", genome, call. = FALSE)
  dst <- file.path(cache, "bundles", row$file[1])
  if (file.exists(dst)) return(dst)
  if (is.null(src)) src <- .bundle_url(row$file[1])
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  part <- paste0(dst, ".part")
  ok <- FALSE
  on.exit(if (!ok) unlink(part), add = TRUE)
  old <- options(timeout = max(3600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  utils::download.file(src, part, mode = "wb", quiet = TRUE)
  got <- .sha256(part)
  if (!identical(got, row$sha256[1]))
    stop("checksum mismatch for model bundle ", row$file[1], " (downloaded from ", src, "): expected ",
         row$sha256[1], ", got ", got, ". The download was deleted; run the call again to retry, or download the ",
         "bundle yourself, unpack it and set CRAFTGRN_MODEL_DIR to that folder", call. = FALSE)
  file.rename(part, dst)
  ok <- TRUE
  dst
}

#' Download ready-made models in advance
#'
#' [predict_tfbs()] downloads the models it needs by itself, so you rarely need this function. Use it to download
#' models before working offline. The first time, all models of a genome are downloaded at once (human about
#' 352 MB, mouse about 92 MB) and kept on your computer, so later calls are fast. Each file is checked after
#' download.
#'
#' To use model files you downloaded yourself, set the environment variable `CRAFTGRN_MODEL_DIR` to their folder.
#' The model files are shared under the CC BY 4.0 licence, separately from the package code.
#'
#' @inheritParams list_models
#' @param tfs Which TFs to get, for example `c("CTCF", "FOXA1")`. Leave empty to get all.
#' @param cache Folder to keep the models in. Leave empty to use the standard place on your computer (or the folder
#'   in the environment variable `CRAFTGRN_CACHE`).
#' @return The rows of [list_models()] for the models downloaded (returned invisibly).
#' @examples
#' \dontrun{
#' # downloads the hg38 model bundle (about 352 MB) once
#' download_models("hg38", tfs = c("CTCF", "FOXA1"), input = "ATAC")
#' }
#' @export
download_models <- function(genome, tfs = NULL, input = NULL, cache = NULL) {
  r <- .registry(genome)
  r <- r[r$kind == "model", , drop = FALSE]
  if (!is.null(tfs)) r <- r[toupper(r$tf) %in% toupper(tfs), , drop = FALSE]
  if (!is.null(input)) r <- r[r$input == input, , drop = FALSE]
  for (i in seq_len(nrow(r))) .fetch_model(r[i, ], cache)
  invisible(r)
}

.new_model <- function(card, start_model, prior_model = NULL, prior_table = NULL, motif = NULL, parts = NULL) {
  structure(list(card = card, start_model = start_model, prior_model = prior_model, prior_table = prior_table,
                 motif = motif, parts = parts), class = "craftgrn_tfbs_model")
}

#' @rdname load_model
#' @param x A model.
#' @param ... Not used.
#' @export
print.craftgrn_tfbs_model <- function(x, ...) {
  c <- x$card
  cat(sprintf("CraftGRN TFBS model: %s (%s), input %s, features %s, scoring %s, source %s\n", c$tf, c$genome,
              c$input, paste(unlist(c$features), collapse = " + "), c$scoring,
              if (is.null(c$source)) "shipped" else c$source))
  invisible(x)
}

.read_text <- function(path) readChar(path, file.size(path), useBytes = TRUE)

#' Open or save a model
#'
#' `save_model()` saves a model (for example one you trained with [train_tfbs_model()]) to a folder, so you can use
#' it again later. `load_model()` opens a saved model. Give the opened model to [predict_tfbs()] with
#' `models = list(TF = model)`.
#'
#' @param path The model's folder.
#' @param genome,input Optional checks: the genome (`"hg38"` or `"mm10"`) and data type (for example `"ATAC"`) you
#'   expect. `load_model()` stops with an error if the model was made for something else.
#' @return `load_model()`: the model. `save_model()`: the folder it was saved to (returned invisibly).
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' model <- load_model(file.path(example_dir, "models", "CTCF_ATAC"), genome = "hg38", input = "ATAC")
#' model
#' save_model(model, tempfile())
#' @export
load_model <- function(path, genome = NULL, input = NULL) {
  card <- jsonlite::read_json(file.path(path, "model.json"))
  if (!is.null(genome) && card$genome != genome)
    stop("model ", path, " is for ", card$genome, ", not ", genome, call. = FALSE)
  if (!is.null(input) && gsub(" + ", "+", card$input, fixed = TRUE) != input)
    stop("model ", path, " takes input ", card$input, ", not ", input, call. = FALSE)
  card$features <- as.character(unlist(card$features))
  card$prior_features <- as.character(unlist(card$prior_features))
  f <- function(x) file.path(path, x)
  pt <- if (file.exists(f("prior_table.tsv.gz"))) {
    t <- utils::read.delim(gzfile(f("prior_table.tsv.gz")), colClasses = "numeric")
    t[c("bin", "n_experiments")]
  }
  motif <- NULL
  for (nm in c("motif.jaspar", "denovo_motif.jaspar"))
    if (file.exists(f(nm))) motif <- lapply(.read_jaspar(readLines(f(nm))), function(m) m[c("id", "counts")])
  if (identical(card$source, "local") && length(card$motif_ids)) {
    ids <- vapply(motif, `[[`, "", "id")
    if (!setequal(ids, unlist(card$motif_ids)))
      stop("model ", path, ": motif file does not match the motif the model was trained with (",
           paste(unlist(card$motif_ids), collapse = ", "), ")", call. = FALSE)
  }
  prior <- if (file.exists(f("prior_model.txt"))) .read_text(f("prior_model.txt"))
  parts <- if (identical(card$scoring, "combine")) list(load_model(f("local")), load_model(f("shipped")))
  .new_model(card, .read_text(f("start_model.txt")), prior, pt, motif, parts)
}

#' @rdname load_model
#' @param model The model to save, for example from [train_tfbs_model()].
#' @export
save_model <- function(model, path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!is.null(model$parts)) {
    save_model(model$parts[[1L]], file.path(path, "local"))
    save_model(model$parts[[2L]], file.path(path, "shipped"))
  }
  card <- model$card
  card$features <- I(card$features)
  card$prior_features <- I(card$prior_features)
  jsonlite::write_json(card, file.path(path, "model.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA,
                       null = "null", na = "null")
  writeChar(model$start_model, file.path(path, "start_model.txt"), eos = NULL, useBytes = TRUE)
  if (!is.null(model$prior_model)) writeChar(model$prior_model, file.path(path, "prior_model.txt"), eos = NULL)
  if (!is.null(model$prior_table)) {
    con <- gzfile(file.path(path, "prior_table.tsv.gz"), "w")
    utils::write.table(format(model$prior_table, scientific = FALSE, trim = TRUE), con, sep = "\t",
                       quote = FALSE, row.names = FALSE)
    close(con)
  }
  if (!is.null(model$motif)) writeLines(.write_jaspar(model$motif, card$tf), file.path(path, "motif.jaspar"))
  invisible(path)
}

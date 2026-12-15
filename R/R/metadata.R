.schema <- function() jsonlite::read_json(.shared("metadata_schema.json"))

.read_metadata <- function(metadata, base_dir = NULL) {
  if (is.data.frame(metadata)) {
    md <- metadata
    base <- if (is.null(base_dir)) getwd() else base_dir
  } else {
    if (!file.exists(metadata)) stop("metadata file not found: ", metadata, call. = FALSE)
    sep <- if (grepl("\\.csv$", metadata, ignore.case = TRUE)) "," else "\t"
    md <- utils::read.table(metadata, sep = sep, header = TRUE, colClasses = "character", quote = "\"",
                            comment.char = "", na.strings = character(), check.names = FALSE)
    base <- dirname(normalizePath(metadata))
  }
  .validate_metadata(md, base)
}

# Data types a model row may be restricted to.
.model_inputs <- function() unlist(.schema()$module1$model_inputs)

# Data type a model row holds for, "" for every data type.
.model_input <- function(file_type) if (file_type %in% .model_inputs()) file_type else ""

# A model is a property of the TF and data type, not of one sample: two models for the same pair is an error.
.model_row_errors <- function(mr) {
  if (!nrow(mr)) return(character())
  key <- paste0(toupper(mr$tf), "|", vapply(mr$file_type, .model_input, ""))
  err <- character()
  for (k in unique(key)) {
    p <- unique(mr$path[key == k])
    if (length(p) > 1L) {
      ty <- sub("^[^|]*\\|", "", k)
      err <- c(err, sprintf(paste0("two model rows choose different models for %s (%s): '%s' and '%s'. A model is ",
                                   "chosen per TF and data type, not per sample"),
                            mr$tf[match(k, key)], if (nzchar(ty)) ty else "every data type", p[1L], p[2L]))
    }
  }
  sort(err)
}

.validate_metadata <- function(md, base) {
  sc <- .schema()$columns
  md[] <- lapply(md, function(x) trimws(as.character(x)))
  req <- names(sc)[vapply(sc, function(d) isTRUE(d$required), logical(1L))]
  miss <- setdiff(req, names(md))
  if (length(miss)) stop("metadata is missing required column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  for (c in names(sc)) {
    d <- sc[[c]]
    if (!c %in% names(md)) md[[c]] <- if (is.null(d$default)) rep("", nrow(md)) else rep(d$default, nrow(md))
    else if (!is.null(d$default)) md[[c]][md[[c]] == ""] <- d$default
  }
  err <- character()
  for (c in names(sc)) {
    v <- unlist(sc[[c]]$values)
    if (is.null(v)) next
    bad <- setdiff(unique(md[[c]]), c(v, if (!isTRUE(sc[[c]]$required)) ""))
    if (length(bad)) err <- c(err, sprintf("column '%s': unknown value(s) %s; allowed: %s", c,
                                           paste(sort(bad), collapse = ", "), paste(v, collapse = ", ")))
  }
  for (c in c("sample_id", "path")) if (any(md[[c]] == "")) err <- c(err, sprintf("column '%s' has empty values", c))
  if (length(unique(md$genome)) > 1L) err <- c(err, "one genome per object")
  lab <- unlist(.schema()$module1$label_assays)
  if (any(md$assay %in% c(lab, "model") & md$tf == "")) err <- c(err, "TF and model rows need a 'tf' value")
  mod <- md$assay == "model"
  ins <- .model_inputs()
  if (any(mod & !md$file_type %in% c("model", "", ins)))
    err <- c(err, paste0("a model row's file_type is 'model' (the choice holds for every data type) or the data ",
                         "type it holds for (", paste(ins, collapse = ", "), ")"))
  if (any(!mod & md$file_type %in% c("model", ins)))
    err <- c(err, paste0("file_type 'model' (or ", paste(ins, collapse = ", "),
                         ") goes with assay 'model' (and only there)"))
  err <- c(err, .model_row_errors(md[mod, , drop = FALSE]))
  if (length(err)) stop("invalid metadata:\n  ", paste(err, collapse = "\n  "), call. = FALSE)
  files <- !mod  # model rows name a model, not a file
  abs <- grepl("^(/|[A-Za-z]:[/\\\\]|~)", md$path)
  fix <- files & !abs
  md$path[fix] <- file.path(base, md$path[fix])
  md$path[files] <- normalizePath(md$path[files], mustWork = FALSE)
  absent <- md$path[files & !file.exists(md$path)]
  if (length(absent)) stop(length(absent), " file(s) listed in the metadata do not exist, e.g. ",
                           paste(utils::head(absent, 3L), collapse = ", "), call. = FALSE)
  rownames(md) <- NULL
  md
}

.read_peaks <- function(path, file_type, genome) {
  col <- switch(file_type, narrowPeak = 7L, bed = 5L,
                stop(path, ": Module 1 reads peak files (narrowPeak or bed), got file_type '", file_type, "'",
                     call. = FALSE))
  x <- utils::read.delim(path, header = FALSE, comment.char = "", quote = "", colClasses = "character")
  x <- x[!grepl("^(#|track|browser)", x[[1L]]), , drop = FALSE]
  if (!nrow(x)) stop(path, ": no peaks", call. = FALSE)
  if (ncol(x) < col) stop(path, ": ", file_type, " needs >= ", col, " tab-separated columns", call. = FALSE)
  d <- data.frame(chrom = .normalize_chrom(x[[1L]]), start = as.numeric(x[[2L]]), end = as.numeric(x[[3L]]),
                  signal = as.numeric(x[[col]]), stringsAsFactors = FALSE)
  if (anyNA(d$start) || anyNA(d$end) || anyNA(d$signal))
    stop(path, ": start / end / signal columns must be numeric", call. = FALSE)
  d <- d[d$end > d$start, , drop = FALSE]
  on <- mean(d$chrom %in% .chroms(genome))
  if (on < 0.5) stop(sprintf("%s: only %.0f%% of peaks are on %s chromosomes", path, 100 * on, genome), call. = FALSE)
  if (genome == "hg38" && .detect_hg19(d))
    stop(path, ": peak positions match hg19 TSSs, not hg38; lift the file over to hg38 first", call. = FALSE)
  rownames(d) <- NULL
  d
}

.input_assays <- c("ATAC", "DNase", "H3K27ac")
.label_assays <- c("TF_ChIP", "CUT&Tag", "CUT&RUN")

#' Create a CraftGRN object from a metadata table
#'
#' Every module starts from one metadata table with one row per file. Its columns are `sample_id`, `condition`,
#' `cell_type`, `replicate`, `genome`, `assay`, `tf`, `file_type`, `path` and `role`. The object holds the checked
#' table and a project folder for results.
#'
#' Module 1 uses three kinds of files:
#' * input peaks: ATAC, DNase or H3K27ac, role `input` (signal in `narrowPeak` column 7 or `bed` column 5);
#' * TF ChIP, CUT&Tag or CUT&RUN peaks, role `training_label` (training) or `evaluation`;
#' * an optional genome FASTA (assay `reference`, file_type `fasta`), needed for motif scores.
#'
#' @param metadata Metadata table: a TSV / CSV path or a data frame. Relative paths in a file refer to its folder.
#' @param output_dir Project folder to create.
#' @param base_dir Folder that relative paths in a data-frame `metadata` refer to (default: the working directory).
#' @return A `craftgrn` object.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' obj
#' @export
create_craftgrn_object <- function(metadata, output_dir, base_dir = NULL) {
  md <- .read_metadata(metadata, base_dir)
  genome <- .check_genome(md$genome[1L])
  ref <- md[md$assay == "reference" & md$file_type == "fasta", , drop = FALSE]
  if (nrow(ref) > 1L) stop("give at most one genome FASTA (assay 'reference', file_type 'fasta')", call. = FALSE)
  md <- md[md$assay != "reference", , drop = FALSE]
  rownames(md) <- NULL
  obj <- structure(list(metadata = md, project = output_dir, genome = genome,
                        fasta = if (nrow(ref)) ref$path else NULL, tfbs = NULL), class = "craftgrn")
  .save_object(obj)
  obj
}

#' Re-open a CraftGRN project
#'
#' @param project Project folder written by [create_craftgrn_object()].
#' @return A `craftgrn` object, with `tfbs` when predictions exist.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' obj <- load_craftgrn_object(obj$project)
#' obj$genome
#' @export
load_craftgrn_object <- function(project) {
  if (!file.exists(file.path(project, "craftgrn.json")))
    stop(project, " is not a CraftGRN project folder (no craftgrn.json)", call. = FALSE)
  info <- jsonlite::read_json(file.path(project, "craftgrn.json"))
  md <- utils::read.delim(file.path(project, "metadata.tsv"), colClasses = "character", na.strings = character(),
                          quote = "", comment.char = "", check.names = FALSE)
  f <- file.path(project, "tfbs_predictions.tsv.gz")
  tfbs <- if (file.exists(f)) {
    t <- utils::read.delim(gzfile(f), na.strings = c("NA", ""), quote = "", comment.char = "",
                           colClasses = c(sample_id = "character", tf = "character", chrom = "character",
                                          binding_call = "character", model = "character", input = "character"))
    t
  }
  structure(list(metadata = md, project = project, genome = info$genome, fasta = info$fasta, tfbs = tfbs),
            class = "craftgrn")
}

.check_object <- function(obj) {
  if (!inherits(obj, "craftgrn")) stop("expected a craftgrn object from create_craftgrn_object()", call. = FALSE)
  invisible(obj)
}

.save_object <- function(obj) {
  dir.create(obj$project, recursive = TRUE, showWarnings = FALSE)
  utils::write.table(obj$metadata, file.path(obj$project, "metadata.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  info <- list(craftgrn_version = as.character(utils::packageVersion("craftgrn")), genome = obj$genome,
               fasta = obj$fasta)
  jsonlite::write_json(info, file.path(obj$project, "craftgrn.json"), auto_unbox = TRUE, pretty = TRUE,
                       null = "null")
  if (!is.null(obj$tfbs)) {
    con <- gzfile(file.path(obj$project, "tfbs_predictions.tsv.gz"), "w")
    on.exit(close(con))
    t <- obj$tfbs
    # %.17g: round-trip precision, same text as the Python writer
    for (j in names(t)[vapply(t, is.double, logical(1))]) t[[j]] <- ifelse(is.na(t[[j]]), "", sprintf("%.17g", t[[j]]))
    utils::write.table(t, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  }
  invisible(obj$project)
}

#' Summarise a CraftGRN object
#'
#' Lists the samples, Module 1 inputs, ChIP files and FASTA, and which steps can run.
#'
#' @param object,x A `craftgrn` object.
#' @param ... Unused.
#' @return `summary()`: the summary lines (class `summary.craftgrn`). The `print()` methods return their argument
#'   invisibly.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' summary(obj)
#' @export
summary.craftgrn <- function(object, ...) {
  md <- object$metadata
  inp <- md[md$assay %in% .input_assays & md$role == "input", , drop = FALSE]
  lab <- md[md$assay %in% .label_assays, , drop = FALSE]
  tab <- table(inp$assay)
  out <- c(
    sprintf("CraftGRN object (%s), project %s", object$genome, object$project),
    sprintf("  samples: %d; cell types: %d; conditions: %d", length(unique(md$sample_id)),
            length(unique(md$cell_type)), length(unique(md$condition))),
    paste0("  Module 1 inputs: ", if (length(tab)) paste(names(tab), as.integer(tab), collapse = ", ") else "none"),
    sprintf("  TF ChIP / CUT&Tag / CUT&RUN files: %d (%d TFs; training %d, evaluation %d)", nrow(lab),
            length(unique(lab$tf)), sum(lab$role == "training_label"), sum(lab$role == "evaluation")),
    paste0("  genome FASTA: ", if (is.null(object$fasta)) "not given (needed for motif scores)" else object$fasta),
    sprintf("  can run: predict_tfbs %s; train_tfbs_model %s; evaluate_tfbs %s",
            if (nrow(inp)) "yes" else "no (no ATAC / DNase / H3K27ac peaks)",
            if (any(lab$role == "training_label") && nrow(inp)) "yes" else "no",
            if (any(lab$role == "evaluation")) "yes" else "no")
  )
  if (!is.null(object$tfbs))
    out <- c(out, sprintf("  TFBS predictions: %d rows, %d TFs", nrow(object$tfbs), length(unique(object$tfbs$tf))))
  structure(out, class = "summary.craftgrn")
}

#' @rdname summary.craftgrn
#' @export
print.summary.craftgrn <- function(x, ...) {
  cat(x, sep = "\n")
  invisible(x)
}

#' @rdname summary.craftgrn
#' @export
print.craftgrn <- function(x, ...) {
  print(summary(x))
  invisible(x)
}

.input_assays <- c("ATAC", "DNase", "H3K27ac")
.label_assays <- c("TF_ChIP", "CUT&Tag", "CUT&RUN")

#' Start a CraftGRN project from a metadata table
#'
#' CraftGRN starts every analysis from one table that lists your files, one row per file. This function checks
#' the table, finds the files and makes a project folder where results are saved. It returns a CraftGRN object
#' that you pass to the other functions.
#'
#' The table needs these columns: `sample_id`, `condition`, `cell_type`, `replicate`, `genome` (`hg38` or `mm10`),
#' `assay`, `tf`, `file_type`, `path` and `role`. Module 1 uses these rows:
#' * open-chromatin peaks of your samples (ATAC-seq, DNase-seq or H3K27ac), with `role = input`. The signal is read
#'   from column 7 of a `narrowPeak` file or column 5 of a `bed` file;
#' * optionally, peaks from ChIP-seq, CUT&Tag or CUT&RUN of a transcription factor (TF), to test models:
#'   `role = evaluation`. (To train your own models, list such peaks with `role = training_label` in a separate
#'   table for [train_local_tfbs_model()].);
#' * optionally the genome sequence as a FASTA file (`assay = reference`, `file_type = fasta`). It is needed to
#'   score the DNA motif of each TF;
#' * optionally, rows that choose the model of a TF: `assay = model`, `file_type = model`, `tf` = the TF and
#'   `path` = the model name, for example `GATA1_nutrient` (see [predict_tfbs()]). To choose a model for one data
#'   type only, put that data type in `file_type` (`ATAC`, `DNase`, `H3K27ac` or `ATAC+H3K27ac`) instead of `model`.
#'   A model is chosen per TF and data type, not per sample: the `sample_id` of a model row is ignored.
#'
#' @param metadata Your file table: the path of a TSV or CSV file, or a data frame already in R. File paths in the
#'   table may be relative to the table's own folder.
#' @param output_dir Folder for the project's results, for example `"my_project"`. It is created if needed.
#' @param base_dir Only used when `metadata` is a data frame: the folder that relative file paths start from.
#'   Leave empty to use the current working folder.
#' @return A CraftGRN object. Print it or call `summary()` to see what it holds and which steps can run.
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

#' Re-open a saved CraftGRN project
#'
#' Loads a project made earlier, so you can continue where you stopped.
#'
#' @param project The project folder, the same one you gave to [create_craftgrn_object()].
#' @return The CraftGRN object, including any predictions saved in the project (in `$tfbs`).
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
                                          binding_call = "character", model = "character", input = "character",
                                          source = "character", chosen_by = "character"))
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

#' Show what a CraftGRN object holds
#'
#' Lists the samples, the peak files, the TF ChIP files and the genome FASTA, and says which steps can run.
#'
#' @param object,x A CraftGRN object, made by [create_craftgrn_object()].
#' @param ... Not used.
#' @return `summary()` returns the summary as text lines. The `print()` methods show it and return their input
#'   unchanged.
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' summary(obj)
#' @export
summary.craftgrn <- function(object, ...) {
  md <- object$metadata[object$metadata$assay != "model", , drop = FALSE]  # model rows choose models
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
    sprintf("  can run: predict_tfbs %s; evaluate_tfbs %s",
            if (nrow(inp)) "yes" else "no (no ATAC / DNase / H3K27ac peaks)",
            if (any(lab$role == "evaluation")) "yes" else "no")
  )
  sc <- .supported_counts(object)
  out <- c(out,
           sprintf("  supported TFs: %d of %d for %s; see supported_tfs(obj)", sc$scored, sc$total,
                   if (length(sc$keys)) paste(sc$keys, collapse = " / ") else "no input"),
           sprintf("    %d with a ready-made model%s", sc$model,
                   if (sc$ag_more) sprintf("; %d more with an AlphaGenome key", sc$ag_more) else ""))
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

#' Save predictions as genome browser files
#'
#' Writes the predictions made by [predict_tfbs()] as BED or narrowPeak files, which genome browsers such as IGV
#' and the UCSC browser can open. You get one file per sample and TF, named `<sample>.<tf>.narrowPeak` (or `.bed`).
#' In each file, the name column holds the binding call (`bound`, `unbound`, or `.` when there is no call), and the
#' score column ranks the regions from 0 to 1000. A narrowPeak file also holds the `binding_score`.
#'
#' @param obj Your CraftGRN object, after [predict_tfbs()].
#' @param path Folder to write the files to. It is created if needed.
#' @param format File type: `"narrowPeak"` (default) or `"bed"`.
#' @param bound_only `FALSE` (default) writes every region. `TRUE` writes only regions called bound.
#' @return The paths of the files written (returned invisibly).
#' @examples
#' example_dir <- system.file("shared", "example", package = "craftgrn")
#' obj <- create_craftgrn_object(file.path(example_dir, "metadata.tsv"), tempfile())
#' model <- load_model(file.path(example_dir, "models", "CTCF_ATAC"))
#' obj <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = model), verbose = FALSE)
#' files <- export_tfbs(obj, tempfile())
#' basename(files)
#' @export
export_tfbs <- function(obj, path, format = c("narrowPeak", "bed"), bound_only = FALSE) {
  .check_object(obj)
  format <- match.arg(format)
  if (is.null(obj$tfbs)) stop("no predictions: run predict_tfbs() first", call. = FALSE)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  t <- obj$tfbs
  keys <- unique(t[c("sample_id", "tf")])
  keys <- keys[order(keys$sample_id, keys$tf, method = "radix"), , drop = FALSE]
  files <- character()
  for (i in seq_len(nrow(keys))) {
    d <- t[t$sample_id == keys$sample_id[i] & t$tf == keys$tf[i], , drop = FALSE]
    if (bound_only) d <- d[!is.na(d$binding_call) & d$binding_call == "bound", , drop = FALSE]
    d <- d[order(d$chrom, d$start, d$end, method = "radix"), , drop = FALSE]
    s <- d$binding_score
    # percentile among the regions with a score; regions without one (NA, e.g. no AlphaGenome value) get 0
    score <- if (length(s)) {
      r <- round(1000 * rank(s, ties.method = "average", na.last = "keep") / sum(!is.na(s)))
      pmin(pmax(ifelse(is.na(r), 0, r), 0), 1000)
    } else integer()
    name <- ifelse(is.na(d$binding_call), ".", d$binding_call)
    o <- data.frame(d$chrom, format(d$start, scientific = FALSE, trim = TRUE),
                    format(d$end, scientific = FALSE, trim = TRUE), name, as.integer(score), rep(".", nrow(d)))
    if (format == "narrowPeak") o <- cbind(o, ifelse(is.finite(s), sprintf("%.6g", s), "-1"), -1L, -1L, -1L)
    f <- file.path(path, paste0(keys$sample_id[i], ".", keys$tf[i], ".", format))
    utils::write.table(o, f, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    files <- c(files, f)
  }
  meta <- list(craftgrn_version = as.character(utils::packageVersion("craftgrn")), genome = obj$genome,
               format = format, bound_only = bound_only,
               columns = paste("signalValue (narrowPeak) = binding_score; score = within-file percentile x 1000;",
                               "name = binding_call ('.' when no cutoff)"),
               files = I(basename(files)), models = I(sort(unique(t$model), method = "radix")))
  jsonlite::write_json(meta, file.path(path, "tfbs_export.json"), auto_unbox = TRUE, pretty = TRUE)
  invisible(files)
}

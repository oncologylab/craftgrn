#' Write TFBS predictions as BED / narrowPeak files
#'
#' One file per sample and TF, `<sample>.<tf>.<bed|narrowPeak>`: name = `binding_call` (`.` without a cutoff),
#' score = within-file percentile x 1000, narrowPeak `signalValue` = `binding_score`; plus `tfbs_export.json`.
#'
#' @param obj A `craftgrn` object with predictions from [predict_tfbs()].
#' @param path Output folder.
#' @param format `"narrowPeak"` or `"bed"`.
#' @param bound_only Write only regions called bound.
#' @return The written file paths (invisibly).
#' @examples
#' ex <- system.file("shared", "example", package = "craftgrn")
#' md <- utils::read.delim(file.path(ex, "metadata.tsv"), colClasses = "character")
#' md$role[md$assay == "TF_ChIP" & md$sample_id == "A"] <- "training_label"
#' obj <- create_craftgrn_object(md, file.path(tempdir(), "craftgrn_ex"), base_dir = ex)
#' params <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 20)
#' cfg <- training_config(default_params = params, use_motif = FALSE)
#' m <- train_tfbs_model(obj, "CTCF", config = cfg, input = "ATAC", evaluate = FALSE)
#' obj <- predict_tfbs(obj, tfs = "CTCF", models = list(CTCF = m), verbose = FALSE)
#' files <- export_tfbs(obj, file.path(tempdir(), "craftgrn_export"))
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
    score <- if (length(s)) pmin(pmax(round(1000 * rank(s, ties.method = "average") / length(s)), 0), 1000) else
      integer()
    name <- ifelse(is.na(d$binding_call), ".", d$binding_call)
    o <- data.frame(d$chrom, format(d$start, scientific = FALSE, trim = TRUE),
                    format(d$end, scientific = FALSE, trim = TRUE), name, as.integer(score), rep(".", nrow(d)))
    if (format == "narrowPeak") o <- cbind(o, sprintf("%.6g", s), -1L, -1L, -1L)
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

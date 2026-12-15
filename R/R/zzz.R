# Ask once, when the package is attached in an interactive session, whether to download the ready-made models
# (same question and answers file as Python prompt.py). Never asks in scripts, R CMD check or tests, nor when
# CRAFTGRN_NO_PROMPT is set.

.prompt_labels <- c(hg38 = "human", mm10 = "mouse")

.prompt_file <- function() file.path(tools::R_user_dir("craftgrn", "data"), "download_prompt.tsv")

.prompt_interactive <- function() {
  interactive() && !nzchar(Sys.getenv("CRAFTGRN_NO_PROMPT")) && !nzchar(Sys.getenv("TESTTHAT")) &&
    !nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))
}

.prompt_answers <- function(p) {
  if (!file.exists(p)) return(character())
  l <- strsplit(readLines(p, warn = FALSE), "\t", fixed = TRUE)
  l <- Filter(function(x) length(x) >= 1L && nzchar(x[1L]), l)
  stats::setNames(vapply(l, function(x) if (length(x) > 1L) x[2L] else "", ""), vapply(l, `[[`, "", 1L))
}

# The load question; returns the answers given now (genome -> "yes" / "no").
.ask_download <- function(ask = readline, force = FALSE) {
  if (!force && !.prompt_interactive()) return(character())
  p <- .prompt_file()
  old <- .prompt_answers(p)
  b <- .bundles()
  new <- character()
  for (g in names(.prompt_labels)) {
    row <- b[b$genome == g, , drop = FALSE]
    if (g %in% names(old) || !nrow(row) || file.exists(file.path(.cache_dir(), "bundles", row$file[1L]))) next
    mb <- round(as.numeric(row$bytes[1L]) / 1e6)
    a <- tryCatch(ask(sprintf("Download the ready-made %s models (%d MB)? [y/N] ", .prompt_labels[[g]], mb)),
                  error = function(e) "", interrupt = function(e) "")
    new[[g]] <- if (tolower(trimws(a)) %in% c("y", "yes")) "yes" else "no"
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    cat(g, "\t", new[[g]], "\n", file = p, append = TRUE, sep = "")
    if (new[[g]] == "yes") {
      tryCatch({
        download_tfbs_models(g)
        packageStartupMessage(.prompt_labels[[g]], " models downloaded")
      }, error = function(e) {
        packageStartupMessage("download failed (", conditionMessage(e), "); predict_tfbs() will try again when it ",
                              "needs the models")
      })
    }
  }
  if (length(new))
    packageStartupMessage("You will not be asked again; predict_tfbs() downloads models when it needs them.")
  new
}

.onAttach <- function(libname, pkgname) {
  tryCatch(.ask_download(), error = function(e) NULL)
  invisible()
}

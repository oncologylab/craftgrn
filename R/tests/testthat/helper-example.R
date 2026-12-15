example_dir <- function() system.file("shared", "example", package = "craftgrn")

# Tests (and examples run by them) never touch the user's real model store; fresh_store() gives a test an empty one.
Sys.setenv(CRAFTGRN_MODEL_STORE = tempfile("craftgrn_store_"))
fresh_store <- function() {
  d <- tempfile("craftgrn_store_")
  Sys.setenv(CRAFTGRN_MODEL_STORE = d)
  d
}
stored_model <- function(name, genome = "hg38") file.path(Sys.getenv("CRAFTGRN_MODEL_STORE"), genome, name)

toy_fasta <- local({
  path <- NULL
  function() {
    if (is.null(path)) {
      path <<- tempfile(fileext = ".fa")
      set.seed(7)
      lines <- character()
      for (chr in c("chr1", "chr2", "chr3")) {
        s <- paste(sample(c("A", "C", "G", "T"), 1e6, replace = TRUE), collapse = "")
        lines <- c(lines, paste0(">", chr), substring(s, seq(1, 1e6, 60), pmin(seq(60, 1e6 + 59, 60), 1e6)))
      }
      writeLines(lines, path)
    }
    path
  }
})

training_metadata <- function(dir = tempfile()) {
  dir.create(dir, showWarnings = FALSE)
  ex <- example_dir()
  md <- utils::read.delim(file.path(ex, "metadata_training.tsv"), colClasses = "character", na.strings = character())
  file.copy(file.path(ex, md$path), dir)
  md$role[md$assay == "TF_ChIP"] <- "training_label"
  md <- rbind(md, data.frame(sample_id = "ref", condition = "", cell_type = "", replicate = "", genome = "hg38",
                             assay = "reference", tf = "", file_type = "fasta", path = toy_fasta(), role = "input"))
  out <- file.path(dir, "metadata.tsv")
  utils::write.table(md, out, sep = "\t", quote = FALSE, row.names = FALSE)
  out
}

small_config <- function() training_config(grid = list(list(num_leaves = 7, learning_rate = 0.1, n_estimators = 30)))
multi_config <- function() {
  p <- list(num_leaves = 7, learning_rate = 0.1, n_estimators = 30)
  training_config(grid = list(p), default_params = p, use_motif = FALSE)
}

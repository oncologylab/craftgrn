# Your model store: one folder per user that keeps the models you trained, by name (same layout as Python
# store.py). Layout: <store>/<genome>/<TF>_<name>/ with model.json, start_model.txt, held_out.tsv and checks.tsv.
# The store is the folder in CRAFTGRN_MODEL_STORE, else tools::R_user_dir("craftgrn", "data")/models (Python uses
# the same folder, so R and Python share one store).

.reserved_names <- c("craftgrn", "alphagenome", "fallback")

.store_dir <- function() {
  env <- Sys.getenv("CRAFTGRN_MODEL_STORE")
  if (nzchar(env)) env else file.path(tools::R_user_dir("craftgrn", "data"), "models")
}

.check_name <- function(name) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", name))
    stop("name must be a short word of letters, digits, '.', '-' or '_' (for example 'nutrient'), got '",
         paste(name, collapse = " "), "'", call. = FALSE)
  if (tolower(name) %in% .reserved_names)
    stop("name '", name, "' is kept for CraftGRN's own models; choose another name", call. = FALSE)
  name
}

.full_name <- function(tf, name) paste0(tf, "_", name)

# Folders of the stored models of one genome, named by model name (sorted).
.stored <- function(genome) {
  d <- file.path(.store_dir(), .check_genome(genome))
  if (!dir.exists(d)) return(stats::setNames(character(), character()))
  subs <- list.dirs(d, recursive = FALSE, full.names = TRUE)
  subs <- subs[file.exists(file.path(subs, "model.json"))]
  subs <- subs[order(basename(subs), method = "radix")]
  stats::setNames(subs, basename(subs))
}

.stored_cards <- function(genome) {
  s <- .stored(genome)
  stats::setNames(lapply(s, function(p) jsonlite::read_json(file.path(p, "model.json"))), names(s))
}

.store_find <- function(genome, name) {
  s <- .stored(genome)
  hit <- s[toupper(names(s)) == toupper(name)]
  if (length(hit)) hit[[1L]] else NULL
}

# Save a model folder into the store in one step (write to a temporary folder, then move it into place).
# `save` is a function that writes the model files into a given folder.
.store_write <- function(save, genome, full, overwrite) {
  d <- file.path(.store_dir(), .check_genome(genome))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  dst <- file.path(d, full)
  old <- .store_find(genome, full)
  if (!is.null(old) && !overwrite)
    stop("a model named ", basename(old), " already exists; choose another name or set overwrite = TRUE",
         call. = FALSE)
  tmp <- tempfile(pattern = ".tmp_", tmpdir = d)
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  save(tmp)
  if (!is.null(old)) unlink(old, recursive = TRUE)
  if (!file.rename(tmp, dst)) stop("could not move the model into ", dst, call. = FALSE)
  dst
}

#' Delete one of your models
#'
#' Deletes a model you trained with [train_local_tfbs_model()] from your model store. The ready-made CraftGRN
#' models cannot be deleted. [list_tfbs_models()] shows the names of your models.
#'
#' @param name The model's name, as [list_tfbs_models()] shows it: the TF and the name you gave when training, for
#'   example `"GATA1_nutrient"`.
#' @param genome `"hg38"` (human) or `"mm10"` (mouse). Needed only when both genomes have a model with this name.
#'   Leave empty to look in both.
#' @return The folder that was deleted (invisibly).
#' @examples
#' \dontrun{
#' remove_tfbs_model("GATA1_nutrient")
#' }
#' @export
remove_tfbs_model <- function(name, genome = NULL) {
  if (tolower(name) %in% .reserved_names) stop("'", name, "' is a ready-made model and cannot be deleted", call. = FALSE)
  genomes <- if (!is.null(genome)) .check_genome(genome) else c("hg38", "mm10")
  hits <- unlist(lapply(genomes, .store_find, name = name))
  if (!length(hits))
    stop("no model named ", name, " in your model store (", .store_dir(), "); see list_tfbs_models()", call. = FALSE)
  if (length(hits) > 1L)
    stop("both genomes have a model named ", name, "; give genome = \"hg38\" or genome = \"mm10\"", call. = FALSE)
  unlink(hits[[1L]], recursive = TRUE)
  invisible(hits[[1L]])
}

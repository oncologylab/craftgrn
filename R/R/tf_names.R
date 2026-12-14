# The built-in list of TFs CraftGRN supports (ready-made models, motif fallbacks, AlphaGenome 2 lines), their other
# names (aliases, previous symbols), and checking TF names against it. Same rules in Python (core/tf_names.py).

.aliases <- function(genome) {
  key <- paste0("aliases_", genome)
  if (is.null(.reg_env[[key]]))
    .reg_env[[key]] <- utils::read.delim(.shared("models", paste0("aliases_", genome, ".tsv")),
                                         colClasses = "character", na.strings = character(), quote = "",
                                         comment.char = "")
  .reg_env[[key]]
}

.tf_list <- function(genome) {
  key <- paste0("tf_list_", genome)
  if (is.null(.reg_env[[key]])) .reg_env[[key]] <- toupper(readLines(.shared("models", paste0(key, ".txt"))))
  .reg_env[[key]]
}

# Upper-case name -> official spelling of each supported TF on the CraftGRN TF list (mouse: the MGI spelling when the files have both, e.g. Ahr and AHR).
.official <- function(genome) {
  key <- paste0("official_", genome)
  if (is.null(.reg_env[[key]])) {
    n <- sort(unique(c(.registry(genome)$tf, .alphagenome_lines(genome)$tf)), method = "radix")
    n <- n[toupper(n) %in% .tf_list(genome)]
    out <- character()
    for (x in n) {
      k <- toupper(x)
      if (is.na(out[k]) || (out[k] == toupper(out[k]) && x != toupper(x))) out[k] <- x
    }
    .reg_env[[key]] <- out
  }
  .reg_env[[key]]
}

.join <- function(x) if (length(x)) paste(x, collapse = ";") else ""

#' List the TFs CraftGRN supports
#'
#' The built-in list of transcription factors (TFs) that [predict_tfbs()] can score for a genome, with the data
#' types that have a ready-made model and the TF's other names. Only TFs on the CraftGRN TF list are included
#' (about 1,600 human TFs with a DNA-binding domain, from HGNC; mouse = their orthologs). Nothing is downloaded.
#'
#' @param x A CraftGRN object (its genome is used), or `"hg38"` (human) or `"mm10"` (mouse).
#' @param input Show only TFs with a ready-made model or fallback for one data type: `"ATAC"`, `"DNase"`,
#'   `"H3K27ac"` or `"ATAC+H3K27ac"`. Leave empty to show all.
#' @return A table with one row per TF:
#' * `tf`: the official name (HGNC for human, MGI for mouse);
#' * `aliases`: other names you can use, such as old symbols, separated by `;`;
#' * `source`: what scores the TF without an AlphaGenome key: `"model"` (a ready-made model for at least one data
#'   type), `"fallback"` (only a simple score from the TF's DNA motif and the peak signal) or `"alphagenome"` (only
#'   AlphaGenome 2, which needs an API key);
#' * `model_inputs`: data types with a ready-made model;
#' * `fallback_inputs`: data types scored by the motif fallback;
#' * `alphagenome_default`: data types where AlphaGenome 2 is used instead of the model when you give a key
#'   (it scored better in tests);
#' * `alphagenome_fallback`: data types where AlphaGenome 2 scores the TF when you give a key and there is no
#'   model;
#' * `training_tier`: how much training data the best model had: 1 = 3 or more cell types, 2 = 2, 3 = 1,
#'   4 = no model;
#' * `performance_tier`: how well the best model found the TF's own binding sites on data it was not trained on
#'   (median TF-specific AUPRC): 1 = 0.65 or more and better than a random TF, 2 = 0.55 to 0.65, 3 = below 0.55;
#'   `NA` = not tested.
#' @examples
#' tfs <- supported_tfs("hg38")
#' nrow(tfs)
#' tfs[tfs$tf == "BMAL1", ]
#' @export
supported_tfs <- function(x, input = NULL) {
  genome <- if (inherits(x, "craftgrn")) x$genome else .check_genome(x)
  if (!is.null(input) && !input %in% .input_keys)
    stop("input must be one of ", paste(.input_keys, collapse = ", "), call. = FALSE)
  key <- paste0("supported_", genome)
  if (is.null(.reg_env[[key]])) .reg_env[[key]] <- .build_supported(genome)
  out <- .reg_env[[key]]
  if (!is.null(input))
    out <- out[vapply(strsplit(paste(out$model_inputs, out$fallback_inputs, sep = ";"), ";", fixed = TRUE),
                      function(v) input %in% v, logical(1)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.build_supported <- function(genome) {
  off <- .official(genome)
  reg <- .registry(genome)
  ag <- .alphagenome_lines(genome)
  ho <- utils::read.delim(.shared("models", paste0("heldout_", genome, ".tsv")), colClasses = "character",
                          na.strings = character(), quote = "", comment.char = "")
  al <- .aliases(genome)
  ord <- function(v) .input_keys[.input_keys %in% v]
  k <- names(off)
  pick <- function(t, col, keep) split(t[[col]][keep], toupper(t$tf[keep]))
  mod <- pick(reg, "input", reg$kind == "model")
  fb <- pick(reg, "input", reg$kind != "model")
  tier <- pick(reg, "tier", reg$kind == "model")
  agd <- pick(ag, "input", ag$use == "default")
  agf <- pick(ag, "input", ag$use == "fallback")
  perf <- pick(ho, "performance_tier", nzchar(ho$performance_tier))
  als <- split(al$alias, toupper(al$tf))
  get <- function(l, x) if (is.null(l[[x]])) character() else l[[x]]
  tiers <- c(A = 1L, B = 2L, C = 3L)
  out <- data.frame(
    tf = unname(off),
    aliases = vapply(k, function(x) .join(sort(unique(get(als, x)), method = "radix")), ""),
    source = vapply(k, function(x) if (length(get(mod, x))) "model" else if (length(get(fb, x))) "fallback" else
      "alphagenome", ""),
    model_inputs = vapply(k, function(x) .join(ord(get(mod, x))), ""),
    fallback_inputs = vapply(k, function(x) .join(ord(setdiff(get(fb, x), get(mod, x)))), ""),
    alphagenome_default = vapply(k, function(x) .join(ord(get(agd, x))), ""),
    alphagenome_fallback = vapply(k, function(x) .join(ord(get(agf, x))), ""),
    training_tier = vapply(k, function(x) {
      t <- tiers[get(tier, x)]
      if (any(!is.na(t))) min(t, na.rm = TRUE) else 4L
    }, 1L),
    performance_tier = vapply(k, function(x) {
      p <- suppressWarnings(as.integer(get(perf, x)))
      if (any(!is.na(p))) min(p, na.rm = TRUE) else NA_integer_
    }, 1L),
    stringsAsFactors = FALSE
  )
  out[order(toupper(out$tf), method = "radix"), , drop = FALSE]
}

# Edit distance with swaps of two neighbouring letters (optimal string alignment), case-insensitive; same in Python.
.lev <- function(a, b) {
  a <- strsplit(toupper(a), "")[[1L]]
  b <- strsplit(toupper(b), "")[[1L]]
  n <- length(a)
  m <- length(b)
  d <- matrix(0, n + 1L, m + 1L)
  d[, 1L] <- 0:n
  d[1L, ] <- 0:m
  for (i in seq_len(n)) for (j in seq_len(m)) {
    d[i + 1L, j + 1L] <- min(d[i, j + 1L] + 1, d[i + 1L, j] + 1, d[i, j] + (a[i] != b[j]))
    if (i > 1L && j > 1L && a[i] == b[j - 1L] && a[i - 1L] == b[j])
      d[i + 1L, j + 1L] <- min(d[i + 1L, j + 1L], d[i - 1L, j - 1L] + 1)
  }
  d[n + 1L, m + 1L]
}

# Up to 3 supported names within edit distance 2, closest first, official names before aliases (shown as
# "alias (= TF)") at the same distance.
.close_matches <- function(name, genome) {
  off <- .official(genome)
  al <- .aliases(genome)
  cand <- c(unname(off), al$alias)
  show <- c(unname(off), paste0(al$alias, " (= ", al$tf, ")"))
  is_alias <- c(rep(0L, length(off)), rep(1L, nrow(al)))
  near <- abs(nchar(cand) - nchar(name)) <= 2L
  d <- rep(Inf, length(cand))
  d[near] <- vapply(cand[near], .lev, 1, b = name)
  keep <- which(d <= 2)
  keep <- keep[order(d[keep], is_alias[keep], toupper(show[keep]), method = "radix")]
  s <- unique(show[keep])
  s[seq_len(min(3L, length(s)))]
}

# Check TF names against the built-in list. Official names (any case) and aliases become the official name; an
# alias of several TFs or an unknown name stops with a message (unknown = "error"), or is kept as given with a
# message (unknown = "keep"). `extra` = names that are always accepted as given (e.g. your own models).
.check_tf_names <- function(tfs, genome, extra = character(), unknown = c("error", "keep"), verbose = TRUE) {
  unknown <- match.arg(unknown)
  off <- .official(genome)
  al <- .aliases(genome)
  out <- character(length(tfs))
  bad <- character()
  for (i in seq_along(tfs)) {
    x <- tfs[i]
    if (toupper(x) %in% toupper(extra)) {
      out[i] <- x
      next
    }
    o <- off[toupper(x)]
    if (!is.na(o)) {
      out[i] <- unname(o)
      next
    }
    hit <- unique(al$tf[toupper(al$alias) == toupper(x)])
    if (length(hit) == 1L) {
      if (verbose) message(x, " is another name of ", hit, "; using ", hit)
      out[i] <- hit
      next
    }
    why <- if (length(hit) > 1L) paste0(x, " is another name of several TFs (", paste(hit, collapse = ", "),
                                        "); give one of them") else {
      cm <- .close_matches(x, genome)
      paste0(x, " is not in the CraftGRN TF list for ", genome,
             if (length(cm)) paste0("; did you mean ", paste(cm, collapse = ", "), "?") else ".",
             " See supported_tfs(\"", genome, "\").")
    }
    if (unknown == "error") bad <- c(bad, why) else {
      if (verbose) message(why)
      out[i] <- x
    }
  }
  if (length(bad)) stop(paste(bad, collapse = "\n"), call. = FALSE)
  out
}

# Data types (input keys) of the object's samples, and how many listed TFs can be scored on them.
.supported_counts <- function(obj) {
  md <- obj$metadata
  ins <- md[md$assay %in% .input_assays & md$role == "input", , drop = FALSE]
  keys <- unique(vapply(split(ins$assay, ins$sample_id), .input_key, ""))
  keys <- .input_keys[.input_keys %in% keys]
  s <- supported_tfs(obj)
  alts <- list(ATAC = "ATAC", DNase = c("DNase", "ATAC"), H3K27ac = "H3K27ac",
               "ATAC+H3K27ac" = c("ATAC+H3K27ac", "ATAC", "H3K27ac"))
  ok <- function(col, want) vapply(strsplit(col, ";", fixed = TRUE), function(v) any(v %in% want), logical(1))
  want <- unique(unlist(alts[keys]))
  own <- ok(paste(s$model_inputs, s$fallback_inputs, sep = ";"), want)
  ag <- ok(paste(s$alphagenome_default, s$alphagenome_fallback, sep = ";"), keys)
  list(keys = keys, total = nrow(s), scored = sum(own), model = sum(own & ok(s$model_inputs, want)),
       ag_more = sum(ag & !own))
}

# Metadata TF label used for training `tf`: the same name (any case), else a label that is another name of the
# same TF (e.g. ARNTL in the metadata, BMAL1 asked). Stops with the TFs that have training ChIP when none fits.
.label_name <- function(md, tf, genome) {
  labs <- unique(md$tf[md$assay %in% .label_assays & md$role == "training_label"])
  if (toupper(tf) %in% toupper(labs)) return(tf)
  want <- .check_tf_names(tf, genome, unknown = "keep", verbose = FALSE)
  off <- if (length(labs)) .check_tf_names(labs, genome, unknown = "keep", verbose = FALSE) else character()
  hit <- labs[toupper(off) == toupper(want)]
  if (length(hit)) {
    message(tf, " is another name of ", hit[1L], " in your metadata; using ", hit[1L])
    return(hit[1L])
  }
  stop("no ", tf, " ChIP / CUT&Tag / CUT&RUN files with role 'training_label'",
       if (length(labs)) paste0("; TFs with training files: ", paste(sort(labs, method = "radix"), collapse = ", ")),
       call. = FALSE)
}

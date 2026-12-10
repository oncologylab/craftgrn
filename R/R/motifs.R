# Motif score: max PWM log2-odds over both strands and all positions of a region (see scan_many_cpp).

.log_odds <- function(counts) {
  counts <- as.matrix(counts)
  if (ncol(counts) != 4L) stop("a motif matrix must have 4 columns (A, C, G, T)", call. = FALSE)
  log2(((counts + 0.2) / (rowSums(counts) + 0.8)) / 0.25)
}

# JASPAR count format -> list of list(id, tf, counts = positions x 4 matrix).
.read_jaspar <- function(lines) {
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  head <- which(startsWith(lines, ">"))
  lapply(seq_along(head), function(i) {
    h <- strsplit(substring(lines[head[i]], 2L), "[ \t]+")[[1L]]
    rows <- lines[head[i] + 1:4]
    v <- lapply(rows, function(r) as.numeric(strsplit(trimws(sub(".*\\[(.*)\\].*", "\\1", r)), "[ \t]+")[[1L]]))
    list(id = h[1L], tf = h[length(h)], counts = do.call(cbind, v))
  })
}

.write_jaspar <- function(mats, tf) {
  unlist(lapply(mats, function(m) {
    c(paste0(">", m$id, "\t", tf),
      vapply(1:4, function(j) paste0(c("A", "C", "G", "T")[j], " [ ",
                                     paste(format(m$counts[, j], digits = 17, trim = TRUE), collapse = " "), " ]"),
             character(1L)))
  }))
}

.lib_env <- new.env(parent = emptyenv())

# Built-in motifs of a genome: TF -> list of list(id, counts).
.motif_library <- function(genome) {
  if (is.null(.lib_env[[genome]])) {
    m <- .read_jaspar(readLines(.shared("motifs", paste0(genome, ".jaspar"))))
    tfs <- vapply(m, `[[`, "", "tf")
    .lib_env[[genome]] <- split(lapply(m, function(x) x[c("id", "counts")]), factor(tfs, levels = unique(tfs)))
  }
  .lib_env[[genome]]
}

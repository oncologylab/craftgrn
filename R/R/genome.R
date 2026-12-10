.genomes <- c("hg38", "mm10")

.chroms <- function(genome) {
  n <- switch(genome, hg38 = 22L, mm10 = 19L, stop("genome must be hg38 or mm10", call. = FALSE))
  c(paste0("chr", seq_len(n)), "chrX")
}

# TF site prior chromosome index: chr1..chr22, chrX, chrY -> 0..23 (both genomes).
.prior_chrom_index <- function(chrom) {
  match(chrom, c(paste0("chr", 1:22), "chrX", "chrY")) - 1L
}

.check_genome <- function(genome) {
  if (!is.character(genome) || length(genome) != 1L || !genome %in% .genomes) {
    stop("genome must be one of ", paste(.genomes, collapse = ", "), call. = FALSE)
  }
  genome
}

.normalize_chrom <- function(x) {
  x <- as.character(x)
  bare <- !startsWith(x, "chr")
  x[bare] <- paste0("chr", sub("^MT$", "M", x[bare]))
  x
}

.shared <- function(...) {
  p <- system.file("shared", ..., package = "craftgrn")
  if (!nzchar(p)) stop("craftgrn data file missing: ", file.path(...), call. = FALSE)
  p
}

# Indexed FASTA access (uncompressed FASTA; .fai built next to the file or in the session temp folder).
.fasta_open <- function(path) {
  if (!file.exists(path)) stop("FASTA file not found: ", path, call. = FALSE)
  if (grepl("\\.gz$", path)) stop("compressed FASTA is not supported, decompress it first: ", path, call. = FALSE)
  fai <- paste0(path, ".fai")
  if (!file.exists(fai)) {
    fai <- file.path(tempdir(), paste0(basename(path), ".fai"))
    if (!file.exists(fai)) .build_fai(path, fai)
  }
  idx <- utils::read.delim(fai, header = FALSE, colClasses = c("character", rep("numeric", 4L))[seq_len(5L)],
                           quote = "", comment.char = "")[, 1:5]
  names(idx) <- c("name", "length", "offset", "lbases", "lbytes")
  list(path = path, index = idx)
}

.build_fai <- function(path, fai) {
  con <- file(path, "rb")
  on.exit(close(con))
  out <- character()
  pos <- 0
  name <- NULL
  repeat {
    lines <- readLines(con, n = 100000L, warn = FALSE)
    if (!length(lines)) break
    for (ln in lines) {
      nb <- nchar(ln, type = "bytes") + 1
      if (startsWith(ln, ">")) {
        if (!is.null(name)) out <- c(out, paste(name, len, off, lb, lby, sep = "\t"))
        name <- strsplit(substring(ln, 2L), "[ \t]")[[1L]][1L]
        len <- 0; lb <- 0; lby <- 0; off <- pos + nb
      } else {
        n <- nchar(sub("\r$", "", ln), type = "bytes")
        if (lb == 0) { lb <- n; lby <- nb }
        len <- len + n
      }
      pos <- pos + nb
    }
  }
  if (!is.null(name)) out <- c(out, paste(name, len, off, lb, lby, sep = "\t"))
  writeLines(out, fai)
}

# Sequences of regions (0-based, half-open), clipped to the chromosome; "" for unknown chromosomes.
.fasta_fetch <- function(fa, chrom, start, end) {
  ix <- fa$index
  j <- match(chrom, ix$name) - 1L
  fasta_fetch_cpp(fa$path, j, ix$length, ix$offset, ix$lbases, ix$lbytes, as.numeric(start), as.numeric(end))
}

.tss_hit_share <- function(peaks, build) {
  t <- utils::read.delim(gzfile(.shared("genome", paste0("tss_bins_", build, ".tsv.gz"))))
  keys <- paste(t$chrom, t$bin)
  mid <- as.integer(((peaks$start + peaks$end) %/% 2) %/% 1000)
  hit <- paste(peaks$chrom, mid - 1) %in% keys | paste(peaks$chrom, mid) %in% keys |
    paste(peaks$chrom, mid + 1) %in% keys
  if (length(hit)) mean(hit) else 0
}

.detect_hg19 <- function(peaks) {
  if (nrow(peaks) < 500L) return(FALSE)
  a <- .tss_hit_share(peaks, "hg38"); b <- .tss_hit_share(peaks, "hg19")
  b > 2 * a && b >= 0.01
}

# Per-sample region sets and model features (within-sample percentile ranks).
# ATAC / DNase = union of the sample's peak files (per file max, summed over files); H3K27ac = union (max);
# ATAC + H3K27ac = the two unions merged (bedtools merge -d 0; ATAC summed, H3K27ac max, absent = 0; motif score =
# max over the merged parts). f_atac / f_k27 = pct(signal); f_pwm / f_dn = pct(motif max log-odds); f_prior = TF prior.

.pct <- function(x) rank(x, ties.method = "average") / max(length(x), 1L)

.input_key <- function(assays) {
  open <- if ("ATAC" %in% assays) "ATAC" else if ("DNase" %in% assays) "DNase" else ""
  if (open == "ATAC" && "H3K27ac" %in% assays) return("ATAC+H3K27ac")
  if (nzchar(open)) return(open)
  if ("H3K27ac" %in% assays) return("H3K27ac")
  stop("a sample needs ATAC, DNase or H3K27ac peaks", call. = FALSE)
}

.union <- function(files, genome, agg) {
  peaks <- Map(.read_peaks, files$path, files$file_type, MoreArgs = list(genome = genome))
  .peak_union(unname(peaks), .chroms(genome), agg)
}

# Region set of one sample (input chosen from its peak files unless given); an environment caches motif scores.
.sample_regions <- function(md, sample_id, genome, fasta, input = NULL) {
  s <- md[md$sample_id == sample_id & md$role == "input" & md$assay %in% c("ATAC", "DNase", "H3K27ac") &
            md$file_type %in% c("narrowPeak", "bed"), , drop = FALSE]
  key <- if (is.null(input)) .input_key(s$assay) else input
  open_assay <- if (key == "DNase" || (!"ATAC" %in% s$assay && key != "H3K27ac")) "DNase" else "ATAC"
  af <- s[s$assay == open_assay, , drop = FALSE]
  kf <- s[s$assay == "H3K27ac", , drop = FALSE]
  need_a <- key %in% c("ATAC", "DNase", "ATAC+H3K27ac")
  need_k <- key %in% c("H3K27ac", "ATAC+H3K27ac")
  if ((need_a && !nrow(af)) || (need_k && !nrow(kf)))
    stop("sample ", sample_id, ": input ", key, " needs peak files that the metadata does not list", call. = FALSE)
  a <- if (need_a) .union(af, genome, "sum")
  k <- if (need_k) .union(kf, genome, "max")
  sr <- new.env(parent = emptyenv())
  sr$sample_id <- sample_id; sr$input <- key; sr$fasta <- fasta; sr$pwm <- list()
  cols <- c("chrom", "start", "end")
  if (!is.null(a) && !is.null(k)) {
    m <- .merge_ids(rbind(a[cols], k[cols]))
    ra <- m$rid[seq_len(nrow(a))]; rk <- m$rid[nrow(a) + seq_len(nrow(k))]
    n <- nrow(m$regions)
    sr$regions <- m$regions
    sr$atac <- .reduce_by(ra, n, a$signal, "sum", 0)
    sr$k27 <- .reduce_by(rk, n, k$signal, "max", 0)
    sr$parts <- list(list(regions = a[cols], ix = ra, unit = "A"), list(regions = k[cols], ix = rk, unit = "K"))
  } else {
    u <- if (is.null(a)) k else a
    sr$regions <- u[cols]
    sr$atac <- if (!is.null(a)) u$signal
    sr$k27 <- if (!is.null(k)) u$signal
    sr$parts <- list(list(regions = u[cols], ix = seq_len(nrow(u)), unit = if (is.null(a)) "K" else "A"))
  }
  sr
}

# A motif spec is a named list unit -> list of count matrices: "A" (ATAC / DNase part), "K" (H3K27ac part) or
# "*" (any part without its own entry). An unnamed list of matrices applies to every part.
.as_spec <- function(spec) if (is.null(names(spec))) list("*" = spec) else spec

# Motif cache keys ending in .denovo_key are de novo motifs, scanned with block sums as in training (see pwm.cpp).
.denovo_key <- "|scan=denovo"
.denovo_block <- 5L

.part_spec <- function(spec, unit) {
  m <- spec[[unit]]
  if (is.null(m)) spec[["*"]] else m
}

# Scan the motifs of many keys in one threaded pass per part; region sequences are read once per sample.
.motif_prefetch <- function(sr, requests, threads = 1L) {
  todo <- requests[setdiff(names(requests), names(sr$pwm))]
  if (!length(todo)) return(invisible(NULL))
  if (is.null(sr$fasta))
    stop("motif scores need a genome FASTA: add a metadata row with assay 'reference' and file_type 'fasta' ",
         "(or pass fasta =)", call. = FALSE)
  if (is.null(sr$seqs))
    sr$seqs <- lapply(sr$parts, function(p) .fasta_fetch(sr$fasta, p$regions$chrom, p$regions$start, p$regions$end))
  n <- nrow(sr$regions)
  vals <- lapply(todo, function(x) rep(-Inf, n))
  for (pi in seq_along(sr$parts)) {
    p <- sr$parts[[pi]]
    sets <- lapply(todo, function(sp) lapply(.part_spec(.as_spec(sp), p$unit), .log_odds))
    blocks <- ifelse(endsWith(names(todo), .denovo_key), .denovo_block, 1L)
    sc <- scan_many_cpp(sr$seqs[[pi]], unname(sets), as.integer(blocks), as.integer(threads))
    for (j in seq_along(todo)) vals[[j]] <- pmax(vals[[j]], .reduce_by(p$ix, n, sc[, j], "max", -Inf))
  }
  sr$pwm[names(todo)] <- vals
  invisible(NULL)
}

.motif_max <- function(sr, key, spec, threads = 1L) {
  if (is.null(sr$pwm[[key]])) .motif_prefetch(sr, stats::setNames(list(spec), key), threads)
  sr$pwm[[key]]
}

.prior_values <- function(sr, table, n_experiments) {
  ci <- .prior_chrom_index(sr$regions$chrom)
  mid <- (sr$regions$start + sr$regions$end) %/% 2
  b <- ifelse(is.na(ci), -1, ci * 2e6 + mid %/% 200)
  v <- table$n_experiments[match(b, table$bin)]
  v[is.na(v)] <- 0
  v / n_experiments
}

# Feature columns in `features` order. served_as "partial": an ATAC model given H3K27ac reads H3K27ac as f_atac
# and vice versa; an ATAC + H3K27ac model given one input sets the other column to 0.
.feature_matrix <- function(sr, features, motif, motif_key, prior = NULL, served_as = "native") {
  two <- all(c("f_atac", "f_k27") %in% features)
  n <- nrow(sr$regions)
  cols <- lapply(features, function(f) {
    if (f %in% c("f_atac", "f_k27")) {
      own <- if (f == "f_atac") sr$atac else sr$k27
      other <- if (f == "f_atac") sr$k27 else sr$atac
      if (!is.null(own)) return(.pct(own))
      if (served_as == "partial" && !two && !is.null(other)) return(.pct(other))
      if (served_as == "partial" && two) return(numeric(n))
      stop("sample ", sr$sample_id, ": model needs ", f, " which input ", sr$input, " lacks", call. = FALSE)
    }
    if (f %in% c("f_pwm", "f_dn")) {
      if (is.null(motif)) stop("model needs a motif matrix", call. = FALSE)
      v <- .motif_max(sr, motif_key, motif)
      v[is.na(v)] <- -Inf
      return(.pct(v))
    }
    if (f == "f_prior") {
      if (is.null(prior)) stop("model needs a TF prior table", call. = FALSE)
      return(prior)
    }
    stop("unknown feature ", f, call. = FALSE)
  })
  m <- matrix(unlist(cols), nrow = n)
  colnames(m) <- features
  m
}

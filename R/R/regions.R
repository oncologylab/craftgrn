# Region sets (0-based, half-open): peak unions, ATAC + H3K27ac merged regions, interval overlaps.

.region_ids <- function(d) paste0(d$chrom, ":", format(d$start, scientific = FALSE, trim = TRUE), "-",
                                  format(d$end, scientific = FALSE, trim = TRUE))

# Max of v within each group g; returns list(group, max) ordered by group.
.group_max <- function(g, v) {
  o <- order(g, -v, method = "radix")
  k <- o[!duplicated(g[o])]
  list(g = g[k], v = v[k])
}

.cummax_by <- function(x, grp) {
  unsplit(lapply(split(x, grp), cummax), grp)
}

# Overlapping peaks fused into regions (book-ended peaks stay separate); signal = per file the max signal of its
# peaks in the region, then 'sum' or 'max' over files. Ordered by chromosome (order of `chroms`) and start.
.peak_union <- function(peaks, chroms, agg = c("max", "sum")) {
  agg <- match.arg(agg)
  x <- do.call(rbind, Map(function(p, i) {
    p$exp <- rep(i, nrow(p))
    p
  }, peaks, seq_along(peaks)))
  x <- x[x$chrom %in% chroms, , drop = FALSE]
  if (!nrow(x)) return(data.frame(chrom = character(), start = numeric(), end = numeric(), signal = numeric()))
  ci <- match(x$chrom, chroms)
  o <- order(ci, x$start, x$end, method = "radix")
  x <- x[o, , drop = FALSE]
  ci <- ci[o]
  n <- nrow(x)
  run <- .cummax_by(x$end, ci)
  new <- c(TRUE, ci[-1L] != ci[-n] | x$start[-1L] >= run[-n])
  cid <- cumsum(new)
  first <- which(new)
  last <- c(first[-1L] - 1L, n)
  per <- .group_max(cid * (length(peaks) + 1) + x$exp, x$signal)
  pc <- per$g %/% (length(peaks) + 1)
  sig <- if (agg == "sum") as.numeric(rowsum(per$v, pc, reorder = TRUE)) else .group_max(pc, per$v)$v
  data.frame(chrom = chroms[ci[first]], start = x$start[first], end = run[last], signal = sig,
             stringsAsFactors = FALSE)
}

# bedtools merge -d 0 (overlapping or book-ended intervals fused): list(rid = region index per interval, regions).
.merge_ids <- function(iv) {
  o <- order(iv$chrom, iv$start, iv$end, method = "radix")
  ch <- iv$chrom[o]; s <- iv$start[o]; e <- iv$end[o]
  n <- length(o)
  run <- .cummax_by(e, ch)
  new <- c(TRUE, ch[-1L] != ch[-n] | s[-1L] > run[-n])
  rs <- cumsum(new)
  rid <- integer(n)
  rid[o] <- rs
  first <- which(new)
  last <- c(first[-1L] - 1L, n)
  list(rid = rid, regions = data.frame(chrom = ch[first], start = s[first], end = run[last],
                                       stringsAsFactors = FALSE))
}

.reduce_by <- function(rid, n, v, how = c("max", "sum"), fill = NA_real_) {
  how <- match.arg(how)
  out <- rep(fill, n)
  if (!length(rid)) return(out)
  if (how == "sum") {
    r <- rowsum(as.numeric(v), rid, reorder = TRUE)
    out[as.integer(rownames(r))] <- r[, 1L]
  } else {
    r <- .group_max(rid, as.numeric(v))
    out[r$g] <- r$v
  }
  out
}

# Per region (disjoint, sorted by start within chromosome) the max signal of overlapping peaks; 0 when none.
.overlap_max <- function(regions, peaks) {
  out <- numeric(nrow(regions))
  for (c in unique(regions$chrom)) {
    ix <- which(regions$chrom == c)
    gp <- peaks[peaks$chrom == c, , drop = FALSE]
    if (!nrow(gp)) next
    lo <- findInterval(gp$start, regions$end[ix])
    hi <- findInterval(gp$end, regions$start[ix], left.open = TRUE)
    k <- hi - lo
    keep <- k > 0
    if (!any(keep)) next
    k <- k[keep]; lo <- lo[keep]
    tgt <- rep(lo, k) + sequence(k)
    r <- .group_max(ix[tgt], rep(gp$signal[keep], k))
    out[r$g] <- pmax(out[r$g], r$v)
  }
  out
}

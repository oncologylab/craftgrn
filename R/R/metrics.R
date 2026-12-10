.auroc <- function(y, s) {
  y <- as.logical(y)
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s, ties.method = "average")
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Average precision: sum over distinct thresholds of (recall step) x precision.
.auprc <- function(y, s) {
  y <- as.logical(y)
  if (!any(y) || all(y)) return(NA_real_)
  o <- order(-s, method = "radix")
  ys <- y[o]; ss <- s[o]
  last <- c(which(diff(ss) != 0), length(ss))
  tp <- cumsum(ys)[last]
  prec <- tp / last
  rec <- tp / sum(y)
  sum(diff(c(0, rec)) * prec)
}

# Bound regions (highest signal first, ties by `tie`) each take the free unbound region with the nearest signal.
.match_pairs <- function(signal, bound, unbound, tie) {
  if (!length(bound) || !length(unbound)) return(list(b = integer(), u = integer()))
  uo <- unbound[order(signal[unbound], tie[unbound], method = "radix")]
  bo <- bound[order(-signal[bound], tie[bound], method = "radix")]
  slot <- match_slots_cpp(signal[uo], signal[bo])
  k <- !is.na(slot)
  list(b = bo[k], u = uo[slot[k] + 1L])
}

# TF-specific AUROC / AUPRC: bound vs unbound regions of equal openness (0.5 AUROC = no better than openness).
.tf_specific <- function(y, score, signal, tie) {
  y <- as.logical(y)
  p <- .match_pairs(as.numeric(signal), which(y), which(!y), tie)
  if (!length(p$b)) return(list(auroc = NA_real_, auprc = NA_real_, n = 0L))
  idx <- c(p$b, p$u)
  list(auroc = .auroc(y[idx], score[idx]), auprc = .auprc(y[idx], score[idx]), n = length(p$b))
}

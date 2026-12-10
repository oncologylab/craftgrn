test_that("AUROC matches the pairwise definition", {
  set.seed(0)
  y <- runif(300) < 0.3
  s <- round(runif(300) + 0.3 * y, 2)
  pos <- s[y]
  neg <- s[!y]
  brute <- mean(outer(pos, neg, ">") + 0.5 * outer(pos, neg, "=="))
  expect_equal(craftgrn:::.auroc(y, s), brute, tolerance = 1e-12)
})

test_that("peak union, merge and overlap follow bedtools semantics", {
  a <- data.frame(chrom = "chr1", start = c(0, 50, 100), end = c(60, 100, 150), signal = c(1, 2, 3))
  b <- data.frame(chrom = "chr1", start = 10, end = 20, signal = 5)
  u <- craftgrn:::.peak_union(list(a, b), "chr1", agg = "sum")
  expect_equal(u$start, c(0, 100))
  expect_equal(u$end, c(100, 150))
  expect_equal(u$signal, c(7, 3))
})

test_that("openness matching takes the nearest free unbound region", {
  sig <- c(10, 9, 1, 9.5, 2, 8)
  m <- craftgrn:::.match_pairs(sig, c(1L, 2L), c(3L, 4L, 5L, 6L), seq_along(sig))
  expect_equal(m$u[order(m$b)], c(4L, 6L))
})

test_that("log-odds use the 0.2 / 0.8 pseudocount", {
  lo <- craftgrn:::.log_odds(matrix(c(10, 0, 0, 0, 0, 0, 0, 10), nrow = 2, byrow = TRUE))
  expect_equal(lo[1, ], log2(c(10.2, 0.2, 0.2, 0.2) / 10.8 / 0.25))
})

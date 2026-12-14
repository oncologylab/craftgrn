test_that("an object is created, saved and reloaded", {
  out <- file.path(tempdir(), "obj1")
  obj <- create_craftgrn_object(file.path(example_dir(), "metadata.tsv"), out)
  expect_s3_class(obj, "craftgrn")
  expect_equal(obj$genome, "hg38")
  expect_true(file.exists(file.path(out, "craftgrn.json")))
  again <- load_craftgrn_object(out)
  expect_equal(again$metadata, obj$metadata)
  expect_output(print(summary(obj)), "Module 1 inputs: ATAC 2, H3K27ac 1")
})

test_that("bad metadata gives actionable errors", {
  ex <- example_dir()
  md <- utils::read.delim(file.path(ex, "metadata.tsv"), colClasses = "character", na.strings = character())
  bad <- md
  bad$assay[bad$assay == "ATAC"] <- "atac"
  expect_error(create_craftgrn_object(bad, tempfile(), base_dir = ex), "unknown value")
  expect_error(create_craftgrn_object(md[, names(md) != "genome"], tempfile(), base_dir = ex), "missing required")
  mixed <- md
  mixed$genome[1] <- "mm10"
  expect_error(create_craftgrn_object(mixed, tempfile(), base_dir = ex), "one genome")
  nofile <- md
  nofile$path <- "nope.bed"
  expect_error(create_craftgrn_object(nofile, tempfile(), base_dir = ex), "do not exist")
})

test_that("the model registry lists shipped models", {
  m <- list_models("hg38", "ATAC")
  expect_gt(nrow(m), 0)
  expect_setequal(unique(m$input), "ATAC")
  expect_identical(names(m), c("tf", "input", "kind", "tier", "scoring", "features", "motif_A", "motif_K", "motif_flags",
                                  "cutoff_p50", "cutoff_p60", "cutoff_p70", "cutoff_note", "bytes"))
  expect_type(m$cutoff_p60, "double")
  # empty note = cutoffs at every target precision; a missing cutoff always carries a note
  expect_true(all(!nzchar(m$cutoff_note) == (!is.na(m$cutoff_p50) & !is.na(m$cutoff_p60) & !is.na(m$cutoff_p70))))
  uses_motif <- grepl("f_pwm|f_dn", m$features) | m$kind != "per-TF model"
  expect_identical(nzchar(m$motif_A), uses_motif)
  expect_true(all(!nzchar(m$motif_K) | nzchar(m$motif_A)))  # K parts only on ATAC models also served for H3K27ac
  expect_error(list_models("hg19"))
})

test_that("every served motif-feature line names its motif matrix for each scored part", {
  parts <- c(ATAC = "A", DNase = "A", H3K27ac = "K", "ATAC+H3K27ac" = "AK")
  for (g in c("hg38", "mm10")) {
    r <- .registry(g)
    need <- r$kind != "model" | grepl("f_pwm|f_dn", paste(r$features, r$prior_features))
    model <- r$kind == "model"
    for (u in c("A", "K")) {
      col <- r[[paste0("motif_", u)]]
      miss <- need & model & grepl(u, parts[r$input]) & !nzchar(col)
      expect_identical(paste(r$tf[miss], r$input[miss]), character(0), label = paste(g, "model lines without motif", u))
    }
    fb <- !model & !nzchar(r$motif_A) & !nzchar(r$motif_K)
    expect_identical(paste(r$tf[fb], r$input[fb]), character(0), label = paste(g, "fallback lines without motif"))
  }
})

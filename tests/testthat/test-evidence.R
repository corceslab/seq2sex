# ---------------------------------------------------------------------------
# Tests for evidence gates
# ---------------------------------------------------------------------------

test_that("ATAC evidence gating: low total signal fails the depth gate", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(2, 0, 1),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 100, min_markers_in_replicate = 0
  )
  expect_false(out$evidence_ok)
  expect_equal(out$total_signal, 3)
})

test_that("ATAC evidence gating: zero regions detected on either side fails min_markers_in_replicate", {
  # No signal on either class at all. min_markers_in_replicate (combined,
  # not split by class) is what catches this for ATAC;
  # min_female_markers_in_dataset/min_male_markers_in_dataset are RNA-only
  # dataset-wide presence checks (see extractRNA()) and don't apply here.
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(0, 0, 0),  # no signal on either side at all
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0, min_markers_in_replicate = 1
  )
  expect_false(out$evidence_ok)
  expect_equal(out$n_female_regions_detected, 0)
  expect_equal(out$n_male_regions_detected, 0)
  expect_equal(out$n_total_regions_detected, 0)
})

test_that("ATAC evidence gating: passes when depth and region coverage are both sufficient", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 40, 30),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 10, min_markers_in_replicate = 2
  )
  expect_true(out$evidence_ok)
})

test_that("ATAC evidence gating: min_markers_in_replicate gates on combined (not per-class) region count", {
  # 1 female + 1 male region detected -- min_markers_in_replicate = 2
  # requires 2 TOTAL regions combined, which this meets (1 + 1 = 2).
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 0, 30),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0, min_markers_in_replicate = 2
  )
  expect_true(out$evidence_ok)
  expect_equal(out$n_total_regions_detected, 2)
})

test_that("ATAC evidence gating: min_markers_in_replicate fails when combined region count falls short", {
  # Only 1 region detected total (male only) -- min_markers_in_replicate = 2
  # requires 2 TOTAL regions combined, which this does not meet (1 < 2).
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(0, 0, 30),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0, min_markers_in_replicate = 2
  )
  expect_false(out$evidence_ok)
  expect_equal(out$n_total_regions_detected, 1)
})

test_that("ATAC depth gate defaults to 50 fragments (0.2.5): one male fragment is not a call", {
  expect_equal(formals(extractATAC)$min_total_signal, 50)
  counts <- data.frame(chrom = c("chrX", "chrY"), start = c(1L, 1L), end = c(100L, 100L),
                       class = c("female", "male"), n_frags = c(0L, 1L))
  out <- seq2sex:::.summariseATAC(counts, "s1", min_total_signal = formals(extractATAC)$min_total_signal,
                                  min_markers_in_replicate = 1)
  expect_false(out$evidence_ok)
  counts$n_frags <- c(49L, 0L)
  out <- seq2sex:::.summariseATAC(counts, "s2", min_total_signal = 50, min_markers_in_replicate = 1)
  expect_false(out$evidence_ok)
  counts$n_frags <- c(50L, 0L)
  out <- seq2sex:::.summariseATAC(counts, "s3", min_total_signal = 50, min_markers_in_replicate = 1)
  expect_true(out$evidence_ok)
})

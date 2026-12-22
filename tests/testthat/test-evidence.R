# ---------------------------------------------------------------------------
# Tests for evidence gates
# ---------------------------------------------------------------------------

test_that("ATAC evidence gating: too few marker reads fails the depth gate", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(2, 0, 1),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "replicate1", min_marker_reads_per_replicate = 100
  )
  expect_false(out$evidence_ok)
  expect_equal(out$marker_reads, 3)
})

test_that("ATAC evidence gating: no fragments in any marker region is never enough", {
  # No signal on either class at all: marker_reads is 0, so the replicate
  # is not called.
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(0, 0, 0),  # no signal on either side at all
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "replicate1", min_marker_reads_per_replicate = 0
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
    counts, "replicate1", min_marker_reads_per_replicate = 10
  )
  expect_true(out$evidence_ok)
})

test_that("ATAC depth gate defaults to 50 fragments: one male fragment is not a call", {
  counts <- data.frame(chrom = c("chrX", "chrY"), start = c(1L, 1L), end = c(100L, 100L),
                       class = c("female", "male"), n_frags = c(0L, 1L))
  out <- seq2sex:::.summariseATAC(counts, "s1", min_marker_reads_per_replicate = 50)
  expect_false(out$evidence_ok)
  counts$n_frags <- c(49L, 0L)
  out <- seq2sex:::.summariseATAC(counts, "s2", min_marker_reads_per_replicate = 50)
  expect_false(out$evidence_ok)
  counts$n_frags <- c(50L, 0L)
  out <- seq2sex:::.summariseATAC(counts, "s3", min_marker_reads_per_replicate = 50)
  expect_true(out$evidence_ok)
})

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
    counts, "sample1", min_total_signal = 100,
    min_female_regions_detected = 1, min_male_regions_detected = 1
  )
  expect_false(out$evidence_ok)
  expect_equal(out$total_signal, 3)
})

test_that("ATAC evidence gating: too few regions detected fails even with enough total signal", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 0, 50),  # only 1 of 2 female regions detected
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0,
    min_female_regions_detected = 2, min_male_regions_detected = 1
  )
  expect_false(out$evidence_ok)
  expect_equal(out$n_female_regions_detected, 1)
})

test_that("ATAC evidence gating: passes when depth and region coverage are both sufficient", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 40, 30),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 10,
    min_female_regions_detected = 2, min_male_regions_detected = 1
  )
  expect_true(out$evidence_ok)
})

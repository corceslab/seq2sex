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

test_that("ATAC evidence gating: confident signal on just one side is enough, not both", {
  # Female region detection falls short of its own threshold (1 of 2), but
  # male detection fully clears its threshold (1 of 1) -- this should PASS,
  # since the two region-count thresholds are OR'd, not AND'd. A real
  # single-sex sample correctly shows less/no signal on the other class's
  # regions; requiring both to clear their thresholds would penalize
  # exactly the clearest, most confident calls.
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
  expect_true(out$evidence_ok)
  expect_equal(out$n_female_regions_detected, 1)
})

test_that("ATAC evidence gating: fails only when NEITHER class clears its region-count threshold", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(0, 0, 0),  # no signal on either side at all
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0,
    min_female_regions_detected = 1, min_male_regions_detected = 1
  )
  expect_false(out$evidence_ok)
  expect_equal(out$n_female_regions_detected, 0)
  expect_equal(out$n_male_regions_detected, 0)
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

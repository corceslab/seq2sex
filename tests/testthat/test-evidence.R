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
    min_female_markers_in_dataset = 1, min_male_markers_in_dataset = 1, min_markers_in_replicate = 0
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
    min_female_markers_in_dataset = 2, min_male_markers_in_dataset = 1, min_markers_in_replicate = 0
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
    min_female_markers_in_dataset = 1, min_male_markers_in_dataset = 1, min_markers_in_replicate = 0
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
    min_female_markers_in_dataset = 2, min_male_markers_in_dataset = 1, min_markers_in_replicate = 0
  )
  expect_true(out$evidence_ok)
})

test_that("ATAC evidence gating: min_markers_in_replicate gates on combined (not per-class) region count", {
  # 1 female + 1 male region detected -- passes the per-class OR'd check
  # trivially (both classes clear their own threshold of 1), but
  # min_markers_in_replicate = 2 requires 2 TOTAL regions combined, which
  # this also meets (1 + 1 = 2).
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 0, 30),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0,
    min_female_markers_in_dataset = 1, min_male_markers_in_dataset = 1, min_markers_in_replicate = 2
  )
  expect_true(out$evidence_ok)
  expect_equal(out$n_total_regions_detected, 2)
})

test_that("ATAC evidence gating: min_markers_in_replicate can fail even when the per-class OR'd check passes", {
  # Only 1 region detected total (male only) -- clears the per-class OR'd
  # check trivially (male alone meets its own threshold of 1), but
  # min_markers_in_replicate = 2 requires 2 TOTAL regions combined, which
  # this does not meet (1 < 2). min_markers_in_replicate is a real,
  # independent gate, not implied by the per-class thresholds passing.
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(0, 0, 30),
    class = c("female", "female", "male")
  )
  out <- seq2sex:::.summariseATAC(
    counts, "sample1", min_total_signal = 0,
    min_female_markers_in_dataset = 1, min_male_markers_in_dataset = 1, min_markers_in_replicate = 2
  )
  expect_false(out$evidence_ok)
  expect_equal(out$n_total_regions_detected, 1)
})

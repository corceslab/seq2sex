test_that("classify_sex calls clear-cut male and female cases", {
  out <- classify_sex(y_signal = c(500, 1), x_signal = c(10, 500))
  expect_equal(out$sex, c("M", "F"))
})

test_that("classify_sex calls ambiguous when ratio is between thresholds", {
  # ratio = (30+1)/(30+1) = 1, not > male_threshold(1) and not <= female_threshold(0.1)
  out <- classify_sex(y_signal = 30, x_signal = 30)
  expect_equal(out$sex, "ambiguous")
})

test_that("evidence_ok = FALSE forces NA regardless of ratio", {
  out <- classify_sex(y_signal = 500, x_signal = 1, evidence_ok = FALSE)
  expect_true(is.na(out$sex))
})

test_that("thresholds are configurable per call", {
  out <- classify_sex(y_signal = 6, x_signal = 10, male_threshold = 0.5, female_threshold = 0.1)
  # ratio = (6+1)/(10+1) = 0.636 > 0.5 -> M
  expect_equal(out$sex, "M")
})

test_that("female_threshold must be strictly less than male_threshold", {
  expect_error(
    classify_sex(y_signal = 1, x_signal = 1, male_threshold = 0.1, female_threshold = 0.5),
    "strictly less"
  )
})

test_that("mismatched vector lengths error clearly", {
  expect_error(
    classify_sex(y_signal = c(1, 2), x_signal = 1),
    "same length"
  )
})

test_that("ATAC evidence gating: low total signal fails the depth gate", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(2, 0, 1),
    class = c("x", "x", "y")
  )
  out <- seq2sex:::.summarise_atac_signal(
    counts, "sample1", min_total_signal = 100,
    min_x_regions_detected = 1, min_y_regions_detected = 1
  )
  expect_false(out$evidence_ok)
  expect_equal(out$total_signal, 3)
})

test_that("ATAC evidence gating: too few regions detected fails even with enough total signal", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 0, 50),  # only 1 of 2 X regions detected
    class = c("x", "x", "y")
  )
  out <- seq2sex:::.summarise_atac_signal(
    counts, "sample1", min_total_signal = 0,
    min_x_regions_detected = 2, min_y_regions_detected = 1
  )
  expect_false(out$evidence_ok)
  expect_equal(out$n_x_regions_detected, 1)
})

test_that("ATAC evidence gating: passes when depth and region coverage are both sufficient", {
  counts <- data.frame(
    chrom = c("chrX", "chrX", "chrY"),
    start = c(1, 100, 1), end = c(50, 150, 50),
    n_frags = c(50, 40, 30),
    class = c("x", "x", "y")
  )
  out <- seq2sex:::.summarise_atac_signal(
    counts, "sample1", min_total_signal = 10,
    min_x_regions_detected = 2, min_y_regions_detected = 1
  )
  expect_true(out$evidence_ok)
})

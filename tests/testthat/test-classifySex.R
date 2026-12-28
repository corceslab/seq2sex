# ---------------------------------------------------------------------------
# Tests for classifySex()
# ---------------------------------------------------------------------------

test_that("classifySex calls clear-cut male and female cases", {
  out <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  expect_equal(out$predicted_sex, c("M", "F"))
})

test_that("classifySex calls ambiguous when ratio is between thresholds", {
  # ratio = (30+1)/(30+1) = 1, not > male_threshold(1) and not <= female_threshold(0.1)
  out <- classifySex(male_signal = 30, female_signal = 30)
  expect_equal(out$predicted_sex, "ambiguous")
})

test_that("evidence_ok = FALSE returns 'insufficient_evidence' regardless of ratio", {
  out <- classifySex(male_signal = 500, female_signal = 1, evidence_ok = FALSE)
  expect_equal(out$predicted_sex, "insufficient_evidence")
  # ratio is still computed -- only the label changes, not the computation
  expect_equal(out$ratio, 501 / 2)
})

test_that("thresholds are configurable per call", {
  out <- classifySex(male_signal = 6, female_signal = 10, male_threshold = 0.5, female_threshold = 0.1)
  # ratio = (6+1)/(10+1) = 0.636 > 0.5 -> M
  expect_equal(out$predicted_sex, "M")
})

test_that("female_threshold must be strictly less than male_threshold", {
  expect_error(
    classifySex(male_signal = 1, female_signal = 1, male_threshold = 0.1, female_threshold = 0.5),
    "strictly less"
  )
})

test_that("mismatched vector lengths error clearly", {
  expect_error(
    classifySex(male_signal = c(1, 2), female_signal = 1),
    "same length"
  )
})

test_that("the default male threshold is a ratio above 2", {
  # ratios (with pseudocount 1): 1.5, 2, 4
  out <- classifySex(male_signal = c(2, 3, 7), female_signal = c(1, 1, 1))
  expect_equal(out$predicted_sex, c("ambiguous", "ambiguous", "M"))
})

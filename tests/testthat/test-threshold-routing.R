# Automatic thresholds (0.3.0): two groups from the data, then a fit to the
# reported sex, then one group named by the defaults or the reported sex.

bimodal <- function(n = 10, seed = 3) {
  set.seed(seed)
  list(male = pmax(c(rnorm(n, 500, 20), rnorm(n, 5, 1)), 0.01),
       female = pmax(c(rnorm(n, 5, 1), rnorm(n, 500, 20)), 0.01))
}
auto <- function(m, f, rs = NULL, direction = FALSE) {
  seq2sex:::.autoThresholds(m, f, rs, pseudocount = 1, default_male = 1, default_female = 0.1,
                            check_direction = direction)
}

test_that("replicates reported 'mixed' are left out of the groups", {
  s <- bimodal()
  # a pool halfway between, reported mixed, must not stop the split
  r <- auto(c(s$male, 200), c(s$female, 200), c(rep(NA, 20), "mixed"))
  expect_equal(r$method, "two_groups")
})

test_that("a few labels never stop the two-group method", {
  s <- bimodal()
  r <- auto(s$male, s$female, c("M", rep(NA, 10), "F", rep(NA, 8)))
  expect_equal(r$method, "two_groups")
  expect_true(is.na(r$note))
})

test_that("a lone male among females gets its own group", {
  set.seed(8)
  r <- auto(c(pmax(rnorm(20, 0.5, 0.2), 0), 300), c(rnorm(20, 800, 50), 2))
  expect_equal(r$method, "two_groups")
  expect_true((300 + 1) / 3 > r$male_threshold)
})

test_that("two male groups (one with little Y signal) are not called male and female in RNA", {
  # Normal males (Y 100, XIST 2) and males with little Y (Y 0.5, XIST 2):
  # the ratio splits, but the low group has no more XIST, so it is not female
  set.seed(9)
  m <- c(rnorm(10, 100, 5), rnorm(10, 0.5, 0.05)); f <- rep(2, 20)
  rna <- suppressWarnings(auto(m, f, direction = TRUE))
  expect_false(rna$method == "two_groups")
  # Without the RNA check (ATAC/WGS), only the 10x check on the defaults applies
  other <- auto(m, f, direction = FALSE)
  expect_equal(other$method, "two_groups")
})

test_that("reported sex can confirm groups that fail the naming check", {
  set.seed(9)
  m <- c(rnorm(10, 100, 5), rnorm(10, 0.5, 0.05)); f <- rep(2, 20)
  r <- auto(m, f, rep(c("M", "F"), each = 10), direction = TRUE)
  expect_equal(r$method, "two_groups")
  expect_match(r$note, "confirmed by the reported sex")
})

test_that("one group between the default thresholds warns and keeps the defaults", {
  set.seed(10)
  expect_warning(r <- auto(rnorm(12, 30, 2), rnorm(12, 100, 5)), "between the default thresholds")
  expect_equal(r$method, "default")
})

test_that("one group between the defaults is named by the reported sex", {
  set.seed(10)
  r <- auto(rnorm(12, 30, 2), rnorm(12, 100, 5), c("F", rep(NA, 11)))
  expect_equal(r$method, "one_group_reported")
  expect_gt(r$female_threshold, 0.3)
})

test_that("one group: two unanimous labels override clear defaults, one label does not", {
  set.seed(11)
  m <- rnorm(12, 1, 0.1); f <- rnorm(12, 800, 20)          # called female by the defaults
  expect_warning(r2 <- auto(m, f, c("M", "M", rep(NA, 10))), "named by the reported sex")
  expect_equal(r2$method, "one_group_reported")
  r1 <- auto(m, f, c("M", rep(NA, 11)))
  expect_equal(r1$method, "default")
})

test_that("too few replicates are noted", {
  r <- auto(c(500, 5, 400), c(5, 500, 6))
  expect_equal(r$method, "default")
  expect_match(r$note, "3 replicate\\(s\\) are too few \\(need 6\\)")
})

test_that("calibrated thresholds near the defaults pass without a warning", {
  cal <- list(male_threshold = 0.8, female_threshold = 0.15, method = "two_groups")
  expect_silent(out <- seq2sex:::.checkCalibratedThresholds(cal, 1, 0.1))
  expect_equal(out$male_threshold, 0.8)
  expect_true(is.na(out$note))
})

test_that("an extreme female threshold is kept but warned about and noted", {
  cal <- list(male_threshold = 0.5, female_threshold = 0.0049, method = "reported_sex_calibration")
  expect_warning(out <- seq2sex:::.checkCalibratedThresholds(cal, 0.5, 0.1), "female threshold 0.0049")
  expect_equal(out$female_threshold, 0.0049)
  expect_equal(out$method, "reported_sex_calibration")
  expect_match(out$note, "unusual")
})

test_that("an extreme male threshold and a too-wide zone are both reported", {
  cal <- list(male_threshold = 20, female_threshold = 0.1, method = "reported_sex_calibration")
  expect_warning(out <- seq2sex:::.checkCalibratedThresholds(cal, 1, 0.1), "male threshold 20")
  expect_match(out$note, "200x the female threshold")
})

test_that("two groups are only flagged 100x from the defaults, and never for a wide zone", {
  expect_silent(seq2sex:::.checkCalibratedThresholds(list(male_threshold = 20, female_threshold = 0.005,
                                                          method = "two_groups"), 1, 0.1))
  expect_warning(seq2sex:::.checkCalibratedThresholds(list(male_threshold = 500, female_threshold = 0.05,
                                                           method = "two_groups"), 1, 0.1), "more than 100x")
})

test_that("an invalid pair (male <= female) falls back to the defaults with a warning", {
  cal <- list(male_threshold = 0.1, female_threshold = 0.3, method = "two_groups")
  expect_warning(out <- seq2sex:::.checkCalibratedThresholds(cal, 1, 0.1), "were invalid")
  expect_equal(out[c("male_threshold", "female_threshold", "method")],
               list(male_threshold = 1, female_threshold = 0.1, method = "default"))
})

test_that("default and manual results are not checked", {
  cal <- list(male_threshold = 100, female_threshold = 0.001, method = "default", note = "x")
  expect_silent(out <- seq2sex:::.checkCalibratedThresholds(cal, 1, 0.1))
  expect_identical(out, cal)
})

test_that("predictSex records threshold_note in parameters", {
  sig <- data.frame(replicate = c("a", "b", "c"), male_signal = c(100, 0, 50), female_signal = c(0, 100, 50),
                    reported_sex = c("mixed", "mixed", NA))
  res <- suppressWarnings(predictSex(input = sig, modality = "RNA", species = "human", verbose = FALSE))
  expect_equal(res$parameters$threshold_method, "default")
  expect_match(res$parameters$threshold_note, "too few")

  res2 <- suppressWarnings(predictSex(input = sig, modality = "RNA", species = "human",
                                      male_threshold = 1, female_threshold = 0.1, verbose = FALSE))
  expect_equal(res2$parameters$threshold_method, "manual")
  expect_true(is.na(res2$parameters$threshold_note))
})

test_that("reported sex of one sex cannot confirm a split inside that sex", {
  # 7 females, one with a higher ratio: the split fails the 10x check, and
  # labels that are all "F" do not name a male group, so no two groups
  r <- auto(c(0.01, 0.02, 0.015, 0.01, 0.02, 0.012, 9), rep(800, 7), rep("F", 7))
  expect_false(r$method == "two_groups")
})

test_that("automatic thresholds are reported in a message, hand-set ones are not", {
  s <- bimodal()
  sig <- data.frame(replicate = paste0("r", 1:20), male_signal = s$male, female_signal = s$female)
  msgs <- testthat::capture_messages(predictSex(sig, modality = "RNA", species = "human"))
  expect_true(any(grepl("Thresholds: set from the male and female groups", msgs)))
  msgs <- testthat::capture_messages(
    predictSex(sig, modality = "RNA", species = "human", male_threshold = 1, female_threshold = 0.1))
  expect_false(any(grepl("Thresholds:", msgs)))
  expect_silent(predictSex(sig, modality = "RNA", species = "human", verbose = FALSE))
})

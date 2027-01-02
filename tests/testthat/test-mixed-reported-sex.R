test_that("reported sex 'mixed' is recognized, not read as 'M'", {
  std <- seq2sex:::.standardizeReportedSex(c("mixed", "Mixed", "both", "M/F", "male and female", "pooled mixed",
                                             "male", "M", "Female", "f", "unknown", NA, "", "Mouse"))
  expect_equal(std, c(rep("mixed", 6), "M", "M", "F", "F", NA, NA, NA, NA))
  # whole values only: words that merely start with m or f are not a sex
  expect_equal(seq2sex:::.standardizeReportedSex(c("missing", "multiple", "man", "Women", "girls", " male ")),
               c(NA, NA, "M", "F", "F", "M"))
})

test_that("a confident call on a mixed sample is a mismatch; ambiguous is not", {
  expect_equal(seq2sex:::.isSexMismatch(c("M", "F", "ambiguous", "insufficient_evidence", "M"),
                                        c("mixed", "mixed", "mixed", "mixed", "male")),
               c(TRUE, TRUE, FALSE, NA, FALSE))
})

test_that("mixed samples are left out when the thresholds are set from the data", {
  # 2 M and 2 F plus 10 'mixed' in between: the groups are found on the 4 alone
  std <- seq2sex:::.standardizeReportedSex
  r <- seq2sex:::.chooseThresholds(c(50, 60, 0, 0, rep(5, 10)), c(0, 0, 50, 60, rep(5, 10)),
                                   std(c("male", "male", "female", "female", rep("mixed", 10))), 1,
                                   c(male = 1, female = 0.1), TRUE, 3.5, "both")
  r2 <- seq2sex:::.chooseThresholds(c(50, 60, 0, 0), c(0, 0, 50, 60), std(c("male", "male", "female", "female")), 1,
                                    c(male = 1, female = 0.1), TRUE, 3.5, "both")
  expect_equal(r$method, r2$method)
  expect_equal(r$male_threshold, r2$male_threshold)
})

test_that("predictSex on a signal table flags confident calls on mixed samples", {
  sig <- data.frame(sample = c("a", "b", "c", "d"), male_signal = c(100, 0, 100, 40), female_signal = c(0, 100, 0, 60),
                    reported_sex = c("male", "female", "mixed", "mixed"))
  out <- suppressWarnings(predictSex(input = sig, modality = "RNA", species = "human", male_threshold = 1,
                                     female_threshold = 0.1, verbose = FALSE))$results
  expect_equal(out$sex_mismatch, c(FALSE, FALSE, TRUE, FALSE))
})

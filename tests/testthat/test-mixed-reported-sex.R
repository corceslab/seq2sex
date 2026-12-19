test_that("reported sex 'mixed' is recognised, not read as 'M' (0.3.0)", {
  std <- seq2sex:::.standardizeReportedSex(c("mixed", "Mixed", "both", "M/F", "male and female", "pooled mixed",
                                             "male", "M", "Female", "f", "unknown", NA, "", "Mouse"))
  expect_equal(std, c(rep("mixed", 6), "M", "M", "F", "F", NA, NA, NA, "M"))
})

test_that("a confident call on a mixed replicate is a mismatch; ambiguous is not", {
  expect_equal(seq2sex:::.isSexMismatch(c("M", "F", "ambiguous", "insufficient_evidence", "M"),
                                        c("mixed", "mixed", "mixed", "mixed", "male")),
               c(TRUE, TRUE, FALSE, NA, FALSE))
})

test_that("mixed replicates are not used for reported-sex calibration", {
  # 2 known M and 2 known F plus 10 'mixed': calibration must see only the 4 known
  r <- seq2sex:::.autoThresholds(male_signal = c(50, 60, 0, 0, rep(5, 10)), female_signal = c(0, 0, 50, 60, rep(5, 10)),
                                 reported_sex = c("male", "male", "female", "female", rep("mixed", 10)),
                                 pseudocount = 1, default_male = 1, default_female = 0.1)
  r2 <- seq2sex:::.autoThresholds(male_signal = c(50, 60, 0, 0), female_signal = c(0, 0, 50, 60),
                                  reported_sex = c("male", "male", "female", "female"),
                                  pseudocount = 1, default_male = 1, default_female = 0.1)
  expect_equal(r$method, r2$method)
})

test_that("predictSex on a signal table flags confident calls on mixed replicates", {
  sig <- data.frame(replicate = c("a", "b", "c", "d"), male_signal = c(100, 0, 100, 40), female_signal = c(0, 100, 0, 60),
                    reported_sex = c("male", "female", "mixed", "mixed"))
  out <- suppressWarnings(predictSex(input = sig, modality = "RNA", species = "human", male_threshold = 1,
                                     female_threshold = 0.1, verbose = FALSE))$results
  expect_equal(out$sex_mismatch, c(FALSE, FALSE, TRUE, FALSE))
})

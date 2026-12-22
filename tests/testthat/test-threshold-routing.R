# Automatic thresholds (0.4.0): auto_detected from a clear male and female
# group, else the defaults for the built-in markers on raw counts, else
# uncalibrated. The reported sex only checks the calls.

bimodal <- function(n = 10, seed = 3) {
  set.seed(seed)
  list(male = pmax(c(rnorm(n, 500, 20), rnorm(n, 5, 1)), 0.01),
       female = pmax(c(rnorm(n, 5, 1), rnorm(n, 500, 20)), 0.01))
}
# Ratio as male_signal with female_signal 1 and pseudocount 0
choose <- function(ratio, rs = rep(NA, length(ratio)), defaults = c(male = 1, female = 0.1), usual = 3.5,
                   defaults_apply = TRUE, markers_used = "both", m = ratio, f = rep(1, length(ratio)), pc = 0) {
  seq2sex:::.chooseThresholds(m, f, seq2sex:::.standardizeReportedSex(rs), pc, defaults, defaults_apply, usual,
                              markers_used, no_defaults_why = "user-supplied markers were given")
}

test_that("a clear male and female group sets the thresholds in the middle of the gap", {
  r <- choose(c(rep(0.01, 5), rep(100, 5)))
  expect_equal(r$method, "auto_detected")
  # midpoint 1 (log 0), gap 10,000-fold (4 on the log10 scale), h = 0.6
  expect_equal(log10(r$male_threshold), 0.6)
  expect_equal(log10(r$female_threshold), -0.6)
  expect_match(r$note, "5 replicate\\(s\\) around ratio 0.01 and 5 around ratio 100")
  expect_match(r$note, "middle 30%")
})

test_that("two replicates per group are enough, one is not", {
  expect_equal(choose(c(0.01, 0.012, 100, 120))$method, "auto_detected")
  r <- choose(c(0.01, 0.012, 0.011, 100))
  expect_equal(r$method, "default")
  expect_match(r$note, "two groups of at least 2")
  r <- choose(c(0.01, 100, 120))
  expect_match(r$note, "too few")
})

test_that("groups closer than 70% of the usual distance are not used", {
  # 100-fold apart; RNA usually ~3,200-fold, so ~280-fold needed
  r <- choose(c(rep(0.03, 4), rep(3, 4)))
  expect_equal(r$method, "default")
  expect_match(r$note, "100-fold apart; 280-fold needed, where males and females are usually 3,200-fold apart")
  # WGS: usually 10-fold, so 5-fold is enough
  expect_equal(choose(c(rep(0.1, 4), rep(0.95, 4)), defaults = c(male = 0.5, female = 0.2), usual = 1)$method,
               "auto_detected")
})

test_that("two groups on one side of the defaults are not called male and female", {
  # two female-looking groups, far apart
  r <- choose(c(rep(1e-6, 4), rep(0.01, 4)), usual = 1)
  expect_equal(r$method, "default")
  expect_match(r$note, "not on either side of the default thresholds")
})

test_that("the reported sex never moves the thresholds, and disagreement warns", {
  x <- c(rep(0.01, 5), rep(100, 5))
  a <- choose(x)
  b <- suppressWarnings(choose(x, rs = c(rep("M", 5), rep("F", 5))))
  expect_equal(c(a$male_threshold, a$female_threshold), c(b$male_threshold, b$female_threshold))
  expect_warning(choose(x, rs = c(rep("M", 5), rep("F", 5))), "only 0 of 10")
  expect_silent(choose(x, rs = c(rep("F", 5), rep("M", 5))))
  # a single group with labels of the other sex stays on the defaults
  r <- choose(rep(0.01, 8), rs = rep("M", 8))
  expect_equal(r$method, "default")
})

test_that("replicates reported 'mixed' are left out of the groups", {
  x <- c(0.01, 0.012, 100, 120, rep(1, 6))
  r <- choose(x, rs = c(rep(NA, 4), rep("mixed", 6)))
  expect_equal(r$method, "auto_detected")
})

test_that("without defaults: groups need 10x, a clear gap, and the expected direction", {
  m <- c(rep(500, 4), rep(5, 4)); f <- c(rep(5, 4), rep(500, 4))
  r <- choose(m / f, defaults_apply = FALSE, m = m, f = f, pc = 1)
  expect_equal(r$method, "auto_detected")
  expect_false(grepl("usually", r$note))
  # two male groups (one with little Y signal): the low group lacks female signal
  m2 <- c(rep(500, 4), rep(5, 4)); f2 <- rep(5, 8)
  r2 <- choose(m2 / f2, defaults_apply = FALSE, m = m2, f = f2, pc = 1)
  expect_equal(r2$method, "uncalibrated")
  expect_match(r2$note, "user-supplied markers were given.*do not differ as males and females do")
  expect_true(is.na(r2$male_threshold))
})

test_that("defaults: the note says why the data did not set the thresholds", {
  r <- choose(rep(0.01, 6))
  expect_equal(r$method, "default")
  expect_match(r$note, "^Default thresholds for the built-in markers: male if ratio > 1, female if ratio <= 0.1\\. Not auto-detected")
})

test_that("single-marker-class and chrX-only thresholds are described on their own scale", {
  expect_equal(seq2sex:::.describeThresholds("male_only", 6, 2, 1), "male if male_signal > 5, female if male_signal <= 1")
  expect_equal(seq2sex:::.describeThresholds("female_only", 1 / 1501, 1 / 5501, 1),
               "male if female_signal < 1,500, female if female_signal >= 5,500")
})

test_that("predictSex records method, markers_used and a full note", {
  s <- bimodal()
  sig <- data.frame(replicate = paste0("r", 1:20), male_signal = s$male, female_signal = s$female)
  res <- predictSex(sig, modality = "RNA", species = "human", verbose = FALSE)
  expect_equal(res$parameters$threshold_method, "auto_detected")
  expect_equal(res$parameters$markers_used, "both")
  expect_match(res$parameters$threshold_note, "Thresholds auto-detected from the data")
  res2 <- predictSex(sig, modality = "RNA", species = "human", male_threshold = 1, female_threshold = 0.1,
                     verbose = FALSE)
  expect_equal(res2$parameters$threshold_method, "manual")
  expect_equal(res2$parameters$threshold_note,
               "Thresholds set by the user: male if ratio > 1, female if ratio <= 0.1.")
})

test_that("own markers with no split are uncalibrated, with a warning", {
  sig <- data.frame(replicate = paste0("r", 1:3), male_signal = c(100, 0, 50), female_signal = c(0, 100, 50))
  testthat::local_mocked_bindings(.predictSexFromSignal = function(signal, ...) {
    out <- tibble::as_tibble(signal); out$evidence_ok <- TRUE; out$ratio <- NA_real_
    out$predicted_sex <- NA_character_; out
  }, .package = "seq2sex")
  expect_warning(res <- seq2sex:::.finishPrediction(
    tibble::tibble(replicate = sig$replicate, male_signal = sig$male_signal, female_signal = sig$female_signal,
                   evidence_ok = TRUE, ratio = NA_real_, predicted_sex = NA_character_),
    parameters = list(modality = "RNA", pseudocount = 1), auto_threshold = TRUE, male_threshold = NULL,
    female_threshold = NULL, default_male = 1, default_female = 0.1, counts_type = "raw", species = "human",
    atac_matrix = FALSE, own_markers = TRUE, donor_labels = NULL, input = NULL, replicate_labels = NULL,
    cell_metadata = NULL, n_files = NULL, verbose = FALSE), "uncalibrated")
  expect_equal(res$parameters$threshold_method, "uncalibrated")
  expect_equal(res$results$predicted_sex, rep("uncalibrated", 3))
  expect_false("mixed_signal" %in% names(res$results))
})

test_that("most replicates ambiguous with the defaults gives a warning", {
  sig <- data.frame(replicate = paste0("r", 1:5), male_signal = 50, female_signal = c(100, 120, 90, 110, 100))
  w <- testthat::capture_warnings(predictSex(sig, modality = "RNA", species = "human", verbose = FALSE))
  expect_true(any(grepl("Most replicates \\(5 of 5\\) are ambiguous", w)))
})

test_that("automatic thresholds are reported in a message, hand-set ones are not", {
  s <- bimodal()
  sig <- data.frame(replicate = paste0("r", 1:20), male_signal = s$male, female_signal = s$female)
  msgs <- testthat::capture_messages(predictSex(sig, modality = "RNA", species = "human"))
  expect_true(any(grepl("Thresholds \\(auto_detected\\)", msgs)))
  msgs <- testthat::capture_messages(
    predictSex(sig, modality = "RNA", species = "human", male_threshold = 1, female_threshold = 0.1))
  expect_false(any(grepl("Thresholds", msgs)))
  expect_silent(predictSex(sig, modality = "RNA", species = "human", verbose = FALSE))
})

# mixed_signal ---------------------------

test_that("RNA replicates with both sexes' signal are flagged, with a warning, and calls unchanged", {
  sig <- data.frame(replicate = paste0("r", 1:6), male_signal = c(80, 90, 0.1, 0.2, 40, 9),
                    female_signal = c(0.1, 0.2, 90, 100, 40, 12))
  expect_warning(res <- predictSex(sig, modality = "RNA", species = "human", male_threshold = 1,
                                   female_threshold = 0.1, verbose = FALSE),
                 "2 of 6 replicate\\(s\\) carry both male and female marker signal")
  expect_equal(res$results$mixed_signal, c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_equal(res$results$predicted_sex, c("M", "M", "F", "F", "ambiguous", "ambiguous"))
})

test_that("mixed_signal: dataset-wide wording, NA without evidence, none for inflated levels", {
  sig <- data.frame(replicate = paste0("r", 1:5), male_signal = c(40, 50, 30, 45, 40),
                    female_signal = c(40, 30, 50, 45, 40), evidence_ok = c(TRUE, TRUE, TRUE, TRUE, FALSE))
  w <- testthat::capture_warnings(res <- predictSex(sig, modality = "RNA", species = "human", male_threshold = 1,
                                                     female_threshold = 0.1, verbose = FALSE))
  expect_true(any(grepl("whole dataset", w)))
  expect_true(is.na(res$results$mixed_signal[5]))
  # CPM over the marker genes alone (e.g. an object holding only them): no flag
  big <- data.frame(replicate = paste0("r", 1:4), male_signal = c(1e5, 1e5, 500, 400),
                    female_signal = c(1e4, 1e4, 4e5, 4e5))
  res <- predictSex(big, modality = "RNA", species = "human", verbose = FALSE)
  expect_false("mixed_signal" %in% names(res$results))
})

test_that("ATAC mixed_signal uses autosomal_reference_counts and is skipped without them", {
  sig <- data.frame(replicate = paste0("r", 1:3), male_signal = c(900, 5, 400), female_signal = c(100, 1600, 600),
                    autosomal_reference_counts = 1e5)
  res <- suppressWarnings(predictSex(sig, modality = "ATAC", species = "human", verbose = FALSE))
  # per million chr21: male 9,000 / 50 / 4,000; female 1,000 / 16,000 / 6,000
  expect_equal(res$results$mixed_signal, c(FALSE, FALSE, TRUE))
  sig$autosomal_reference_counts <- NULL
  res <- suppressWarnings(predictSex(sig, modality = "ATAC", species = "human", verbose = FALSE))
  expect_false("mixed_signal" %in% names(res$results))
})

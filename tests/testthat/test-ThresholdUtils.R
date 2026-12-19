# ---------------------------------------------------------------------------
# .calibrateFromReportedSex
# ---------------------------------------------------------------------------

test_that(".calibrateFromReportedSex finds thresholds that separate clearly-bimodal signal", {
  # 5 clear males (high ratio), 5 clear females (low ratio)
  male_signal   <- c(500, 480, 520, 510, 490,   5,   4,   6,   5,   5)
  female_signal <- c(5,     4,   6,   5,   5, 500, 480, 520, 510, 490)
  reported_std  <- c("M","M","M","M","M","F","F","F","F","F")

  result <- seq2sex:::.calibrateFromReportedSex(
    male_signal, female_signal, reported_std, pseudocount = 1,
    default_male = 1, default_female = 0.1
  )

  expect_equal(result$method, "reported_sex_calibration")
  ratio <- (male_signal + 1) / (female_signal + 1)
  called <- ifelse(ratio > result$male_threshold, "M",
                    ifelse(ratio <= result$female_threshold, "F", "ambiguous"))
  expect_true(all(called == reported_std))
})

test_that(".calibrateFromReportedSex returns NULL with too few known-sex replicates", {
  result <- seq2sex:::.calibrateFromReportedSex(
    male_signal = c(500, 5), female_signal = c(5, 500), reported_std = c("M", "F"),
    pseudocount = 1, default_male = 1, default_female = 0.1
  )
  expect_null(result)
})

test_that(".calibrateFromReportedSex breaks ties toward the modality default", {
  # Symmetric, well-separated signal -- many threshold pairs achieve zero
  # mismatches, so the tie-break should prefer whichever is closest to
  # the supplied default rather than an arbitrary one
  male_signal   <- c(500, 500, 5, 5)
  female_signal <- c(5, 5, 500, 500)
  reported_std  <- c("M", "M", "F", "F")

  result <- seq2sex:::.calibrateFromReportedSex(
    male_signal, female_signal, reported_std, pseudocount = 1,
    default_male = 1, default_female = 0.1
  )

  expect_equal(result$male_threshold, 1)
  expect_equal(result$female_threshold, 0.1)
})

# ---------------------------------------------------------------------------
# .anchorToGap
# ---------------------------------------------------------------------------

test_that(".anchorToGap finds the midpoint (in log10 space) of the nearest real gap", {
  # Values at 1 and 100 -- the only real gap is between them, regardless
  # of where threshold starts within it
  result <- seq2sex:::.anchorToGap(ratio = c(1, 100), threshold = 5)
  expect_equal(result, 10^((log10(1) + log10(100)) / 2))
})

test_that(".anchorToGap anchors to the NEAREST gap, not just any gap, when there are several", {
  # Three clusters: near 1, near 10, near 1000. A threshold sitting just
  # above 10 should anchor to the gap between 10 and 1000, not the one
  # between 1 and 10 -- it's on the wrong side of that one entirely.
  result <- seq2sex:::.anchorToGap(ratio = c(1, 1, 10, 10, 1000, 1000), threshold = 11)
  expect_equal(result, 10^((log10(10) + log10(1000)) / 2))
})

test_that(".anchorToGap falls back to the input threshold when nothing exists on one side", {
  # Nothing in the data is above 1000
  result <- seq2sex:::.anchorToGap(ratio = c(1, 5, 10), threshold = 1000)
  expect_equal(result, 1000)
})

# ---------------------------------------------------------------------------
# .calibrateFromReportedSex + gap-anchoring together
# ---------------------------------------------------------------------------

test_that(".calibrateFromReportedSex anchors the threshold to the real cluster edge, not just past the outlier", {
  # Like the outlier test below, but with the male cluster far away (ratio
  # ~500): the threshold should land near that cluster, not just above the
  # outlier (ratio ~2.67).
  male_signal   <- c(rep(5, 10), rep(50000, 10), 15)
  female_signal <- c(rep(500, 10), rep(5, 10), 5)
  reported_std  <- c(rep("F", 10), rep("M", 10), "F")

  result <- seq2sex:::.calibrateFromReportedSex(
    male_signal, female_signal, reported_std, pseudocount = 1,
    default_male = 0.5, default_female = 0.1
  )

  outlier_ratio <- (15 + 1) / (5 + 1)
  m_cluster_ratio <- (50000 + 1) / (5 + 1)

  # Still correctly ambiguous, not swept into the male cluster
  expect_true(outlier_ratio <= result$male_threshold)
  # But no longer sitting right on top of the outlier either -- roughly
  # midway (in log space) to where the real male cluster begins, not
  # just barely past it
  expect_true(result$male_threshold > outlier_ratio * 2)
  expect_true(result$male_threshold < m_cluster_ratio / 2)
})

test_that(".findTwoGroups finds two groups in clearly bimodal data", {
  set.seed(1)
  x <- c(rnorm(10, 2, 0.2), rnorm(10, -2, 0.2))
  g <- seq2sex:::.findTwoGroups(x)
  expect_false(is.null(g))
  expect_true(g$centre_high > 1.5 && g$centre_low < -1.5)
})

test_that(".findTwoGroups finds no groups in one group with noise", {
  set.seed(2)
  expect_null(seq2sex:::.findTwoGroups(rnorm(30, -2, 0.3)))
})

test_that(".findTwoGroups splits off a single far replicate", {
  set.seed(3)
  g <- seq2sex:::.findTwoGroups(c(rnorm(20, -2, 0.2), 2))
  expect_false(is.null(g))
  expect_equal(g$centre_high, 2)
})

test_that(".groupThresholds sits at each group's inner edge, and never crosses", {
  th <- seq2sex:::.groupThresholds(list(centre_low = -2, centre_high = 2, spread_low = 0.1, spread_high = 0.1))
  expect_equal(unname(log10(th)), c(1, -1))
  th <- seq2sex:::.groupThresholds(list(centre_low = -0.8, centre_high = 0.8, spread_low = 0.1, spread_high = 0.1))
  expect_true(th[["female"]] < th[["male"]])
})

# ---------------------------------------------------------------------------
# .autoThresholds -- order of methods
# ---------------------------------------------------------------------------

bimodal_signal <- function(n = 10, seed = 3) {
  set.seed(seed)
  list(male = pmax(c(rnorm(n, 500, 20), rnorm(n, 5, 1)), 0.01),
       female = pmax(c(rnorm(n, 5, 1), rnorm(n, 500, 20)), 0.01))
}

test_that(".autoThresholds uses two groups when the data split, with or without reported sex", {
  s <- bimodal_signal()
  r0 <- seq2sex:::.autoThresholds(s$male, s$female, reported_sex = NULL, pseudocount = 1,
                                  default_male = 1, default_female = 0.1)
  r1 <- seq2sex:::.autoThresholds(s$male, s$female, reported_sex = rep(c("M", "F"), each = 10), pseudocount = 1,
                                  default_male = 1, default_female = 0.1)
  expect_equal(r0$method, "two_groups")
  expect_equal(r1$method, "two_groups")
  expect_true(is.na(r1$note))
})

test_that(".autoThresholds two groups follow the data's scale", {
  s <- bimodal_signal()
  r1 <- seq2sex:::.autoThresholds(s$male, s$female, NULL, 1, 1, 0.1)
  r30 <- seq2sex:::.autoThresholds(s$male * 30, s$female, NULL, 1, 1, 0.1)
  expect_equal(r30$method, "two_groups")
  expect_gt(r30$male_threshold, r1$male_threshold * 5)
})

test_that(".autoThresholds fits to reported sex when there are no clear groups", {
  # Overlapping signal: no two groups, but 4 M and 4 F reported
  male_signal   <- c(30, 20, 12, 8, 6, 4, 3, 2)
  female_signal <- c(2, 3, 4, 6, 8, 12, 20, 30)
  reported_sex  <- c("M", "M", "M", "M", "F", "F", "F", "F")
  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)
  expect_equal(result$method, "reported_sex_calibration")
})

test_that(".autoThresholds calls a single-sex dataset by the defaults when they are clear", {
  set.seed(4)
  male_signal   <- pmax(rnorm(15, 5, 1), 0.01)
  female_signal <- pmax(rnorm(15, 500, 20), 0.01)
  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex = NULL, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)
  expect_equal(result[c("male_threshold", "female_threshold", "method")],
               list(male_threshold = 1, female_threshold = 0.1, method = "default"))
  expect_match(result$note, "one group .* called female")
})

test_that(".autoThresholds uses the defaults with too few replicates and too few labels", {
  result <- seq2sex:::.autoThresholds(c(500, 5, 50), c(5, 500, 50), reported_sex = c("M", "F", "unknown"),
                                      pseudocount = 1, default_male = 1, default_female = 0.1)
  expect_equal(result$method, "default")
  expect_match(result$note, "too few")
})

# ---------------------------------------------------------------------------
# predictSex() integration -- validation of the NULL/"auto"/numeric forms
# ---------------------------------------------------------------------------

test_that("predictSex errors when male_threshold is not NULL, 'auto', or numeric", {
  counts <- makeTestCounts()
  expect_error(
    predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
              replicate_labels = colnames(counts), male_threshold = "not_auto",
              male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")),
    "male_threshold must be NULL"
  )
})

test_that("predictSex errors when one threshold is auto and the other is manual", {
  counts <- makeTestCounts()
  expect_error(
    predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
              replicate_labels = colnames(counts), male_threshold = "auto", female_threshold = 0.1,
              male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")),
    "Setting only one of them is not supported"
  )
})

test_that("predictSex's manual thresholds are unaffected by the auto-calibration machinery", {
  counts <- makeTestCounts()
  output <- predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
                       replicate_labels = colnames(counts), male_threshold = 2, female_threshold = 0.2,
                       male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

  expect_equal(output$parameters$male_threshold, 2)
  expect_equal(output$parameters$female_threshold, 0.2)
  expect_equal(output$parameters$threshold_method, "manual")
})

test_that("predictSex's default (NULL) thresholds fall back to the modality default for a tiny fixture, recording that method", {
  counts <- makeTestCounts()
  output <- predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
                       replicate_labels = colnames(counts),
                       male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

  # makeTestCounts() has only 4 replicates -- too few for either
  # calibration tier, so this should fall straight through to the same
  # modality default predictSex() has always used
  expect_equal(output$parameters$threshold_method, "default")
  expect_equal(output$parameters$male_threshold, 1)
  expect_equal(output$parameters$female_threshold, 0.1)
})

test_that("predictSex's explicit 'auto' string behaves the same as leaving thresholds at NULL", {
  counts <- makeTestCounts()
  output <- predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
                       replicate_labels = colnames(counts),
                       male_threshold = "auto", female_threshold = "auto",
                       male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

  expect_equal(output$parameters$threshold_method, "default")
})

test_that("predictSex's auto-calibration recalibrates from real reported_sex-labeled RNA signal", {
  # 8 replicates, bimodal signal, reported M and F: enough for reported-sex
  # calibration, through predictSex() with extractRNA() mocked
  testthat::local_mocked_bindings(
    extractRNA = function(...) {
      tibble::tibble(
        replicate = paste0("s", 1:8),
        male_signal   = c(500, 480, 520, 510, 5, 4, 6, 5),
        female_signal = c(5, 4, 6, 5, 500, 480, 520, 510),
        evidence_ok = TRUE
      )
    },
    .package = "seq2sex"
  )

  reported <- stats::setNames(c(rep("M", 4), rep("F", 4)), paste0("s", 1:8))

  output <- predictSex(verbose = FALSE, input = matrix(0, 1, 8, dimnames = list("g", paste0("s", 1:8))),
                       modality = "RNA", species = "human",
                       replicate_labels = paste0("s", 1:8), reported_sex = reported)

  expect_equal(output$parameters$threshold_method, "two_groups")
  expect_true(all(!output$results$sex_mismatch))
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds: rows that failed extraction (batch mode's error
# column) keep their NA ratio and call, not "insufficient_evidence"
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds leaves failed rows' NA predicted_sex/ratio untouched", {
  results <- tibble::tibble(
    replicate = c("a", "b"),
    male_signal = NA_real_, female_signal = NA_real_,
    ratio = NA_real_, predicted_sex = NA_character_,
    error = c("some extraction error", "another extraction error")
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_true(all(is.na(out$results$predicted_sex)))
  expect_true(all(is.na(out$results$ratio)))
  expect_equal(out$method, "default")
})

test_that(".applyAutoThresholds classifies successful rows normally even when some rows in the same batch failed", {
  results <- tibble::tibble(
    replicate = c("a", "b", "c"),
    male_signal = c(500, NA, 5), female_signal = c(5, NA, 500),
    ratio = c(NA_real_, NA_real_, NA_real_),
    predicted_sex = c(NA_character_, NA_character_, NA_character_),
    error = c(NA_character_, "extraction failed", NA_character_)
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_equal(out$results$predicted_sex[out$results$replicate == "a"], "M")
  expect_equal(out$results$predicted_sex[out$results$replicate == "c"], "F")
  expect_true(is.na(out$results$predicted_sex[out$results$replicate == "b"]))
})

test_that(".applyAutoThresholds re-derives sex_mismatch as NA for an unrecognized reported_sex, not a mismatch", {
  results <- tibble::tibble(
    replicate = c("a", "b", "c", "d"),
    male_signal   = c(500, 480, 5, 4),
    female_signal = c(5, 4, 500, 480),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c("M", "unknown", "F", "M")
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  # "b" has an unrecognized label, so sex_mismatch is NA. "d" is a real
  # mismatch (female-like signal, reported male) and must stay TRUE.
  expect_true(is.na(out$results$sex_mismatch[out$results$replicate == "b"]))
  expect_false(out$results$sex_mismatch[out$results$replicate == "a"])
  expect_false(out$results$sex_mismatch[out$results$replicate == "c"])
  expect_true(out$results$sex_mismatch[out$results$replicate == "d"])
})

# ---------------------------------------------------------------------------
# .calibrateFromReportedSex: an outlier in the gap between two clusters
# should be "ambiguous", not a wrong confident call
# ---------------------------------------------------------------------------

test_that(".calibrateFromReportedSex widens the ambiguous zone around a genuine outlier rather than guessing wrong", {
  # 10 female-like and 10 male-like replicates, plus one reported F with an
  # intermediate ratio. Counting only disagreements would not prefer
  # "ambiguous" over "M" for it; the weighted penalty should.
  male_signal   <- c(rep(5, 10), rep(500, 10), 15)
  female_signal <- c(rep(500, 10), rep(5, 10), 5)
  reported_std  <- c(rep("F", 10), rep("M", 10), "F")

  result <- seq2sex:::.calibrateFromReportedSex(
    male_signal, female_signal, reported_std, pseudocount = 1,
    default_male = 0.5, default_female = 0.1
  )

  outlier_ratio <- (15 + 1) / (5 + 1)
  expect_true(outlier_ratio <= result$male_threshold)
  expect_true(outlier_ratio > result$female_threshold)

  # And the two clean clusters are still called correctly -- this isn't
  # just trivially widening the ambiguous zone to cover everything
  called <- ifelse((male_signal + 1) / (female_signal + 1) > result$male_threshold, "M",
                    ifelse((male_signal + 1) / (female_signal + 1) <= result$female_threshold, "F", "ambiguous"))
  expect_true(all(called[1:10] == "F"))
  expect_true(all(called[11:20] == "M"))
})

# ---------------------------------------------------------------------------
# .autoThresholds: a run reported all one sex keeps the defaults, even when
# the signal looks bimodal
# ---------------------------------------------------------------------------

test_that(".autoThresholds keeps two groups when reported sex disagrees, and warns", {
  # Two clear groups, but every replicate is reported "F": the data win, the
  # 8 male-like replicates become mismatches, and a warning says so
  set.seed(6)
  male_signal   <- pmax(c(rnorm(8, 500, 20), rnorm(8, 5, 1)), 0.01)
  female_signal <- pmax(c(rnorm(8, 5, 1), rnorm(8, 500, 20)), 0.01)
  expect_warning(result <- seq2sex:::.autoThresholds(male_signal, female_signal, rep("F", 16), pseudocount = 1,
                                                     default_male = 1, default_female = 0.1),
                 "only 8 of 16")
  expect_equal(result$method, "two_groups")
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds: insufficient_evidence rows are left out of
# calibration but still reclassified
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds excludes insufficient_evidence rows from calibration, but still reclassifies them", {
  # 4 M, 4 F, plus one row reported "F" with a male-like ratio and
  # evidence_ok = FALSE, which must not affect the thresholds.
  results <- tibble::tibble(
    replicate = paste0("r", 1:9),
    male_signal   = c(rep(500, 4), rep(5, 4), 500),
    female_signal = c(rep(5, 4), rep(500, 4), 5),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c(rep("M", 4), rep("F", 4), "F"),
    evidence_ok = c(rep(TRUE, 8), FALSE)
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_equal(out$method, "two_groups")
  # Forced to insufficient_evidence regardless of threshold
  # (evidence_ok=FALSE), not "M" despite its male-looking ratio
  expect_equal(out$results$predicted_sex[9], "insufficient_evidence")
  # The 8 clean replicates are still confidently, correctly classified
  expect_equal(out$results$predicted_sex[1:4], rep("M", 4))
  expect_equal(out$results$predicted_sex[5:8], rep("F", 4))
})


# ---------------------------------------------------------------------------
# .applyAutoThresholds: a marker class absent from the dataset (single-sex
# RNA data) skips calibration
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds skips calibration and uses single-class thresholds when a marker class was absent", {
  # Male signal is zero (class absent). Reported-sex calibration would
  # otherwise move the thresholds to hide the 4 reported-M replicates that
  # look female.
  results <- tibble::tibble(
    replicate = paste0("r", 1:8),
    male_signal = rep(0, 8),
    female_signal = c(500, 480, 520, 510, 490, 505, 495, 500),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c(rep("F", 4), rep("M", 4)),
    evidence_ok = TRUE,
    absent_marker_class = "male"
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_equal(out$method, "single_class_default")
  expect_equal(out$male_threshold, 1 / 3)
  expect_equal(out$female_threshold, 1 / 21)
  expect_equal(out$results$predicted_sex, rep("F", 8))
  expect_equal(out$results$sex_mismatch, c(rep(FALSE, 4), rep(TRUE, 4)))

  # Contrast: the same rows without the absent-class marker DO calibrate, so
  # it's the marker that causes the skip
  results$absent_marker_class <- NULL
  out_calibrated <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                                   default_male = 1, default_female = 0.1)
  expect_equal(out_calibrated$method, "reported_sex_calibration")
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds -- WGS-style row with zero female signal (pseudocount 0)
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds handles a zero-female-signal row (pseudocount 0, evidence_ok = FALSE) without distorting calibration", {
  # r5 has zero female (chrX) signal, so its ratio is infinite with
  # pseudocount = 0. It must be excluded from calibration and come out as
  # insufficient_evidence, while the 4 normal rows are classified correctly.
  results <- tibble::tibble(
    replicate = paste0("r", 1:5),
    male_signal   = c(2, 2, 0.1, 0.1, 2),
    female_signal = c(1, 1, 1, 1, 0),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c("M", "M", "F", "F", "F"),
    evidence_ok = c(TRUE, TRUE, TRUE, TRUE, FALSE)
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 0,
                                        default_male = 0.5, default_female = 0.2)

  expect_equal(out$method, "reported_sex_calibration")
  expect_equal(out$results$predicted_sex, c("M", "M", "F", "F", "insufficient_evidence"))
  expect_true(is.infinite(out$results$ratio[5]))
})

# ---------------------------------------------------------------------------
# Single-class rule: the absent sex can be called, with a depth gate
# ---------------------------------------------------------------------------

test_that("female markers absent: low male signal is F, high is M, in between ambiguous", {
  # Mixed-sex dataset whose gene models lack XIST (female_signal identically 0)
  results <- tibble::tibble(
    replicate = paste0("r", 1:6),
    male_signal = c(150, 230, 80, 0.3, 0.05, 3),
    female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c("M", "M", "M", "F", "F", "F"),
    evidence_ok = TRUE, library_size = 5e6,
    n_male_genes_measured = 6L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)
  expect_equal(out$method, "single_class_default")
  expect_equal(out$male_threshold, 6)
  expect_equal(out$female_threshold, 2)
  expect_equal(out$results$predicted_sex, c("M", "M", "M", "F", "F", "ambiguous"))
  expect_equal(out$results$sex_mismatch, c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
})

test_that("an all-male dataset without its XIST row is still called M", {
  results <- tibble::tibble(
    replicate = paste0("m", 1:4), male_signal = c(60, 90, 120, 45), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 2e6, n_male_genes_measured = 5L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 1, 0.1)
  expect_equal(out$results$predicted_sex, rep("M", 4))
})

test_that("an absence call on a shallow replicate is insufficient_evidence", {
  # 1 male gene measured, 1e5 reads: at 5 CPM a male would give 0.5 reads,
  # so zero male signal says nothing. The M call (signal present) stands.
  results <- tibble::tibble(
    replicate = c("deep_f", "shallow_f", "shallow_m"), male_signal = c(0, 0, 200), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = c(5e6, 1e5, 1e5), n_male_genes_measured = 1L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 1, 0.1)
  expect_equal(out$results$predicted_sex, c("F", "insufficient_evidence", "M"))
})

test_that("male markers absent: high female signal is F, low is M", {
  results <- tibble::tibble(
    replicate = paste0("r", 1:3), male_signal = 0, female_signal = c(900, 0.5, 8),
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e6, n_male_genes_measured = 0L, n_female_genes_measured = 2L,
    absent_marker_class = "male"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 1, 0.1)
  expect_equal(out$results$predicted_sex, c("F", "M", "ambiguous"))
})

test_that("pseudocount 0 with an absent class falls back to 1 with a warning", {
  results <- tibble::tibble(
    replicate = c("a", "b"), male_signal = c(100, 0), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    absent_marker_class = "female"
  )
  expect_warning(out <- seq2sex:::.applyAutoThresholds(results, TRUE, 0, 1, 0.1), "pseudocount 1")
  expect_equal(out$results$predicted_sex, c("M", "F"))
})

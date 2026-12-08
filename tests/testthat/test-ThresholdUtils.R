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
  # Same shape as the outlier test further down, but with the male cluster much
  # further away (ratio ~500) -- a threshold that just barely clears the
  # outlier (ratio ~2.67) would sit nowhere near where real male signal
  # actually begins. This confirms it lands out near the real cluster
  # instead of hugging the one hard case.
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

test_that(".calibrateFromValley finds a threshold pair separating a genuinely bimodal distribution", {
  set.seed(1)
  male_signal   <- c(rnorm(10, 500, 20), rnorm(10, 5, 1))
  female_signal <- c(rnorm(10, 5, 1), rnorm(10, 500, 20))
  male_signal   <- pmax(male_signal, 0.01)
  female_signal <- pmax(female_signal, 0.01)

  result <- seq2sex:::.calibrateFromValley(male_signal, female_signal, pseudocount = 1)

  expect_equal(result$method, "valley")
  expect_true(result$female_threshold < result$male_threshold)
  # The valley should sit somewhere between the two true clusters, not
  # off in one corner
  expect_true(result$female_threshold > 0.1 && result$female_threshold < 10)
  expect_true(result$male_threshold > 1 && result$male_threshold < 100)
})

test_that(".calibrateFromValley returns NULL for a single-sex (unimodal) distribution", {
  set.seed(2)
  # All replicates look female-like -- one mode only, no real second peak
  male_signal   <- pmax(rnorm(15, 5, 1), 0.01)
  female_signal <- pmax(rnorm(15, 500, 20), 0.01)

  result <- seq2sex:::.calibrateFromValley(male_signal, female_signal, pseudocount = 1)

  expect_null(result)
})

test_that(".calibrateFromValley returns NULL with too few replicates", {
  result <- seq2sex:::.calibrateFromValley(c(500, 5, 500), c(5, 500, 5), pseudocount = 1)
  expect_null(result)
})

# ---------------------------------------------------------------------------
# .autoThresholds -- tier fall-through
# ---------------------------------------------------------------------------

test_that(".autoThresholds prefers reported-sex calibration when enough known sex is available", {
  male_signal   <- c(500, 480, 520, 510, 5, 4, 6, 5)
  female_signal <- c(5, 4, 6, 5, 500, 480, 520, 510)
  reported_sex  <- c("M", "M", "M", "M", "F", "F", "F", "F")

  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)

  expect_equal(result$method, "reported_sex_calibration")
})

test_that(".autoThresholds falls through to valley-finding without enough known reported sex", {
  set.seed(3)
  male_signal   <- c(rnorm(10, 500, 20), rnorm(10, 5, 1))
  female_signal <- c(rnorm(10, 5, 1), rnorm(10, 500, 20))
  male_signal   <- pmax(male_signal, 0.01)
  female_signal <- pmax(female_signal, 0.01)

  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex = NULL, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)

  expect_equal(result$method, "valley")
})

test_that(".autoThresholds falls through to the modality default for a single-sex dataset with no reported sex", {
  set.seed(4)
  male_signal   <- pmax(rnorm(15, 5, 1), 0.01)
  female_signal <- pmax(rnorm(15, 500, 20), 0.01)

  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex = NULL, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)

  expect_equal(result, list(male_threshold = 1, female_threshold = 0.1, method = "default"))
})

test_that(".autoThresholds falls through to the modality default for a single-sex dataset with all-one reported sex", {
  set.seed(5)
  male_signal   <- pmax(rnorm(15, 5, 1), 0.01)
  female_signal <- pmax(rnorm(15, 500, 20), 0.01)
  reported_sex  <- rep("F", 15)

  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)

  expect_equal(result$method, "default")
})

test_that(".autoThresholds falls through to the modality default with too few replicates for anything", {
  result <- seq2sex:::.autoThresholds(c(500, 5), c(5, 500), reported_sex = c("M", "F"), pseudocount = 1,
                                      default_male = 1, default_female = 0.1)
  expect_equal(result$method, "default")
})

test_that(".autoThresholds does not count an unrecognized reported_sex label toward the known-sex minimum", {
  # Only 1 real M and 1 real F -- below min_known_per_class (2) -- plus
  # one "unknown"-labeled replicate that must NOT be miscounted as a
  # second known label of either class (which would wrongly let
  # calibration proceed with too little real ground truth). Kept under
  # min_replicates_for_valley (6) too, so valley-finding (tier 3) can't
  # confound this specific check.
  male_signal   <- c(500, 5, 50)
  female_signal <- c(5, 500, 50)
  reported_sex  <- c("M", "F", "unknown")

  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)

  expect_equal(result$method, "default")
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
    "mixing one automatic and one manual"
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
  # 8 replicates with clearly bimodal signal and a full reported_sex mix
  # -- enough for the reported-sex calibration tier to actually kick in,
  # via a real (mocked) predictSex() call end to end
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

  expect_equal(output$parameters$threshold_method, "reported_sex_calibration")
  expect_true(all(!output$results$sex_mismatch))
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds -- rows that failed extraction entirely (batch
# mode's error column) must keep their existing NA ratio/predicted_sex,
# not get relabeled "insufficient_evidence" by the recalibration step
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

  # "b" is masked as unrecognized here to isolate the specific claim: an
  # unrecognized label -> NA, not a mismatch, regardless of what the
  # underlying signal would have called. "d" is a genuine mismatch
  # (signal looks female, but reported male) kept alongside it to
  # confirm real mismatches still get flagged correctly -- this isn't
  # just suppressing sex_mismatch across the board.
  expect_true(is.na(out$results$sex_mismatch[out$results$replicate == "b"]))
  expect_false(out$results$sex_mismatch[out$results$replicate == "a"])
  expect_false(out$results$sex_mismatch[out$results$replicate == "c"])
  expect_true(out$results$sex_mismatch[out$results$replicate == "d"])
})

# ---------------------------------------------------------------------------
# .calibrateFromReportedSex -- an isolated outlier sitting in the gap
# between two clean clusters should be absorbed into "ambiguous", not
# forced into a confident (and wrong) call just because it happens to
# sit slightly closer to one threshold than the other
# ---------------------------------------------------------------------------

test_that(".calibrateFromReportedSex widens the ambiguous zone around a genuine outlier rather than guessing wrong", {
  # Two clean, well-separated clusters (10 female-like, 10 male-like),
  # plus one isolated point sitting alone in the gap between them --
  # reported F, but with signal that looks intermediate, not confidently
  # female. A calibration that just minimizes raw disagreement has no
  # reason to prefer calling this one "ambiguous" over "M"; this checks
  # that it does anyway.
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
# .autoThresholds -- all-one-sex shortcut overrides valley-finding even
# when the signal itself happens to look genuinely bimodal
# ---------------------------------------------------------------------------

test_that(".autoThresholds skips valley-finding entirely when reported_sex indicates all-one-sex, even if the signal looks genuinely bimodal", {
  set.seed(6)
  # Deliberately bimodal-LOOKING signal (two well-separated clusters) --
  # exactly the shape valley-finding would normally split on -- but
  # reported_sex says every replicate is "F". Confirms the all-one-sex
  # shortcut overrides what the distribution's shape alone would suggest,
  # rather than letting a spurious "valley" through just because the
  # signal happens to cluster into two groups.
  male_signal   <- c(rnorm(8, 500, 20), rnorm(8, 5, 1))
  female_signal <- c(rnorm(8, 5, 1), rnorm(8, 500, 20))
  male_signal   <- pmax(male_signal, 0.01)
  female_signal <- pmax(female_signal, 0.01)
  reported_sex  <- rep("F", 16)

  result <- seq2sex:::.autoThresholds(male_signal, female_signal, reported_sex, pseudocount = 1,
                                      default_male = 1, default_female = 0.1)

  expect_equal(result$method, "default")
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds -- insufficient_evidence rows excluded from
# calibration, but still reclassified
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds excludes insufficient_evidence rows from calibration, but still reclassifies them", {
  # 4 clean M, 4 clean F, plus one row reported "F" but with a
  # male-looking ratio and evidence_ok=FALSE. If this row leaked into
  # calibration it would be visible to the grid search as a "reported F,
  # looks like M" case; excluded, it never influences where the
  # threshold lands at all.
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

  expect_equal(out$method, "reported_sex_calibration")
  # Forced to insufficient_evidence regardless of threshold
  # (evidence_ok=FALSE), not "M" despite its male-looking ratio
  expect_equal(out$results$predicted_sex[9], "insufficient_evidence")
  # The 8 clean replicates are still confidently, correctly classified
  expect_equal(out$results$predicted_sex[1:4], rep("M", 4))
  expect_equal(out$results$predicted_sex[5:8], rep("F", 4))
})


# ---------------------------------------------------------------------------
# .applyAutoThresholds -- a marker class entirely absent from the dataset
# (single-sex RNA data) skips calibration
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds skips calibration and uses single-class thresholds when a marker class was absent", {
  # Male-associated signal is identically zero (class absent). With a mixed
  # reported_sex this would otherwise trigger reported-sex calibration, which
  # could move the thresholds to "explain away" the 4 reported-M replicates
  # that look female.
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

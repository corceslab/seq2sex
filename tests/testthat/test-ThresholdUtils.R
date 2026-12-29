# predictSex() threshold arguments and .applyAutoThresholds() (see also
# test-threshold-routing.R)

test_that("predictSex errors when male_threshold is not NULL, 'auto', or numeric", {
  counts <- makeTestCounts()
  expect_error(
    predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
              sample_labels = colnames(counts), male_threshold = "not_auto",
              male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")),
    "male_threshold must be NULL"
  )
})

test_that("predictSex errors when one threshold is auto and the other is manual", {
  counts <- makeTestCounts()
  expect_error(
    predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
              sample_labels = colnames(counts), male_threshold = "auto", female_threshold = 0.1,
              male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")),
    "Setting only one of them is not supported"
  )
})

test_that("predictSex's manual thresholds are used as given", {
  counts <- makeTestCounts()
  output <- predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
                       sample_labels = colnames(counts), male_threshold = 2, female_threshold = 0.2,
                       male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

  expect_equal(output$parameters$male_threshold, 2)
  expect_equal(output$parameters$female_threshold, 0.2)
  expect_equal(output$parameters$threshold_method, "manual")
})

test_that("predictSex's default (NULL) thresholds are chosen automatically and recorded", {
  counts <- makeTestCounts()
  output <- predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
                       sample_labels = colnames(counts),
                       male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

  # Own markers, so the defaults do not apply; the 4 samples split into
  # a male and a female group, so the thresholds come from the data
  expect_equal(output$parameters$threshold_method, "auto_detected")
  expect_true(output$parameters$male_threshold > output$parameters$female_threshold)
})

test_that("predictSex's explicit 'auto' string behaves the same as leaving thresholds at NULL", {
  counts <- makeTestCounts()
  output <- predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
                       sample_labels = colnames(counts),
                       male_threshold = "auto", female_threshold = "auto",
                       male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

  expect_equal(output$parameters$threshold_method, "auto_detected")
})

test_that("predictSex sets thresholds from a male and a female group in RNA signal", {
  # 8 samples, bimodal signal, through predictSex() with extractRNA() mocked
  testthat::local_mocked_bindings(
    extractRNA = function(...) {
      tibble::tibble(
        sample = paste0("s", 1:8),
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
                       sample_labels = paste0("s", 1:8), reported_sex = reported)

  expect_equal(output$parameters$threshold_method, "auto_detected")
  expect_true(all(!output$results$sex_mismatch))
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds: rows that failed extraction (batch mode's error
# column) keep their NA ratio and call, not "insufficient_evidence"
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds leaves failed rows' NA predicted_sex/ratio untouched", {
  results <- tibble::tibble(
    sample = c("a", "b"),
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
    sample = c("a", "b", "c"),
    male_signal = c(500, NA, 5), female_signal = c(5, NA, 500),
    ratio = c(NA_real_, NA_real_, NA_real_),
    predicted_sex = c(NA_character_, NA_character_, NA_character_),
    error = c(NA_character_, "extraction failed", NA_character_)
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_equal(out$results$predicted_sex[out$results$sample == "a"], "M")
  expect_equal(out$results$predicted_sex[out$results$sample == "c"], "F")
  expect_true(is.na(out$results$predicted_sex[out$results$sample == "b"]))
})

test_that(".applyAutoThresholds re-derives sex_mismatch as NA for an unrecognized reported_sex, not a mismatch", {
  results <- tibble::tibble(
    sample = c("a", "b", "c", "d"),
    male_signal   = c(500, 480, 5, 4),
    female_signal = c(5, 4, 500, 480),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c("M", "unknown", "F", "M")
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  # "b" has an unrecognized label, so sex_mismatch is NA. "d" is a real
  # mismatch (female-like signal, reported male) and must stay TRUE.
  expect_true(is.na(out$results$sex_mismatch[out$results$sample == "b"]))
  expect_false(out$results$sex_mismatch[out$results$sample == "a"])
  expect_false(out$results$sex_mismatch[out$results$sample == "c"])
  expect_true(out$results$sex_mismatch[out$results$sample == "d"])
})

# ---------------------------------------------------------------------------
# .applyAutoThresholds: insufficient_evidence rows are left out of calibration
# and still reported as insufficient_evidence
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds excludes insufficient_evidence rows from calibration, but still reclassifies them", {
  # 4 M, 4 F, plus one row reported "F" with a male-like ratio and
  # evidence_ok = FALSE, which must not affect the thresholds.
  results <- tibble::tibble(
    sample = paste0("r", 1:9),
    male_signal   = c(rep(500, 4), rep(5, 4), 500),
    female_signal = c(rep(5, 4), rep(500, 4), 5),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c(rep("M", 4), rep("F", 4), "F"),
    evidence_ok = c(rep(TRUE, 8), FALSE)
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_equal(out$method, "auto_detected")
  # Forced to insufficient_evidence regardless of threshold
  # (evidence_ok=FALSE), not "M" despite its male-looking ratio
  expect_equal(out$results$predicted_sex[9], "insufficient_evidence")
  # The 8 clean samples are still confidently, correctly classified
  expect_equal(out$results$predicted_sex[1:4], rep("M", 4))
  expect_equal(out$results$predicted_sex[5:8], rep("F", 4))
})


# ---------------------------------------------------------------------------
# .applyAutoThresholds: a marker class absent from the dataset (single-sex
# RNA data) skips calibration
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds uses the single-marker-class thresholds when a marker class was absent", {
  # Male signal is zero (class absent). The 4 reported-M samples that look
  # female are mismatches; the reported sex does not move the thresholds.
  results <- tibble::tibble(
    sample = paste0("r", 1:8),
    male_signal = rep(0, 8),
    female_signal = c(500, 480, 520, 510, 490, 505, 495, 500),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c(rep("F", 4), rep("M", 4)),
    evidence_ok = TRUE,
    absent_marker_class = "male"
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)

  expect_equal(out$method, "default")
  expect_equal(out$markers_used, "female_only")
  expect_equal(out$male_threshold, 1 / 3)
  expect_equal(out$female_threshold, 1 / 21)
  expect_equal(out$results$predicted_sex, rep("F", 8))
  expect_equal(out$results$sex_mismatch, c(rep(FALSE, 4), rep(TRUE, 4)))

})

# ---------------------------------------------------------------------------
# .applyAutoThresholds -- WGS-style row with zero female signal (pseudocount 0)
# ---------------------------------------------------------------------------

test_that(".applyAutoThresholds handles a zero-female-signal row (pseudocount 0, evidence_ok = FALSE) without distorting calibration", {
  # r5 has zero female (chrX) signal, so its ratio is infinite with
  # pseudocount = 0. It must be excluded from calibration and come out as
  # insufficient_evidence, while the 4 normal rows are classified correctly.
  results <- tibble::tibble(
    sample = paste0("r", 1:5),
    male_signal   = c(2, 2, 0.1, 0.1, 2),
    female_signal = c(1, 1, 1, 1, 0),
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c("M", "M", "F", "F", "F"),
    evidence_ok = c(TRUE, TRUE, TRUE, TRUE, FALSE)
  )

  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 0,
                                        default_male = 0.5, default_female = 0.2, modality = "WGS")

  expect_equal(out$method, "auto_detected")
  expect_equal(out$results$predicted_sex, c("M", "M", "F", "F", "insufficient_evidence"))
  expect_true(is.infinite(out$results$ratio[5]))
})

# ---------------------------------------------------------------------------
# Single-marker-class rule: the absent sex can be called, with a depth gate
# ---------------------------------------------------------------------------

test_that("female markers absent: low male signal is F, high is M, in between ambiguous", {
  # Mixed-sex dataset whose gene models lack XIST (female_signal identically 0)
  # 3 samples: too few for two groups, so the default single-marker-class cutoffs
  results <- tibble::tibble(
    sample = paste0("r", 1:3),
    male_signal = c(150, 0.3, 3),
    female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_,
    reported_sex = c("M", "F", "F"),
    evidence_ok = TRUE, library_size = 5e6,
    n_male_genes_measured = 6L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, auto_threshold = TRUE, pseudocount = 1,
                                        default_male = 1, default_female = 0.1)
  expect_equal(out$method, "default")
  expect_equal(out$markers_used, "male_only")
  expect_equal(out$male_threshold, 11)   # (10 CPM + pseudocount 1) / 1
  expect_equal(out$female_threshold, 2)
  expect_equal(out$results$predicted_sex, c("M", "F", "ambiguous"))
  expect_equal(out$results$sex_mismatch, c(FALSE, FALSE, TRUE))
})

test_that("an all-male dataset without its XIST row is still called M", {
  results <- tibble::tibble(
    sample = paste0("m", 1:4), male_signal = c(60, 90, 120, 45), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 2e6, n_male_genes_measured = 5L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 1, 0.1)
  expect_equal(out$results$predicted_sex, rep("M", 4))
})

test_that("an absence call on a shallow sample is insufficient_evidence", {
  # 1 male gene measured, 1e5 reads: at 10 CPM a male would give 1 read,
  # so zero male signal says nothing. The M call (signal present) stands.
  results <- tibble::tibble(
    sample = c("deep_f", "shallow_f", "shallow_m"), male_signal = c(0, 0, 200), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = c(5e6, 1e5, 1e5), n_male_genes_measured = 1L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 1, 0.1)
  expect_equal(out$results$predicted_sex, c("F", "insufficient_evidence", "M"))
})

test_that("male markers absent: high female signal is F, low is M", {
  results <- tibble::tibble(
    sample = paste0("r", 1:3), male_signal = 0, female_signal = c(900, 0.5, 8),
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e6, n_male_genes_measured = 0L, n_female_genes_measured = 2L,
    absent_marker_class = "male"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 1, 0.1)
  expect_equal(out$results$predicted_sex, c("F", "M", "ambiguous"))
})

test_that("pseudocount 0 with an absent class falls back to 1 with a warning", {
  results <- tibble::tibble(
    sample = c("a", "b"), male_signal = c(100, 0), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    absent_marker_class = "female"
  )
  expect_warning(out <- seq2sex:::.applyAutoThresholds(results, TRUE, 0, 1, 0.1), "pseudocount 1")
  expect_equal(out$results$predicted_sex, c("M", "F"))
})

test_that("without female markers the default male cutoff is 10 CPM", {
  results <- tibble::tibble(
    sample = c("s6", "s9", "s12", "s0"), male_signal = c(6, 9, 12, 0), female_signal = 0,
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e7, n_male_genes_measured = 4L, n_female_genes_measured = 0L,
    absent_marker_class = "female"
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 2, 0.1)
  expect_equal(out$results$predicted_sex, c("ambiguous", "ambiguous", "M", "F"))
})

test_that("zero female signal with the female markers measured needs 10 CPM of male signal for M", {
  # Both classes in the data; 3 samples are too few for two groups, so the defaults (ratio > 2) apply
  results <- tibble::tibble(
    sample = c("y5", "y12", "y5_with_xist"), male_signal = c(5, 12, 5), female_signal = c(0, 0, 0.2),
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e6, n_male_genes_measured = 5L, n_female_genes_measured = 2L,
    absent_marker_class = NA_character_
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 2, 0.1)
  expect_equal(out$method, "default")
  expect_equal(out$markers_used, "both")
  # y5: ratio 6 > 2 but female signal 0 and male signal <= 10 CPM; y5_with_xist: ratio 5 is still M
  expect_equal(out$results$predicted_sex, c("ambiguous", "M", "M"))
  expect_match(out$note, "1 sample\\(s\\) with no female marker signal were called ambiguous")
})

test_that("the zero-female-signal rule also applies to auto-detected thresholds, not to manual ones", {
  results <- tibble::tibble(
    sample = paste0("s", 1:9),
    male_signal = c(300, 280, 320, 310, 0.01, 0.02, 0.01, 0.02, 4),
    female_signal = c(0.5, 0.4, 0.6, 0.5, 400, 380, 420, 410, 0),
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e6, n_male_genes_measured = 5L, n_female_genes_measured = 2L,
    absent_marker_class = NA_character_
  )
  out <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 2, 0.1)
  expect_equal(out$method, "auto_detected")
  expect_equal(out$results$predicted_sex[9], "ambiguous")
  expect_equal(out$results$predicted_sex[1:8], rep(c("M", "F"), each = 4))
  # thresholds set by hand are used as given
  res_m <- results
  res_m$predicted_sex <- seq2sex::classifySex(res_m$male_signal, res_m$female_signal, 1, 2, 0.1)$predicted_sex
  man <- seq2sex:::.applyAutoThresholds(res_m, FALSE, 1, 2, 0.1, male_threshold = 2, female_threshold = 0.1)
  expect_equal(man$results$predicted_sex[9], "M")
})

no_signal_set <- function() {
  # two clear groups, plus two samples with almost no signal on either side
  tibble::tibble(
    sample = c(paste0("m", 1:5), paste0("f", 1:6), "none1", "none2"),
    male_signal = c(38, 29, 25, 31, 27, 0.04, 0, 0, 0.007, 0, 0.008, 0.0036, 0.0045),
    female_signal = c(0.18, 11.3, 0.27, 9, 10, 178, 154, 152, 133, 208, 141, 1.0027, 0.7686),
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e7, n_male_genes_measured = 5L, n_female_genes_measured = 2L,
    absent_marker_class = NA_character_
  )
}

test_that("samples with both signals below the pseudocount are not called M or F", {
  out <- seq2sex:::.applyAutoThresholds(no_signal_set(), TRUE, 1, 2, 0.1)
  expect_equal(out$method, "auto_detected")
  expect_lt(out$male_threshold, 0.6)   # the thresholds fall inside the 0.5-2 range
  expect_equal(out$results$predicted_sex[13], "ambiguous")   # both signals below 1
  expect_equal(out$results$predicted_sex[1:11], rep(c("M", "F"), c(5, 6)))
  expect_match(out$note, "1 sample\\(s\\) with male and female signal both below the pseudocount \\(1\\)")
  gate <- seq2sex:::.belowPseudocountGate(no_signal_set(), rep("M", 13), 1)
  expect_equal(gate$n, 1)
  expect_equal(gate$predicted[13], "ambiguous")
})

test_that("a pseudocount below 1 warns about calls with both signals below 1", {
  res <- no_signal_set()
  res$female_signal[13] <- 0.6
  res$male_signal[13] <- 0.7
  expect_warning(out <- seq2sex:::.applyAutoThresholds(res, TRUE, 0.5, 2, 0.1),
                 "pseudocount is 0.5: 1 sample\\(s\\) with male and female signal both below 1 were still called")
  expect_true(out$results$predicted_sex[13] %in% c("M", "F"))
  # no warning with pseudocount 1, where such a sample is ambiguous
  expect_no_warning(out1 <- seq2sex:::.applyAutoThresholds(res, TRUE, 1, 2, 0.1))
  expect_equal(out1$results$predicted_sex[13], "ambiguous")
})

test_that("the below-pseudocount rule leaves thresholds set by hand as given", {
  res <- no_signal_set()
  res$predicted_sex <- seq2sex::classifySex(res$male_signal, res$female_signal, 1, 0.4, 0.05)$predicted_sex
  man <- seq2sex:::.applyAutoThresholds(res, FALSE, 1, 2, 0.1, male_threshold = 0.4, female_threshold = 0.05)
  expect_equal(man$results$predicted_sex[13], "M")
})

test_that("the zero-female-signal rule is not used for normalized data or other modalities", {
  results <- tibble::tibble(
    sample = c("a", "b", "c"), male_signal = c(5, 400, 0.1), female_signal = c(0, 0.5, 300),
    ratio = NA_real_, predicted_sex = NA_character_, evidence_ok = TRUE,
    library_size = 5e6, n_male_genes_measured = 5L, n_female_genes_measured = 2L,
    absent_marker_class = NA_character_
  )
  wgs <- seq2sex:::.applyAutoThresholds(results, TRUE, 1, 0.5, 0.2, modality = "WGS")
  expect_equal(wgs$results$predicted_sex[1], "M")
  gate <- seq2sex:::.noFemaleSignalMaleGate(results, c("M", "M", "F"))
  expect_equal(gate$predicted, c("ambiguous", "M", "F"))
  expect_equal(gate$n, 1)
})

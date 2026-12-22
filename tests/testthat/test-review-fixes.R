# Depth checks, missing evidence, counts_type and messages ---------------------------

test_that("manual thresholds keep the depth check for a single marker class", {
  # No Y genes in the data: the call rests on XIST alone. r2 has no XIST and
  # too small a library to expect 10 XIST reads at the cutoff, so its "M"
  # (absence of female signal) is not trusted.
  counts <- matrix(c(500, 0, 400, 600,
                     99500, 2000, 99600, 99400), nrow = 2, byrow = TRUE,
                   dimnames = list(c("geneX1", "geneOther"), paste0("r", 1:4)))
  expect_warning(
    r <- predictSex(counts, modality = "RNA", species = "human", replicate_labels = colnames(counts),
                    female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE),
    "None of the 2 male-associated")
  expect_equal(r$parameters$threshold_method, "manual")
  expect_equal(r$parameters$markers_used, "female_only")
  expect_equal(r$results$predicted_sex[r$results$replicate == "r2"], "insufficient_evidence")
  expect_equal(r$results$predicted_sex[r$results$replicate == "r1"], "F")
})

test_that("a missing evidence_ok value means insufficient evidence", {
  st <- data.frame(replicate = paste0("r", 1:4), male_signal = c(100, 0, 90, 1),
                   female_signal = c(0, 300, 1, 280), evidence_ok = c(TRUE, TRUE, NA, TRUE))
  r <- predictSex(st, modality = "RNA", species = "human", verbose = FALSE)
  expect_equal(r$results$predicted_sex[3], "insufficient_evidence")
  expect_equal(classifySex(c(100, 0), c(0, 100), evidence_ok = c(NA, TRUE))$predicted_sex,
               c("insufficient_evidence", "F"))
})

test_that("classifySex refuses negative signal", {
  expect_error(classifySex(-10, 5), "must not be negative")
})

test_that("n_cores is checked", {
  expect_error(predictSex(makeTestCounts(), modality = "RNA", n_cores = NA, verbose = FALSE), "n_cores")
})

test_that("the minimum marker reads used is recorded in parameters", {
  counts <- makeTestCounts()
  r <- suppressMessages(predictSex(counts, modality = "RNA", species = "human",
                                   replicate_labels = colnames(counts),
                                   female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
                                   male_threshold = 1, female_threshold = 0.1, verbose = FALSE))
  expect_equal(r$parameters$min_marker_reads_per_replicate, 20)
})

test_that("verbose = FALSE hides information messages but keeps the results", {
  counts <- makeTestCounts()
  run <- function(v) predictSex(counts, modality = "RNA", species = "human", replicate_labels = colnames(counts),
                                female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
                                male_threshold = 1, female_threshold = 0.1, verbose = v)
  expect_silent(r <- run(FALSE))
  expect_true(all(is.na(r$results$n_cells)))
  expect_message(run(TRUE), "n_cells is NA")
})

test_that("normalized RNA count files are kept as normalized", {
  d <- tempfile(); dir.create(d)
  f <- file.path(d, "tpm.tsv")
  counts <- makeTestCounts()
  utils::write.table(data.frame(gene = rownames(counts), counts / 3), f, sep = "\t", quote = FALSE,
                     row.names = FALSE)
  r <- suppressWarnings(predictSex(f, modality = "RNA", species = "human", counts_type = "normalized",
                                   female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
                                   verbose = FALSE))
  expect_equal(r$parameters$counts_type, "normalized")
})

test_that("predictSex records the time of each step", {
  counts <- makeTestCounts()
  r <- suppressMessages(predictSex(counts, modality = "RNA", species = "human", replicate_labels = colnames(counts),
                                   female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
                                   male_threshold = 1, female_threshold = 0.1, verbose = FALSE))
  expect_named(r$time, c("total", "step1_setup", "step2_extraction", "step3_classification"))
  expect_equal(nrow(r$time), 1)
  expect_true(all(vapply(r$time, inherits, logical(1), "difftime")))
  steps <- sum(as.numeric(r$time[, -1]))
  expect_equal(steps, as.numeric(r$time$total), tolerance = 1e-6)
  # a signal table has no extraction to speak of; batch mode records time too
  st <- data.frame(replicate = c("a", "b"), male_signal = c(100, 0), female_signal = c(0, 100))
  expect_named(predictSex(st, modality = "RNA", species = "human", verbose = FALSE)$time,
               c("total", "step1_setup", "step2_extraction", "step3_classification"))
})

test_that("verbose progress messages are numbered by step", {
  st <- data.frame(replicate = c("a", "b"), male_signal = c(100, 0), female_signal = c(0, 100))
  msgs <- character(0)
  withCallingHandlers(predictSex(st, modality = "RNA", species = "human"),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_true(any(grepl("\\(Step 1/3\\)", msgs)))
  expect_true(any(grepl("\\(Step 2/3\\)", msgs)))
  expect_true(any(grepl("\\(Step 3/3\\)", msgs)))
  expect_true(any(grepl("Done in [0-9.]+ s", msgs)))
})

# ---------------------------------------------------------------------------
# Tests for plotting functions
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# seq2sexTheme
# ---------------------------------------------------------------------------

test_that("seq2sexTheme returns a ggplot theme", {
  testthat::skip_if_not_installed("ggplot2")

  theme <- seq2sexTheme()

  expect_s3_class(theme, "theme")
  expect_s3_class(theme, "gg")
})

test_that("seq2sexTheme supports axis text rotation", {
  testthat::skip_if_not_installed("ggplot2")

  theme <- seq2sexTheme(rotate_x_axis_text_90 = TRUE, rotate_y_axis_text_90 = TRUE)

  expect_s3_class(theme, "theme")
})

# ---------------------------------------------------------------------------
# seq2sexPalette
# ---------------------------------------------------------------------------

test_that("seq2sexPalette returns the fixed 7-category palette", {
  pal <- seq2sexPalette()

  expect_type(pal, "character")
  expect_length(pal, 7)
  expect_named(pal, c("M", "F", "ambiguous", "insufficient_evidence", "uncalibrated", "mixed", "mismatch"))
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", pal)))
})

test_that("seq2sexPalette returns the specific requested hex values", {
  pal <- seq2sexPalette()

  expect_equal(pal[["M"]], "#00B3EA")
  expect_equal(pal[["F"]], "#FF4D73")
  expect_equal(pal[["insufficient_evidence"]], "#BBBBBB")
  expect_equal(pal[["mismatch"]], "#FFB300")
})

# ---------------------------------------------------------------------------
# getMarkerCPM
# ---------------------------------------------------------------------------

test_that("getMarkerCPM returns correct long-format CPM values for a bulk matrix", {
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  long <- getMarkerCPM(object = counts, markers = markers, replicate_labels = colnames(counts))

  expect_s3_class(long, "tbl_df")
  expect_named(long, c("gene", "class", "replicate", "cpm"))
  # 3 marker genes x 4 replicates
  expect_equal(nrow(long), 12)

  # Spot-check exact values against the same hand-computed numbers used in
  # test-extractRNA.R (library size is 1000 for every replicate in this fixture)
  geneY1_s1 <- long$cpm[long$gene == "geneY1" & long$replicate == "s1"]
  geneX1_s3 <- long$cpm[long$gene == "geneX1" & long$replicate == "s3"]
  geneY1_s3 <- long$cpm[long$gene == "geneY1" & long$replicate == "s3"]

  expect_equal(geneY1_s1, 100000)
  expect_equal(geneX1_s3, 200000)
  expect_equal(geneY1_s3, 0)
})

test_that("getMarkerCPM aggregates a cell matrix into replicates correctly", {
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCellCounts()
  reps <- makeTestCellReplicates()
  markers <- makeTestMarkers()

  long <- getMarkerCPM(object = counts, markers = markers, replicate_labels = reps)

  expect_equal(sort(unique(long$replicate)), c("rep1", "rep2"))
  expect_equal(long$cpm[long$gene == "geneY1" & long$replicate == "rep1"], 100000)
  expect_equal(long$cpm[long$gene == "geneX1" & long$replicate == "rep2"], 200000)
})

test_that("getMarkerCPM does not apply extractRNA's dataset-wide presence check", {
  testthat::skip_if_not_installed("tidyr")

  # Only 1 of 2 male marker genes present as a row -- extractRNA() would error
  # on this (see test-extractRNA.R), but getMarkerCPM() is meant to still
  # work here, since it's the tool for diagnosing exactly this situation.
  counts <- makeTestCounts()
  counts_partial <- counts[rownames(counts) != "geneY2", , drop = FALSE]
  markers <- makeTestMarkers()

  long <- getMarkerCPM(object = counts_partial, markers = markers,
                        replicate_labels = colnames(counts_partial))

  expect_false("geneY2" %in% long$gene)
  expect_true("geneY1" %in% long$gene)
})

# ---------------------------------------------------------------------------
# .mismatchCategory (shared internal helper)
# ---------------------------------------------------------------------------

test_that(".mismatchCategory returns concordant M/F when predicted matches reported", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("M", "F"), reported = c("M", "F"))
  expect_equal(cat, c("M", "F"))
})

test_that(".mismatchCategory flags mismatches with a single category, regardless of direction", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("M", "F"), reported = c("F", "M"))
  expect_equal(cat, c("mismatch", "mismatch"))
})

test_that(".mismatchCategory keeps ambiguous as its own color category regardless of reported sex", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("ambiguous", "ambiguous"), reported = c("F", "M"))
  expect_equal(cat, c("ambiguous", "ambiguous"))
})

test_that(".mismatchCategory keeps insufficient_evidence as its own color category regardless of reported sex", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("insufficient_evidence", "insufficient_evidence"),
                                      reported = c("M", "F"))
  expect_equal(cat, c("insufficient_evidence", "insufficient_evidence"))
})

test_that(".mismatchCategory normalizes lenient reported spellings (male/female)", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("M", "F"), reported = c("male", "female"))
  expect_equal(cat, c("M", "F"))
})

test_that(".mismatchCategory falls back to reported sex alone when predicted is NULL", {
  cat <- seq2sex:::.mismatchCategory(predicted = NULL, reported = c("M", "F"))
  expect_equal(cat, c("M", "F"))
})

test_that(".mismatchCategory falls back to predicted sex alone when reported is NULL", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("M", "F", "ambiguous"), reported = NULL)
  expect_equal(cat, c("M", "F", "ambiguous"))
})

test_that(".mismatchCategory treats an unrecognized reported sex as missing, mixed with real M/F labels", {
  # "unknown" counts as missing: the replicate takes its predicted category
  cat <- seq2sex:::.mismatchCategory(predicted = c("M", "F", "M"),
                                     reported = c("male", "unknown", "female"))
  expect_equal(cat, c("M", "F", "mismatch"))
})

# ---------------------------------------------------------------------------
# .isSexMismatch: the sex_mismatch column. Unlike .mismatchCategory(), it is
# TRUE for "ambiguous" when the reported sex is known (NA for
# insufficient_evidence and uncalibrated)
# ---------------------------------------------------------------------------

test_that(".isSexMismatch is FALSE for concordant M/F calls", {
  result <- seq2sex:::.isSexMismatch(predicted = c("M", "F"), reported = c("M", "F"))
  expect_equal(result, c(FALSE, FALSE))
})

test_that(".isSexMismatch is TRUE for a genuine M/F disagreement", {
  result <- seq2sex:::.isSexMismatch(predicted = c("M", "F"), reported = c("F", "M"))
  expect_equal(result, c(TRUE, TRUE))
})

test_that(".isSexMismatch is TRUE for ambiguous when reported sex is known", {
  result <- seq2sex:::.isSexMismatch(predicted = c("ambiguous", "ambiguous"), reported = c("F", "M"))
  expect_equal(result, c(TRUE, TRUE))
})

test_that(".isSexMismatch is NA for insufficient_evidence even when reported sex is known", {
  result <- seq2sex:::.isSexMismatch(predicted = c("insufficient_evidence", "insufficient_evidence"),
                                     reported = c("M", "F"))
  expect_equal(result, c(NA, NA))
})

test_that(".isSexMismatch is NA when reported is NULL", {
  result <- seq2sex:::.isSexMismatch(predicted = c("M", "F", "ambiguous"), reported = NULL)
  expect_equal(result, c(NA, NA, NA))
})

test_that(".isSexMismatch normalizes lenient reported spellings (male/female)", {
  result <- seq2sex:::.isSexMismatch(predicted = c("M", "F"), reported = c("male", "female"))
  expect_equal(result, c(FALSE, FALSE))
})

test_that(".isSexMismatch is NA for an unrecognized reported sex, mixed with real M/F labels", {
  result <- seq2sex:::.isSexMismatch(predicted = c("M", "F", "M"),
                                     reported = c("male", "unknown", "female"))
  expect_equal(result, c(FALSE, NA, TRUE))
})

# ---------------------------------------------------------------------------
# .orderByCategoryPriority (shared internal helper)
# ---------------------------------------------------------------------------

test_that(".orderByCategoryPriority sorts F, M, insufficient_evidence, ambiguous, mismatch bottom to top", {
  df <- data.frame(
    id = 1:5,
    plot_category = c("mismatch", "ambiguous", "insufficient_evidence", "M", "F")
  )

  ordered <- seq2sex:::.orderByCategoryPriority(df)

  expect_equal(ordered$plot_category, c("F", "M", "insufficient_evidence", "ambiguous", "mismatch"))
  # Rows travel with their category, not just the category column alone
  expect_equal(ordered$id, c(5, 4, 3, 2, 1))
})

test_that(".orderByCategoryPriority handles a subset of categories correctly", {
  df <- data.frame(plot_category = c("mismatch", "F", "ambiguous"))

  ordered <- seq2sex:::.orderByCategoryPriority(df)

  expect_equal(ordered$plot_category, c("F", "ambiguous", "mismatch"))
})

test_that(".orderByCategoryPriority is a no-op when every category is already in priority order", {
  df <- data.frame(plot_category = c("F", "M", "ambiguous"))

  ordered <- seq2sex:::.orderByCategoryPriority(df)

  expect_equal(ordered$plot_category, c("F", "M", "ambiguous"))
})

test_that(".orderByCategoryPriority tolerates an all-NA category column", {
  df <- data.frame(id = 1:3, plot_category = rep(NA_character_, 3))

  ordered <- seq2sex:::.orderByCategoryPriority(df)

  expect_equal(nrow(ordered), 3)
  expect_true(all(is.na(ordered$plot_category)))
})

# ---------------------------------------------------------------------------
# .mismatchSubtitleLines (shared internal helper)
# ---------------------------------------------------------------------------

test_that(".mismatchSubtitleLines returns NULL when nothing is flagged", {
  df <- data.frame(replicate = c("a", "b"), reported_sex = c("M", "F"),
                    predicted_sex = c("M", "F"), mismatch = c(FALSE, FALSE))

  expect_null(seq2sex:::.mismatchSubtitleLines(df))
})

# ---------------------------------------------------------------------------
# plotMarkerGenes
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes colors by reported_sex alone when predicted_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts), reported_sex = reported)

  expect_true("reported_sex" %in% names(p$data))
  expect_false("predicted_sex" %in% names(p$data))
  # No predicted_sex means no mismatch is possible -- plot_category just
  # reflects the (normalized) reported label directly
  expect_setequal(p$data$plot_category[p$data$replicate == "s1"], "M")
  # NA, not FALSE -- there's no predicted_sex to compare reported_sex
  # against, same as predictSex()'s own sex_mismatch column in that situation
  expect_true(all(is.na(p$data$mismatch)))
  # predicted_sex is absent but reported_sex is present -- the color is
  # coming from reported_sex alone here, so the legend should say so
  expect_equal(p$labels$fill, "Reported sex")
})

test_that("plotMarkerGenes normalizes lenient reported_sex spellings (male/female)", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "male", s2 = "male", s3 = "female", s4 = "female")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts), reported_sex = reported)

  expect_setequal(unique(p$data$reported_sex), c("M", "F"))
})

test_that("plotMarkerGenes subtitle is unset when nothing mismatches", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted)

  expect_true(all(!p$data$mismatch))
  expect_length(p$layers, 1)
  expect_null(p$labels$subtitle)
})

test_that("plotMarkerGenes respects an explicit subtitle override, skipping auto-generation", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "F", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        title = "My title", subtitle = "My subtitle")

  expect_equal(p$labels$title, "My title")
  expect_equal(p$labels$subtitle, "My subtitle")
})

# ---------------------------------------------------------------------------
# plotMarkerGenes legend title: "Predicted sex", or "Reported sex" when only
# reported_sex is given
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes fill label is 'Predicted sex' when predicted_sex is supplied, even alongside reported_sex", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "F", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted)

  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotMarkerGenes fill label is 'Predicted sex' when only predicted_sex is supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts), predicted_sex = predicted)

  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotMarkerGenes dotplot fill label is 'Reported sex' when only reported_sex is supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts), reported_sex = reported,
                        plot_type = "dotplot")

  expect_equal(p$labels$fill, "Reported sex")
})

test_that("plotMarkerGenes dotplot fill label is 'Predicted sex' when predicted_sex is supplied, even alongside reported_sex", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "F", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotMarkerGenes errors on an invalid plot_type", {
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  expect_error(
    plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                    replicate_labels = colnames(counts), plot_type = "not_a_type"),
    "should be one of"
  )
})

# ---------------------------------------------------------------------------
# plotMarkerGenes, plot_type = "dotplot"
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes dotplot adds no ggrepel layer when nothing mismatches", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  expect_length(p$layers, 1)
})

test_that("plotMarkerGenes dotplot draws mismatched points last (on top), per-gene", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  # s2 mismatches (reported F, predicted M); s1/s3/s4 are concordant
  reported  <- c(s1 = "M", s2 = "F", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  # Within each gene's facet, the mismatched replicate's row should be last
  by_gene <- split(p$data, p$data$gene)
  for (gene_data in by_gene) {
    expect_equal(gene_data$plot_category[nrow(gene_data)], "mismatch")
  }
})

# ---------------------------------------------------------------------------
# plotSexRatio
# ---------------------------------------------------------------------------

test_that("plotSexRatio returns a ggplot for classifySex() output", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))

  p <- plotSexRatio(results)

  expect_s3_class(p, "ggplot")
})

test_that("plotSexRatio respects log_scale = FALSE", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexRatio(results, log_scale = FALSE)

  expect_setequal(p$data$plot_value, results$ratio)
})

test_that("plotSexRatio errors clearly when required columns are missing", {
  testthat::skip_if_not_installed("ggplot2")

  expect_error(
    plotSexRatio(data.frame(not_ratio = 1:3)),
    "ratio.*sex"
  )
})

test_that("plotSexRatio colors by the combined category when reported_sex is present", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  # Predicted M, F, ambiguous; the first replicate's reported sex differs, so
  # its category is "mismatch". The ambiguous replicate keeps its own color,
  # although the subtitle lists it as a mismatch (tested below).
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results)

  expect_setequal(p$data$plot_category, c("mismatch", "F", "ambiguous"))
  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotSexRatio normalizes lenient reported_sex spellings (male/female) for coloring", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  results$reported_sex <- c("male", "female")

  p <- plotSexRatio(results)

  expect_setequal(p$data$plot_category, c("M", "F"))
})

test_that("plotSexRatio falls back to coloring by predicted sex when reported_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexRatio(results)

  expect_setequal(p$data$plot_category, results$predicted_sex)
  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotSexRatio respects an explicit subtitle override, skipping auto-generation", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  results$replicate <- c("a", "b", "c")
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results, subtitle = "My subtitle")

  expect_equal(p$labels$subtitle, "My subtitle")
})



# ---------------------------------------------------------------------------
# plotSexSignal
# ---------------------------------------------------------------------------

test_that("plotSexSignal returns a ggplot for classifySex() output", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))

  p <- plotSexSignal(results)

  expect_s3_class(p, "ggplot")
})

test_that("plotSexSignal respects log_scale = FALSE", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexSignal(results, log_scale = FALSE)

  # plotSexSignal reorders rows (.orderByCategoryPriority()), so compare
  # (x, y) pairs as a set; a swap of x and y within a row is still caught
  expect_setequal(paste(p$data$plot_x, p$data$plot_y),
                   paste(results$female_signal, results$male_signal))
})

test_that("plotSexSignal errors clearly when required columns are missing", {
  testthat::skip_if_not_installed("ggplot2")

  expect_error(
    plotSexSignal(data.frame(male_signal = 1:3)),
    "male_signal.*female_signal.*predicted_sex"
  )
})

test_that("plotSexSignal colors by the combined category when reported_sex is present", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  # Same fixture as the plotSexRatio tests: predicted M, F, ambiguous, first
  # replicate's reported sex differs. The ambiguous replicate keeps its own color
  # (the subtitle test below lists it as a mismatch).
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexSignal(results)

  # Categories: mismatch (replicate 1), F (replicate 2), ambiguous (replicate 3).
  # .orderByCategoryPriority() (F, M, uncalibrated, insufficient_evidence,
  # ambiguous, mismatch) puts F first and mismatch last (drawn on top)
  expect_equal(p$data$plot_category, c("F", "ambiguous", "mismatch"))
  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotSexSignal falls back to coloring by predicted sex when reported_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexSignal(results)

  # predicted_sex is M, F -- reordered by z-order priority (F before M),
  # not left in the original row order
  expect_equal(p$data$plot_category, c("F", "M"))
  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotSexSignal respects an explicit subtitle override, skipping auto-generation", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  results$replicate <- c("a", "b", "c")
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexSignal(results, subtitle = "My subtitle")

  expect_equal(p$labels$subtitle, "My subtitle")
})

# ---------------------------------------------------------------------------
# .resolvePredictSexInput (shared internal helper)
# ---------------------------------------------------------------------------

test_that(".resolvePredictSexInput passes a plain tibble through unchanged, using defaults", {
  df <- data.frame(ratio = c(1, 2))

  resolved <- seq2sex:::.resolvePredictSexInput(df, NULL, NULL, default_male = 1, default_female = 0.1)

  expect_identical(resolved$results, df)
  expect_equal(resolved$male_threshold, 1)
  expect_equal(resolved$female_threshold, 0.1)
})

test_that(".resolvePredictSexInput respects explicit thresholds over defaults for a plain tibble", {
  df <- data.frame(ratio = c(1, 2))

  resolved <- seq2sex:::.resolvePredictSexInput(df, 2, 0.05, default_male = 1, default_female = 0.1)

  expect_equal(resolved$male_threshold, 2)
  expect_equal(resolved$female_threshold, 0.05)
})

test_that(".resolvePredictSexInput extracts results/thresholds from a predictSex()-shaped list", {
  output <- list(
    results = data.frame(ratio = c(1, 2)),
    parameters = list(male_threshold = 0.5, female_threshold = 0.3)
  )

  resolved <- seq2sex:::.resolvePredictSexInput(output, NULL, NULL, default_male = 1, default_female = 0.1)

  expect_identical(resolved$results, output$results)
  expect_equal(resolved$male_threshold, 0.5)
  expect_equal(resolved$female_threshold, 0.3)
})

test_that(".resolvePredictSexInput lets an explicit threshold override a predictSex()-shaped list's parameters", {
  output <- list(
    results = data.frame(ratio = c(1, 2)),
    parameters = list(male_threshold = 0.5, female_threshold = 0.3)
  )

  resolved <- seq2sex:::.resolvePredictSexInput(output, 2, NULL, default_male = 1, default_female = 0.1)

  # male_threshold explicitly overridden -- takes precedence over parameters
  expect_equal(resolved$male_threshold, 2)
  # female_threshold left NULL -- still pulled from parameters
  expect_equal(resolved$female_threshold, 0.3)
})

# ---------------------------------------------------------------------------
# plotSexRatio/plotSexSignal accepting predictSex()'s list output directly
# ---------------------------------------------------------------------------

test_that("plotSexSignal keeps a zero-signal replicate visible instead of dropping it via log10(0) = -Inf", {
  testthat::skip_if_not_installed("ggplot2")

  # Zero female signal: without the pseudocount, log10(0) = -Inf and ggplot2
  # drops the point without notice
  results <- classifySex(male_signal = c(500, 5), female_signal = c(5, 0))

  p <- plotSexSignal(results)

  expect_true(all(is.finite(p$data$plot_x)))
  expect_true(all(is.finite(p$data$plot_y)))
  expect_equal(nrow(p$data), 2)
})

# ---------------------------------------------------------------------------
# getMarkerCPM -- a marker class entirely absent from the object
# ---------------------------------------------------------------------------

test_that("getMarkerCPM works, without error or warning, when a whole marker class is absent", {
  testthat::skip_if_not_installed("tidyr")

  # No male marker rows at all (single-sex dataset with zero-count genes
  # filtered out). extractRNA() warns and treats male signal as zero here;
  # getMarkerCPM() just returns the genes that exist.
  counts <- makeTestCounts()
  counts_no_male <- counts[!rownames(counts) %in% c("geneY1", "geneY2"), , drop = FALSE]

  expect_warning(
    long <- getMarkerCPM(object = counts_no_male, markers = makeTestMarkers(),
                         replicate_labels = colnames(counts_no_male)),
    regexp = NA
  )
  expect_equal(unique(long$gene), "geneX1")
  expect_false(any(long$class == "male"))
})

# ---------------------------------------------------------------------------
# Samples that can't be plotted (non-finite value) are listed in the subtitle
# ---------------------------------------------------------------------------
#
# With the WGS pseudocount of 0, zero chrX signal gives an infinite ratio and
# zero chrY signal a ratio of 0, which a log scale cannot show. These
# replicates are left out of the plot data and listed in the subtitle as
# "<replicate>: <predicted_sex> (not plotted)".

wgs_zero_results <- function() {
  results <- classifySex(
    male_signal = c(2, 0.1, 2, 0), female_signal = c(1, 1, 0, 1),
    pseudocount = 0, male_threshold = 0.5, female_threshold = 0.2,
    evidence_ok = c(TRUE, TRUE, FALSE, TRUE)
  )
  # a, b: normal M/F.  c: zero chrX -> insufficient_evidence, infinite ratio.
  # d: zero chrY, normal chrX -> confident F, but ratio 0 (-Inf on the log scale)
  results$replicate <- c("a", "b", "c", "d")
  list(results = results,
       parameters = list(male_threshold = 0.5, female_threshold = 0.2, pseudocount = 0))
}

test_that(".notPlottedSubtitleLines returns NULL when every row is plottable", {
  df <- data.frame(replicate = c("a", "b"), predicted_sex = c("M", "F"), plot_x = c(0, 1), plot_y = c(1, 0))
  expect_null(seq2sex:::.notPlottedSubtitleLines(df, c("plot_x", "plot_y")))
})

test_that(".notPlottedSubtitleLines lists each non-finite row as 'replicate: call (not plotted)'", {
  df <- data.frame(replicate = c("a", "b", "c"),
                   predicted_sex = c("M", "insufficient_evidence", "F"),
                   plot_x = c(0, -Inf, 1), plot_y = c(1, 0, NA))
  lines <- seq2sex:::.notPlottedSubtitleLines(df, c("plot_x", "plot_y"))
  expect_equal(lines, c("b: insufficient_evidence (not plotted)", "c: F (not plotted)"))
})

test_that(".notPlottedSubtitleLines labels an NA call 'no call'", {
  df <- data.frame(replicate = "a", predicted_sex = NA_character_, plot_value = NA_real_)
  expect_equal(seq2sex:::.notPlottedSubtitleLines(df, "plot_value"), "a: no call (not plotted)")
})

test_that(".notPlottedSubtitleLines summarizes by call past the threshold, and without a replicate column", {
  df <- data.frame(replicate = paste0("r", 1:12),
                   predicted_sex = c(rep("insufficient_evidence", 9), rep("F", 3)),
                   plot_value = Inf)
  expect_equal(seq2sex:::.notPlottedSubtitleLines(df, "plot_value"),
               c("9 replicates: insufficient_evidence (not plotted)", "3 replicates: F (not plotted)"))

  no_rep <- data.frame(predicted_sex = c("insufficient_evidence", "insufficient_evidence"), plot_value = c(Inf, Inf))
  expect_equal(seq2sex:::.notPlottedSubtitleLines(no_rep, "plot_value"),
               "2 replicates: insufficient_evidence (not plotted)")
})

test_that("an explicit subtitle suppresses the not-plotted lines too", {
  testthat::skip_if_not_installed("ggplot2")

  p <- plotSexSignal(wgs_zero_results(), subtitle = "My subtitle")
  expect_equal(p$labels$subtitle, "My subtitle")
})


# ---------------------------------------------------------------------------
# Mismatch subtitle text
# ---------------------------------------------------------------------------

mismatch_df <- function(n) {
  data.frame(replicate = paste0("r", seq_len(n)), reported_sex = "M", predicted_sex = "F", mismatch = TRUE)
}

test_that(".mismatchSubtitleLines gives one line per replicate, then counts past the threshold", {
  expect_equal(seq2sex:::.mismatchSubtitleLines(mismatch_df(2)),
               c("r1: reported M, predicted F", "r2: reported M, predicted F"))
  expect_length(seq2sex:::.mismatchSubtitleLines(mismatch_df(10)), 10)
  big <- rbind(mismatch_df(11), data.frame(replicate = "x", reported_sex = "F", predicted_sex = "M", mismatch = TRUE))
  expect_equal(seq2sex:::.mismatchSubtitleLines(big),
               c("11 replicates: reported M, predicted F", "1 replicates: reported F, predicted M"))
  expect_length(seq2sex:::.mismatchSubtitleLines(mismatch_df(5), summarize_threshold = 3), 1)
})

test_that(".mismatchSubtitle puts up to 3 mismatches on one line", {
  expect_equal(seq2sex:::.mismatchSubtitle(mismatch_df(1)), "Mismatch: r1 (reported M, predicted F)")
  expect_equal(seq2sex:::.mismatchSubtitle(mismatch_df(2)),
               "Mismatches: r1 (reported M, predicted F), r2 (reported M, predicted F)")
  expect_equal(strsplit(seq2sex:::.mismatchSubtitle(mismatch_df(4)), "\n")[[1]][1], "Mismatches:")
  expect_null(seq2sex:::.mismatchSubtitle(transform(mismatch_df(2), mismatch = FALSE)))
})

test_that("log-scale axis labels are plain numbers", {
  expect_equal(seq2sex:::.plainNumbers(c(0.01, 1, 100, 10000)), c("0.01", "1", "100", "10,000"))
})

# ---------------------------------------------------------------------------
# plotMarkerGenes
# ---------------------------------------------------------------------------

marker_results <- function(counts = makeTestCounts()) {
  predictSex(counts, modality = "RNA", species = "human", replicate_labels = colnames(counts),
             female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
             reported_sex = c(s1 = "M", s2 = "F", s3 = "F", s4 = "F"),
             male_threshold = 1, female_threshold = 0.1, verbose = FALSE)
}

test_that("plotMarkerGenes uses the shipped markers for the species when markers is NULL", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  captured <- NULL
  testthat::local_mocked_bindings(getSexMarkers = function(...) { captured <<- list(...); makeTestMarkers() },
                                  .package = "seq2sex")
  p <- expect_warning(plotMarkerGenes(counts, replicate_labels = colnames(counts), verbose = FALSE), NA)
  expect_equal(captured$species, "human")
  expect_s3_class(p, "ggplot")
  expect_warning(plotMarkerGenes(counts, markers = makeTestMarkers(), species = "human",
                                 replicate_labels = colnames(counts), verbose = FALSE), "species")
})

test_that("plotMarkerGenes takes the calls and reported sex from a predictSex() result", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  res <- marker_results(counts)
  p <- plotMarkerGenes(counts, results = res, markers = makeTestMarkers(), replicate_labels = colnames(counts),
                       verbose = FALSE)
  expect_equal(p$labels$fill, "Predicted sex")
  expect_equal(p$labels$subtitle, "Mismatch: s2 (reported F, predicted M)")
  s2 <- p$data[p$data$replicate == "s2", ]
  expect_true(all(s2$plot_category == "mismatch"))
})

test_that("plotMarkerGenes plots log10(CPM + 1), or CPM", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  p <- plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts), verbose = FALSE)
  expect_equal(p$data$plot_value, log10(p$data$cpm + 1))
  expect_equal(p$labels$y, seq2sex:::.LOG10_CPM_LABEL)
  lin <- plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts),
                         log_scale = FALSE, verbose = FALSE)
  expect_equal(lin$data$plot_value, lin$data$cpm)
  expect_equal(lin$labels$y, "CPM")
})

test_that("plotMarkerGenes names markers that are not in the data in the caption", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  mk <- rbind(makeTestMarkers(), tibble::tibble(gene = "geneMissing", class = "male"))
  p <- plotMarkerGenes(counts, markers = mk, replicate_labels = colnames(counts), verbose = FALSE)
  expect_equal(p$labels$caption, "Not in the data: geneMissing")
})

test_that("plotMarkerGenes refuses unnamed sex vectors of the wrong length and non-RNA results", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  expect_error(plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts),
                               predicted_sex = c("M", "F"), verbose = FALSE), "one value per replicate")
  atac <- list(results = tibble::tibble(replicate = "a"), parameters = list(modality = "ATAC"))
  expect_error(plotMarkerGenes(counts, results = atac, markers = makeTestMarkers(),
                               replicate_labels = colnames(counts), verbose = FALSE), "for RNA")
})

# ---------------------------------------------------------------------------
# plotSexRatio / plotSexSignal subtitles, scales and data
# ---------------------------------------------------------------------------

test_that("the ratio and signal plots list mismatches in the subtitle, not the thresholds", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  results$replicate <- c("a", "b")
  out <- list(results = results, parameters = list(male_threshold = 0.5, female_threshold = 0.3,
                                                   threshold_method = "manual", pseudocount = 1))
  expect_null(plotSexRatio(out)$labels$subtitle)
  out$results$reported_sex <- c("F", "F")
  expect_equal(plotSexRatio(out)$labels$subtitle, "Mismatch: a (reported F, predicted M)")
  sub <- plotSexSignal(out)$labels$subtitle
  expect_equal(sub, "Mismatch: a (reported F, predicted M)")
  expect_null(plotSexSignal(results)$labels$subtitle)
})

test_that("plotSexRatio draws the thresholds from the parameters, or as given", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  out <- list(results = results, parameters = list(male_threshold = 0.5, female_threshold = 0.3))
  vline <- function(p) p$layers[[which(vapply(p$layers, function(l) class(l$geom)[1], "") == "GeomVline")]]
  expect_equal(sort(vline(plotSexRatio(out))$data$xintercept), log10(c(0.3, 0.5)))
  expect_equal(sort(vline(plotSexRatio(out, male_threshold = 2))$data$xintercept), log10(c(0.3, 2)))
})

test_that("plotSexSignal plots log10(signal + pseudocount), with the pseudocount from the parameters", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 0), female_signal = c(10, 500), pseudocount = 5)
  out <- list(results = results, parameters = list(male_threshold = 1, female_threshold = 0.1, pseudocount = 5,
                                                   modality = "RNA"))
  p <- plotSexSignal(out)
  expect_equal(p$data$plot_x[order(p$data$female_signal)], log10(c(15, 505)))
  expect_equal(p$labels$x, quote(log[10] * "(female-associated signal + 5)"))
})

test_that("plotSexSignal centers the thresholds on the diagonal of a square window", {
  testthat::skip_if_not_installed("ggplot2")
  out <- wgs_zero_results()
  p <- plotSexSignal(out)
  expect_equal(p$labels$y, quote(log[10] * "(male-associated signal)"))
  lims <- p$coordinates$limits
  expect_equal(diff(lims$x), diff(lims$y))
  # the line midway between the thresholds runs through the center of the window
  mid <- (log10(0.5) + log10(0.2)) / 2
  expect_equal(mean(lims$y) - mean(lims$x), mid)
  expect_equal(p$coordinates$ratio, 1)
})

test_that("replicates that cannot be plotted are left out and listed after the mismatches", {
  testthat::skip_if_not_installed("ggplot2")
  out <- wgs_zero_results()
  p <- plotSexRatio(out)
  expect_equal(sort(p$data$replicate), c("a", "b"))
  expect_equal(strsplit(p$labels$subtitle, "\n")[[1]],
               c("c: insufficient_evidence (not plotted)", "d: F (not plotted)"))
  out$results$reported_sex <- c("M", "F", "M", "M")
  lines <- strsplit(plotSexSignal(out)$labels$subtitle, "\n")[[1]]
  expect_equal(lines, c("Mismatch: d (reported M, predicted F)",
                            "c: insufficient_evidence (not plotted)", "d: F (not plotted)"))
  # everything finite: no subtitle
  fine <- classifySex(male_signal = c(500, 5), female_signal = c(5, 0))
  expect_null(plotSexRatio(fine)$labels$subtitle)
  expect_null(plotSexSignal(fine)$labels$subtitle)
})

test_that("plotMarkerGenes has one panel per gene, female markers first, split by reported sex", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  p <- plotMarkerGenes(counts, results = marker_results(counts), markers = makeTestMarkers(),
                       replicate_labels = colnames(counts), verbose = FALSE)
  expect_equal(levels(p$data$gene)[1], "geneX1")
  expect_true(inherits(p$facet, "FacetWrap"))
  expect_equal(p$labels$x, "Reported sex")
  expect_setequal(as.character(p$data$x_group), c("F", "M"))
  # without a reported sex there is one group per panel
  q <- plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts), verbose = FALSE)
  expect_equal(levels(q$data$x_group), "Unknown")
  expect_true(all(is.na(q$data$plot_category)))
})

test_that("plotMarkerGenes colors each gene's header by its class when ggh4x is installed", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggh4x")
  counts <- makeTestCounts()
  p <- plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts), verbose = FALSE)
  expect_true(inherits(p$facet, "FacetWrap2"))
  el <- p$facet$strip$given_elements
  fills <- vapply(el$background_x, function(e) e$fill, "")
  # genes in panel order: geneX1 (female), geneY1, geneY2 (male)
  expect_equal(unname(fills), unname(seq2sexPalette()[c("F", "M", "M")]))
  expect_equal(el$text_x[[1]]$colour, "white")
  expect_equal(el$text_x[[1]]$face, "bold.italic")
})

test_that("plotMarkerGenes labels mismatches in every panel", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggrepel")
  counts <- makeTestCounts()
  p <- plotMarkerGenes(counts, results = marker_results(counts), markers = makeTestMarkers(),
                       replicate_labels = colnames(counts), verbose = FALSE)
  label_layer <- p$layers[[which(vapply(p$layers, function(l) class(l$geom)[1], "") == "GeomTextRepel")]]
  labelled <- label_layer$data[label_layer$data$mismatch_label != "", ]
  expect_setequal(as.character(labelled$gene), c("geneX1", "geneY1", "geneY2"))
  expect_true(all(labelled$replicate == "s2"))
})

test_that("plotMarkerGenes histogram has one panel per gene and counts replicates", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  p <- plotMarkerGenes(counts, results = marker_results(counts), markers = makeTestMarkers(),
                       replicate_labels = colnames(counts), plot_type = "histogram", verbose = FALSE)
  expect_true(inherits(p$facet, "FacetWrap"))
  expect_equal(p$labels$y, "Number of replicates")
  expect_equal(p$labels$x, seq2sex:::.LOG10_CPM_LABEL)
})


test_that("plotSexRatio dot plot has one row per reported sex and labels mismatches", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("ggrepel")
  results <- classifySex(male_signal = c(500, 1, 300), female_signal = c(10, 500, 1))
  results$replicate <- c("a", "b", "c")
  results$reported_sex <- c("M", "F", "F")
  p <- plotSexRatio(results)
  expect_setequal(as.character(p$data$y_group), c("F", "M"))
  expect_equal(p$labels$y, "Reported sex")
  expect_equal(p$labels$x, quote(log[10] * "(male / female marker signal)"))
  label_layer <- p$layers[[which(vapply(p$layers, function(l) class(l$geom)[1], "") == "GeomTextRepel")]]
  expect_equal(label_layer$data$replicate[label_layer$data$mismatch_label != ""], "c")
  h <- plotSexRatio(results, plot_type = "histogram")
  expect_equal(h$labels$y, "Number of replicates")
  # no reported sex: one row labeled Unknown
  results$reported_sex <- NULL
  expect_equal(levels(plotSexRatio(results)$data$y_group), "Unknown")
})

# The two dashed threshold lines of plotSexSignal(), as data frames (x, y)
signal_threshold_lines <- function(p) {
  is_line <- vapply(p$layers, function(l) inherits(l$geom, "GeomLine"), logical(1))
  lapply(p$layers[is_line], function(l) l$data)
}

test_that("plotSexSignal draws the thresholds as y = x + log10(t) on the log scale", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  out <- list(results = results, parameters = list(male_threshold = 0.5, female_threshold = 0.3))
  lines <- signal_threshold_lines(plotSexSignal(out))
  expect_length(lines, 2)
  expect_equal(unname(sort(vapply(lines, function(d) unique(round(d$y - d$x, 8)), 0))), sort(round(log10(c(0.3, 0.5)), 8)))
})

test_that("plotSexSignal draws the thresholds as male = t * female + pc * (t - 1) on the linear scale", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  lines <- signal_threshold_lines(plotSexSignal(results, male_threshold = 2, female_threshold = 0.5,
                                                pseudocount = 5, log_scale = FALSE))
  # every point on a line has ratio t
  ratios <- vapply(lines, function(d) unique(round((d$y + 5) / (d$x + 5), 8)), 0)
  expect_equal(unname(sort(ratios)), c(0.5, 2))
})

test_that("plotSexSignal shades the zones and draws no lines for uncalibrated results", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  p <- plotSexSignal(results)
  expect_equal(sum(vapply(p$layers, function(l) inherits(l$geom, "GeomRibbon"), logical(1))), 3)
  out <- list(results = results, parameters = list(male_threshold = NA, female_threshold = NA))
  q <- plotSexSignal(out)
  expect_length(signal_threshold_lines(q), 0)
  expect_match(q$labels$subtitle, "uncalibrated")
})

# ---------------------------------------------------------------------------
# Example data and plot inputs
# ---------------------------------------------------------------------------

test_that("sample_data has 12 donors whose calls all match the reported sex", {
  skip_if_not_installed("SeuratObject")
  data(sample_data, package = "seq2sex", envir = environment())
  expect_equal(ncol(sample_data), 600)
  expect_true("other-genes" %in% rownames(sample_data))
  res <- predictSex(sample_data, modality = "RNA", species = "human", replicate_labels = "replicate",
                    reported_sex = "reported_sex", verbose = FALSE)
  expect_equal(nrow(res$results), 12)
  expect_equal(sum(res$results$sex_mismatch), 0)
  expect_setequal(res$results$predicted_sex, c("F", "M"))
})

test_that("plotMarkerGenes maps unnamed sex vectors to sorted replicate names and warns on unmatched names", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()[, c("s3", "s1", "s4", "s2")]
  p <- plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts),
                       predicted_sex = c("M", "M", "F", "F"), verbose = FALSE)
  got <- unique(p$data[, c("replicate", "predicted_sex")])
  expect_equal(got$predicted_sex[match(c("s1", "s2", "s3", "s4"), got$replicate)], c("M", "M", "F", "F"))
  expect_warning(plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts),
                                 predicted_sex = c(x1 = "M", s2 = "F"), verbose = FALSE),
                 "3 of 4 replicates have no predicted_sex")
})

test_that("plotMarkerGenes adds no fill scale or legend title without any sex", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  p <- plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts), verbose = FALSE)
  expect_null(p$labels$fill)
  expect_false(any(vapply(p$scales$scales, function(s) "fill" %in% s$aesthetics, logical(1))))
  expect_silent(print(p))
})

test_that("plotMarkerGenes(verbose = FALSE) prints no messages", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  expect_silent(plotMarkerGenes(counts, markers = makeTestMarkers(), replicate_labels = colnames(counts),
                                verbose = FALSE))
})

test_that("plotSexSignal wraps long subtitle lines", {
  testthat::skip_if_not_installed("ggplot2")
  results <- classifySex(male_signal = c(500, 1, 400, 300), female_signal = c(10, 500, 1, 2))
  results$replicate <- c("a_long_replicate_name", "b_long_replicate_name", "c_long_replicate_name", "d")
  results$reported_sex <- c("F", "F", "F", "F")
  lines <- strsplit(plotSexSignal(results)$labels$subtitle, "\n")[[1]]
  expect_true(all(nchar(lines) <= 62))
})

# ---------------------------------------------------------------------------
# Tests for plotting functions
# ---------------------------------------------------------------------------
#
# Structure mirrors permuteDE's test-PlottingUtils.R: expect_s3_class(p,
# "ggplot") as the baseline check for every plot, plus theme/palette checks
# specific to what those functions return. Where seq2sex's existing
# hand-verified fixtures (helper-test-data.R) make it easy, tests also check
# actual computed values, not just "did it error" -- e.g. getMarkerCPM()'s
# exact CPM numbers, not just its shape.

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
# seq2sexPalette / seq2sexMismatchPalette
# ---------------------------------------------------------------------------

test_that("seq2sexPalette returns the fixed sex-category palette", {
  pal <- seq2sexPalette()

  expect_type(pal, "character")
  expect_length(pal, 4)
  expect_named(pal, c("M", "F", "ambiguous", "insufficient_evidence"))
  # "grey60" isn't hex, so only check the three that are
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", pal[c("M", "F", "ambiguous")])))
})

test_that("seq2sexMismatchPalette extends seq2sexPalette with a single mismatch category", {
  base_pal <- seq2sexPalette()
  pal <- seq2sexMismatchPalette()

  expect_type(pal, "character")
  expect_length(pal, 5)
  expect_named(pal, c(names(base_pal), "mismatch"))
  # Base categories are identical to seq2sexPalette()'s own values, not
  # redefined separately
  expect_equal(pal[names(base_pal)], base_pal)
  expect_true(grepl("^#[0-9A-Fa-f]{6}$", pal["mismatch"]))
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
  expect_named(long, c("gene", "class", "sample", "cpm"))
  # 3 marker genes x 4 samples
  expect_equal(nrow(long), 12)

  # Spot-check exact values against the same hand-computed numbers used in
  # test-extractRNA.R (library size is 1000 for every sample in this fixture)
  geneY1_s1 <- long$cpm[long$gene == "geneY1" & long$sample == "s1"]
  geneX1_s3 <- long$cpm[long$gene == "geneX1" & long$sample == "s3"]
  geneY1_s3 <- long$cpm[long$gene == "geneY1" & long$sample == "s3"]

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

  expect_equal(sort(unique(long$sample)), c("rep1", "rep2"))
  expect_equal(long$cpm[long$gene == "geneY1" & long$sample == "rep1"], 100000)
  expect_equal(long$cpm[long$gene == "geneX1" & long$sample == "rep2"], 200000)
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

test_that(".mismatchCategory keeps ambiguous as-is regardless of reported sex", {
  cat <- seq2sex:::.mismatchCategory(predicted = c("ambiguous", "ambiguous"), reported = c("F", "M"))
  expect_equal(cat, c("ambiguous", "ambiguous"))
})

test_that(".mismatchCategory keeps insufficient_evidence as-is regardless of reported sex", {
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

# ---------------------------------------------------------------------------
# .mismatchSubtitleLines (shared internal helper)
# ---------------------------------------------------------------------------

test_that(".mismatchSubtitleLines returns NULL when nothing is flagged", {
  df <- data.frame(sample = c("a", "b"), reported_sex = c("M", "F"),
                    predicted_sex = c("M", "F"), mismatch = c(FALSE, FALSE))

  expect_null(seq2sex:::.mismatchSubtitleLines(df))
})

test_that(".mismatchSubtitleLines formats one line per flagged sample", {
  df <- data.frame(
    sample = c("a", "b", "c"),
    reported_sex = c("F", "M", "F"),
    predicted_sex = c("M", "M", "F"),
    mismatch = c(TRUE, FALSE, FALSE)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_equal(lines, "a: F (reported), M (predicted)")
})

test_that(".mismatchSubtitleLines returns one line per sample when multiple are flagged", {
  df <- data.frame(
    sample = c("a", "b", "c"),
    reported_sex = c("F", "M", "F"),
    predicted_sex = c("M", "F", "F"),
    mismatch = c(TRUE, TRUE, FALSE)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_equal(lines, c("a: F (reported), M (predicted)", "b: M (reported), F (predicted)"))
})

# ---------------------------------------------------------------------------
# plotMarkerGenes
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes returns a ggplot with no coloring when neither sex is supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(object = counts, markers = markers, replicate_labels = colnames(counts))

  expect_s3_class(p, "ggplot")
  expect_false("reported_sex" %in% names(p$data))
  expect_false("predicted_sex" %in% names(p$data))
  expect_true(all(is.na(p$data$plot_category)))
  expect_true(all(!p$data$mismatch))
})

test_that("plotMarkerGenes colors by reported_sex alone when predicted_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts), reported_sex = reported)

  expect_true("reported_sex" %in% names(p$data))
  expect_false("predicted_sex" %in% names(p$data))
  # No predicted_sex means no mismatch is possible -- plot_category just
  # reflects the (normalized) reported label directly
  expect_setequal(p$data$plot_category[p$data$sample == "s1"], "M")
  expect_true(all(!p$data$mismatch))
})

test_that("plotMarkerGenes normalizes lenient reported_sex spellings (male/female)", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "male", s2 = "male", s3 = "female", s4 = "female")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts), reported_sex = reported)

  expect_setequal(unique(p$data$reported_sex), c("M", "F"))
})

test_that("plotMarkerGenes respects log_transform = FALSE", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts), log_transform = FALSE)

  # plot_value should equal raw cpm, not log1p(cpm), when log_transform = FALSE
  expect_equal(p$data$plot_value, p$data$cpm)
})

test_that("plotMarkerGenes computes plot_category and lists a genuine mismatch in the subtitle", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  # This fixture's predicted sex is M, M, F, F (see helper-test-data.R) --
  # s2 is deliberately given a reported sex that disagrees, to create one
  # genuine mismatch (reported F, predicted M)
  reported  <- c(s1 = "M", s2 = "F", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted)

  expect_setequal(p$data$plot_category[p$data$sample == "s2"], "mismatch")
  expect_setequal(p$data$plot_category[p$data$sample == "s1"], "M")
  expect_true(all(p$data$mismatch[p$data$sample == "s2"]))
  expect_false(any(p$data$mismatch[p$data$sample != "s2"]))

  # No in-plot label or outline anymore -- just the histogram itself
  expect_length(p$layers, 1)
  expect_equal(p$labels$subtitle, "s2: F (reported), M (predicted)")
})

test_that("plotMarkerGenes subtitle is unset when nothing mismatches", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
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

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        title = "My title", subtitle = "My subtitle")

  expect_equal(p$labels$title, "My title")
  expect_equal(p$labels$subtitle, "My subtitle")
})

test_that("plotMarkerGenes errors on an invalid plot_type", {
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  expect_error(
    plotMarkerGenes(object = counts, markers = markers,
                    replicate_labels = colnames(counts), plot_type = "not_a_type"),
    "should be one of"
  )
})

# ---------------------------------------------------------------------------
# plotMarkerGenes, plot_type = "dotplot"
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes dotplot returns a ggplot", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts), plot_type = "dotplot")

  expect_s3_class(p, "ggplot")
  expect_length(p$layers, 1)
})

test_that("plotMarkerGenes dotplot groups by 'All samples' when reported_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts), plot_type = "dotplot")

  expect_true(all(p$data$x_group == "All samples"))
})

test_that("plotMarkerGenes dotplot groups by reported_sex on the x-axis when supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts), reported_sex = reported,
                        plot_type = "dotplot")

  expect_true("reported_sex" %in% names(p$data))
  expect_setequal(unique(p$data$x_group), c("M", "F"))
})

test_that("plotMarkerGenes dotplot adds a ggrepel label layer and the same subtitle for a genuine mismatch", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")
  testthat::skip_if_not_installed("ggrepel")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "F", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  # Base beeswarm layer + one ggrepel text layer -- labeling on the plot
  # itself is unchanged in dotplot mode
  expect_length(p$layers, 2)
  # Non-flagged samples get a blank label, not omitted rows -- so the
  # beeswarm jitter (computed from every row) matches between layers
  flagged_label <- p$layers[[2]]$data$mismatch_label[p$layers[[2]]$data$sample == "s2"]
  expect_true(all(flagged_label == "s2"))
  blank_labels <- p$layers[[2]]$data$mismatch_label[p$layers[[2]]$data$sample != "s2"]
  expect_true(all(blank_labels == ""))
  # Dotplot also gets the same auto-generated subtitle as histogram mode
  expect_equal(p$labels$subtitle, "s2: F (reported), M (predicted)")
})

test_that("plotMarkerGenes dotplot adds no ggrepel layer when nothing mismatches", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported  <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  expect_length(p$layers, 1)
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

  expect_equal(p$data$plot_value, results$ratio)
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
  # Predicted sex here is M, F, ambiguous -- reported_sex is deliberately
  # different for the first sample, to prove the category reflects the
  # combination, not just the reported label alone
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results)

  expect_equal(p$data$plot_category, c("mismatch", "F", "ambiguous"))
  expect_equal(p$labels$fill, "Reported sex")
})

test_that("plotSexRatio normalizes lenient reported_sex spellings (male/female) for coloring", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  results$reported_sex <- c("male", "female")

  p <- plotSexRatio(results)

  expect_equal(p$data$plot_category, c("M", "F"))
})

test_that("plotSexRatio falls back to coloring by predicted sex when reported_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexRatio(results)

  expect_equal(p$data$plot_category, results$predicted_sex)
  expect_equal(p$labels$fill, "Predicted sex")
})

test_that("plotSexRatio lists a genuine mismatch in the subtitle, derived directly from predicted_sex vs reported_sex", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  results$sample <- c("a", "b", "c")
  # Predicted here is M, F, ambiguous -- flip just the first sample's
  # reported sex to create one genuine mismatch. Note this is computed
  # directly from predicted_sex/reported_sex, not a separate precomputed
  # sex_mismatch column -- plotSexRatio() no longer depends on one.
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results)

  expect_s3_class(p, "ggplot")
  # No in-plot label or outline -- always just the histogram + dashed
  # threshold vlines, regardless of whether anything mismatches
  expect_length(p$layers, 2)
  expect_equal(p$labels$subtitle,
               "Dashed lines show classification thresholds\na: F (reported), M (predicted)")
})

test_that("plotSexRatio's subtitle has no mismatch lines when reported_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexRatio(results)

  expect_length(p$layers, 2)
  expect_equal(p$labels$subtitle, "Dashed lines show classification thresholds")
})

test_that("plotSexRatio's subtitle has no mismatch lines when nothing mismatches", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  results$sample <- c("a", "b")
  results$reported_sex <- results$predicted_sex

  p <- plotSexRatio(results)

  expect_length(p$layers, 2)
  expect_equal(p$labels$subtitle, "Dashed lines show classification thresholds")
})

test_that("plotSexRatio respects an explicit subtitle override, skipping auto-generation", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  results$sample <- c("a", "b", "c")
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results, subtitle = "My subtitle")

  expect_equal(p$labels$subtitle, "My subtitle")
})



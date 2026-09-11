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
# seq2sexPalette
# ---------------------------------------------------------------------------

test_that("seq2sexPalette returns the fixed sex-category palette", {
  pal <- seq2sexPalette()

  expect_type(pal, "character")
  expect_length(pal, 4)
  expect_named(pal, c("M", "F", "ambiguous", "insufficient_evidence"))
  # "grey60" isn't hex, so only check the three that are
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", pal[c("M", "F", "ambiguous")])))
})

# ---------------------------------------------------------------------------
# getMarkerCPM
# ---------------------------------------------------------------------------

test_that("getMarkerCPM returns correct long-format CPM values for a bulk matrix", {
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  long <- getMarkerCPM(object = counts, markers = markers, replicate_col = colnames(counts))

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

  long <- getMarkerCPM(object = counts, markers = markers, replicate_col = reps)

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
                        replicate_col = colnames(counts_partial))

  expect_false("geneY2" %in% long$gene)
  expect_true("geneY1" %in% long$gene)
})

# ---------------------------------------------------------------------------
# plotMarkerGenes
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes returns a ggplot without sex coloring", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(object = counts, markers = markers, replicate_col = colnames(counts))

  expect_s3_class(p, "ggplot")
})

test_that("plotMarkerGenes returns a ggplot with sex coloring, named vector", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  sex_calls <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_col = colnames(counts), sex = sex_calls)

  expect_s3_class(p, "ggplot")
  expect_true("sex" %in% names(p$data))
})

test_that("plotMarkerGenes respects log_transform = FALSE", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(object = counts, markers = markers,
                        replicate_col = colnames(counts), log_transform = FALSE)

  # plot_value should equal raw cpm, not log1p(cpm), when log_transform = FALSE
  expect_equal(p$data$plot_value, p$data$cpm)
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

# ---------------------------------------------------------------------------
# plotSexHeatmap
# ---------------------------------------------------------------------------

test_that("plotSexHeatmap returns a ggplot with no known_sex_col", {
  testthat::skip_if_not_installed("ggplot2")

  comparison_df <- data.frame(
    sample = rep(c("s1", "s2"), each = 2),
    modality = rep(c("atac", "rnaseq"), times = 2),
    sex = c("M", "M", "F", "F")
  )

  p <- plotSexHeatmap(comparison_df, sample_col = "sample", group_col = "modality")

  expect_s3_class(p, "ggplot")
  # No known_sex_col -> no mismatch-marker layer, just the tile layer
  expect_length(p$layers, 1)
})

test_that("plotSexHeatmap adds a mismatch layer when disagreements exist", {
  testthat::skip_if_not_installed("ggplot2")

  comparison_df <- data.frame(
    sample = c("s1", "s1", "s2", "s2"),
    modality = c("atac", "rnaseq", "atac", "rnaseq"),
    sex = c("M", "M", "F", "M"),          # s2 disagrees between modalities
    reported_sex = c("M", "M", "F", "F")  # compare rnaseq call against reported
  )

  p <- plotSexHeatmap(comparison_df, sample_col = "sample", group_col = "modality",
                       sex_col = "sex", known_sex_col = "reported_sex")

  expect_s3_class(p, "ggplot")
  # Tile layer + mismatch point layer
  expect_length(p$layers, 2)
})

test_that("plotSexHeatmap adds no mismatch layer when there are no disagreements", {
  testthat::skip_if_not_installed("ggplot2")

  comparison_df <- data.frame(
    sample = c("s1", "s2"),
    modality = c("atac", "atac"),
    sex = c("M", "F"),
    reported_sex = c("M", "F")
  )

  p <- plotSexHeatmap(comparison_df, sample_col = "sample", group_col = "modality",
                       sex_col = "sex", known_sex_col = "reported_sex")

  expect_length(p$layers, 1)
})

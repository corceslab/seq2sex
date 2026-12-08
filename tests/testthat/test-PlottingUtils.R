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

test_that("seq2sexPalette returns the fixed 6-category palette", {
  pal <- seq2sexPalette()

  expect_type(pal, "character")
  expect_length(pal, 6)
  expect_named(pal, c("M", "F", "ambiguous", "insufficient_evidence", "uncalibrated", "mismatch"))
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
  # 3 marker genes x 4 samples
  expect_equal(nrow(long), 12)

  # Spot-check exact values against the same hand-computed numbers used in
  # test-extractRNA.R (library size is 1000 for every sample in this fixture)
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
  # An "unknown"-labeled replicate shouldn't get colored as a mismatch
  # just because "unknown" != the predicted category -- it should fall
  # back to predicted sex alone, same as if reported_sex were NA for
  # that one replicate.
  cat <- seq2sex:::.mismatchCategory(predicted = c("M", "F", "M"),
                                     reported = c("male", "unknown", "female"))
  expect_equal(cat, c("M", "F", "mismatch"))
})

# ---------------------------------------------------------------------------
# .isSexMismatch (shared internal helper) -- decoupled from
# .mismatchCategory() above: this is TRUE for ambiguous/insufficient_evidence
# too, whenever reported_sex is known, even though those calls keep their
# own color category. Mirrors predictSex()'s own sex_mismatch column.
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

test_that(".mismatchSubtitleLines formats one line per flagged sample", {
  df <- data.frame(
    replicate = c("a", "b", "c"),
    reported_sex = c("F", "M", "F"),
    predicted_sex = c("M", "M", "F"),
    mismatch = c(TRUE, FALSE, FALSE)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_equal(lines, "a: F (reported), M (predicted)")
})

test_that(".mismatchSubtitleLines returns one line per sample when multiple are flagged", {
  df <- data.frame(
    replicate = c("a", "b", "c"),
    reported_sex = c("F", "M", "F"),
    predicted_sex = c("M", "F", "F"),
    mismatch = c(TRUE, TRUE, FALSE)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_equal(lines, c("a: F (reported), M (predicted)", "b: M (reported), F (predicted)"))
})

test_that(".mismatchSubtitleLines still lists individually at exactly the summarize threshold", {
  # summarize_threshold defaults to 10 -- exactly 10 flagged rows should
  # NOT trigger summarizing (only strictly more than 10 should)
  df <- data.frame(
    replicate = paste0("r", 1:10),
    reported_sex = rep("F", 10),
    predicted_sex = rep("M", 10),
    mismatch = rep(TRUE, 10)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_length(lines, 10)
  expect_true(all(grepl("^r[0-9]+: F \\(reported\\), M \\(predicted\\)$", lines)))
})

test_that(".mismatchSubtitleLines summarizes by (reported, predicted) combination past the threshold", {
  df <- data.frame(
    replicate = paste0("r", 1:11),
    reported_sex = rep("F", 11),
    predicted_sex = rep("M", 11),
    mismatch = rep(TRUE, 11)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_equal(lines, "11 replicates: F (reported), M (predicted)")
})

test_that(".mismatchSubtitleLines summarizes multiple combinations, sorted by count descending", {
  # 8 F-reported-as-M, 3 M-reported-as-F, 1 M-reported-as-ambiguous --
  # 12 total, past the threshold. The most common combination should
  # come first.
  df <- data.frame(
    replicate = paste0("r", 1:12),
    reported_sex = c(rep("F", 8), rep("M", 3), "M"),
    predicted_sex = c(rep("M", 8), rep("F", 3), "ambiguous"),
    mismatch = rep(TRUE, 12)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df)

  expect_equal(lines, c(
    "8 replicates: F (reported), M (predicted)",
    "3 replicates: M (reported), F (predicted)",
    "1 replicates: M (reported), ambiguous (predicted)"
  ))
})

test_that(".mismatchSubtitleLines's summarize_threshold is adjustable", {
  df <- data.frame(
    replicate = paste0("r", 1:5),
    reported_sex = rep("F", 5),
    predicted_sex = rep("M", 5),
    mismatch = rep(TRUE, 5)
  )

  lines <- seq2sex:::.mismatchSubtitleLines(df, summarize_threshold = 3)

  expect_equal(lines, "5 replicates: F (reported), M (predicted)")
})

# ---------------------------------------------------------------------------
# plotMarkerGenes
# ---------------------------------------------------------------------------

test_that("plotMarkerGenes resolves markers internally via getSexMarkers() when left NULL, with no warning", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  captured_args <- NULL
  testthat::local_mocked_bindings(
    getSexMarkers = function(...) {
      captured_args <<- list(...)
      makeTestMarkers()
    },
    .package = "seq2sex"
  )

  p <- expect_warning(
    plotMarkerGenes(object = counts, replicate_labels = colnames(counts), verbose = FALSE),
    regexp = NA
  )

  expect_equal(captured_args$species, "human")
  expect_equal(captured_args$assay, "RNA")
  expect_s3_class(p, "ggplot")
})

test_that("plotMarkerGenes warns when species is supplied alongside an explicit markers", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  expect_warning(
    plotMarkerGenes(object = counts, markers = markers, species = "human",
                    replicate_labels = colnames(counts), verbose = FALSE),
    "species"
  )
})

test_that("plotMarkerGenes returns a ggplot with no coloring when neither sex is supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers, replicate_labels = colnames(counts))

  expect_s3_class(p, "ggplot")
  expect_false("reported_sex" %in% names(p$data))
  expect_false("predicted_sex" %in% names(p$data))
  expect_true(all(is.na(p$data$plot_category)))
  # NA, not FALSE -- there's no reported_sex at all to compare against,
  # same as predictSex()'s own sex_mismatch column in that situation
  expect_true(all(is.na(p$data$mismatch)))
})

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

test_that("plotMarkerGenes respects log_transform = FALSE", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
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

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted)

  expect_setequal(p$data$plot_category[p$data$replicate == "s2"], "mismatch")
  expect_setequal(p$data$plot_category[p$data$replicate == "s1"], "M")
  expect_true(all(p$data$mismatch[p$data$replicate == "s2"]))
  expect_false(any(p$data$mismatch[p$data$replicate != "s2"]))

  # No in-plot label or outline anymore -- just the histogram itself
  expect_length(p$layers, 1)
  expect_equal(p$labels$subtitle, "Mismatches:\ns2: F (reported), M (predicted)")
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
# plotMarkerGenes fill legend label -- "Predicted sex" by default, except
# when only reported_sex (not predicted_sex) is supplied, in which case
# the color is coming from reported_sex alone, so the legend says that.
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

test_that("plotMarkerGenes fill label is 'Predicted sex' when neither sex is supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts))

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

test_that("plotMarkerGenes dotplot returns a ggplot", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts), plot_type = "dotplot")

  expect_s3_class(p, "ggplot")
  expect_length(p$layers, 1)
})

test_that("plotMarkerGenes dotplot groups by 'All replicates' when reported_sex is absent", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts), plot_type = "dotplot")

  expect_true(all(p$data$x_group == "All replicates"))
})

test_that("plotMarkerGenes dotplot groups by reported_sex on the x-axis when supplied", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  reported <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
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

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  # Base beeswarm layer + one ggrepel text layer -- labeling on the plot
  # itself is unchanged in dotplot mode
  expect_length(p$layers, 2)
  # Non-flagged samples get a blank label, not omitted rows -- so the
  # beeswarm jitter (computed from every row) matches between layers
  flagged_label <- p$layers[[2]]$data$mismatch_label[p$layers[[2]]$data$replicate == "s2"]
  expect_true(all(flagged_label == "s2"))
  blank_labels <- p$layers[[2]]$data$mismatch_label[p$layers[[2]]$data$replicate != "s2"]
  expect_true(all(blank_labels == ""))
  # Dotplot also gets the same auto-generated subtitle as histogram mode
  expect_equal(p$labels$subtitle, "Mismatches:\ns2: F (reported), M (predicted)")
})

test_that("plotMarkerGenes dotplot labels and subtitles an ambiguous/insufficient_evidence call, while keeping its own color", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("tidyr")
  testthat::skip_if_not_installed("ggbeeswarm")
  testthat::skip_if_not_installed("ggrepel")

  counts <- makeTestCounts()
  markers <- makeTestMarkers()
  # s2 is ambiguous with a known reported sex -- flagged as a mismatch for
  # subtitle/labeling purposes, but keeps its own "ambiguous" color rather
  # than being lumped into the "mismatch" category on the plot itself.
  reported  <- c(s1 = "M", s2 = "M", s3 = "F", s4 = "F")
  predicted <- c(s1 = "M", s2 = "ambiguous", s3 = "F", s4 = "F")

  p <- plotMarkerGenes(verbose = FALSE, object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        reported_sex = reported, predicted_sex = predicted,
                        plot_type = "dotplot")

  expect_setequal(p$data$plot_category[p$data$replicate == "s2"], "ambiguous")
  expect_true(all(p$data$mismatch[p$data$replicate == "s2"]))

  flagged_label <- p$layers[[2]]$data$mismatch_label[p$layers[[2]]$data$replicate == "s2"]
  expect_true(all(flagged_label == "s2"))

  expect_equal(p$labels$subtitle, "Mismatches:\ns2: M (reported), ambiguous (predicted)")
})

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

  # Within each gene's facet, the mismatched sample's row should be last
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
  # combination, not just the reported label alone. The third sample's
  # ambiguous call keeps its OWN color category here (unlike the subtitle,
  # which does list it as a mismatch -- see the dedicated subtitle test
  # below; color and mismatch-flagging are deliberately decoupled).
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results)

  expect_equal(p$data$plot_category, c("mismatch", "F", "ambiguous"))
  expect_equal(p$labels$fill, "Predicted sex")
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
  results$replicate <- c("a", "b", "c")
  # Predicted here is M, F, ambiguous -- flip just the first sample's
  # reported sex to create one mismatch there; the third sample's
  # ambiguous call is also a mismatch, since its reported sex ("M") is
  # known. This is computed directly from predicted_sex/reported_sex;
  # plotSexRatio() doesn't need a precomputed sex_mismatch column.
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexRatio(results)

  expect_s3_class(p, "ggplot")
  # No in-plot label or outline -- always just the histogram + dashed
  # threshold vlines, regardless of whether anything mismatches
  expect_length(p$layers, 2)
  expect_equal(p$labels$subtitle,
               "Dashed lines show classification thresholds\nMismatches:\na: F (reported), M (predicted)\nc: M (reported), ambiguous (predicted)")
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
  results$replicate <- c("a", "b")
  results$reported_sex <- results$predicted_sex

  p <- plotSexRatio(results)

  expect_length(p$layers, 2)
  expect_equal(p$labels$subtitle, "Dashed lines show classification thresholds")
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

  # plotSexSignal reorders rows by z-order priority (see
  # .orderByCategoryPriority()), so p$data no longer matches results'
  # original row order -- compare (x, y) pairs as a set, not positionally,
  # so a bug that swapped x/y within a row would still be caught
  expect_setequal(paste(p$data$plot_x, p$data$plot_y),
                   paste(results$female_signal, results$male_signal))
})

test_that("plotSexSignal log-scales both axes by default", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexSignal(results)

  # See note above -- compare (x, y) pairs as a set, not positionally.
  # +1 is the default pseudocount (classifySex() output has no
  # parameters$pseudocount to pull from, so it falls back to the default)
  expect_setequal(paste(p$data$plot_x, p$data$plot_y),
                   paste(log10(results$female_signal + 1), log10(results$male_signal + 1)))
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
  # Predicted sex here is M, F, ambiguous -- reported_sex is deliberately
  # different for the first sample, same fixture as the plotSexRatio tests.
  # The third sample's ambiguous call keeps its OWN color category here
  # (color and mismatch-flagging are deliberately decoupled -- see the
  # dedicated subtitle test below, which does list it as a mismatch).
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexSignal(results)

  # Categories present are mismatch (sample 1), F (sample 2), ambiguous
  # (sample 3) -- plotSexSignal reorders rows by z-order priority (see
  # .orderByCategoryPriority(): F, M, insufficient_evidence, ambiguous,
  # mismatch), so F sorts first, then ambiguous, then mismatch last (on top)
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

test_that("plotSexSignal lists a genuine mismatch in the subtitle", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1, 30), female_signal = c(10, 500, 30))
  results$replicate <- c("a", "b", "c")
  # Predicted here is M, F, ambiguous -- the third sample's ambiguous call
  # is also a mismatch, since its reported sex ("M") is known.
  results$reported_sex <- c("F", "F", "M")

  p <- plotSexSignal(results)

  expect_equal(p$labels$subtitle,
               "Dashed lines show classification thresholds\nMismatches:\na: F (reported), M (predicted)\nc: M (reported), ambiguous (predicted)")
})

test_that("plotSexSignal's subtitle has no mismatch lines when nothing mismatches", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  results$replicate <- c("a", "b")
  results$reported_sex <- results$predicted_sex

  p <- plotSexSignal(results)

  expect_equal(p$labels$subtitle, "Dashed lines show classification thresholds")
})

test_that("plotSexSignal draws threshold lines with slope 1 on the log scale", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexSignal(results, male_threshold = 1, female_threshold = 0.1)

  geom_classes <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  abline_layer <- p$layers[[which(geom_classes == "GeomAbline")]]
  expect_equal(unique(abline_layer$data$slope), 1)
  expect_equal(sort(abline_layer$data$intercept), sort(log10(c(1, 0.1))))
})

test_that("plotSexSignal draws threshold lines with slope = threshold on the raw scale", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))

  p <- plotSexSignal(results, male_threshold = 1, female_threshold = 0.1, log_scale = FALSE)

  geom_classes <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  abline_layer <- p$layers[[which(geom_classes == "GeomAbline")]]
  expect_equal(unique(abline_layer$data$intercept), 0)
  expect_equal(sort(abline_layer$data$slope), sort(c(1, 0.1)))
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

test_that("plotSexRatio pulls thresholds from a predictSex()-shaped list's parameters", {
  testthat::skip_if_not_installed("ggplot2")

  results_df <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  output <- list(results = results_df, parameters = list(male_threshold = 0.5, female_threshold = 0.3))

  p <- plotSexRatio(output)

  # Dashed threshold vlines should use 0.5/0.3 from parameters, not
  # plotSexRatio()'s own 1/0.1 fallback defaults
  vline_layer <- p$layers[[which(vapply(p$layers, function(l) class(l$geom)[1], character(1)) == "GeomVline")]]
  expect_equal(sort(vline_layer$data$xintercept), sort(log10(c(0.5, 0.3))))
})

test_that("plotSexRatio lets an explicit threshold override a predictSex()-shaped list's parameters", {
  testthat::skip_if_not_installed("ggplot2")

  results_df <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  output <- list(results = results_df, parameters = list(male_threshold = 0.5, female_threshold = 0.3))

  p <- plotSexRatio(output, male_threshold = 2)

  vline_layer <- p$layers[[which(vapply(p$layers, function(l) class(l$geom)[1], character(1)) == "GeomVline")]]
  expect_equal(sort(vline_layer$data$xintercept), sort(log10(c(2, 0.3))))
})

test_that("plotSexSignal pulls thresholds from a predictSex()-shaped list's parameters", {
  testthat::skip_if_not_installed("ggplot2")

  results_df <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500))
  output <- list(results = results_df, parameters = list(male_threshold = 0.5, female_threshold = 0.3))

  p <- plotSexSignal(output)

  geom_classes <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  abline_layer <- p$layers[[which(geom_classes == "GeomAbline")]]
  expect_equal(sort(abline_layer$data$intercept), sort(log10(c(0.5, 0.3))))
})

test_that("plotSexSignal keeps a zero-signal replicate visible instead of dropping it via log10(0) = -Inf", {
  testthat::skip_if_not_installed("ggplot2")

  # A replicate with EXACTLY zero female-associated signal -- without a
  # pseudocount added before logging, log10(0) is -Inf, which ggplot2
  # silently drops from the plot entirely (not shown as an out-of-range
  # point, just gone, with no visible sign anything was omitted).
  results <- classifySex(male_signal = c(500, 5), female_signal = c(5, 0))

  p <- plotSexSignal(results)

  expect_true(all(is.finite(p$data$plot_x)))
  expect_true(all(is.finite(p$data$plot_y)))
  expect_equal(nrow(p$data), 2)
})

test_that("plotSexSignal pulls pseudocount from a predictSex()-shaped list's parameters", {
  testthat::skip_if_not_installed("ggplot2")

  results_df <- classifySex(male_signal = c(500, 1), female_signal = c(10, 500), pseudocount = 5)
  output <- list(results = results_df, parameters = list(pseudocount = 5))

  p <- plotSexSignal(output)

  expect_setequal(paste(p$data$plot_x, p$data$plot_y),
                   paste(log10(results_df$female_signal + 5), log10(results_df$male_signal + 5)))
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
# WGS defaults to pseudocount = 0, so a sample with zero female (chrX) signal
# has an infinite ratio / log10(0) position; a zero chrY signal gives a log
# ratio of -Inf. ggplot2 drops non-finite values at render time, so these
# samples are kept in p$data but listed in the subtitle as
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

test_that("plotSexRatio lists non-plottable WGS samples in the subtitle and keeps them in p$data", {
  testthat::skip_if_not_installed("ggplot2")

  p <- plotSexRatio(wgs_zero_results())

  expect_equal(nrow(p$data), 4)
  expect_equal(p$labels$subtitle,
               paste("Dashed lines show classification thresholds",
                     "c: insufficient_evidence (not plotted)",
                     "d: F (not plotted)", sep = "\n"))
})

test_that("plotSexSignal lists non-plottable WGS samples in the subtitle and keeps them in p$data", {
  testthat::skip_if_not_installed("ggplot2")

  p <- plotSexSignal(wgs_zero_results())

  expect_equal(nrow(p$data), 4)
  expect_equal(p$labels$subtitle,
               paste("Dashed lines show classification thresholds",
                     "c: insufficient_evidence (not plotted)",
                     "d: F (not plotted)", sep = "\n"))
})

test_that("the not-plotted lines follow the mismatch block in the subtitle", {
  testthat::skip_if_not_installed("ggplot2")

  output <- wgs_zero_results()
  output$results$reported_sex <- c("M", "F", "M", "M")  # d: F vs reported M (c: insufficient_evidence is not a mismatch)

  p <- plotSexRatio(output)

  expect_equal(p$labels$subtitle,
               paste("Dashed lines show classification thresholds",
                     "Mismatches:",
                     "d: M (reported), F (predicted)",
                     "c: insufficient_evidence (not plotted)",
                     "d: F (not plotted)", sep = "\n"))
})

test_that("an explicit subtitle suppresses the not-plotted lines too", {
  testthat::skip_if_not_installed("ggplot2")

  p <- plotSexSignal(wgs_zero_results(), subtitle = "My subtitle")
  expect_equal(p$labels$subtitle, "My subtitle")
})

test_that("plotSexSignal/plotSexRatio add no not-plotted lines when everything is finite (default pseudocount)", {
  testthat::skip_if_not_installed("ggplot2")

  results <- classifySex(male_signal = c(500, 5), female_signal = c(5, 0))  # zero female, pseudocount 1

  expect_equal(plotSexSignal(results)$labels$subtitle, "Dashed lines show classification thresholds")
  expect_equal(plotSexRatio(results)$labels$subtitle, "Dashed lines show classification thresholds")
})

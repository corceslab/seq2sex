# ---------------------------------------------------------------------------
# Plotting-related functions
# ---------------------------------------------------------------------------

# Suppresses R CMD check NOTEs for symbols used inside ggplot2::aes()
utils::globalVariables(c("plot_value", "gene", "plot_category", "x_group", "mismatch_label"))

# Combines predicted + reported sex into one category for coloring, so a
# mismatch is visible directly via a distinct color rather than a separate
# marker. Doesn't distinguish mismatch direction (F->M vs M->F) or which
# sex an ambiguous call was reported as -- those specifics belong in a
# plot's subtitle text (see .mismatchSubtitleLines()), not in the color
# itself. Handles partial information gracefully: with only one of the
# two, falls back to that one directly (no mismatch category possible).
# With neither, returns NA throughout.
.mismatchCategory <- function(predicted = NULL, reported = NULL) {
  n <- max(length(predicted), length(reported), 0)
  if (is.null(predicted)) predicted <- rep(NA_character_, n)
  if (is.null(reported))  reported  <- rep(NA_character_, n)
  reported_std <- toupper(substr(reported, 1, 1))

  dplyr::case_when(
    is.na(predicted) & !is.na(reported_std) ~ reported_std,
    is.na(reported_std) ~ predicted,
    predicted == "insufficient_evidence" ~ predicted,
    predicted == "ambiguous" ~ predicted,
    predicted == reported_std ~ predicted,
    TRUE ~ "mismatch"
  )
}

# Builds "sample: X (reported), Y (predicted)" lines, one per flagged
# mismatch, for use as a plot subtitle. `df` must have one row per sample
# already, with sample/reported_sex/predicted_sex/mismatch columns.
# Returns NULL if nothing is flagged.
.mismatchSubtitleLines <- function(df) {
  flagged <- df[which(df$mismatch), , drop = FALSE]
  if (nrow(flagged) == 0) return(NULL)
  paste0(flagged$sample, ": ", flagged$reported_sex, " (reported), ",
         flagged$predicted_sex, " (predicted)")
}

#' seq2sex ggplot theme
#'
#' The ggplot2 theme used across seq2sex's plotting functions. Ported
#' directly from `permuteDEtheme()` in permuteDE -- same visual style
#' across the lab's packages, not a from-scratch design.
#'
#' @param color Color of text and lines of the plot.
#' @param base_size The size of the font for the axis labels.
#' @param base_line_linewidth The line width for most lines.
#' @param base_rect_linewidth The line width for rectangular boxes.
#' @param axis_title_size The font size of the axis title.
#' @param plot_title_size The font size of the plot title.
#' @param plot_margin_cm The margin around the plot in centimeters.
#' @param legend_text_size Font size for legend text.
#' @param legend_position The placement of the legend in the plot.
#' @param legend_title_hjust Left-right justification of legend title.
#' @param legend_title_vjust Top-bottom justification of legend title.
#' @param axis_tick_length_mm Axis tick length in mm.
#' @param rotate_x_axis_text_90 Whether to rotate x-axis text by 90 degrees.
#' @param rotate_y_axis_text_90 Whether to rotate y-axis text by 90 degrees.
#'
#' @export
seq2sexTheme <- function(color = "black",
                          base_size = 10,
                          base_line_linewidth = 0.5,
                          base_rect_linewidth = 0.5,
                          axis_title_size = 12,
                          plot_title_size = 14,
                          plot_margin_cm = 1,
                          legend_text_size = 10,
                          legend_position = "bottom",
                          legend_title_hjust = 0,
                          legend_title_vjust = 0.5,
                          axis_tick_length_mm = 1,
                          rotate_x_axis_text_90 = FALSE,
                          rotate_y_axis_text_90 = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }

  custom_theme <- ggplot2::theme(
    text = ggplot2::element_text(color = color, size = base_size),
    axis.text = ggplot2::element_text(color = color, size = base_size),
    axis.title = ggplot2::element_text(color = color, size = axis_title_size),
    plot.title = ggplot2::element_text(color = color, size = plot_title_size),
    plot.margin = grid::unit(c(plot_margin_cm, plot_margin_cm, plot_margin_cm, plot_margin_cm), "cm"),
    panel.background = ggplot2::element_rect(fill = "transparent", colour = NA),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(fill = NA, color = color, linewidth = (4 / 3) * base_rect_linewidth),
    axis.ticks.length = grid::unit(axis_tick_length_mm, "mm"),
    axis.ticks = ggplot2::element_line(color = color, linewidth = (4 / 3) * base_line_linewidth),
    legend.key = ggplot2::element_rect(fill = "transparent", colour = NA),
    legend.text = ggplot2::element_text(color = color, size = legend_text_size),
    legend.title = ggplot2::element_text(color = color, size = legend_text_size, hjust = legend_title_hjust, vjust = legend_title_vjust),
    legend.box.background = ggplot2::element_rect(fill = "transparent"),
    legend.position = legend_position,
    legend.spacing = ggplot2::unit(15, "pt"),
    strip.text = ggplot2::element_text(size = base_size, color = "black"),
    plot.background = ggplot2::element_rect(fill = "transparent", color = NA)
  )
  if (rotate_x_axis_text_90) {
    custom_theme <- custom_theme + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
  }
  if (rotate_y_axis_text_90) {
    custom_theme <- custom_theme + ggplot2::theme(axis.text.y = ggplot2::element_text(angle = 90, vjust = 1))
  }
  custom_theme
}

#' Default color palette for seq2sex sex categories
#'
#' A small, fixed, named palette covering the exact label set
#' `classifySex()` produces (`"M"`, `"F"`, `"ambiguous"`,
#' `"insufficient_evidence"`), used as the default fill scale in
#' `plotSexRatio()` and `plotMarkerGenes()`. Unlike permuteDE's
#' `permuteDEpalette()`, this doesn't generate arbitrary-length discrete
#' palettes -- seq2sex only ever needs to color a fixed, small set of sex
#' categories, so a generic many-category generator isn't useful here.
#'
#' @return a named character vector of hex colors.
#' @export
seq2sexPalette <- function() {
  c(
    "M"                     = "#0072B2",
    "F"                     = "#D55E00",
    "ambiguous"             = "#009E73",
    "insufficient_evidence" = "grey60"
  )
}

#' Extended color palette including a reported-vs-predicted sex mismatch
#'
#' Adds one category to `seq2sexPalette()`, `"mismatch"`, for use when
#' coloring by both reported and predicted sex. Doesn't distinguish
#' mismatch direction (reported female/predicted male vs. the reverse) --
#' that detail belongs in a plot's subtitle text, not its color. Used by
#' `plotSexRatio()` and `plotMarkerGenes()` whenever both values are
#' available.
#'
#' @return a named character vector of hex colors.
#' @export
seq2sexMismatchPalette <- function() {
  c(
    seq2sexPalette(),
    "mismatch" = "#CC79A7"
  )
}

#' Get per-marker-gene CPM values for RNA-seq input
#'
#' Exposes the gene-level detail that `extractRNA()` deliberately collapses
#' into `male_signal`/`female_signal` means. Useful on its own (inspecting
#' exactly which marker genes drove a call, or why one didn't clear
#' `min_total_genes_present`) and is what `plotMarkerGenes()` is built on.
#'
#' Note this does NOT apply the `min_male_genes`/`min_female_genes`
#' dataset-wide presence check that `extractRNA()` does -- that's
#' deliberate. This function is precisely the tool you'd reach for to
#' diagnose *why* that check failed (e.g. to see whether male-associated
#' markers truly aren't present, or whether it's an assay/gene-symbol
#' mismatch), so it shouldn't refuse to run in exactly the situation you'd
#' want to investigate.
#'
#' @param object as in `extractRNA()`: a `Seurat`, `SingleCellExperiment`,
#'   or plain feature x sample/cell matrix of raw counts.
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#' @param replicate_labels as in `extractRNA()`.
#' @param use_assay as in `extractRNA()`.
#' @param use_layer as in `extractRNA()`.
#'
#' @return a long-format tibble: `gene`, `class` (`"female"`/`"male"`),
#'   `sample`, `cpm`.
#'
#' @export
getMarkerCPM <- function(object, markers, replicate_labels = NULL,
                          use_assay = NULL, use_layer = NULL) {
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    stop("Package 'tidyr' is required for getMarkerCPM() (install.packages('tidyr'))", call. = FALSE)
  }

  # Resolving counts + replicate_labels here mirrors .getMatrix.Seurat()/
  # .getMatrix.SingleCellExperiment() in HelperUtils.R. Kept self-contained
  # (rather than refactoring those internals to share this step) since it's
  # a handful of lines and this avoids touching already-tested code for a
  # diagnostic-only helper.
  if (methods::is(object, "Seurat")) {
    if (!requireNamespace("Seurat", quietly = TRUE)) {
      stop("Package 'Seurat' is required to use a Seurat object as input", call. = FALSE)
    }
    if (is.null(use_assay)) use_assay <- Seurat::DefaultAssay(object)
    if (is.null(use_layer)) use_layer <- "counts"
    reps <- if (is.character(replicate_labels) && length(replicate_labels) == 1 &&
                replicate_labels %in% colnames(object[[]])) {
      object[[]][[replicate_labels]]
    } else {
      replicate_labels
    }
    counts <- Seurat::GetAssayData(object, assay = use_assay, layer = use_layer)
  } else if (methods::is(object, "SingleCellExperiment")) {
    if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
      stop("Package 'SingleCellExperiment' is required to use an SCE object as input", call. = FALSE)
    }
    if (is.null(use_assay)) use_assay <- "counts"
    reps <- if (is.character(replicate_labels) && length(replicate_labels) == 1 &&
                replicate_labels %in% colnames(SummarizedExperiment::colData(object))) {
      SummarizedExperiment::colData(object)[[replicate_labels]]
    } else {
      replicate_labels
    }
    counts <- SummarizedExperiment::assay(object, use_assay)
  } else {
    counts <- object
    reps <- replicate_labels
  }

  pb <- .pseudobulkMatrix(counts, reps, markers$gene)
  cpm_mat <- sweep(pb$counts, 2, pb$library_size, "/") * 1e6

  long <- as.data.frame(cpm_mat)
  long$gene <- rownames(cpm_mat)
  long <- tidyr::pivot_longer(long, cols = -"gene", names_to = "sample", values_to = "cpm")
  long <- dplyr::left_join(long, markers, by = "gene")
  tibble::as_tibble(long[, c("gene", "class", "sample", "cpm")])
}

#' Plot per-marker-gene CPM distributions
#'
#' One panel per gene. Useful as a QC check that individual marker genes
#' separate samples the way they're supposed to, rather than trusting the
#' aggregate `male_signal`/`female_signal` alone.
#'
#' If both `reported_sex` and `predicted_sex` are supplied, the plot is
#' colored by their combination, so a mismatched sample shows up as a
#' distinct color (see `seq2sexMismatchPalette()`). The specific reported
#' vs. predicted values for each mismatched sample are listed in the plot
#' subtitle, one line per sample, rather than in the color itself or an
#' in-plot label. With only `reported_sex`, it's colored by that alone
#' with no mismatch detection. With neither, no coloring is applied.
#'
#' For `plot_type = "dotplot"`, mismatched samples are also labeled
#' directly on the plot (via `ggrepel`), in addition to the subtitle.
#'
#' @param object,markers,replicate_labels,use_assay,use_layer passed to
#'   `getMarkerCPM()`.
#' @param reported_sex,predicted_sex optional named vectors (or vectors in
#'   the same order as the resulting samples) of reported and predicted
#'   sex -- typically the `reported_sex` and `predicted_sex` columns from
#'   `predictSex()` output. Matched by name if named, else by position.
#'   Values are matched loosely (first letter, case-insensitive), so
#'   `"M"`/`"F"` and `"male"`/`"female"` both work.
#' @param plot_type one of `"histogram"` (default) or `"dotplot"`.
#'   `"dotplot"` (requires `ggbeeswarm`, and `ggrepel` for labels) shows
#'   each sample as its own point, arranged in a beeswarm -- useful since a
#'   histogram bins samples together and can't show individual samples as
#'   clearly.
#' @param log_transform Plot `log1p(cpm)` (default) or raw CPM.
#' @param bins Number of histogram bins. Only used for
#'   `plot_type = "histogram"`.
#' @param title,subtitle Optional plot title/subtitle. If `subtitle` is
#'   `NULL` and any sample mismatches, one is generated automatically
#'   listing each mismatched sample.
#'
#' @return a `ggplot2` object.
#' @export
plotMarkerGenes <- function(object, markers, replicate_labels = NULL,
                             use_assay = NULL, use_layer = NULL,
                             reported_sex = NULL, predicted_sex = NULL,
                             plot_type = c("histogram", "dotplot"),
                             log_transform = TRUE, bins = 30,
                             title = NULL, subtitle = NULL) {
  plot_type <- match.arg(plot_type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }

  cpm_long <- getMarkerCPM(object, markers, replicate_labels, use_assay, use_layer)
  cpm_long$gene <- factor(cpm_long$gene, levels = unique(markers$gene))
  cpm_long$plot_value <- if (log_transform) log1p(cpm_long$cpm) else cpm_long$cpm

  if (!is.null(reported_sex)) {
    reported_sex <- toupper(substr(reported_sex, 1, 1))
    cpm_long <- .joinSampleVector(cpm_long, reported_sex, "reported_sex")
  }
  if (!is.null(predicted_sex)) {
    cpm_long <- .joinSampleVector(cpm_long, predicted_sex, "predicted_sex")
  }

  has_reported  <- "reported_sex" %in% names(cpm_long)
  has_predicted <- "predicted_sex" %in% names(cpm_long)

  cpm_long$plot_category <- .mismatchCategory(
    if (has_predicted) cpm_long$predicted_sex else rep(NA_character_, nrow(cpm_long)),
    if (has_reported) cpm_long$reported_sex else rep(NA_character_, nrow(cpm_long))
  )
  cpm_long$mismatch <- !is.na(cpm_long$plot_category) & cpm_long$plot_category == "mismatch"

  if (is.null(subtitle) && has_reported && has_predicted) {
    per_sample <- unique(cpm_long[, c("sample", "reported_sex", "predicted_sex", "mismatch")])
    mismatch_lines <- .mismatchSubtitleLines(per_sample)
    if (!is.null(mismatch_lines)) subtitle <- paste(mismatch_lines, collapse = "\n")
  }

  if (plot_type == "histogram") {
    .plotMarkerGenesHistogram(cpm_long, bins, log_transform, title, subtitle)
  } else {
    .plotMarkerGenesDotplot(cpm_long, log_transform, has_reported, title, subtitle)
  }
}

# Joins a named-or-positional sample vector (matching the convention used
# throughout seq2sex's plotting functions) onto a long-format tibble by
# its `sample` column.
.joinSampleVector <- function(df, values, col_name) {
  sample_levels <- unique(df$sample)
  values_df <- if (!is.null(names(values))) {
    tibble::tibble(sample = names(values), !!col_name := unname(values))
  } else {
    tibble::tibble(sample = sample_levels, !!col_name := values)
  }
  dplyr::left_join(df, values_df, by = "sample")
}

.plotMarkerGenesHistogram <- function(cpm_long, bins, log_transform, title, subtitle) {
  has_category <- !all(is.na(cpm_long$plot_category))
  mapping <- if (has_category) {
    ggplot2::aes(x = plot_value, fill = plot_category)
  } else {
    ggplot2::aes(x = plot_value)
  }

  ggplot2::ggplot(cpm_long, mapping) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexMismatchPalette(), na.value = "grey70") +
    ggplot2::labs(
      x = if (log_transform) "Log1p CPM" else "CPM",
      y = "Count",
      fill = "Sex",
      title = title,
      subtitle = subtitle
    )
}

.plotMarkerGenesDotplot <- function(cpm_long, log_transform, has_reported, title, subtitle) {
  if (!requireNamespace("ggbeeswarm", quietly = TRUE)) {
    stop("Package 'ggbeeswarm' is required for plot_type = 'dotplot' (install.packages('ggbeeswarm'))", call. = FALSE)
  }

  cpm_long$x_group <- if (has_reported) toupper(substr(cpm_long$reported_sex, 1, 1)) else "All samples"

  has_category <- !all(is.na(cpm_long$plot_category))
  mapping <- if (has_category) {
    ggplot2::aes(x = x_group, y = plot_value, fill = plot_category)
  } else {
    ggplot2::aes(x = x_group, y = plot_value)
  }

  p <- ggplot2::ggplot(cpm_long, mapping) +
    ggbeeswarm::geom_beeswarm(shape = 21, size = 2.4, stroke = 0.6, color = "grey30",
                               corral = "random", corral.width = 0.7) +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexMismatchPalette(), na.value = "grey70") +
    ggplot2::labs(
      x = if (has_reported) "Reported sex" else NULL,
      y = if (log_transform) "Log1p CPM" else "CPM",
      fill = "Sex",
      title = title,
      subtitle = subtitle
    )

  if (any(cpm_long$mismatch, na.rm = TRUE)) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
      stop("Package 'ggrepel' is required to label mismatched samples ",
           "in plot_type = 'dotplot' (install.packages('ggrepel'))", call. = FALSE)
    }
    # Passing the FULL data (with blank labels for non-flagged rows),
    # rather than just the flagged subset, so ggrepel's
    # position_beeswarm() recomputes the identical jitter used by the
    # point layer above -- a beeswarm's spacing depends on every point
    # sharing the swarm, so a subset alone would jitter differently and
    # the label wouldn't track the right point.
    cpm_long$mismatch_label <- ifelse(cpm_long$mismatch, cpm_long$sample, "")
    p <- p +
      ggrepel::geom_text_repel(
        data = cpm_long,
        ggplot2::aes(x = x_group, y = plot_value, label = mismatch_label),
        position = ggbeeswarm::position_beeswarm(corral = "random", corral.width = 0.7),
        size = 2.5, color = "black", fontface = "bold",
        min.segment.length = 0, seed = 1, max.overlaps = Inf,
        inherit.aes = FALSE
      )
  }

  p
}

#' Plot the male-associated/female-associated ratio distribution
#'
#' Histogram of `ratio` from `classifySex()`/`predictSex()` output, with
#' dashed lines marking `male_threshold`/`female_threshold`. Works on any
#' modality's output, since they all share the same `ratio`/`predicted_sex`
#' columns.
#'
#' If `results` has a `reported_sex` column, the histogram is colored by
#' the combination of reported and predicted sex, so a mismatched sample
#' shows up as a distinct color (see `seq2sexMismatchPalette()`) instead of
#' blending into its reported group. The specific reported vs. predicted
#' values for each mismatched sample are listed in the plot subtitle, one
#' line per sample, rather than in the color itself or an in-plot label.
#' Falls back to coloring by `predicted_sex` alone if `reported_sex` isn't
#' present.
#'
#' @param results a tibble with `ratio` and `predicted_sex` columns (any
#'   modality's `classifySex()`/`predictSex()` output). `reported_sex`/`sample`
#'   columns, if present, enable mismatch coloring and the subtitle listing.
#' @param male_threshold,female_threshold thresholds used to generate
#'   `results` -- pass whatever you called `predictSex()`/`classifySex()`
#'   with, since they aren't stored in `results` itself.
#' @param log_scale Plot `log10(ratio)` (default) or raw `ratio`.
#' @param bins Number of histogram bins.
#' @param title,subtitle Optional plot title/subtitle. If `subtitle` is
#'   `NULL` and any sample mismatches, one is generated automatically
#'   listing each mismatched sample.
#'
#' @return a `ggplot2` object.
#' @export
plotSexRatio <- function(results,
                          male_threshold = 1,
                          female_threshold = 0.1,
                          log_scale = TRUE,
                          bins = 50,
                          title = NULL,
                          subtitle = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }
  if (!all(c("ratio", "predicted_sex") %in% names(results))) {
    stop("results must contain 'ratio' and 'predicted_sex' columns -- the output of ",
         "classifySex() or predictSex()", call. = FALSE)
  }

  results$plot_value <- if (log_scale) log10(results$ratio) else results$ratio
  vlines <- if (log_scale) log10(c(female_threshold, male_threshold)) else c(female_threshold, male_threshold)

  has_reported <- "reported_sex" %in% names(results)
  if (has_reported) {
    results$reported_sex <- toupper(substr(results$reported_sex, 1, 1))
  }
  results$plot_category <- .mismatchCategory(
    results$predicted_sex,
    if (has_reported) results$reported_sex else NULL
  )
  results$mismatch <- !is.na(results$plot_category) & results$plot_category == "mismatch"

  mismatch_lines <- if (has_reported && "sample" %in% names(results)) {
    .mismatchSubtitleLines(results)
  } else {
    NULL
  }

  if (is.null(title)) title <- "Sex ratio distribution"
  if (is.null(subtitle)) {
    subtitle <- "Dashed lines show classification thresholds"
    if (!is.null(mismatch_lines)) {
      subtitle <- paste0(subtitle, "\n", paste(mismatch_lines, collapse = "\n"))
    }
  }

  ggplot2::ggplot(results, ggplot2::aes(x = plot_value, fill = plot_category)) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    ggplot2::geom_vline(xintercept = vlines, linetype = "dashed") +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexMismatchPalette(), na.value = "grey70") +
    ggplot2::labs(
      x = if (log_scale) "Log10(male-associated / female-associated signal ratio)" else "Male-associated / female-associated signal ratio",
      y = "Count",
      fill = if (has_reported) "Reported sex" else "Predicted sex",
      title = title,
      subtitle = subtitle
    )
}

# ---------------------------------------------------------------------------
# Plotting-related functions
# ---------------------------------------------------------------------------

# Suppresses R CMD check NOTEs for symbols used inside ggplot2::aes() in
# this file. plot_value/sex/gene are literal, fixed column names the
# functions below create themselves. .data is the tidyeval pronoun used
# for the dynamic (user-supplied string) column names in plotSexHeatmap()
# -- silenced here rather than via `#' @importFrom rlang .data`
utils::globalVariables(c("plot_value", "sex", "gene", ".data"))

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
#' `plotSexRatio()` and `plotSexHeatmap()`. Unlike permuteDE's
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
#' @param markers a markers tibble from `getSexMarkers(assay = "rnaseq", ...)`.
#' @param replicate_col as in `extractRNA()`.
#' @param use_assay as in `extractRNA()`.
#' @param use_layer as in `extractRNA()`.
#'
#' @return a long-format tibble: `gene`, `class` (`"female"`/`"male"`),
#'   `sample`, `cpm`.
#'
#' @export
getMarkerCPM <- function(object, markers, replicate_col = NULL,
                          use_assay = NULL, use_layer = NULL) {
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    stop("Package 'tidyr' is required for getMarkerCPM() (install.packages('tidyr'))", call. = FALSE)
  }

  # Resolving counts + replicate_col here mirrors .getMatrix.Seurat()/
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
    reps <- if (is.character(replicate_col) && length(replicate_col) == 1 &&
                replicate_col %in% colnames(object[[]])) {
      object[[]][[replicate_col]]
    } else {
      replicate_col
    }
    counts <- Seurat::GetAssayData(object, assay = use_assay, layer = use_layer)
  } else if (methods::is(object, "SingleCellExperiment")) {
    if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
      stop("Package 'SingleCellExperiment' is required to use an SCE object as input", call. = FALSE)
    }
    if (is.null(use_assay)) use_assay <- "counts"
    reps <- if (is.character(replicate_col) && length(replicate_col) == 1 &&
                replicate_col %in% colnames(SummarizedExperiment::colData(object))) {
      SummarizedExperiment::colData(object)[[replicate_col]]
    } else {
      replicate_col
    }
    counts <- SummarizedExperiment::assay(object, use_assay)
  } else {
    counts <- object
    reps <- replicate_col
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
#' Histogram of marker gene CPM values, one facet per gene, generalizing
#' the per-gene expression plots in `sex_detection_permuteAD.R`. Useful as
#' a QC check that individual marker genes actually separate samples the
#' way they're supposed to, rather than trusting the aggregate
#' `male_signal`/`female_signal` alone.
#'
#' @param object,markers,replicate_col,use_assay,use_layer passed to
#'   `getMarkerCPM()`.
#' @param sex optional named vector (or same length/order as the resulting
#'   samples) of sex calls -- typically the `sex` column from
#'   `predictSex()`/`classifySex()` output -- used to color the histogram.
#'   If named, matched by name; if unnamed, matched by position against the
#'   samples as they appear in `getMarkerCPM()`'s output.
#' @param log_transform Whether to plot `log1p(cpm)` (default) or raw CPM.
#' @param bins Number of histogram bins.
#'
#' @return a `ggplot2` object.
#' @export
plotMarkerGenes <- function(object, markers, replicate_col = NULL,
                             use_assay = NULL, use_layer = NULL,
                             sex = NULL, log_transform = TRUE, bins = 30) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }

  cpm_long <- getMarkerCPM(object, markers, replicate_col, use_assay, use_layer)
  cpm_long$gene <- factor(cpm_long$gene, levels = unique(markers$gene))
  cpm_long$plot_value <- if (log_transform) log1p(cpm_long$cpm) else cpm_long$cpm

  if (!is.null(sex)) {
    sample_levels <- unique(cpm_long$sample)
    sex_df <- if (!is.null(names(sex))) {
      tibble::tibble(sample = names(sex), sex = unname(sex))
    } else {
      tibble::tibble(sample = sample_levels, sex = sex)
    }
    cpm_long <- dplyr::left_join(cpm_long, sex_df, by = "sample")
  }

  mapping <- if ("sex" %in% names(cpm_long)) {
    ggplot2::aes(x = plot_value, fill = sex)
  } else {
    ggplot2::aes(x = plot_value)
  }

  ggplot2::ggplot(cpm_long, mapping) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "grey70") +
    ggplot2::labs(
      x = if (log_transform) "Log1p CPM" else "CPM",
      y = "Count",
      fill = "Predicted sex"
    )
}

#' Plot the male-associated/female-associated ratio distribution with classification thresholds
#'
#' Histogram of `ratio` from `classifySex()`/`predictSex()` output, colored
#' by predicted sex, with vertical dashed lines marking `male_threshold`
#' and `female_threshold`. Works on output from any modality (ATAC, WGS,
#' RNA-seq) since they all share the same `ratio`/`sex` columns -- this is
#' the one plot that's genuinely modality-agnostic, not RNA-specific.
#' Adapted directly from the "sex score distribution" plot in
#' `sex_detection_permuteAD.R`.
#'
#' @param results a tibble with `ratio` and `sex` columns -- the output of
#'   `classifySex()` or `predictSex()` (any modality).
#' @param male_threshold,female_threshold the thresholds actually used to
#'   generate `results` -- these aren't stored in the output tibble itself,
#'   so pass whatever you called `predictSex()`/`classifySex()` with (or
#'   leave at the defaults if you didn't override them).
#' @param log_scale Whether to plot `log10(ratio)` (default, matches the
#'   original script) or raw `ratio`.
#' @param bins Number of histogram bins.
#' @param title,subtitle Optional plot title/subtitle.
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
  if (!all(c("ratio", "sex") %in% names(results))) {
    stop("results must contain 'ratio' and 'sex' columns -- the output of ",
         "classifySex() or predictSex()", call. = FALSE)
  }

  results$plot_value <- if (log_scale) log10(results$ratio) else results$ratio
  vlines <- if (log_scale) log10(c(female_threshold, male_threshold)) else c(female_threshold, male_threshold)

  if (is.null(title)) title <- "Sex ratio distribution"
  if (is.null(subtitle)) subtitle <- "Dashed lines show classification thresholds"

  ggplot2::ggplot(results, ggplot2::aes(x = plot_value, fill = sex)) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    ggplot2::geom_vline(xintercept = vlines, linetype = "dashed") +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "grey70") +
    ggplot2::labs(
      x = if (log_scale) "Log10(male-associated / female-associated signal ratio)" else "Male-associated / female-associated signal ratio",
      y = "Count",
      fill = "Predicted sex",
      title = title,
      subtitle = subtitle
    )
}

#' Plot predicted sex as a tile heatmap, with optional mismatch markers
#'
#' Adapted directly from the donor x dataset/celltype/region tile plot in
#' `sex_detection_permuteAD.R`. Useful for comparing sex calls across some
#' grouping dimension per sample -- e.g. across modalities (ATAC vs RNA vs
#' WGS) for the same donors, across batches, or against a known/reported
#' sex -- with an "X" marker over any cell that disagrees with a supplied
#' comparison column.
#'
#' @param data a data frame with one row per (sample, group) combination.
#' @param sample_col,group_col column names (strings) in `data` giving the
#'   x-axis (typically sample/donor ID) and y-axis (typically the grouping
#'   dimension being compared, e.g. modality or dataset) categories.
#' @param sex_col column name (string) holding the predicted sex to plot as
#'   fill color. Default `"sex"`.
#' @param known_sex_col optional column name (string) holding a comparison
#'   sex (e.g. reported/self-identified sex, or a call from a different
#'   modality) to check `sex_col` against. Rows where they disagree get an
#'   "X" marker overlaid. Default `NULL` (no comparison, no markers).
#' @param title,subtitle Optional plot title/subtitle. If `known_sex_col`
#'   is supplied and `subtitle` is `NULL`, a default subtitle explaining
#'   the markers is used.
#'
#' @return a `ggplot2` object.
#' @export
plotSexHeatmap <- function(data, sample_col, group_col, sex_col = "sex",
                            known_sex_col = NULL, title = NULL, subtitle = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }

  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data[[sample_col]], y = .data[[group_col]], fill = .data[[sex_col]])) +
    ggplot2::geom_tile(color = "grey85")

  if (!is.null(known_sex_col)) {
    mismatch <- data[!is.na(data[[sex_col]]) & !is.na(data[[known_sex_col]]) &
                        data[[sex_col]] != data[[known_sex_col]], , drop = FALSE]
    if (nrow(mismatch) > 0) {
      p <- p + ggplot2::geom_point(data = mismatch,
                                    ggplot2::aes(x = .data[[sample_col]], y = .data[[group_col]]),
                                    shape = 4, size = 3, stroke = 1, inherit.aes = FALSE)
    }
    if (is.null(subtitle)) subtitle <- "X = mismatch with comparison sex"
  }

  if (is.null(title)) title <- "Predicted sex"

  p +
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "grey95") +
    seq2sexTheme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Predicted sex", title = title, subtitle = subtitle)
}

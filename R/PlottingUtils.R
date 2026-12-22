# ---------------------------------------------------------------------------
# Plotting-related functions
# ---------------------------------------------------------------------------

# Suppresses R CMD check NOTEs for symbols used inside ggplot2::aes()
utils::globalVariables(c("plot_value", "plot_x", "plot_y", "gene",
                          "plot_category", "x_group", "mismatch_label",
                          "reported_sex", "predicted_sex"))

# Combine predicted and reported sex into one plot color category ---------------------------

.mismatchCategory <- function(predicted = NULL,
                              reported = NULL) {
  n <- max(length(predicted), length(reported), 0)
  if (is.null(predicted)) predicted <- rep(NA_character_, n)
  if (is.null(reported))  reported  <- rep(NA_character_, n)
  reported_std <- .standardizeReportedSex(reported)

  dplyr::case_when(
    is.na(predicted) & !is.na(reported_std) ~ reported_std,
    is.na(reported_std) ~ predicted,
    predicted == "insufficient_evidence" ~ predicted,
    predicted == "ambiguous" ~ predicted,
    reported_std == "mixed" ~ "mismatch",          # confident M/F call on a known mixed-sex replicate
    predicted == "uncalibrated" ~ predicted,
    predicted == reported_std ~ predicted,
    TRUE ~ "mismatch"
  )
}

# Whether predicted_sex disagrees with reported_sex ---------------------------
#
# TRUE when the call differs from the reported sex, "ambiguous" included. For a
# reported "mixed" replicate the expected call is "ambiguous", so "M" or "F" is
# TRUE. NA when there is no reported sex, or the call is "insufficient_evidence"
# or "uncalibrated" (nothing to compare).

.isSexMismatch <- function(predicted, reported) {
  if (is.null(reported)) return(rep(NA, length(predicted)))
  reported_std <- .standardizeReportedSex(reported)
  expected <- ifelse(!is.na(reported_std) & reported_std == "mixed", "ambiguous", reported_std)
  ifelse(is.na(reported_std) | predicted %in% c("insufficient_evidence", "uncalibrated"), NA,
         predicted != expected)
}

# Build mismatch subtitle lines ---------------------------
#
# One "replicate: X (reported), Y (predicted)" line per flagged row. Above
# summarize_threshold rows, one line per (reported, predicted) pair with a
# count instead ("11 replicates: M (reported), F (predicted)"), most common
# first. NULL if nothing is flagged.

.mismatchSubtitleLines <- function(df, summarize_threshold = 10) {
  flagged <- df[which(df$mismatch), , drop = FALSE]
  if (nrow(flagged) == 0) return(NULL)

  if (nrow(flagged) > summarize_threshold) {
    grouped <- dplyr::count(flagged, reported_sex, predicted_sex, name = "n")
    grouped <- grouped[order(-grouped$n), ]
    return(paste0(grouped$n, " replicates: ", grouped$reported_sex, " (reported), ",
                  grouped$predicted_sex, " (predicted)"))
  }

  paste0(flagged$replicate, ": ", flagged$reported_sex, " (reported), ",
         flagged$predicted_sex, " (predicted)")
}

# Build "not plotted" subtitle lines ---------------------------
#
# ggplot2 drops rows with a non-finite plotted value (log10(0) = -Inf, an
# infinite ratio from a zero denominator with pseudocount 0 as for a WGS
# replicate with no chrX signal, or NA from a failed extraction). They are listed
# in the subtitle instead, as "replicate: predicted_sex (not plotted)". Above
# summarize_threshold rows (or without a `replicate` column), one line per
# predicted_sex with a count. NULL if every row can be plotted.

.notPlottedSubtitleLines <- function(df, plotted_cols, summarize_threshold = 10) {
  not_plotted <- Reduce(`|`, lapply(plotted_cols, function(col) !is.finite(df[[col]])))
  if (!any(not_plotted)) return(NULL)

  flagged <- df[which(not_plotted), , drop = FALSE]
  label <- ifelse(is.na(flagged$predicted_sex), "no call", flagged$predicted_sex)

  if (nrow(flagged) > summarize_threshold || !"replicate" %in% names(flagged)) {
    counts <- sort(table(label), decreasing = TRUE)
    return(paste0(as.integer(counts), " replicates: ", names(counts), " (not plotted)"))
  }

  paste0(flagged$replicate, ": ", label, " (not plotted)")
}

# Join a replicate vector onto a long-format tibble ---------------------------
#
# Named vector matched by replicate; unnamed vector matched by position.

.joinReplicateVector <- function(df,
                                 values,
                                 col_name) {
  replicate_levels <- unique(df$replicate)
  values_df <- if (!is.null(names(values))) {
    tibble::tibble(replicate = names(values), value = unname(values))
  } else {
    tibble::tibble(replicate = replicate_levels, value = values)
  }
  names(values_df)[2] <- col_name
  dplyr::left_join(df, values_df, by = "replicate")
}

# Reorder rows by mismatch-category z-order priority ---------------------------
#
# Sorts rows so they draw bottom to top as F, M, uncalibrated,
# insufficient_evidence, ambiguous, mismatch

.orderByCategoryPriority <- function(df, category_col = "plot_category") {
  priority <- c("F", "M", "uncalibrated", "insufficient_evidence", "ambiguous", "mismatch")
  df[order(factor(df[[category_col]], levels = priority)), , drop = FALSE]
}

#' seq2sex ggplot theme
#'
#' The ggplot2 theme used by the seq2sex plotting functions, adapted from
#' `permuteDEtheme()` in the permuteDE package.
#'
#' @param color Color of text and lines.
#' @param base_size Base font size.
#' @param base_line_linewidth,base_rect_linewidth Base line/border widths.
#' @param axis_title_size,plot_title_size Font sizes for axis/plot titles.
#' @param plot_margin_cm Plot margin, in cm.
#' @param legend_text_size Legend font size.
#' @param legend_position Legend placement.
#' @param legend_title_hjust,legend_title_vjust Legend title justification.
#' @param axis_tick_length_mm Axis tick length, in mm.
#' @param rotate_x_axis_text_90,rotate_y_axis_text_90 Rotate axis text 90 degrees.
#'
#' @return a `ggplot2` theme.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
#'     ggplot2::geom_point() +
#'     seq2sexTheme()
#' }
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

#' Color palette for seq2sex sex categories
#'
#' Fixed colors for every category the seq2sex plots use: `"M"`, `"F"`,
#' `"ambiguous"`, `"insufficient_evidence"`, `"uncalibrated"` (same grey as
#' `"insufficient_evidence"`), `"mixed"` and `"mismatch"`.
#'
#' @return a named character vector of hex colors.
#'
#' @examples
#' seq2sexPalette()
#'
#' @export
seq2sexPalette <- function() {
  c(
    "M"                     = "#00B3EA",
    "F"                     = "#FF4D73",
    "ambiguous"             = "#C9A0DC",
    "insufficient_evidence" = "#BBBBBB",
    "uncalibrated"          = "#BBBBBB",
    "mixed"                 = "#8E7CC3",
    "mismatch"              = "#FFB300"
  )
}

#' Get the CPM of each marker gene per replicate (RNA)
#'
#' Pseudobulks `object` by replicate and returns the CPM of each marker gene
#' that is present: the per-gene values that `extractRNA()` averages into
#' `male_signal` and `female_signal`.
#'
#' @inheritParams extractRNA
#' @param object any RNA input that `extractRNA()` accepts: a `Seurat`,
#'   `SingleCellExperiment` or `SummarizedExperiment` object, a MarchR
#'   project, a plain feature (gene) x cell/replicate matrix of raw counts, or
#'   the path to a count file or Cell Ranger output.
#' @param replicate_labels which replicate each column belongs to, as for
#'   `extractRNA()`: a metadata column name, or a vector of length
#'   `ncol(object)`. Required for cell-level data; bulk
#'   `SummarizedExperiment` objects and count files default to one replicate
#'   per column or file.
#'
#' @return a long-format tibble with columns `gene`, `class`, `replicate`,
#'   `cpm`.
#'
#' @examples
#' data(sample_data)
#' markers <- getSexMarkers(species = "human", assay = "RNA")
#' head(getMarkerCPM(sample_data, markers, replicate_labels = "replicate"))
#'
#' @export
getMarkerCPM <- function(object,
                          markers,
                          replicate_labels = NULL,
                          use_assay = NULL,
                          use_layer = NULL) {
  pb <- .rnaPseudobulk(object, markers, replicate_labels, use_assay, use_layer)
  .markerCPMLong(pb)
}

# Pseudobulk (from .rnaPseudobulk()) -> long tibble of CPM per gene and
# replicate
.markerCPMLong <- function(pb) {
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    stop("Package 'tidyr' is required for getMarkerCPM() (install.packages('tidyr'))", call. = FALSE)
  }
  cpm_mat <- sweep(pb$counts, 2, pb$library_size, "/") * 1e6
  long <- as.data.frame(cpm_mat, check.names = FALSE)
  long$gene <- rownames(cpm_mat)
  long <- tidyr::pivot_longer(long, cols = -"gene", names_to = "replicate", values_to = "cpm")
  long <- dplyr::left_join(long, unique(pb$markers[, c("gene", "class")]), by = "gene")
  tibble::as_tibble(long[, c("gene", "class", "replicate", "cpm")])
}

# reported_sex for plotMarkerGenes(), as one value per replicate (named by
# replicate) wherever it can be resolved as predictSex() does: a metadata
# column name, or an unnamed vector with one value per cell, is reduced to
# one value per replicate. A named vector, or an unnamed one with one value
# per replicate, is returned as given.
.replicateReportedSex <- function(reported_sex, object, pb, replicate_labels, use_assay) {
  if (is.null(reported_sex) || !is.null(names(reported_sex))) return(reported_sex)
  reps <- colnames(pb$counts)
  is_name <- is.character(reported_sex) && length(reported_sex) == 1
  if (is_name && inherits(object, "MarchRProject")) {
    return(.marchrReportedSex(object, reported_sex, replicate_labels, use_assay))
  }
  if (is_name && .hasMetadataColumn(object, reported_sex)) {
    reported_sex <- .resolveMetadataColumn(object, reported_sex)
  } else if (length(reported_sex) == length(reps) || is.null(pb$cell_replicates) ||
             length(reported_sex) != length(pb$cell_replicates)) {
    return(reported_sex)
  }
  stats::setNames(.collapsePerCellToReplicate(reported_sex, pb$cell_replicates, reps), reps)
}

#' Plot per-marker-gene CPM distributions
#'
#' Plots the CPM of each marker gene across replicates, one panel per gene,
#' as a histogram or a dot plot. Colored by predicted sex, by reported sex,
#' or (when both are given) by their combination, with mismatches listed in
#' the subtitle and, in the dot plot, labeled on the plot.
#'
#' @inheritParams getMarkerCPM
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#'   If `NULL` (default), the shipped RNA markers for `species` are used;
#'   give `markers` for a custom marker set.
#' @param species used only when `markers` is `NULL`: the species whose
#'   shipped RNA markers to use (see `predictSex()`). Default `NULL` means
#'   `"human"`.
#' @param reported_sex,predicted_sex optional vectors with one value per
#'   replicate. A named vector is matched by replicate; an unnamed one is
#'   taken in the sorted order of the replicate labels. `reported_sex` can
#'   also be a metadata column name or a vector with one value per cell,
#'   reduced to one value per replicate as in `predictSex()`. It is read by
#'   its first letter, ignoring case (`"mixed"` is recognized as for
#'   `predictSex()`); `predicted_sex` is used as given.
#' @param plot_type `"histogram"` (default) or `"dotplot"` (one point per
#'   replicate; needs `ggbeeswarm`, and `ggrepel` to label mismatches).
#' @param log_transform plot `log1p(cpm)` (default) or CPM.
#' @param bins number of histogram bins (histogram only).
#' @param title,subtitle optional. If `subtitle` is `NULL` and both
#'   `reported_sex` and `predicted_sex` are given, it lists the mismatches.
#' @param verbose logical; print progress messages. Default `TRUE`.
#'
#' @return a `ggplot2` object.
#'
#' @examples
#' data(sample_data)
#' if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("tidyr", quietly = TRUE)) {
#'   plotMarkerGenes(sample_data, species = "human", replicate_labels = "replicate",
#'                   reported_sex = "reported_sex", verbose = FALSE)
#' }
#'
#' @export
plotMarkerGenes <- function(object,
                             markers = NULL,
                             species = NULL,
                             replicate_labels = NULL,
                             use_assay = NULL,
                             use_layer = NULL,
                             reported_sex = NULL,
                             predicted_sex = NULL,
                             plot_type = c("histogram", "dotplot"),
                             log_transform = TRUE,
                             bins = 30,
                             title = NULL,
                             subtitle = NULL,
                             verbose = TRUE) {
  plot_type <- match.arg(plot_type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }
  
  if (is.null(markers)) {
    if (is.null(species)) species <- "human"
    species <- match.arg(species, choices = c("human", "mouse", "chimp", "macaque",
                                              "marmoset", "rat"))
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Resolving ", species,
                          " RNA sex markers..")
    markers <- getSexMarkers(species = species, assay = "RNA")
  } else {
    .warnIfUnused(species, "species", "when markers is supplied directly")
  }

  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Computing marker gene CPM values..")
  pb <- .rnaPseudobulk(object, markers, replicate_labels, use_assay, use_layer)
  cpm_long <- .markerCPMLong(pb)
  reported_sex <- .replicateReportedSex(reported_sex, object, pb, replicate_labels, use_assay)
  cpm_long$gene <- factor(cpm_long$gene, levels = unique(markers$gene))
  cpm_long$plot_value <- if (log_transform) log1p(cpm_long$cpm) else cpm_long$cpm

  if (!is.null(reported_sex)) {
    reported_sex <- .standardizeReportedSex(reported_sex)
    cpm_long <- .joinReplicateVector(cpm_long, reported_sex, "reported_sex")
  }
  if (!is.null(predicted_sex)) {
    cpm_long <- .joinReplicateVector(cpm_long, predicted_sex, "predicted_sex")
  }

  has_reported  <- "reported_sex" %in% names(cpm_long)
  has_predicted <- "predicted_sex" %in% names(cpm_long)

  cpm_long$plot_category <- .mismatchCategory(
    if (has_predicted) cpm_long$predicted_sex else rep(NA_character_, nrow(cpm_long)),
    if (has_reported) cpm_long$reported_sex else rep(NA_character_, nrow(cpm_long))
  )
  cpm_long$mismatch <- if (has_predicted && has_reported) {
    .isSexMismatch(cpm_long$predicted_sex, cpm_long$reported_sex)
  } else {
    NA
  }

  if (is.null(subtitle) && has_reported && has_predicted) {
    per_replicate <- unique(cpm_long[, c("replicate", "reported_sex", "predicted_sex", "mismatch")])
    mismatch_lines <- .mismatchSubtitleLines(per_replicate)
    if (!is.null(mismatch_lines)) subtitle <- paste(c("Mismatches:", mismatch_lines), collapse = "\n")
  }

  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Building plot..")
  result <- if (plot_type == "histogram") {
    .plotMarkerGenesHistogram(cpm_long, bins, log_transform, has_predicted, has_reported, title, subtitle)
  } else {
    .plotMarkerGenesDotplot(cpm_long, log_transform, has_predicted, has_reported, title, subtitle)
  }
  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Done..")
  result
}

# Histogram variant of plotMarkerGenes() ---------------------------
#
# One panel per gene.

.plotMarkerGenesHistogram <- function(cpm_long,
                                       bins,
                                       log_transform,
                                       has_predicted,
                                       has_reported,
                                       title,
                                       subtitle) {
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
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "grey70") +
    ggplot2::labs(
      x = if (log_transform) "Log1p CPM" else "CPM",
      y = "Count",
      fill = if (!has_predicted && has_reported) "Reported sex" else "Predicted sex",
      title = title,
      subtitle = subtitle
    )
}

# Dotplot (beeswarm) variant of plotMarkerGenes() ---------------------------
#
# One point per replicate per gene. Mismatches are labeled with ggrepel at
# the same beeswarm position.

.plotMarkerGenesDotplot <- function(cpm_long,
                                     log_transform,
                                     has_predicted,
                                     has_reported,
                                     title,
                                     subtitle) {
  if (!requireNamespace("ggbeeswarm", quietly = TRUE)) {
    stop("Package 'ggbeeswarm' is required for plot_type = 'dotplot' (install.packages('ggbeeswarm'))", call. = FALSE)
  }

  cpm_long$x_group <- if (has_reported) .standardizeReportedSex(cpm_long$reported_sex) else "All replicates"

  # Sort once so the point and label layers share draw order and jitter
  cpm_long <- .orderByCategoryPriority(cpm_long)

  has_category <- !all(is.na(cpm_long$plot_category))
  mapping <- if (has_category) {
    ggplot2::aes(x = x_group, y = plot_value, fill = plot_category)
  } else {
    ggplot2::aes(x = x_group, y = plot_value)
  }

  p <- ggplot2::ggplot(cpm_long, mapping) +
    ggbeeswarm::geom_beeswarm(shape = 21, size = 2.4, stroke = 0.6, color = "black",
                               corral = "random", corral.width = 0.7) +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "#BBBBBB") +
    ggplot2::labs(
      x = if (has_reported) "Reported sex" else NULL,
      y = if (log_transform) "Log1p CPM" else "CPM",
      fill = if (!has_predicted && has_reported) "Reported sex" else "Predicted sex",
      title = title,
      subtitle = subtitle
    )

  if (any(cpm_long$mismatch, na.rm = TRUE)) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
      stop("Package 'ggrepel' is required to label mismatched replicates ",
           "in plot_type = 'dotplot' (install.packages('ggrepel'))", call. = FALSE)
    }
    # All rows (blank labels for the rest), so position_beeswarm() gives the
    # same jitter as the point layer; a subset would jitter differently
    cpm_long$mismatch_label <- ifelse(!is.na(cpm_long$mismatch) & cpm_long$mismatch, cpm_long$replicate, "")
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

# Normalize predictSex() output for plotting ---------------------------
#
# Accepts predictSex()'s list or a results tibble. NULL thresholds and
# pseudocount come from parameters when available, else the defaults given.

.resolvePredictSexInput <- function(x,
                                    male_threshold,
                                    female_threshold,
                                    default_male,
                                    default_female,
                                    pseudocount = NULL,
                                    default_pseudocount = 1) {
  if (is.list(x) && !is.data.frame(x) && "results" %in% names(x)) {
    results <- x$results
    if (is.null(male_threshold))   male_threshold   <- x$parameters$male_threshold
    if (is.null(female_threshold)) female_threshold <- x$parameters$female_threshold
    if (is.null(pseudocount))      pseudocount      <- x$parameters$pseudocount
  } else {
    results <- x
  }
  if (is.null(male_threshold))   male_threshold   <- default_male
  if (is.null(female_threshold)) female_threshold <- default_female
  if (is.null(pseudocount))      pseudocount      <- default_pseudocount

  list(results = results, male_threshold = male_threshold, female_threshold = female_threshold,
       pseudocount = pseudocount)
}

#' Plot the distribution of the male/female signal ratio
#'
#' Histogram of `ratio` with dashed lines at the two thresholds, for any
#' modality. Bars are colored by predicted sex, or, if the results have a
#' `reported_sex` column, by the combination of predicted and reported sex,
#' with mismatches listed in the subtitle.
#'
#' @param results the list returned by `predictSex()`, or a tibble with
#'   `ratio` and `predicted_sex` columns (e.g. `classifySex()` output, or
#'   `predictSex()$results`). With the list, the thresholds are taken from
#'   its `parameters` unless given below. A `reported_sex` column adds
#'   mismatch coloring; with a `replicate` column too, the subtitle lists the
#'   mismatches.
#' @param male_threshold,female_threshold the thresholds to draw. If `NULL`,
#'   taken from `results$parameters` when `results` is the `predictSex()`
#'   list, otherwise 1 and 0.1.
#' @param log_scale plot `log10(ratio)` (default) or `ratio`.
#' @param bins number of histogram bins.
#' @param title,subtitle optional. The default subtitle lists mismatches and
#'   any replicate that cannot be plotted (non-finite ratio, e.g. zero female
#'   signal with `pseudocount = 0`) as
#'   `"<replicate>: <predicted_sex> (not plotted)"`.
#'
#' @return a `ggplot2` object.
#'
#' @examples
#' data(sample_data)
#' res <- predictSex(sample_data, modality = "RNA", species = "human",
#'                   replicate_labels = "replicate", reported_sex = "reported_sex",
#'                   verbose = FALSE)
#' if (requireNamespace("ggplot2", quietly = TRUE)) plotSexRatio(res)
#'
#' @export
plotSexRatio <- function(results,
                          male_threshold = NULL,
                          female_threshold = NULL,
                          log_scale = TRUE,
                          bins = 50,
                          title = NULL,
                          subtitle = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }
  resolved <- .resolvePredictSexInput(results, male_threshold, female_threshold,
                                      default_male = 1, default_female = 0.1)
  results <- resolved$results
  male_threshold <- resolved$male_threshold
  female_threshold <- resolved$female_threshold

  if (!all(c("ratio", "predicted_sex") %in% names(results))) {
    stop("results must contain 'ratio' and 'predicted_sex' columns, as returned by ",
         "classifySex() or predictSex().", call. = FALSE)
  }

  results$plot_value <- if (log_scale) log10(results$ratio) else results$ratio
  vlines <- if (log_scale) log10(c(female_threshold, male_threshold)) else c(female_threshold, male_threshold)
  # Uncalibrated results have no thresholds to draw
  has_lines <- length(vlines) == 2 && all(is.finite(vlines))

  has_reported <- "reported_sex" %in% names(results)
  if (has_reported) {
    results$reported_sex <- .standardizeReportedSex(results$reported_sex)
  }
  results$plot_category <- .mismatchCategory(
    results$predicted_sex,
    if (has_reported) results$reported_sex else NULL
  )
  results$mismatch <- .isSexMismatch(results$predicted_sex, if (has_reported) results$reported_sex else NULL)

  mismatch_lines <- if (has_reported && "replicate" %in% names(results)) {
    .mismatchSubtitleLines(results)
  } else {
    NULL
  }

  not_plotted_lines <- .notPlottedSubtitleLines(results, "plot_value")

  if (is.null(title)) title <- "Sex ratio distribution"
  if (is.null(subtitle)) {
    subtitle <- if (has_lines) "Dashed lines show classification thresholds" else
      "No thresholds: the calls are uncalibrated (see parameters$threshold_note)"
    if (!is.null(mismatch_lines)) {
      subtitle <- paste0(subtitle, "\n", "Mismatches:", "\n", paste(mismatch_lines, collapse = "\n"))
    }
    if (!is.null(not_plotted_lines)) {
      subtitle <- paste0(subtitle, "\n", paste(not_plotted_lines, collapse = "\n"))
    }
  }

  ggplot2::ggplot(results, ggplot2::aes(x = plot_value, fill = plot_category)) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    (if (has_lines) ggplot2::geom_vline(xintercept = vlines, linetype = "dashed")) +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "#BBBBBB") +
    ggplot2::labs(
      x = if (log_scale) "Log10(male-associated / female-associated signal ratio)" else "Male-associated / female-associated signal ratio",
      y = "Count",
      fill = "Predicted sex",
      title = title,
      subtitle = subtitle
    )
}

#' Plot male- against female-associated signal
#'
#' Scatter plot of `female_signal` (x) against `male_signal` (y), one point
#' per replicate, with dashed lines for the two thresholds, for any
#' modality. Points are colored as in `plotSexRatio()`.
#'
#' @param results the list returned by `predictSex()`, or a tibble with
#'   `male_signal`, `female_signal` and `predicted_sex` columns (e.g.
#'   `classifySex()` output, or `predictSex()$results`). With the list, the
#'   thresholds and pseudocount are taken from its `parameters` unless given
#'   below. A `reported_sex` column adds mismatch coloring; with a
#'   `replicate` column too, the subtitle lists the mismatches.
#' @param male_threshold,female_threshold the thresholds to draw. If `NULL`,
#'   taken from `results$parameters` when `results` is the `predictSex()`
#'   list, otherwise 1 and 0.1.
#' @param pseudocount added to both signals before `log10()` on the log
#'   scale, so the axes match the ratio that was classified and a zero
#'   signal stays on the plot. If `NULL`, taken from `results$parameters`
#'   when available, otherwise 1.
#' @param log_scale plot both axes on a `log10()` scale (default) or a
#'   linear scale.
#' @param title,subtitle optional. The default subtitle lists mismatches and
#'   any replicate that cannot be plotted (non-finite value on the log scale,
#'   e.g. zero signal with `pseudocount = 0`) as
#'   `"<replicate>: <predicted_sex> (not plotted)"`.
#'
#' @return a `ggplot2` object.
#'
#' @examples
#' data(sample_data)
#' res <- predictSex(sample_data, modality = "RNA", species = "human",
#'                   replicate_labels = "replicate", reported_sex = "reported_sex",
#'                   verbose = FALSE)
#' if (requireNamespace("ggplot2", quietly = TRUE)) plotSexSignal(res)
#'
#' @export
plotSexSignal <- function(results,
                           male_threshold = NULL,
                           female_threshold = NULL,
                           pseudocount = NULL,
                           log_scale = TRUE,
                           title = NULL,
                           subtitle = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }
  resolved <- .resolvePredictSexInput(results, male_threshold, female_threshold,
                                      default_male = 1, default_female = 0.1,
                                      pseudocount = pseudocount)
  results <- resolved$results
  male_threshold <- resolved$male_threshold
  female_threshold <- resolved$female_threshold
  pseudocount <- resolved$pseudocount

  if (!all(c("male_signal", "female_signal", "predicted_sex") %in% names(results))) {
    stop("results must contain 'male_signal', 'female_signal', and 'predicted_sex' ",
         "columns, as returned by classifySex() or predictSex().", call. = FALSE)
  }

  # Pseudocount before log10, as in the classified ratio; otherwise a zero
  # signal gives -Inf and ggplot2 drops the point
  results$plot_x <- if (log_scale) log10(results$female_signal + pseudocount) else results$female_signal
  results$plot_y <- if (log_scale) log10(results$male_signal + pseudocount) else results$male_signal

  has_reported <- "reported_sex" %in% names(results)
  if (has_reported) {
    results$reported_sex <- .standardizeReportedSex(results$reported_sex)
  }
  results$plot_category <- .mismatchCategory(
    results$predicted_sex,
    if (has_reported) results$reported_sex else NULL
  )
  results$mismatch <- .isSexMismatch(results$predicted_sex, if (has_reported) results$reported_sex else NULL)

  mismatch_lines <- if (has_reported && "replicate" %in% names(results)) {
    .mismatchSubtitleLines(results)
  } else {
    NULL
  }

  # Replicates with a non-finite plotted value (e.g. zero signal with
  # pseudocount = 0) are dropped by ggplot2 -- list them in the subtitle
  not_plotted_lines <- .notPlottedSubtitleLines(results, c("plot_x", "plot_y"))

  # Draw order: mismatches on top
  results <- .orderByCategoryPriority(results)
  # Uncalibrated results have no thresholds to draw
  has_lines <- length(c(male_threshold, female_threshold)) == 2 &&
    all(is.finite(c(male_threshold, female_threshold)) & c(male_threshold, female_threshold) > 0)

  if (is.null(title)) title <- "Male- vs. female-associated signal"
  if (is.null(subtitle)) {
    subtitle <- if (has_lines) "Dashed lines show classification thresholds" else
      "No thresholds: the calls are uncalibrated (see parameters$threshold_note)"
    if (!is.null(mismatch_lines)) {
      subtitle <- paste0(subtitle, "\n",  "Mismatches:", "\n", paste(mismatch_lines, collapse = "\n"))
    }
    if (!is.null(not_plotted_lines)) {
      subtitle <- paste0(subtitle, "\n", paste(not_plotted_lines, collapse = "\n"))
    }
  }

  # The threshold t is on (male + pc) / (female + pc). On log-log axes of
  # signal + pc that is the line of slope 1 and intercept log10(t); on linear
  # axes of the signal, male = t * female + pc * (t - 1).
  thresholds <- if (log_scale) {
    list(intercept = log10(c(male_threshold, female_threshold)), slope = 1)
  } else {
    t <- c(male_threshold, female_threshold)
    list(intercept = pseudocount * (t - 1), slope = t)
  }

  ggplot2::ggplot(results, ggplot2::aes(x = plot_x, y = plot_y, fill = plot_category)) +
    (if (has_lines) ggplot2::geom_abline(intercept = thresholds$intercept, slope = thresholds$slope,
                                         linetype = "dashed")) +
    ggplot2::geom_point(shape = 21, size = 2.6, color = "black", stroke = 0.6) +
    seq2sexTheme() +
    ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "#BBBBBB") +
    ggplot2::labs(
      x = if (log_scale) "Log10(female-associated signal)" else "Female-associated signal",
      y = if (log_scale) "Log10(male-associated signal)" else "Male-associated signal",
      fill = "Predicted sex",
      title = title,
      subtitle = subtitle
    )
}

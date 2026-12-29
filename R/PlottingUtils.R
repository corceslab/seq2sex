# ---------------------------------------------------------------------------
# Plotting-related functions
# ---------------------------------------------------------------------------

# Suppresses R CMD check NOTEs for symbols used inside ggplot2::aes()
utils::globalVariables(c("plot_value", "plot_x", "plot_y", "gene",
                          "plot_category", "mismatch_label", "x_group", "y_group",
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
    predicted == "uncalibrated" ~ predicted,       # no call to compare, as in .isSexMismatch()
    predicted == "ambiguous" ~ predicted,
    reported_std == "mixed" ~ "mismatch",          # confident M/F call on a known mixed-sex sample
    predicted == reported_std ~ predicted,
    TRUE ~ "mismatch"
  )
}

# Whether predicted_sex disagrees with reported_sex ---------------------------
#
# TRUE when the call differs from the reported sex, "ambiguous" included. For a
# reported "mixed" sample the expected call is "ambiguous", so "M" or "F" is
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
# One "sample: reported X, predicted Y" line per flagged row. Above
# summarize_threshold rows, one line per (reported, predicted) pair with a
# count instead ("11 samples: reported M, predicted F"), most common
# first. NULL if nothing is flagged.

.mismatchSubtitleLines <- function(df, summarize_threshold = 10) {
  flagged <- df[which(df$mismatch), , drop = FALSE]
  if (nrow(flagged) == 0) return(NULL)

  if (nrow(flagged) > summarize_threshold) {
    grouped <- dplyr::count(flagged, reported_sex, predicted_sex, name = "n")
    grouped <- grouped[order(-grouped$n), ]
    return(paste0(grouped$n, " samples: reported ", grouped$reported_sex, ", predicted ",
                  grouped$predicted_sex))
  }

  paste0(flagged$sample, ": reported ", flagged$reported_sex, ", predicted ", flagged$predicted_sex)
}

# The mismatches as subtitle text, or NULL: one line for up to 3 samples
# ("Mismatches: S1 (reported M, predicted F), ..."), else one line each
.mismatchSubtitle <- function(df) {
  flagged <- df[which(df$mismatch), , drop = FALSE]
  if (nrow(flagged) == 0) return(NULL)
  if (nrow(flagged) <= 3 && "sample" %in% names(flagged)) {
    return(paste0(if (nrow(flagged) == 1) "Mismatch: " else "Mismatches: ",
                  paste0(flagged$sample, " (reported ", flagged$reported_sex, ", predicted ",
                         flagged$predicted_sex, ")", collapse = ", ")))
  }
  paste(c("Mismatches:", .mismatchSubtitleLines(df)), collapse = "\n")
}

# Build "not plotted" subtitle lines ---------------------------
#
# ggplot2 drops rows with a non-finite plotted value (log10(0) = -Inf, an
# infinite ratio from a zero denominator with pseudocount 0 as for a WGS
# sample with no chrX signal, or NA from a failed extraction). They are listed
# in the subtitle instead, as "sample: predicted_sex (not plotted)". Above
# summarize_threshold rows (or without a `sample` column), one line per
# predicted_sex with a count. NULL if every row can be plotted.

.notPlottedSubtitleLines <- function(df, plotted_cols, summarize_threshold = 10) {
  not_plotted <- Reduce(`|`, lapply(plotted_cols, function(col) !is.finite(df[[col]])))
  if (!any(not_plotted)) return(NULL)

  flagged <- df[which(not_plotted), , drop = FALSE]
  label <- ifelse(is.na(flagged$predicted_sex), "no call", flagged$predicted_sex)

  if (nrow(flagged) > summarize_threshold || !"sample" %in% names(flagged)) {
    counts <- sort(table(label), decreasing = TRUE)
    return(paste0(as.integer(counts), " samples: ", names(counts), " (not plotted)"))
  }

  paste0(flagged$sample, ": ", label, " (not plotted)")
}

# Join a sample vector onto a long-format tibble ---------------------------
#
# Named vector matched by sample; unnamed vector matched by position.

.joinSampleVector <- function(df,
                                 values,
                                 col_name) {
  sample_levels <- unique(df$sample)
  values_df <- if (!is.null(names(values))) {
    tibble::tibble(sample = names(values), value = unname(values))
  } else {
    tibble::tibble(sample = sample_levels, value = values)
  }
  names(values_df)[2] <- col_name
  dplyr::left_join(df, values_df, by = "sample")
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
#' The ggplot2 theme used by the seq2sex plotting functions.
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
    plot.margin = ggplot2::unit(c(plot_margin_cm, plot_margin_cm, plot_margin_cm, plot_margin_cm), "cm"),
    panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(fill = NA, color = color, linewidth = (4 / 3) * base_rect_linewidth),
    axis.ticks.length = ggplot2::unit(axis_tick_length_mm, "mm"),
    axis.ticks = ggplot2::element_line(color = color, linewidth = (4 / 3) * base_line_linewidth),
    legend.key = ggplot2::element_rect(fill = "transparent", color = NA),
    legend.text = ggplot2::element_text(color = color, size = legend_text_size),
    legend.title = ggplot2::element_text(color = color, size = legend_text_size, hjust = legend_title_hjust, vjust = legend_title_vjust),
    legend.box.background = ggplot2::element_blank(),
    legend.position = legend_position,
    legend.spacing = ggplot2::unit(15, "pt"),
    strip.text = ggplot2::element_text(size = base_size, color = "black"),
    strip.background = ggplot2::element_rect(fill = "grey92", color = color,
                                             linewidth = (4 / 3) * base_rect_linewidth),
    plot.caption = ggplot2::element_text(color = "grey30", size = base_size - 1, hjust = 0),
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
#' `"ambiguous"`, `"insufficient_evidence"`, `"uncalibrated"` (same gray as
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

#' Get the CPM of each marker gene per sample (RNA)
#'
#' Pseudobulks `object` by sample and returns the CPM of each marker gene
#' that is present: the per-gene values that `extractRNA()` averages into
#' `male_signal` and `female_signal`.
#'
#' @inheritParams extractRNA
#' @param object any RNA input that `extractRNA()` accepts: a `Seurat`,
#'   `SingleCellExperiment` or `SummarizedExperiment` object, a MarchR
#'   project, a plain feature (gene) x cell/sample matrix of raw counts, or
#'   the path to a count file or Cell Ranger output.
#' @param sample_labels which sample each column belongs to, as for
#'   `extractRNA()`: a metadata column name, or a vector of length
#'   `ncol(object)`. Required for cell-level data; bulk
#'   `SummarizedExperiment` objects and count files default to one sample
#'   per column or file.
#'
#' @return a long-format tibble with columns `gene`, `class`, `sample`,
#'   `cpm`.
#'
#' @examples
#' data(sample_data)
#' markers <- getSexMarkers(species = "human", assay = "RNA")
#' head(getMarkerCPM(sample_data, markers, sample_labels = "sample"))
#'
#' @export
getMarkerCPM <- function(object,
                          markers,
                          sample_labels = NULL,
                          use_assay = NULL,
                          use_layer = NULL) {
  pb <- .rnaPseudobulk(object, markers, sample_labels, use_assay, use_layer)
  .markerCPMLong(pb)
}

# Pseudobulk (from .rnaPseudobulk()) -> long tibble of CPM per gene and
# sample
.markerCPMLong <- function(pb) {
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    stop("Package 'tidyr' is required for getMarkerCPM() (install.packages('tidyr'))", call. = FALSE)
  }
  cpm_mat <- sweep(pb$counts, 2, pb$library_size, "/") * 1e6
  long <- as.data.frame(cpm_mat, check.names = FALSE)
  long$gene <- rownames(cpm_mat)
  long <- tidyr::pivot_longer(long, cols = -"gene", names_to = "sample", values_to = "cpm")
  long <- dplyr::left_join(long, unique(pb$markers[, c("gene", "class")]), by = "gene")
  tibble::as_tibble(long[, c("gene", "class", "sample", "cpm")])
}

# reported_sex for plotMarkerGenes(), as one value per sample (named by
# sample) wherever it can be resolved as predictSex() does: a metadata
# column name, or an unnamed vector with one value per cell, is reduced to
# one value per sample. A named vector, or an unnamed one with one value
# per sample, is returned as given.
.sampleReportedSex <- function(reported_sex, object, pb, sample_labels, use_assay) {
  if (is.null(reported_sex) || !is.null(names(reported_sex))) return(reported_sex)
  reps <- colnames(pb$counts)
  is_name <- is.character(reported_sex) && length(reported_sex) == 1
  if (is_name && inherits(object, "MarchRProject")) {
    return(.marchrReportedSex(object, reported_sex, sample_labels, use_assay))
  }
  if (is_name && .hasMetadataColumn(object, reported_sex)) {
    reported_sex <- .resolveMetadataColumn(object, reported_sex)
  } else if (length(reported_sex) == length(reps) || is.null(pb$cell_samples) ||
             length(reported_sex) != length(pb$cell_samples)) {
    return(reported_sex)
  }
  stats::setNames(.collapsePerCellToSample(reported_sex, pb$cell_samples, reps), reps)
}

#' Plot the CPM of each marker gene per sample (RNA)
#'
#' Shows the CPM of every marker gene in every sample, one panel per
#' gene, to show which genes drove a call. By default a dot plot: one point
#' per sample, split by reported sex and colored by predicted sex, with
#' mismatches (predicted sex different from reported sex) highlighted and
#' labeled. With the `ggh4x` package installed, each gene's panel header is
#' colored by its class (female or male marker).
#'
#' @inheritParams getMarkerCPM
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#'   If `NULL` (default), the shipped RNA markers for `species` are used;
#'   give `markers` for a custom marker set.
#' @param results optional: the list returned by `predictSex()` for the same
#'   `object` and `sample_labels`. The predicted and reported sex of each
#'   sample are taken from it (matched by sample name), and so is the
#'   species when `markers` and `species` are not given.
#' @param species used only when `markers` is `NULL`: the species whose
#'   shipped RNA markers to use (see `predictSex()`). Default `NULL`: the
#'   species of `results`, otherwise `"human"`.
#' @param reported_sex,predicted_sex optional, instead of `results`: one
#'   value per sample, as a vector named by sample (or, unnamed, one
#'   value per sample in the sorted order of the sample names).
#'   `reported_sex` can also be a metadata column name or a vector with one
#'   value per cell, reduced to one value per sample as in `predictSex()`;
#'   it is read by its first letter, ignoring case. Values given here replace
#'   those from `results`.
#' @param plot_type `"dotplot"` (default; one point per sample, split by
#'   reported sex, with samples without one under `"Unknown"`) or
#'   `"histogram"` (a histogram for each gene instead of points; for many
#'   samples). The dot plot spreads overlapping points with the
#'   `ggbeeswarm` package and labels mismatches with `ggrepel`, when they are
#'   installed. Marker genes missing from the data are named in the caption.
#' @param log_scale plot `log10(CPM + 1)` (default) or CPM.
#' @param bins number of histogram bins (histogram only).
#' @param title,subtitle optional. The default subtitle lists the
#'   mismatches.
#' @param verbose logical; print progress messages. Default `TRUE`.
#'
#' @return a `ggplot2` object.
#'
#' @examples
#' data(sample_data)
#' res <- predictSex(sample_data, modality = "RNA", species = "human",
#'                   sample_labels = "sample", reported_sex = "reported_sex",
#'                   verbose = FALSE)
#' if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("tidyr", quietly = TRUE)) {
#'   plotMarkerGenes(sample_data, results = res, sample_labels = "sample", verbose = FALSE)
#' }
#'
#' @export
plotMarkerGenes <- function(object,
                             markers = NULL,
                             results = NULL,
                             species = NULL,
                             sample_labels = NULL,
                             use_assay = NULL,
                             use_layer = NULL,
                             reported_sex = NULL,
                             predicted_sex = NULL,
                             plot_type = c("dotplot", "histogram"),
                             log_scale = TRUE,
                             bins = 30,
                             title = NULL,
                             subtitle = NULL,
                             verbose = TRUE) {
  plot_type <- match.arg(plot_type)
  .requireGgplot2()

  if (!is.null(results)) {
    if (!(is.list(results) && !is.data.frame(results) && "results" %in% names(results))) {
      stop("results must be the list returned by predictSex().", call. = FALSE)
    }
    if (!identical(results$parameters$modality, "RNA")) {
      stop("plotMarkerGenes() is for RNA: results come from modality = '", results$parameters$modality, "'.",
           call. = FALSE)
    }
    res <- results$results
    if (is.null(predicted_sex)) predicted_sex <- stats::setNames(res$predicted_sex, res$sample)
    if (is.null(reported_sex) && "reported_sex" %in% names(res)) {
      reported_sex <- stats::setNames(res$reported_sex, res$sample)
    }
    if (is.null(markers) && is.null(species)) species <- results$parameters$species
  }

  if (is.null(markers)) {
    if (is.null(species)) species <- "human"
    species <- match.arg(species, choices = c("human", "mouse", "chimp", "macaque", "marmoset", "rat"))
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Resolving ", species, " RNA sex markers.")
    markers <- getSexMarkers(species = species, assay = "RNA")
  } else {
    .warnIfUnused(species, "species", "when markers is supplied directly")
  }

  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Computing marker gene CPM.")
  pb <- .quietUnless(verbose, .rnaPseudobulk(object, markers, sample_labels, use_assay, use_layer))
  cpm_long <- .markerCPMLong(pb)
  reps <- colnames(pb$counts)
  reported_sex <- .sampleReportedSex(reported_sex, object, pb, sample_labels, use_assay)
  missing_genes <- setdiff(unique(markers$gene), unique(cpm_long$gene))

  # Female markers first, then male; each class in its marker-list order
  gene_order <- unique(c(markers$gene[markers$class == "female"], markers$gene[markers$class == "male"]))
  cpm_long$gene <- factor(cpm_long$gene, levels = gene_order)
  cpm_long$plot_value <- if (log_scale) log10(cpm_long$cpm + 1) else cpm_long$cpm

  if (!is.null(reported_sex)) {
    cpm_long <- .joinSampleVector(cpm_long, .perSample(reported_sex, reps, "reported_sex"), "reported_sex")
    cpm_long$reported_sex <- .standardizeReportedSex(cpm_long$reported_sex)
  }
  if (!is.null(predicted_sex)) {
    cpm_long <- .joinSampleVector(cpm_long, .perSample(predicted_sex, reps, "predicted_sex"), "predicted_sex")
  }
  has_reported  <- "reported_sex" %in% names(cpm_long)
  has_predicted <- "predicted_sex" %in% names(cpm_long)

  cpm_long$plot_category <- if (has_predicted || has_reported) {
    .mismatchCategory(if (has_predicted) cpm_long$predicted_sex else NULL,
                      if (has_reported) cpm_long$reported_sex else NULL)
  } else {
    rep(NA_character_, nrow(cpm_long))
  }
  cpm_long$mismatch <- if (has_predicted && has_reported) {
    .isSexMismatch(cpm_long$predicted_sex, cpm_long$reported_sex)
  } else {
    NA
  }

  if (is.null(subtitle) && has_reported && has_predicted) {
    per_sample <- unique(cpm_long[, c("sample", "reported_sex", "predicted_sex", "mismatch")])
    subtitle <- .mismatchSubtitle(per_sample)
  }
  if (is.null(title)) title <- "Marker gene CPM per sample"
  caption <- if (length(missing_genes)) {
    paste0("Not in the data: ", paste(missing_genes, collapse = ", "))
  } else NULL

  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Building plot.")
  if (plot_type == "histogram") {
    .plotMarkerGenesHistogram(cpm_long, bins, log_scale, has_predicted, has_reported, title, subtitle, caption)
  } else {
    .plotMarkerGenesDotplot(cpm_long, log_scale, has_predicted, has_reported, title, subtitle, caption)
  }
}

# One value per sample: a named vector is matched by name; an unnamed one
# must have one value per sample (sorted sample names)
.perSample <- function(values, reps, what) {
  if (!is.null(names(values))) {
    missing <- setdiff(reps, names(values))
    if (length(missing) > 0) {
      warning(length(missing), " of ", length(reps), " samples have no ", what, " (e.g. ",
              paste(utils::head(missing, 3), collapse = ", "), "). Check that sample_labels gives the same ",
              "sample names as in the predictSex() call.", call. = FALSE)
    }
    return(values)
  }
  if (length(values) != length(reps)) {
    stop(what, " has ", length(values), " values but there are ", length(reps), " samples. Give one value ",
         "per sample, named by sample, or use results = predictSex(...).", call. = FALSE)
  }
  stats::setNames(values, sort(reps))
}

.requireGgplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting functions (install.packages('ggplot2'))", call. = FALSE)
  }
}

# Panels of plotMarkerGenes(): one per gene, up to 5 per row (the shipped
# marker sets give 2 rows), each with its own x axis. With ggh4x installed, each gene's strip is filled with its class
# color (female or male) and its name is white, bold and italic; without it,
# the strips are plain.
.markerGeneFacets <- function(cpm_long, scales = "fixed") {
  genes <- levels(droplevels(cpm_long$gene))
  nrow <- ceiling(length(genes) / 5)
  if (!requireNamespace("ggh4x", quietly = TRUE)) {
    return(ggplot2::facet_wrap(~gene, nrow = nrow, scales = scales, axes = "all_x"))
  }
  pal <- seq2sexPalette()
  is_female <- genes %in% cpm_long$gene[cpm_long$class %in% "female"]
  strip <- ggh4x::strip_themed(
    background_x = ggh4x::elem_list_rect(fill = ifelse(is_female, pal[["F"]], pal[["M"]]), color = NA),
    text_x = ggh4x::elem_list_text(color = "white", face = "bold.italic")
  )
  ggh4x::facet_wrap2(~gene, nrow = nrow, scales = scales, axes = "x", strip = strip)
}

# Axis title of log10(CPM + 1), with 10 as a subscript
.LOG10_CPM_LABEL <- quote(log[10] * "(CPM + 1)")

# Histogram variant of plotMarkerGenes() ---------------------------

.plotMarkerGenesHistogram <- function(cpm_long, bins, log_scale, has_predicted, has_reported, title, subtitle,
                                       caption = NULL) {
  has_category <- !all(is.na(cpm_long$plot_category))
  mapping <- if (has_category) {
    ggplot2::aes(x = plot_value, fill = plot_category)
  } else {
    ggplot2::aes(x = plot_value)
  }
  p <- ggplot2::ggplot(cpm_long, mapping) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    .markerGeneFacets(cpm_long, scales = "free_y") +
    seq2sexTheme() +
    ggplot2::scale_y_continuous(breaks = .integerBreaks) +
    (if (has_category) ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "grey70",
                                                  breaks = .legendBreaks(cpm_long$plot_category))) +
    ggplot2::labs(
      x = if (log_scale) .LOG10_CPM_LABEL else "CPM",
      y = "Number of samples",
      title = title, subtitle = subtitle, caption = caption
    )
  if (has_category) p <- p + ggplot2::labs(fill = if (!has_predicted && has_reported) "Reported sex" else "Predicted sex")
  p
}

# Dot plot variant of plotMarkerGenes() ---------------------------
#
# One panel per gene, each with its own y axis, one point per sample. With a
# reported sex, the x axis splits each panel by it and mismatches are
# labeled in every panel.

.plotMarkerGenesDotplot <- function(cpm_long, log_scale, has_predicted, has_reported, title, subtitle,
                                     caption = NULL) {
  cpm_long <- .orderByCategoryPriority(cpm_long)
  has_category <- !all(is.na(cpm_long$plot_category))
  cpm_long$x_group <- if (has_reported) {
    factor(ifelse(is.na(cpm_long$reported_sex), "Unknown", cpm_long$reported_sex),
           levels = c("F", "M", "mixed", "Unknown"))
  } else {
    factor("Unknown")
  }
  cpm_long$x_group <- droplevels(cpm_long$x_group)
  mapping <- if (has_category) {
    ggplot2::aes(x = x_group, y = plot_value, fill = plot_category)
  } else {
    ggplot2::aes(x = x_group, y = plot_value)
  }
  position <- if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    ggbeeswarm::position_beeswarm(cex = 2.2, corral = "wrap", corral.width = 0.9)
  } else {
    ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)
  }

  p <- ggplot2::ggplot(cpm_long, mapping) +
    ggplot2::geom_point(position = position, shape = 21, size = 2.4, stroke = 0.5, color = "black") +
    .markerGeneFacets(cpm_long, scales = "free_y") +
    seq2sexTheme() +
    (if (has_category) ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "#BBBBBB",
                                                  breaks = .legendBreaks(cpm_long$plot_category))) +
    ggplot2::labs(
      x = "Reported sex",
      y = if (log_scale) .LOG10_CPM_LABEL else "CPM",
      title = title, subtitle = subtitle, caption = caption
    )
  if (has_category) p <- p + ggplot2::labs(fill = if (!has_predicted && has_reported) "Reported sex" else "Predicted sex")
  if (nlevels(cpm_long$x_group) > 2) p <- p + ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(n.dodge = 2))
  if (!log_scale) p <- p + ggplot2::scale_y_continuous(labels = .plainNumbers)

  if (any(cpm_long$mismatch, na.rm = TRUE) && requireNamespace("ggrepel", quietly = TRUE)) {
    # Every row is passed (blank labels for the rest) so the labels sit on
    # their points
    cpm_long$mismatch_label <- ifelse(cpm_long$mismatch %in% TRUE, cpm_long$sample, "")
    p <- p + ggrepel::geom_text_repel(
      data = cpm_long, ggplot2::aes(label = mismatch_label), position = position,
      size = 2.6, color = "black", fontface = "bold", min.segment.length = 0, seed = 1,
      max.overlaps = Inf, show.legend = FALSE
    )
  }
  p
}

# Normalize predictSex() output for plotting ---------------------------
#
# Accepts predictSex()'s list or a results tibble. NULL thresholds and
# pseudocount come from parameters when available, else the defaults given,
# else the default thresholds of the results' modality.

.resolvePredictSexInput <- function(x,
                                    male_threshold,
                                    female_threshold,
                                    default_male = NULL,
                                    default_female = NULL,
                                    pseudocount = NULL,
                                    default_pseudocount = 1) {
  parameters <- NULL
  if (is.list(x) && !is.data.frame(x) && "results" %in% names(x)) {
    results <- x$results
    parameters <- x$parameters
    if (is.null(male_threshold))   male_threshold   <- x$parameters$male_threshold
    if (is.null(female_threshold)) female_threshold <- x$parameters$female_threshold
    if (is.null(pseudocount))      pseudocount      <- x$parameters$pseudocount
  } else {
    results <- x
  }
  # Fallback thresholds: those given, else the defaults of the modality
  defaults <- .DEFAULT_THRESHOLDS[[.resultsModality(results, parameters)]]
  if (is.null(default_male))     default_male     <- defaults[["male"]]
  if (is.null(default_female))   default_female   <- defaults[["female"]]
  if (is.null(male_threshold))   male_threshold   <- default_male
  if (is.null(female_threshold)) female_threshold <- default_female
  if (is.null(pseudocount))      pseudocount      <- default_pseudocount

  list(results = results, male_threshold = male_threshold, female_threshold = female_threshold,
       pseudocount = pseudocount, parameters = parameters)
}

# The modality of a results table: from the predictSex() parameters, a
# single-valued modality column or the "modality" attribute; "RNA" if none
.resultsModality <- function(results, parameters = NULL) {
  m <- parameters$modality
  if (is.null(m) && "modality" %in% names(results)) m <- unique(stats::na.omit(as.character(results$modality)))
  if (is.null(m) || length(m) != 1) m <- attr(results, "modality")
  if (is.null(m) || length(m) != 1 || !m %in% names(.DEFAULT_THRESHOLDS)) "RNA" else m
}

# Shared pieces of plotSexRatio() and plotSexSignal() ---------------------------

# Axis labels on a log scale as plain numbers (0.01, 1, 100, 10,000), not
# powers of ten
.plainNumbers <- function(x) {
  out <- formatC(x, format = "fg", digits = 3, big.mark = ",")
  small <- !is.na(x) & x != 0 & abs(x) < 1e-3
  out[small] <- formatC(x[small], format = "g", digits = 2)
  sub("^\\s+", "", out)
}

# Whole-number axis breaks (for counts)
.integerBreaks <- function(lim) {
  b <- pretty(lim)
  b <- unique(round(b[b >= 0]))
  if (length(b) < 2) b <- seq(0, max(1, ceiling(lim[2])))
  b
}

# Legend entries in a fixed order, only for categories that occur
.legendBreaks <- function(categories) {
  order <- c("F", "M", "ambiguous", "mixed", "insufficient_evidence", "uncalibrated", "mismatch")
  intersect(order, unique(stats::na.omit(categories)))
}

# Shaded F / ambiguous / M zones along the x axis, with the thresholds
# given on the plotted scale. The ambiguous zone is left white when
# .AMBIGUOUS_ZONE is NULL.
.AMBIGUOUS_ZONE <- list(fill = "#8E7CC3", alpha = 0.08)

.ratioZones <- function(female_at, male_at, middle = .AMBIGUOUS_ZONE) {
  pal <- seq2sexPalette()
  list(
    ggplot2::annotate("rect", xmin = -Inf, xmax = female_at, ymin = -Inf, ymax = Inf,
                      fill = pal[["F"]], alpha = 0.10),
    if (!is.null(middle)) ggplot2::annotate("rect", xmin = female_at, xmax = male_at, ymin = -Inf, ymax = Inf,
                                            fill = middle$fill, alpha = middle$alpha),
    ggplot2::annotate("rect", xmin = male_at, xmax = Inf, ymin = -Inf, ymax = Inf,
                      fill = pal[["M"]], alpha = 0.10)
  )
}

# Axis title of a signal; on the log scale "log10(... + pseudocount)" with
# 10 as a subscript
.signalAxisTitle <- function(class, log_scale, pseudocount) {
  what <- paste0(class, "-associated signal")
  if (!log_scale) return(paste0(toupper(substr(what, 1, 1)), substr(what, 2, nchar(what))))
  bquote(log[10] * .(paste0("(", what, if (pseudocount > 0) paste0(" + ", pseudocount), ")")))
}

#' Plot the male/female signal ratio of each sample
#'
#' Shows the ratio of male to female marker signal that each call rests on,
#' for any modality. By default a dot plot: one point per sample along
#' the ratio, in one row per reported sex, colored by predicted sex, with
#' mismatches (predicted sex different from reported sex) highlighted and
#' labeled. The thresholds are drawn as dashed lines and the female,
#' ambiguous and male zones are shaded.
#'
#' @param results the list returned by `predictSex()`, or a tibble with
#'   `ratio` and `predicted_sex` columns (e.g. `classifySex()` output, or
#'   `predictSex()$results`). With the list, the thresholds are taken from
#'   its `parameters` unless given below. A `reported_sex` column splits the
#'   samples by reported sex (without it, or where it is missing, they are
#'   in a row labeled `"Unknown"`) and adds mismatch coloring; with a
#'   `sample` column too, mismatches are listed and labeled.
#' @param male_threshold,female_threshold the thresholds to draw. If `NULL`,
#'   taken from `results$parameters` when `results` is the `predictSex()`
#'   list. Otherwise the default thresholds of the modality the results come
#'   from (a `modality` column, or the `"modality"` attribute that
#'   `predictSex()` sets on its `results`): RNA 2 and 0.1, ATAC 0.5 and 0.1,
#'   WGS 0.5 and 0.2; the RNA ones when the modality is not known.
#' @param plot_type `"dotplot"` (default; one point per sample) or
#'   `"histogram"` (for many samples). The dot plot spreads overlapping
#'   points with the `ggbeeswarm` package and labels mismatches with
#'   `ggrepel`, when they are installed.
#' @param log_scale plot `log10(ratio)` (default) or the ratio.
#' @param bins number of histogram bins (histogram only).
#' @param title,subtitle optional. The default subtitle lists the mismatches
#'   and any sample that cannot be plotted (e.g. a ratio of 0 on the log
#'   scale). The thresholds used are in `results$parameters$threshold_note`.
#'
#' @return a `ggplot2` object.
#'
#' @examples
#' data(sample_data)
#' res <- predictSex(sample_data, modality = "RNA", species = "human",
#'                   sample_labels = "sample", reported_sex = "reported_sex",
#'                   verbose = FALSE)
#' if (requireNamespace("ggplot2", quietly = TRUE)) plotSexRatio(res)
#'
#' @export
plotSexRatio <- function(results,
                          male_threshold = NULL,
                          female_threshold = NULL,
                          plot_type = c("dotplot", "histogram"),
                          log_scale = TRUE,
                          bins = 50,
                          title = NULL,
                          subtitle = NULL) {
  plot_type <- match.arg(plot_type)
  .requireGgplot2()
  resolved <- .resolvePredictSexInput(results, male_threshold, female_threshold)
  results <- resolved$results
  male_threshold <- resolved$male_threshold
  female_threshold <- resolved$female_threshold

  if (!all(c("ratio", "predicted_sex") %in% names(results))) {
    stop("results must contain 'ratio' and 'predicted_sex' columns, as returned by ",
         "classifySex() or predictSex().", call. = FALSE)
  }

  results$plot_value <- if (log_scale) log10(results$ratio) else results$ratio
  # Uncalibrated results have no thresholds to draw
  has_lines <- length(c(female_threshold, male_threshold)) == 2 &&
    all(is.finite(c(female_threshold, male_threshold)) & c(female_threshold, male_threshold) > 0)
  lines_at <- if (log_scale) log10(c(female_threshold, male_threshold)) else c(female_threshold, male_threshold)

  has_reported <- "reported_sex" %in% names(results)
  if (has_reported) results$reported_sex <- .standardizeReportedSex(results$reported_sex)
  results$plot_category <- .mismatchCategory(results$predicted_sex, if (has_reported) results$reported_sex else NULL)
  results$mismatch <- .isSexMismatch(results$predicted_sex, if (has_reported) results$reported_sex else NULL)

  if (is.null(title)) title <- "Ratio of male to female marker signal"
  if (is.null(subtitle)) {
    lines <- c(
      if (!has_lines) "No thresholds: the calls are uncalibrated (see parameters$threshold_note).",
      if (has_reported && "sample" %in% names(results)) .mismatchSubtitle(results),
      .notPlottedSubtitleLines(results, "plot_value")
    )
    subtitle <- if (length(lines)) paste(lines, collapse = "\n") else NULL
  }

  plotted <- results[is.finite(results$plot_value), , drop = FALSE]
  plotted <- .orderByCategoryPriority(plotted)
  x_title <- if (log_scale) quote(log[10] * "(male / female marker signal)") else "Male / female marker signal"
  layers_under <- list(
    if (has_lines) .ratioZones(lines_at[1], lines_at[2]),
    if (has_lines) ggplot2::geom_vline(xintercept = lines_at, linetype = "dashed")
  )
  fill_scale <- ggplot2::scale_fill_manual(values = seq2sexPalette(), na.value = "#BBBBBB",
                                           breaks = .legendBreaks(plotted$plot_category))

  if (plot_type == "histogram") {
    return(ggplot2::ggplot(plotted, ggplot2::aes(x = plot_value, fill = plot_category)) +
      layers_under +
      ggplot2::geom_histogram(bins = bins, position = "stack", color = "white", linewidth = 0.2) +
      seq2sexTheme() + fill_scale +
      ggplot2::scale_y_continuous(breaks = .integerBreaks, expand = ggplot2::expansion(mult = c(0, 0.05))) +
      ggplot2::labs(x = x_title, y = "Number of samples", fill = "Predicted sex", title = title,
                    subtitle = subtitle))
  }

  # Dot plot: one row per reported sex
  plotted$y_group <- if (has_reported) {
    factor(ifelse(is.na(plotted$reported_sex), "Unknown", plotted$reported_sex),
           levels = rev(c("F", "M", "mixed", "Unknown")))
  } else {
    factor("Unknown")
  }
  plotted$y_group <- droplevels(plotted$y_group)
  position <- if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    ggbeeswarm::position_beeswarm(cex = 2.2, orientation = "y", corral = "wrap", corral.width = 0.9)
  } else {
    ggplot2::position_jitter(width = 0, height = 0.15, seed = 1)
  }
  p <- ggplot2::ggplot(plotted, ggplot2::aes(x = plot_value, y = y_group, fill = plot_category)) +
    layers_under +
    ggplot2::geom_point(position = position, shape = 21, size = 2.6, stroke = 0.5, color = "black") +
    seq2sexTheme() + fill_scale +
    ggplot2::labs(x = x_title, y = "Reported sex", fill = "Predicted sex", title = title, subtitle = subtitle)
  if (any(plotted$mismatch, na.rm = TRUE) && "sample" %in% names(plotted) &&
      requireNamespace("ggrepel", quietly = TRUE)) {
    plotted$mismatch_label <- ifelse(plotted$mismatch %in% TRUE, plotted$sample, "")
    p <- p + ggrepel::geom_text_repel(data = plotted, ggplot2::aes(label = mismatch_label), position = position,
                                      size = 3, fontface = "bold", min.segment.length = 0, seed = 1,
                                      max.overlaps = Inf, show.legend = FALSE)
  }
  p
}

#' Plot male- against female-associated signal
#'
#' Scatter plot of female marker signal (x) against male marker signal (y),
#' one point per sample, for any modality. The two thresholds are drawn
#' as dashed lines, and the male (above the upper line), ambiguous and female
#' (below the lower line) zones are shaded. Points are colored as in
#' `plotSexRatio()`, and mismatches are labeled (with the `ggrepel` package,
#' if installed).
#'
#' @param results the list returned by `predictSex()`, or a tibble with
#'   `male_signal`, `female_signal` and `predicted_sex` columns (e.g.
#'   `classifySex()` output, or `predictSex()$results`). With the list, the
#'   thresholds and pseudocount are taken from its `parameters` unless given
#'   below. A `reported_sex`
#'   column adds mismatch coloring; with a `sample` column too, the
#'   mismatches are listed and labeled.
#' @param male_threshold,female_threshold the thresholds to draw. If `NULL`,
#'   taken from `results$parameters` when `results` is the `predictSex()`
#'   list. Otherwise the default thresholds of the modality the results come
#'   from (a `modality` column, or the `"modality"` attribute that
#'   `predictSex()` sets on its `results`): RNA 2 and 0.1, ATAC 0.5 and 0.1,
#'   WGS 0.5 and 0.2; the RNA ones when the modality is not known.
#' @param pseudocount added to both signals on the log scale, so that the
#'   axes show `log10(signal + pseudocount)`, match the ratio that was
#'   classified and keep a zero signal on the plot. If `NULL`, taken from `results$parameters` when available,
#'   otherwise 1.
#' @param log_scale plot `log10(signal + pseudocount)` on both axes
#'   (default) or the signal.
#' @param title,subtitle optional. The default subtitle lists the mismatches
#'   and any sample that cannot be plotted (e.g. a zero signal on the log
#'   scale with `pseudocount = 0`). The thresholds used are in
#'   `results$parameters$threshold_note`.
#'
#' @return a `ggplot2` object.
#'
#' @examples
#' data(sample_data)
#' res <- predictSex(sample_data, modality = "RNA", species = "human",
#'                   sample_labels = "sample", reported_sex = "reported_sex",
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
  .requireGgplot2()
  resolved <- .resolvePredictSexInput(results, male_threshold, female_threshold,
                                      pseudocount = pseudocount)
  results <- resolved$results
  male_threshold <- resolved$male_threshold
  female_threshold <- resolved$female_threshold
  pseudocount <- resolved$pseudocount

  if (!all(c("male_signal", "female_signal", "predicted_sex") %in% names(results))) {
    stop("results must contain 'male_signal', 'female_signal', and 'predicted_sex' ",
         "columns, as returned by classifySex() or predictSex().", call. = FALSE)
  }

  # Pseudocount before the log, as in the classified ratio; otherwise a zero
  # signal would be dropped
  shift <- if (log_scale) pseudocount else 0
  to_plot <- function(v) if (log_scale) log10(v + shift) else v
  results$plot_x <- to_plot(results$female_signal)
  results$plot_y <- to_plot(results$male_signal)

  has_reported <- "reported_sex" %in% names(results)
  if (has_reported) results$reported_sex <- .standardizeReportedSex(results$reported_sex)
  results$plot_category <- .mismatchCategory(results$predicted_sex, if (has_reported) results$reported_sex else NULL)
  results$mismatch <- .isSexMismatch(results$predicted_sex, if (has_reported) results$reported_sex else NULL)
  has_lines <- length(c(male_threshold, female_threshold)) == 2 &&
    all(is.finite(c(male_threshold, female_threshold)) & c(male_threshold, female_threshold) > 0)

  if (is.null(title)) title <- "Male against female marker signal"
  if (is.null(subtitle)) {
    lines <- c(
      if (!has_lines) "No thresholds: the calls are uncalibrated (see parameters$threshold_note).",
      if (has_reported && "sample" %in% names(results)) .mismatchSubtitle(results),
      .notPlottedSubtitleLines(results, c("plot_x", "plot_y"))
    )
    # The square panel is narrow: wrap long lines
    lines <- unlist(lapply(lines, strwrap, width = 60, exdent = 2))
    subtitle <- if (length(lines)) paste(lines, collapse = "\n") else NULL
  }

  plotted <- results[is.finite(results$plot_x) & is.finite(results$plot_y), , drop = FALSE]
  plotted <- .orderByCategoryPriority(plotted)

  # The threshold t is on (male + pc) / (female + pc). On the log scale that
  # is the line y = x + log10(t); on the linear scale it is
  # y = t * x + pc * (t - 1).
  line_at <- function(t, x) if (log_scale) x + log10(t) else t * x + pseudocount * (t - 1)
  pad <- function(r, f = 0.06) r + c(-1, 1) * max(diff(r), if (log_scale) 0.5 else abs(r[2]) * 0.1, 1e-9) * f
  if (log_scale && has_lines && nrow(plotted) > 0) {
    # Both axes span the same length, and the window is centered so that the
    # line midway between the thresholds runs corner to corner: the
    # thresholds sit symmetrically about the diagonal
    mid <- (log10(male_threshold) + log10(female_threshold)) / 2
    span <- pad(range(c(plotted$plot_x, plotted$plot_y - mid)))
    xr <- span
    yr <- span + mid
  } else {
    xr <- pad(range(plotted$plot_x, na.rm = TRUE))
    yr <- pad(range(plotted$plot_y, na.rm = TRUE))
    if (!log_scale) { xr[1] <- min(xr[1], 0); yr[1] <- min(yr[1], 0) }
  }

  pal <- seq2sexPalette()
  zones <- NULL
  if (has_lines && nrow(plotted) > 0) {
    xs <- seq(xr[1], xr[2], length.out = 200)
    low <- yr[1] - 10 * diff(yr); high <- yr[2] + 10 * diff(yr)
    f_line <- line_at(female_threshold, xs); m_line <- line_at(male_threshold, xs)
    zone <- function(ymin, ymax, fill, alpha) {
      ggplot2::annotate("ribbon", x = xs, ymin = ymin, ymax = ymax, fill = fill, alpha = alpha)
    }
    zones <- list(
      zone(low, f_line, pal[["F"]], 0.10),
      if (!is.null(.AMBIGUOUS_ZONE)) zone(f_line, m_line, .AMBIGUOUS_ZONE$fill, .AMBIGUOUS_ZONE$alpha),
      zone(m_line, high, pal[["M"]], 0.10),
      ggplot2::annotate("line", x = xs, y = f_line, linetype = "dashed"),
      ggplot2::annotate("line", x = xs, y = m_line, linetype = "dashed")
    )
  }

  p <- ggplot2::ggplot(plotted, ggplot2::aes(x = plot_x, y = plot_y, fill = plot_category)) +
    zones +
    ggplot2::geom_point(shape = 21, size = 2.6, color = "black", stroke = 0.6) +
    (if (log_scale && has_lines) ggplot2::coord_fixed(xlim = xr, ylim = yr, expand = FALSE)
     else ggplot2::coord_cartesian(xlim = xr, ylim = yr, expand = FALSE)) +
    seq2sexTheme() +
    ggplot2::theme(plot.title.position = "plot") +
    ggplot2::scale_fill_manual(values = pal, na.value = "#BBBBBB", breaks = .legendBreaks(plotted$plot_category)) +
    ggplot2::labs(
      x = .signalAxisTitle("female", log_scale, shift),
      y = .signalAxisTitle("male", log_scale, shift),
      fill = "Predicted sex",
      title = title,
      subtitle = subtitle
    )
  if (!log_scale) {
    p <- p + ggplot2::scale_x_continuous(labels = .plainNumbers) + ggplot2::scale_y_continuous(labels = .plainNumbers)
  }
  if (any(plotted$mismatch, na.rm = TRUE) && "sample" %in% names(plotted) &&
      requireNamespace("ggrepel", quietly = TRUE)) {
    plotted$mismatch_label <- ifelse(plotted$mismatch %in% TRUE, plotted$sample, "")
    p <- p + ggrepel::geom_text_repel(data = plotted, ggplot2::aes(label = mismatch_label), size = 3,
                                      fontface = "bold", min.segment.length = 0, seed = 1, max.overlaps = Inf,
                                      show.legend = FALSE)
  }
  p
}

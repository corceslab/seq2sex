# ---------------------------------------------------------------------------
# Plotting-related functions
# ---------------------------------------------------------------------------

# Suppresses R CMD check NOTEs for symbols used inside ggplot2::aes()
utils::globalVariables(c("plot_value", "plot_x", "plot_y", "gene",
                          "plot_category", "x_group", "mismatch_label"))

# Combine predicted + reported sex into one category ---------------------------
#
# Used for plot coloring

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
    predicted == "uncalibrated" ~ predicted,
    predicted == reported_std ~ predicted,
    TRUE ~ "mismatch"
  )
}

# Whether predicted_sex disagrees with reported_sex ---------------------------
#
# TRUE when a call disagrees with the reported sex, including "ambiguous".
# NA when there is no reported sex or no call to compare: "insufficient_evidence"
# (too little signal) and "uncalibrated" (no usable thresholds).

.isSexMismatch <- function(predicted, reported) {
  if (is.null(reported)) return(rep(NA, length(predicted)))
  reported_std <- .standardizeReportedSex(reported)
  ifelse(is.na(reported_std) | predicted %in% c("insufficient_evidence", "uncalibrated"), NA,
         predicted != reported_std)
}

# Build mismatch subtitle lines ---------------------------
#
# One "replicate: X (reported), Y (predicted)" line per flagged row in df,
# UNLESS more than summarize_threshold rows are flagged -- past that, the
# subtitle would grow without bound as a dataset gets larger, so it
# collapses instead to one line per (reported, predicted) combination,
# with a count ("11 replicates: M (reported), F (predicted)"), sorted
# with the most common combination first. Returns NULL if nothing is
# flagged.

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
# Rows whose plotted value(s) are non-finite (e.g. log10(0) = -Inf, an
# infinite ratio from a zero denominator with pseudocount = 0 -- as for a WGS
# sample with zero chrX signal -- or an NA ratio from a failed extraction)
# are silently dropped by ggplot2 at render time. They're listed in the
# subtitle instead, as "replicate: predicted_sex (not plotted)", so they don't
# just vanish. Past summarize_threshold rows (or with no `replicate` column),
# collapses to one line per predicted_sex with a count, like
# .mismatchSubtitleLines(). Returns NULL if every row is plottable.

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
    tibble::tibble(replicate = names(values), !!col_name := unname(values))
  } else {
    tibble::tibble(replicate = replicate_levels, !!col_name := values)
  }
  dplyr::left_join(df, values_df, by = "replicate")
}

# Reorder rows by mismatch-category z-order priority ---------------------------
#
# Sorts a data frame so rows draw bottom-to-top as F, M,
# insufficient_evidence, ambiguous, mismatch

.orderByCategoryPriority <- function(df, category_col = "plot_category") {
  priority <- c("F", "M", "uncalibrated", "insufficient_evidence", "ambiguous", "mismatch")
  df[order(factor(df[[category_col]], levels = priority)), , drop = FALSE]
}

#' seq2sex ggplot theme
#'
#' The ggplot2 theme used across seq2sex's plotting functions. Ported
#' directly from `permuteDEtheme()` in permuteDE.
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
#' Fixed palette covering every label `classifySex()`, `plotSexRatio()`,
#' `plotSexSignal()`, and `plotMarkerGenes()` can produce
#'
#' @return a named character vector of hex colors.
#' @export
seq2sexPalette <- function() {
  c(
    "M"                     = "#00B3EA",
    "F"                     = "#FF4D73",
    "ambiguous"             = "#C9A0DC",
    "insufficient_evidence" = "#BBBBBB",
    "uncalibrated"          = "#BBBBBB",
    "mismatch"              = "#FFB300"
  )
}

#' Get per-marker-gene CPM values for RNA-seq input
#'
#' Exposes the gene-level detail `extractRNA()` collapses into
#' `male_signal`/`female_signal`.
#'
#' @param object An object of class `Seurat`, `SingleCellExperiment`, or a
#'   plain feature (gene) x replicate/cell matrix of raw counts.
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#' @param replicate_labels For `Seurat`/`SingleCellExperiment` objects: either
#'   a single metadata column name, or a vector of length `ncol(object)`.
#'   For a plain matrix: a vector of length `ncol(object)` assigning each
#'   column to a pseudobulk replicate.
#' @param use_assay For `Seurat`/`SingleCellExperiment` objects, which assay
#'   to pull counts from. Default `NULL` uses the active assay (Seurat) or
#'   the `"counts"` assay (SingleCellExperiment).
#' @param use_layer For `Seurat` objects only, which layer (formerly
#'   "slot") to pull counts from. Default `NULL` uses `"counts"`.
#'
#' @return a long-format tibble: `gene`, `class`, `replicate`, `cpm`.
#' @export
getMarkerCPM <- function(object,
                          markers,
                          replicate_labels = NULL,
                          use_assay = NULL,
                          use_layer = NULL) {
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    stop("Package 'tidyr' is required for getMarkerCPM() (install.packages('tidyr'))", call. = FALSE)
  }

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

  pb <- .pseudobulkMatrix(counts, reps, markers$gene, aliases = markers[["aliases"]])
  cpm_mat <- sweep(pb$counts, 2, pb$library_size, "/") * 1e6

  long <- as.data.frame(cpm_mat)
  long$gene <- rownames(cpm_mat)
  long <- tidyr::pivot_longer(long, cols = -"gene", names_to = "replicate", values_to = "cpm")
  long <- dplyr::left_join(long, markers[, c("gene", "class")], by = "gene")
  tibble::as_tibble(long[, c("gene", "class", "replicate", "cpm")])
}

#' Plot per-marker-gene CPM distributions
#'
#' One panel per gene. If both `reported_sex` and `predicted_sex` are
#' supplied, colored by their combination and lists any mismatch in the
#' subtitle (and, for `plot_type = "dotplot"`, labels it on the plot too).
#'
#' @param object An object of class `Seurat`, `SingleCellExperiment`, or a
#'   plain feature (gene) x replicate/cell matrix of raw counts.
#' @param markers a markers tibble from `getSexMarkers(assay = "RNA", ...)`.
#'   Left `NULL` (the default), resolved internally via
#'   `getSexMarkers(species = species, assay = "RNA")` -- pass `markers`
#'   directly instead if you need a mouse reference, a custom marker set,
#'   or a specific genome build's gene list.
#' @param species **only used if `markers` is left `NULL`** -- which
#'   species' shipped marker reference to use. Default `"human"`. See
#'   `predictSex()`'s own `species` doc for the full list and which ones
#'   currently only ship RNA markers.
#' @param replicate_labels For `Seurat`/`SingleCellExperiment` objects: either
#'   a single metadata column name, or a vector of length `ncol(object)`.
#'   For a plain matrix: a vector of length `ncol(object)` assigning each
#'   column to a pseudobulk replicate.
#' @param use_assay For `Seurat`/`SingleCellExperiment` objects, which assay
#'   to pull counts from. Default `NULL` uses the active assay (Seurat) or
#'   the `"counts"` assay (SingleCellExperiment).
#' @param use_layer For `Seurat` objects only, which layer (formerly
#'   "slot") to pull counts from. Default `NULL` uses `"counts"`.
#' @param reported_sex,predicted_sex optional named or positional vectors,
#'   matched loosely (first letter, case-insensitive).
#' @param plot_type `"histogram"` (default) or `"dotplot"` (one point per
#'   replicate, requires `ggbeeswarm`/`ggrepel`).
#' @param log_transform Plot `log1p(cpm)` (default) or raw CPM.
#' @param bins Number of histogram bins (histogram only).
#' @param title,subtitle Optional; subtitle auto-lists any mismatch if not supplied.
#' @inheritParams predictSex
#'
#' @return a `ggplot2` object.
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
    .stopUnsupportedSpecies(species)
    species <- match.arg(species, choices = c("human", "mouse", "bonobo", "cattle", "chimp", "macaque",
                                              "marmoset", "orangutan", "pig", "rat"))
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Resolving ", species,
                          " RNA sex markers..")
    markers <- getSexMarkers(species = species, assay = "RNA")
  } else {
    .warnIfUnused(species, "species", "when markers is supplied directly")
  }

  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Computing marker gene CPM values..")
  cpm_long <- getMarkerCPM(object, markers, replicate_labels, use_assay, use_layer)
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
# One point per replicate per gene. Mismatches get a black ring 
# and are labeled directly via ggrepel, using the same beeswarm position.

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

  # Reordered once, here, before either layer below is built -- both the
  # point layer and the ggrepel label layer read the same cpm_long, so
  # this keeps their draw order (and beeswarm jitter) consistent.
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
    # Passing the FULL data (with blank labels for non-flagged rows),
    # rather than just the flagged subset, so ggrepel's
    # position_beeswarm() recomputes the identical jitter used by the
    # point layer above -- a subset alone would jitter differently, and
    # the label wouldn't track the right point.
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
# Accepts either predictSex()'s list (results + parameters) or a plain
# results tibble (e.g. classifySex() output). male_threshold/
# female_threshold/pseudocount, left NULL, are pulled from parameters
# when available, falling back to default_male/default_female/
# default_pseudocount otherwise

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

#' Plot the male-/female-associated ratio distribution
#'
#' Histogram of `ratio`, with dashed lines at the classification
#' thresholds. Works on any modality's output. Colored by the combination
#' of `reported_sex`/`predicted_sex` if `reported_sex` is present
#' (falling back to `predicted_sex` alone otherwise), and lists any
#' mismatch in the subtitle.
#'
#' @param results a tibble with `ratio`/`predicted_sex` columns (any
#'   modality's `classifySex()` output), or the whole list returned by
#'   `predictSex()` -- if the latter, `male_threshold`/`female_threshold`
#'   are pulled from its `parameters` automatically unless overridden
#'   below. `reported_sex`/`replicate`, if present, enable mismatch coloring
#'   and the subtitle listing.
#' @param male_threshold,female_threshold thresholds used to generate
#'   `results`. Left `NULL`, pulled from `results$parameters` if `results`
#'   is `predictSex()`'s list output, else default to `1`/`0.1`.
#' @param log_scale Plot `log10(ratio)` (default) or raw `ratio`.
#' @param bins Number of histogram bins.
#' @param title,subtitle Optional; subtitle auto-lists any mismatch if not supplied,
#'   plus any sample that can't be plotted (non-finite ratio, e.g. zero female
#'   signal with `pseudocount = 0`) as `"<replicate>: <predicted_sex> (not plotted)"`.
#'
#' @return a `ggplot2` object.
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
    stop("results must contain 'ratio' and 'predicted_sex' columns -- the output of ",
         "classifySex() or predictSex()", call. = FALSE)
  }

  results$plot_value <- if (log_scale) log10(results$ratio) else results$ratio
  vlines <- if (log_scale) log10(c(female_threshold, male_threshold)) else c(female_threshold, male_threshold)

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
    subtitle <- "Dashed lines show classification thresholds"
    if (!is.null(mismatch_lines)) {
      subtitle <- paste0(subtitle, "\n", "Mismatches:", "\n", paste(mismatch_lines, collapse = "\n"))
    }
    if (!is.null(not_plotted_lines)) {
      subtitle <- paste0(subtitle, "\n", paste(not_plotted_lines, collapse = "\n"))
    }
  }

  ggplot2::ggplot(results, ggplot2::aes(x = plot_value, fill = plot_category)) +
    ggplot2::geom_histogram(bins = bins, position = "stack") +
    ggplot2::geom_vline(xintercept = vlines, linetype = "dashed") +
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

#' Plot male- vs. female-associated signal directly
#'
#' Scatter of `female_signal` (x) vs. `male_signal` (y), one point per
#' replicate, with dashed lines marking the classification thresholds.
#' Works on any modality's output.
#'
#' @param results a tibble with `male_signal`/`female_signal`/`predicted_sex`
#'   columns (any modality's `classifySex()` output), or the whole list
#'   returned by `predictSex()` -- if the latter, `male_threshold`/
#'   `female_threshold`/`pseudocount` are pulled from its `parameters`
#'   automatically unless overridden below. `reported_sex`/`replicate`, if
#'   present, enable mismatch coloring and the subtitle listing.
#' @param male_threshold,female_threshold thresholds used to generate
#'   `results`. Left `NULL`, pulled from `results$parameters` if `results`
#'   is `predictSex()`'s list output, else default to `1`/`0.1`.
#' @param pseudocount added to `male_signal`/`female_signal` before taking
#'   `log10()` on the log scale, matching the same pseudocount-inclusive
#'   ratio `classifySex()` actually classified on -- without this, a
#'   replicate with exactly zero signal on one side would silently
#'   disappear from the plot (`log10(0)` is `-Inf`). Left `NULL`, pulled
#'   from `results$parameters` if available, else defaults to `1`.
#' @param log_scale Plot both axes on `log10()` (default) or raw scale.
#' @param title,subtitle Optional; subtitle auto-lists any mismatch if not supplied,
#'   plus any sample that can't be plotted (non-finite value on the log scale, e.g.
#'   zero signal with `pseudocount = 0`) as `"<replicate>: <predicted_sex> (not plotted)"`.
#'
#' @return a `ggplot2` object.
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
         "columns -- the output of classifySex() or predictSex()", call. = FALSE)
  }

  # pseudocount added before logging, matching the SAME pseudocount-
  # inclusive ratio classifySex() actually classified on -- without it, a
  # replicate with exactly zero signal on one side gives log10(0) = -Inf,
  # which ggplot2 silently drops from the plot entirely rather than
  # showing it at the edge where it belongs.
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

  # Samples with a non-finite plotted value (e.g. zero signal with
  # pseudocount = 0) are dropped by ggplot2 -- list them in the subtitle
  not_plotted_lines <- .notPlottedSubtitleLines(results, c("plot_x", "plot_y"))

  # Reorder
  results <- .orderByCategoryPriority(results)

  if (is.null(title)) title <- "Male- vs. female-associated signal"
  if (is.null(subtitle)) {
    subtitle <- "Dashed lines show classification thresholds"
    if (!is.null(mismatch_lines)) {
      subtitle <- paste0(subtitle, "\n",  "Mismatches:", "\n", paste(mismatch_lines, collapse = "\n"))
    }
    if (!is.null(not_plotted_lines)) {
      subtitle <- paste0(subtitle, "\n", paste(not_plotted_lines, collapse = "\n"))
    }
  }

  # On a log-log plot, y = slope * x becomes a line of slope 1 (not
  # `slope`) with intercept log10(slope) -- taking logs turns
  # multiplication by a threshold into addition of its log.
  thresholds <- if (log_scale) {
    list(intercept = log10(c(male_threshold, female_threshold)), slope = 1)
  } else {
    list(intercept = 0, slope = c(male_threshold, female_threshold))
  }

  ggplot2::ggplot(results, ggplot2::aes(x = plot_x, y = plot_y, fill = plot_category)) +
    ggplot2::geom_abline(intercept = thresholds$intercept, slope = thresholds$slope, linetype = "dashed") +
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

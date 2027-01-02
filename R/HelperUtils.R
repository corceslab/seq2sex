# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

# Marker counts per feature and sample ---------------------------
#
# Every extractor attaches the counts behind male_signal and female_signal to
# its result as the attribute "marker_counts": one row per sample and marker
# feature (gene, region or chromosome) with columns sample, feature, class and
# count (WGS also length, the chromosome length). predictSex() adds the depth
# the counts are compared with and returns the table as `marker_counts`.

.markerCountsTable <- function(mat, feature, class, samples, ...) {
  mat <- as.matrix(mat)
  n_f <- nrow(mat)
  n_s <- length(samples)
  out <- tibble::tibble(sample = rep(as.character(samples), each = n_f),
                        feature = rep(as.character(feature), times = n_s),
                        class = rep(as.character(class), times = n_s),
                        count = as.numeric(mat))
  extra <- list(...)
  for (nm in names(extra)) out[[nm]] <- rep(extra[[nm]], times = n_s)
  out
}

# Labels of ATAC marker regions: the name column of the shipped markers, else
# the 1-based coordinates (chrX:73850473-73852983). A name given to more than
# one region gets its coordinates added, so each region keeps its own label.
.atacFeatureNames <- function(markers) {
  coords <- sprintf("%s:%.0f-%.0f", markers$chrom, as.numeric(markers$start) + 1, as.numeric(markers$end))
  if (!"name" %in% names(markers)) return(coords)
  nm <- trimws(as.character(markers$name))
  blank <- is.na(nm) | !nzchar(nm) | nm == "."
  out <- ifelse(blank, coords, nm)
  rep_name <- !blank & (duplicated(nm) | duplicated(nm, fromLast = TRUE))
  out[rep_name] <- paste0(nm[rep_name], " (", coords[rep_name], ")")
  out
}

# reported_sex of a file that is one sample: one value (checked before the
# file is read), added as a column
.checkOneReportedSex <- function(reported_sex) {
  if (!is.null(reported_sex) && length(reported_sex) != 1) {
    stop("reported_sex must be one value for a file that is one sample (", length(reported_sex), " given).",
         call. = FALSE)
  }
  invisible(NULL)
}

.withOneReportedSex <- function(result, reported_sex) {
  if (is.null(reported_sex)) return(result)
  .checkOneReportedSex(reported_sex)
  .keepMarkerCounts(dplyr::mutate(result, reported_sex = as.character(reported_sex)), result)
}

.setMarkerCounts <- function(result, marker_counts) {
  attr(result, "marker_counts") <- marker_counts
  result
}

# Copies the marker counts of one result onto another (after steps that may
# drop attributes, such as tibble::add_column())
.keepMarkerCounts <- function(new, old) .setMarkerCounts(new, attr(old, "marker_counts"))

# The marker counts with the depth of each sample from the signal table:
# library_size (RNA) or autosomal_reference_counts (ATAC, when measured)
.markerCountsWithDepth <- function(marker_counts, signal) {
  if (is.null(marker_counts) || nrow(marker_counts) == 0) return(marker_counts)
  for (col in c("library_size", "autosomal_reference_counts")) {
    if (col %in% names(signal) && !col %in% names(marker_counts)) {
      marker_counts[[col]] <- signal[[col]][match(marker_counts$sample, signal$sample)]
    }
  }
  marker_counts
}

# ATAC signal summary ---------------------------
#
# Every ATAC route builds a marker region x sample count matrix (rows in
# the order of markers) and summarizes it here. A region is detected when its
# count is above zero.

.summariseATACCounts <- function(pb,
                                 markers,
                                 sample_names,
                                 min_marker_reads_per_sample) {
  pb <- as.matrix(pb)
  if (ncol(pb) == 0) pb <- matrix(0, nrow(markers), length(sample_names))
  cls <- markers$class
  male <- !is.na(cls) & cls == "male"
  female <- !is.na(cls) & cls == "female"
  male_signal <- colSums(pb[male, , drop = FALSE])
  female_signal <- colSums(pb[female, , drop = FALSE])
  marker_reads <- colSums(pb[!is.na(cls), , drop = FALSE])
  n_female_regions_detected <- as.integer(colSums(pb[female, , drop = FALSE] > 0))
  n_male_regions_detected <- as.integer(colSums(pb[male, , drop = FALSE] > 0))
  n_total_regions_detected <- n_female_regions_detected + n_male_regions_detected

  result <- tibble::tibble(
    sample = as.character(sample_names),
    male_signal = unname(male_signal),
    female_signal = unname(female_signal),
    marker_reads = unname(marker_reads),
    n_female_regions_detected = n_female_regions_detected,
    n_male_regions_detected = n_male_regions_detected,
    n_total_regions_detected = n_total_regions_detected,
    evidence_ok = unname(marker_reads >= min_marker_reads_per_sample & marker_reads > 0)
  )
  is_marker <- !is.na(cls) & cls %in% c("male", "female")
  .setMarkerCounts(result, .markerCountsTable(pb[is_marker, , drop = FALSE], .atacFeatureNames(markers[is_marker, , drop = FALSE]),
                                              cls[is_marker], sample_names))
}

# Region x cell counts -> region x sample counts. reps: the sample of
# each column; levels: the samples, in output order.
.pseudobulkRegions <- function(mat, reps, levels = unique(reps)) {
  ind <- Matrix::sparseMatrix(i = seq_along(reps), j = match(reps, levels), x = 1,
                              dims = c(length(reps), length(levels)))
  as.matrix(mat %*% ind)
}

# Overlap pairs (marker row index, sample) -> region x sample counts.
# n: the count of each pair (default 1).
.regionCountsFromHits <- function(region, sample, levels, n_regions, n = rep(1, length(region))) {
  keep <- !is.na(region) & !is.na(sample) & sample %in% levels
  out <- matrix(0, n_regions, length(levels))
  if (any(keep)) {
    m <- Matrix::sparseMatrix(i = region[keep], j = match(sample[keep], levels), x = n[keep],
                              dims = c(n_regions, length(levels)))
    out <- as.matrix(m)
  }
  out
}

# WGS signal summary ---------------------------
#
# Internal helper for extractWGS(). idx is `samtools idxstats` output
# (chrom, length, n_mapped, n_unmapped). Each signal is mapped reads per base,
# averaged over the class's contigs.
#
# evidence_ok is FALSE when female_signal is 0: chrX coverage is never zero
# in real WGS data (males included), so a zero means an empty or broken file
# or the wrong build. With the WGS pseudocount of 0 it would otherwise give
# an infinite ratio and an "M" call. It is also FALSE below min_marker_reads_per_sample
# reads on chrX and chrY together (an almost empty file).

.summariseWGS <- function(idx,
                          markers,
                          sample_name,
                          bam_file = sample_name,
                          min_marker_reads_per_sample = .DEFAULT_MIN_MARKER_READS_PER_SAMPLE[["WGS"]]) {
  # "chrX" in the markers also matches "X" in the file, and the other way round
  markers <- as.data.frame(markers)
  markers$marker <- markers$chrom
  markers$chrom <- .matchChromNames(markers$chrom, idx$chrom)
  merged <- merge(markers[!is.na(markers$chrom), , drop = FALSE], idx, by = "chrom")
  if (nrow(merged) == 0) {
    stop("None of the marker chromosomes were found in the header of ", bam_file,
         ". Check that the file was aligned to a genome of the species given, with the sex ",
         "chromosomes included.", call. = FALSE)
  }
  merged$rate <- merged$n_mapped / merged$length
  # No male contig in the header (chrY removed, or a female-only reference): the male signal would read as
  # zero and the file would be called F, so it is not called
  no_male <- !any(merged$class == "male")
  if (no_male) {
    warning("None of the male marker chromosomes (", paste(unique(markers$marker[markers$class == "male"]), collapse = ", "),
            ") are in the header of ", bam_file, ", so its sex is not called (insufficient_evidence). ",
            "Check that the file was aligned to a reference with chrY.", call. = FALSE)
  }

  agg <- stats::aggregate(rate ~ class, data = merged, FUN = mean)
  get_class <- function(cls) {
    v <- agg$rate[agg$class == cls]
    if (length(v) == 0) 0 else v
  }

  male_signal <- get_class("male")
  female_signal <- get_class("female")

  result <- tibble::tibble(
    sample = sample_name,
    male_signal = male_signal,
    female_signal = female_signal,
    marker_reads = sum(merged$n_mapped),
    evidence_ok = female_signal > 0 & !no_male & sum(merged$n_mapped) >= min_marker_reads_per_sample
  )
  merged <- merged[order(merged$class != "female", match(merged$chrom, markers$chrom)), , drop = FALSE]
  .setMarkerCounts(result, .markerCountsTable(matrix(merged$n_mapped, ncol = 1), merged$marker, merged$class,
                                              sample_name, length = as.numeric(merged$length)))
}

# RNA-seq signal summary + per-object-type matrix builders ---------------------------
#
# Internal helpers for extractRNA(). .summariseRNA() is the shared step every
# object type funnels through; .getMatrix() dispatches to it.

.summariseRNA <- function(pb_counts, 
                          library_size, 
                          markers, 
                          n_cells_vec,
                          min_marker_reads_per_sample = .DEFAULT_MIN_MARKER_READS_PER_SAMPLE[["RNA"]],
                          case_matches = character(0)) {
  hint <- .caseHint(case_matches)
  cpm_mat <- sweep(pb_counts, 2, library_size, "/") * 1e6
  
  male_genes <- intersect(markers$gene[markers$class == "male"], rownames(cpm_mat))
  female_genes <- intersect(markers$gene[markers$class == "female"], rownames(cpm_mat))

  # Markers present as rows but with zero counts in every sample. No reads
  # on any marker at all: nothing to classify on, so stop. A whole class at
  # zero (two or more samples): warn but classify as usual -- expected in
  # a cohort of one sex, but it also happens when the genes were removed from
  # the data (e.g. a raw matrix with XIST zeroed in every donor), and then the
  # calls of the other sex can be wrong.
  present_mk <- c(male_genes, female_genes)
  if (length(present_mk) > 0) {
    marker_reads <- rowSums(as.matrix(pb_counts[present_mk, , drop = FALSE]), na.rm = TRUE)
    if (all(marker_reads == 0)) {
      stop("All ", length(present_mk), " marker gene(s) present in this object (",
           paste(present_mk, collapse = ", "), ") have zero counts in every sample: ",
           "there is no signal to classify on. Check that the counts are raw and that ",
           "the marker genes were not filtered out.", call. = FALSE)
    }
    if (ncol(pb_counts) >= 2) {
      for (cl in c("male", "female")) {
        g <- if (cl == "male") male_genes else female_genes
        if (length(g) > 0 && all(marker_reads[g] == 0)) {
          warning(
            "All ", length(g), " ", cl, "-associated marker gene(s) present (",
            paste(g, collapse = ", "), ") have zero counts in every sample. ",
            "Either the cohort is all ", if (cl == "male") "female" else "male", ", or these genes ",
            "were removed from the data without notice; in that case ",
            if (cl == "male") "female" else "male", " calls may be wrong (e.g. females ",
            "called M when XIST was removed). Check the data source.", call. = FALSE)
        }
      }
    }
  }

  # Single marker class: if every marker of one class is missing from the
  # object (e.g. no Y genes in an all-female dataset whose zero-count features
  # were dropped), that class is zero signal, with a warning, since absence is
  # only informative if the genes were measured. Both classes missing stops.
  male_absent <- length(male_genes) == 0
  female_absent <- length(female_genes) == 0
  absent_class <- NA_character_
  if (male_absent && female_absent) {
    stop("None of the male- or female-associated marker genes are present as ",
         "features in this object. Check that the gene symbols and species match, and, ",
         "for a Seurat or SingleCellExperiment object, that use_assay names the right assay.",
         hint, call. = FALSE)
  }
  if (male_absent || female_absent) {
    absent_class <- if (male_absent) "male" else "female"
    present_class <- if (male_absent) "female" else "male"
    warning(
      "None of the ", sum(markers$class == absent_class), " ", absent_class,
      "-associated marker gene(s) are present as measured features in this ",
      "object. Treating ", absent_class, "-associated signal as zero and classifying ",
      "on ", present_class, "-associated signal alone (default cutoffs: ",
      if (male_absent) {
        cut <- .SINGLE_MARKER_CLASS_CUTOFFS_CPM$female
        paste0("F at >= ", cut[["present"]], " CPM, M below ", cut[["absent"]], " CPM")
      } else {
        cut <- .SINGLE_MARKER_CLASS_CUTOFFS_CPM$male
        paste0("M above ", cut[["present"]], " CPM, F at <= ", cut[["absent"]], " CPM")
      },
      "; see `absent_marker_class` in the results). This is valid if the genes are ",
      "really unexpressed (a single-sex cohort whose zero-count genes were filtered ",
      "out) or missing from the annotation (e.g. no XIST in a species' gene models). ",
      "If they were removed for another reason (gene symbol or species mismatch, ",
      "filtering, wrong assay), check the calls. Calls that rest on the absence of ",
      present_class, "-associated signal need enough depth to be informative.", hint,
      call. = FALSE
    )
  }
  
  # A class counts as present with one or more of its genes (a fully absent
  # class is handled above). The female signal comes mostly from XIST, but
  # the male signal is averaged over several Y genes: when only one of them
  # is present, warn that it rests on that one gene.
  if (length(male_genes) == 1 && sum(markers$class == "male") > 1) {
    warning(
      "Only 1 of ", sum(markers$class == "male"), " male-associated marker genes (", male_genes, ") is ",
      "present as a measured feature in this object, so the male-associated signal rests on this one gene. ",
      "Check the calls against other evidence where you can; if more of the genes should be present, ",
      "check that the gene symbols and species match, and, for a Seurat or SingleCellExperiment ",
      "object, that use_assay names the right assay.", hint,
      call. = FALSE
    )
  }
  
  male_mat <- cpm_mat[male_genes, , drop = FALSE]
  female_mat <- cpm_mat[female_genes, , drop = FALSE]
  
  n_male_present <- colSums(male_mat > 0, na.rm = TRUE)
  n_female_present <- colSums(female_mat > 0, na.rm = TRUE)
  # colMeans() of a zero-row matrix is NaN; an absent class is zero signal
  male_signal <- if (male_absent) rep(0, ncol(cpm_mat)) else colMeans(male_mat, na.rm = TRUE)
  female_signal <- if (female_absent) rep(0, ncol(cpm_mat)) else colMeans(female_mat, na.rm = TRUE)
  n_total_present <- n_male_present + n_female_present
  
  # Reads on the marker genes. With one class absent, a sample of the
  # absent sex has almost none (a female without XIST in the gene models
  # shows no Y genes), so the minimum is not applied; predictSex() checks
  # depth instead (.singleMarkerClassDepthGate()).
  marker_reads <- colSums(pb_counts[c(male_genes, female_genes), , drop = FALSE])
  evidence_ok <- if (male_absent || female_absent) rep(TRUE, ncol(cpm_mat))
                 else marker_reads >= min_marker_reads_per_sample & marker_reads > 0
  
  result <- tibble::tibble(
    sample = colnames(cpm_mat),
    male_signal = unname(male_signal),
    female_signal = unname(female_signal),
    n_cells = n_cells_vec,
    library_size = unname(library_size),
    marker_reads = unname(marker_reads),
    n_male_genes_present = unname(n_male_present),
    n_female_genes_present = unname(n_female_present),
    n_total_genes_present = unname(n_total_present),
    n_male_genes_measured = length(male_genes),
    n_female_genes_measured = length(female_genes),
    evidence_ok = unname(evidence_ok),
    absent_marker_class = absent_class
  )
  genes <- c(female_genes, male_genes)
  .setMarkerCounts(result, .markerCountsTable(pb_counts[genes, , drop = FALSE], genes,
                                              rep(c("female", "male"), c(length(female_genes), length(male_genes))),
                                              colnames(cpm_mat)))
}

# Marker symbols present only with different letter case ---------------------------
#
# Matching stays exact on purpose: a case-insensitive match could hide a
# species mix-up (human markers on a mouse object). These helpers only
# explain a missing marker: .caseMatches() returns features equal to a
# missing marker apart from case (named by marker); .caseHint() turns them
# into a sentence for an error or warning ("" when none).

.caseMatches <- function(missing_markers, features) {
  if (length(missing_markers) == 0 || length(features) == 0) return(character(0))
  hit <- match(toupper(missing_markers), toupper(features))
  ok <- !is.na(hit)
  stats::setNames(features[hit[ok]], missing_markers[ok])
}

.caseHint <- function(case_matches) {
  if (length(case_matches) == 0) return("")
  shown <- utils::head(case_matches, 5)
  paste0(" Note: ", length(case_matches), " marker(s) are present with different ",
         "letter case (", paste0(names(shown), " as ", shown, collapse = ", "),
         if (length(case_matches) > 5) ", ..." else "", "). Symbols are matched ",
         "exactly on purpose: this usually means the species is wrong (e.g. ",
         "human markers on mouse data). Check the species, or pass ",
         "female_markers/male_markers yourself.")
}

# Marker gene -> feature row ---------------------------
#
# For each marker, the feature row to use: the marker's own name if it is a
# feature, else the first of its aliases (";"-separated, from the marker
# file's optional `aliases` column) that is. An Ensembl gene ID alias also
# matches a versioned feature (ENSG00000229807 matches ENSG00000229807.13).
# Returns a character vector of row names, named by marker gene, for the
# markers found.
.resolveMarkerRows <- function(marker_genes, aliases, features) {
  if (is.null(aliases)) aliases <- rep(NA_character_, length(marker_genes))
  unversioned <- sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", features)
  rows <- vapply(seq_along(marker_genes), function(i) {
    if (marker_genes[i] %in% features) return(marker_genes[i])
    a <- aliases[i]
    if (is.na(a) || !nzchar(a)) return(NA_character_)
    a <- trimws(strsplit(a, ";", fixed = TRUE)[[1]])
    hit <- intersect(a, features)
    if (length(hit)) return(hit[1])
    j <- match(a, unversioned); j <- j[!is.na(j)]
    if (length(j)) features[j[1]] else NA_character_
  }, character(1))
  names(rows) <- marker_genes
  rows <- rows[!is.na(rows)]
  rows[!duplicated(rows)]
}

# Generate pseudobulk matrix ---------------------------
#
# Sums a feature x column matrix (base matrix, dgCMatrix or BPCells
# IterableMatrix) into a feature x sample pseudobulk. Only marker rows are
# summed; library sizes use all rows.

.pseudobulkMatrix <- function(counts, 
                              sample_labels, 
                              marker_genes,
                              n_cells = NULL,
                              aliases = NULL) {
  if (is.null(sample_labels)) {
    stop("sample_labels is required: a vector of length ncol(object) that ",
         "assigns each column (cell) to a sample. If the matrix already has ",
         "one column per sample, pass colnames(object).", call. = FALSE)
  }
  if (length(sample_labels) != ncol(counts)) {
    stop("sample_labels must have length ncol(object)", call. = FALSE)
  }
  # Columns (cells) without a sample label are left out
  if (anyNA(sample_labels)) {
    keep <- which(!is.na(sample_labels))
    if (length(keep) == 0) stop("Every sample label is NA.", call. = FALSE)
    message(ncol(counts) - length(keep), " of ", ncol(counts), " columns (cells or samples) have no ",
            "sample label (NA) and are left out.")
    counts <- counts[, keep, drop = FALSE]
    sample_labels <- sample_labels[keep]
    if (!is.null(n_cells)) n_cells <- n_cells[keep]
  }
  
  # samples in the order they first appear, as for ATAC and WGS
  reps <- factor(sample_labels, levels = unique(as.character(sample_labels)))
  rep_levels <- levels(reps)
  
  indicator <- Matrix::sparseMatrix(
    i = seq_along(reps), j = match(reps, rep_levels), x = 1,
    dims = c(length(reps), length(rep_levels)),
    dimnames = list(NULL, rep_levels)
  )
  
  library_size <- as.numeric(Matrix::colSums(counts) %*% indicator)
  names(library_size) <- rep_levels
  
  # Marker rows: the marker's own name, else its first alias present as a
  # feature (e.g. marmoset UTY as NCBI LOC118150929); the row is renamed to
  # the marker so everything downstream sees marker names
  rows <- .resolveMarkerRows(marker_genes, aliases, rownames(counts))
  present_genes <- names(rows)
  case_matches <- .caseMatches(setdiff(marker_genes, present_genes), rownames(counts))
  if (length(present_genes) == 0) {
    stop("None of the marker genes were found in the object's row names. ",
         "Check that the gene symbols match and, for a Seurat or ",
         "SingleCellExperiment object, that use_assay names the right assay.", .caseHint(case_matches), call. = FALSE)
  }
  
  marker_counts <- counts[unname(rows), , drop = FALSE]
  if (methods::is(marker_counts, "IterableMatrix")) {
    # BPCells: read only the marker rows into memory (a sparse matrix)
    marker_counts <- methods::as(marker_counts, "dgCMatrix")
  }
  pb_counts <- as.matrix(marker_counts %*% indicator)
  rownames(pb_counts) <- present_genes
  n_cells_out <- if (is.null(n_cells)) {
    as.numeric(table(reps)[rep_levels])
  } else {
    # columns are already pseudobulks: sum their cell counts per sample
    # (NA, i.e. a bulk column, makes the sample NA)
    as.numeric(tapply(n_cells, reps, function(x) if (anyNA(x)) NA_real_ else sum(x))[rep_levels])
  }
  
  list(counts = pb_counts, library_size = library_size, n_cells = n_cells_out,
       case_matches = case_matches)
}

# RNA input -> pseudobulk ---------------------------
#
# The step shared by extractRNA(), getMarkerCPM() and plotMarkers(): any
# supported RNA input (a path, Seurat, SingleCellExperiment,
# SummarizedExperiment, MarchR project or matrix) becomes a marker x
# sample pseudobulk. Returns the .pseudobulkMatrix() list plus
# markers (with any aliases added) and cell_samples (the
# sample of each column; NULL for a MarchR project), used to reduce
# per-cell values such as reported_sex to one per sample.
#
# Bulk inputs (count files and SummarizedExperiment objects that are not a
# SingleCellExperiment) get n_cells NA (no cell count).

.rnaPseudobulk <- function(object,
                           markers,
                           sample_labels = NULL,
                           use_assay = NULL,
                           use_layer = NULL) {
  if (inherits(object, "MarchRProject")) {
    .warnIfUnused(use_layer, "use_layer", "for a MarchR project")
    return(.pseudobulkMarchR(object, markers, sample_labels, use_assay))
  }
  bulk <- FALSE
  if (is.character(object) && length(object) == 1) {
    rd <- .readRNAFile(object)
    if (is.null(sample_labels)) {
      sample_labels <- rd$sample_labels
    } else if (length(sample_labels) == 1) {
      if (rd$kind == "bulk" && ncol(rd$counts) > 1) {
        stop(object, " holds ", ncol(rd$counts), " samples, so sample_labels needs one value per sample ",
             "(or none, to use the column names).", call. = FALSE)
      }
      sample_labels <- rep(sample_labels, ncol(rd$counts))
    }
    bulk <- rd$kind == "bulk"
    counts <- rd$counts
  } else if (methods::is(object, "Seurat")) {
    counts <- .seuratLayerCounts(object, use_assay, use_layer)
    sample_labels <- .metadataLabels(object, sample_labels)
  } else if (methods::is(object, "SummarizedExperiment")) {
    .warnIfUnused(use_layer, "use_layer", "for a SingleCellExperiment or SummarizedExperiment (use use_assay)")
    counts <- .summarizedExperimentCounts(object, use_assay)
    # A SummarizedExperiment that is not a SingleCellExperiment holds bulk
    # data: one sample per column unless told otherwise
    bulk <- !methods::is(object, "SingleCellExperiment")
    if (is.null(sample_labels) && bulk) sample_labels <- colnames(object)
    sample_labels <- .metadataLabels(object, sample_labels)
  } else {
    .warnIfUnused(use_assay, "use_assay", "for a matrix")
    .warnIfUnused(use_layer, "use_layer", "for a matrix")
    counts <- object
  }

  n_cells <- if (bulk) rep(NA_real_, ncol(counts)) else NULL

  pb <- .pseudobulkMatrix(counts, sample_labels, markers$gene, n_cells = n_cells,
                          aliases = markers[["aliases"]])
  # Every sample is a single column: the input is already one column per
  # sample (a bulk matrix or a pseudobulk built outside seq2sex), so the
  # number of cells behind each sample is not known
  if (!bulk && length(pb$n_cells) > 0 && all(pb$n_cells %in% 1)) {
    message("Each sample is a single column of the input, so the columns are taken to be samples ",
            "already (not cells) and n_cells is NA.")
    pb$n_cells <- rep(NA_real_, length(pb$n_cells))
  }
  c(pb, list(markers = markers, cell_samples = sample_labels))
}

# sample_labels as a metadata column name, or a vector. A single name
# that is not a column is an error (rather than a label for every cell),
# unless the object has one column.
.metadataLabels <- function(object, labels) {
  if (is.character(labels) && length(labels) == 1 && ncol(object) > 1 && !.hasMetadataColumn(object, labels)) {
    stop("sample_labels = \"", labels, "\" is not a column of the cell metadata. Give a column name, ",
         "or a vector with one value per column (", ncol(object), ").", call. = FALSE)
  }
  .resolveMetadataColumn(object, labels)
}

# Counts of a Seurat object. Seurat v5 objects can hold the counts in several
# layers (counts.1, counts.2, ... after split()); each is read and the cells
# are put back in the object's order.
.seuratLayerCounts <- function(object, use_assay = NULL, use_layer = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("Package 'SeuratObject' is required to use a Seurat object as input", call. = FALSE)
  }
  if (is.null(use_assay)) use_assay <- SeuratObject::DefaultAssay(object)
  if (is.null(use_layer)) use_layer <- "counts"
  layers <- suppressWarnings(SeuratObject::Layers(object[[use_assay]], search = use_layer))
  if (length(layers) <= 1 || use_layer %in% layers) {
    return(SeuratObject::LayerData(object, assay = use_assay, layer = use_layer))
  }
  mats <- lapply(layers, function(l) SeuratObject::LayerData(object, assay = use_assay, layer = l))
  genes <- unique(unlist(lapply(mats, rownames)))
  if (!all(vapply(mats, function(m) identical(rownames(m), genes), logical(1)))) {
    mats <- lapply(mats, .padRows, genes = genes)
  }
  counts <- do.call(cbind, mats)
  cells <- colnames(object)
  ord <- match(cells, colnames(counts))
  if (anyNA(ord)) {
    stop("The '", use_layer, "' layers of assay '", use_assay, "' (", paste(layers, collapse = ", "),
         ") do not hold every cell of the object. Join them first with SeuratObject::JoinLayers().",
         call. = FALSE)
  }
  counts[, ord, drop = FALSE]
}

# A sparse matrix with rows `genes` (zero for genes it does not have)
.padRows <- function(m, genes) {
  m <- methods::as(m, "CsparseMatrix")
  t <- Matrix::summary(m)
  Matrix::sparseMatrix(i = match(rownames(m), genes)[t$i], j = t$j, x = as.numeric(t$x),
                       dims = c(length(genes), ncol(m)), dimnames = list(genes, colnames(m)))
}

# Counts of a SummarizedExperiment: the "counts" assay unless use_assay names
# another one
.summarizedExperimentCounts <- function(object, use_assay = NULL) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required to use a SingleCellExperiment or ",
         "SummarizedExperiment object as input", call. = FALSE)
  }
  if (is.null(use_assay)) {
    available <- SummarizedExperiment::assayNames(object)
    if (!"counts" %in% available) {
      n <- length(SummarizedExperiment::assays(object))
      shown <- if (length(available) && any(nzchar(available))) {
        paste0("assays: ", paste(available, collapse = ", "))
      } else {
        paste0(n, " unnamed assay(s); use_assay = 1 is the first")
      }
      stop("This object has no assay named 'counts'. seq2sex needs raw counts: give the assay that ",
           "holds them with use_assay (", shown, ").", call. = FALSE)
    }
    use_assay <- "counts"
  }
  SummarizedExperiment::assay(object, use_assay)
}

# Retrieve matrix from object ---------------------------
#
# extractRNA()'s work: pseudobulk any RNA input, then summarize it

.getMatrix <- function(object, 
                       markers, 
                       sample_labels = NULL, 
                       use_assay = NULL,
                       use_layer = NULL, 
                       min_marker_reads_per_sample = .DEFAULT_MIN_MARKER_READS_PER_SAMPLE[["RNA"]],
                       reported_sex = NULL) {
  pb <- .rnaPseudobulk(object, markers, sample_labels, use_assay, use_layer)
  result <- .summariseRNA(pb$counts, pb$library_size, pb$markers, n_cells_vec = pb$n_cells,
                          min_marker_reads_per_sample = min_marker_reads_per_sample,
                          case_matches = pb$case_matches)
  if (is.null(reported_sex)) return(result)
  rs <- .sampleReportedSex(reported_sex, object, pb, sample_labels, use_assay)
  rs <- unname(.perSample(rs, result$sample, "reported_sex")[result$sample])
  .keepMarkerCounts(dplyr::mutate(result, reported_sex = as.character(rs)), result)
}

# MarchR project: the RNA counts of each dataset (BPCells matrices, genes x
# cells, rows named by gene ID) are pseudobulked by sample, then summed
# across datasets. Default sample: the dataset. Gene symbols from the
# feature metadata, where present, are added to the marker aliases.
.pseudobulkMarchR <- function(object, markers, sample_labels, use_assay) {
  .requireBPCells()
  if (!is.null(sample_labels) && !(is.character(sample_labels) && length(sample_labels) == 1)) {
    stop("For a MarchR project, sample_labels must be a cell metadata column name.", call. = FALSE)
  }
  if (is.null(use_assay)) use_assay <- "GeneExpressionMatrix"
  assays <- .marchr("get_assay_names", object, as_list = TRUE)
  datasets <- names(assays)[vapply(assays, function(a) use_assay %in% a, logical(1))]
  if (length(datasets) == 0) {
    stop("No dataset in the MarchR project has the assay '", use_assay, "'. Give the RNA count matrix ",
         "name with use_assay.", call. = FALSE)
  }
  markers <- .addSymbolAliases(markers, tryCatch(
    as.data.frame(.marchr("get_feature_metadata", object, assay_names = use_assay)),
    error = function(e) NULL))
  pbs <- lapply(datasets, function(ds) {
    m <- .marchr("get_matrix", object, dataset_name = ds, assay_name = use_assay)
    meta <- as.data.frame(.marchr("get_cell_metadata", object, dataset_names = ds))
    reps <- if (is.null(sample_labels)) {
      rep(ds, ncol(m))
    } else {
      if (!sample_labels %in% names(meta)) {
        stop("Column '", sample_labels, "' not found in the MarchR cell metadata.", call. = FALSE)
      }
      as.character(meta[[sample_labels]][match(.cellKey(colnames(m)), .cellKey(rownames(meta)))])
    }
    keep <- which(!is.na(reps))
    .pseudobulkMatrix(m[, keep], reps[keep], markers$gene, aliases = markers[["aliases"]])
  })
  # sum the per-dataset pseudobulks by sample
  reps <- unique(unlist(lapply(pbs, function(p) colnames(p$counts))))
  genes <- unique(unlist(lapply(pbs, function(p) rownames(p$counts))))
  counts <- matrix(0, length(genes), length(reps), dimnames = list(genes, reps))
  library_size <- n_cells <- stats::setNames(numeric(length(reps)), reps)
  for (p in pbs) {
    counts[rownames(p$counts), colnames(p$counts)] <- counts[rownames(p$counts), colnames(p$counts)] + p$counts
    library_size[colnames(p$counts)] <- library_size[colnames(p$counts)] + p$library_size[colnames(p$counts)]
    n_cells[colnames(p$counts)] <- n_cells[colnames(p$counts)] + p$n_cells
  }
  list(counts = counts, library_size = library_size, n_cells = unname(n_cells), case_matches = character(0),
       markers = markers, cell_samples = NULL)
}

# MarchR project, RNA: reported_sex as a cell metadata column name, reduced
# to one value per sample (named by sample)
.marchrReportedSex <- function(object, reported_sex, sample_labels, use_assay) {
  if (!(is.character(reported_sex) && length(reported_sex) == 1)) {
    stop("For a MarchR project, reported_sex must be a cell metadata column name or a vector ",
         "named by sample.", call. = FALSE)
  }
  if (is.null(use_assay)) use_assay <- "GeneExpressionMatrix"
  assays <- .marchr("get_assay_names", object, as_list = TRUE)
  datasets <- names(assays)[vapply(assays, function(a) use_assay %in% a, logical(1))]
  per_cell <- do.call(rbind, lapply(datasets, function(ds) {
    meta <- as.data.frame(.marchr("get_cell_metadata", object, dataset_names = ds))
    if (!reported_sex %in% names(meta)) {
      stop("Column '", reported_sex, "' not found in the MarchR cell metadata.", call. = FALSE)
    }
    reps <- if (is.null(sample_labels)) rep(ds, nrow(meta)) else as.character(meta[[sample_labels]])
    data.frame(sample = reps, reported_sex = as.character(meta[[reported_sex]]), stringsAsFactors = FALSE)
  }))
  reps <- unique(stats::na.omit(per_cell$sample))
  stats::setNames(.collapsePerCellToSample(per_cell$reported_sex, per_cell$sample, reps), reps)
}

# Adds feature IDs whose gene symbol is a marker gene to that marker's aliases
.addSymbolAliases <- function(markers, feature_meta) {
  if (is.null(feature_meta) || !"gene_symbol" %in% names(feature_meta) || is.null(rownames(feature_meta))) {
    return(markers)
  }
  ids <- rownames(feature_meta)
  if (!"aliases" %in% names(markers)) markers$aliases <- NA_character_
  for (i in seq_len(nrow(markers))) {
    hit <- ids[feature_meta$gene_symbol %in% markers$gene[i]]
    if (length(hit)) {
      old <- if (is.na(markers$aliases[i])) character(0) else strsplit(markers$aliases[i], ";", fixed = TRUE)[[1]]
      markers$aliases[i] <- paste(unique(c(old, hit)), collapse = ";")
    }
  }
  markers
}

# Startup ---------------------------
#
# Adapted from ArchR code, Jeffrey Granja & Ryan Corces

.onAttach <- function(libname, pkgname){
  # ASCII seq2sex logo
  packageStartupMessage("                    ____                     
                  (_____ \\                  
   __ ____    ____  ____) |  __ ____ __   __
 / __|  =  \\/  _  |/ ____/ / __|  =  \\ \\ / /
|__  |  ___/| |_| | (_____|__  |  ___/) X ( 
(___/|_____|\\___  |_______|___/|_____|_/ \\_\\
                |_|                         
")
  
  # package startup
  v <- utils::packageVersion("seq2sex")
  packageStartupMessage("seq2sex : Version ", v,
                        "\nIf you encounter a bug please report : https://github.com/corceslab/seq2sex/issues")
}


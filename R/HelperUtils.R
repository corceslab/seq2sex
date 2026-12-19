# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

# ATAC signal summary ---------------------------
#
# Internal helper for extractATAC().

.summariseATAC <- function(counts, 
                           replicate_name, 
                           min_total_signal,
                           min_markers_in_replicate) {
  agg <- stats::aggregate(n_frags ~ class, data = counts, FUN = sum)
  get_class <- function(cls) {
    v <- agg$n_frags[agg$class == cls]
    if (length(v) == 0) 0 else v
  }
  
  male_signal <- get_class("male")
  female_signal <- get_class("female")
  total_signal <- sum(counts$n_frags[!is.na(counts$class)])
  
  n_female_regions_detected <- sum(counts$class == "female" & counts$n_frags > 0, na.rm = TRUE)
  n_male_regions_detected <- sum(counts$class == "male" & counts$n_frags > 0, na.rm = TRUE)
  # Combined (not split by class) count -- mirrors RNA's n_total_genes_present.
  n_total_regions_detected <- n_female_regions_detected + n_male_regions_detected
  
  evidence_ok <- total_signal >= min_total_signal &
    n_total_regions_detected >= min_markers_in_replicate
  
  tibble::tibble(
    replicate = replicate_name,
    male_signal = male_signal,
    female_signal = female_signal,
    total_signal = total_signal,
    n_female_regions_detected = n_female_regions_detected,
    n_male_regions_detected = n_male_regions_detected,
    n_total_regions_detected = n_total_regions_detected,
    evidence_ok = evidence_ok
  )
}

# ATAC signal summary, one row per replicate ---------------------------
#
# Internal helper for extractATAC()'s pooled path. Same as .summariseATAC(),
# grouped by replicate. hits has one row per fragment-region overlap kept by
# the barcode join (barcode, region_id, class, replicate).

.summariseATACByReplicate <- function(hits,
                                      replicate_labels,
                                      min_total_signal,
                                      min_markers_in_replicate) {

  hits_by_replicate <- split(hits, factor(hits$replicate, levels = replicate_labels))

  rows <- lapply(replicate_labels, function(rep) {
    sub <- hits_by_replicate[[rep]]

    male_signal <- sum(sub$class == "male")
    female_signal <- sum(sub$class == "female")
    total_signal <- male_signal + female_signal

    n_female_regions_detected <- length(unique(sub$region_id[sub$class == "female"]))
    n_male_regions_detected <- length(unique(sub$region_id[sub$class == "male"]))
    n_total_regions_detected <- n_female_regions_detected + n_male_regions_detected

    evidence_ok <- total_signal >= min_total_signal &
      n_total_regions_detected >= min_markers_in_replicate

    tibble::tibble(
      replicate = rep,
      male_signal = male_signal,
      female_signal = female_signal,
      total_signal = total_signal,
      n_female_regions_detected = n_female_regions_detected,
      n_male_regions_detected = n_male_regions_detected,
      n_total_regions_detected = n_total_regions_detected,
      evidence_ok = evidence_ok
    )
  })

  dplyr::bind_rows(rows)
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
# an infinite ratio and an "M" call.

.summariseWGS <- function(idx,
                          markers,
                          replicate_name,
                          bam_file = replicate_name) {
  merged <- merge(markers, idx, by = "chrom")
  if (nrow(merged) == 0) {
    stop("None of the marker chromosomes were found in the header of ", bam_file,
         ". Check that genome_build matches the genome this file was aligned to.", call. = FALSE)
  }
  merged$rate <- merged$n_mapped / merged$length

  agg <- stats::aggregate(rate ~ class, data = merged, FUN = mean)
  get_class <- function(cls) {
    v <- agg$rate[agg$class == cls]
    if (length(v) == 0) 0 else v
  }

  male_signal <- get_class("male")
  female_signal <- get_class("female")

  tibble::tibble(
    replicate = replicate_name,
    male_signal = male_signal,
    female_signal = female_signal,
    evidence_ok = female_signal > 0
  )
}

# RNA-seq signal summary + per-object-type matrix builders ---------------------------
#
# Internal helpers for extractRNA(). .summariseRNA() is the shared step every
# object type funnels through; .getMatrix() dispatches to it.

.summariseRNA <- function(pb_counts, 
                          library_size, 
                          markers, 
                          n_cells_vec,
                          min_cells = 10, 
                          min_total_signal = 0,
                          min_male_markers_in_dataset = 2, 
                          min_female_markers_in_dataset = 1,
                          min_markers_in_replicate = 1,
                          n_cells_given = FALSE,
                          case_matches = character(0)) {
  hint <- .caseHint(case_matches)
  cpm_mat <- sweep(pb_counts, 2, library_size, "/") * 1e6
  
  male_genes <- intersect(markers$gene[markers$class == "male"], rownames(cpm_mat))
  female_genes <- intersect(markers$gene[markers$class == "female"], rownames(cpm_mat))

  # Markers present as rows but with zero counts in every replicate. No reads
  # on any marker at all: nothing to classify on, so stop. A whole class at
  # zero (two or more replicates): warn but classify as usual -- expected in
  # a cohort of one sex, but it also happens when the genes were removed from
  # the data (e.g. a raw matrix with XIST zeroed in every donor), and then the
  # calls of the other sex can be wrong.
  present_mk <- c(male_genes, female_genes)
  if (length(present_mk) > 0) {
    marker_reads <- rowSums(as.matrix(pb_counts[present_mk, , drop = FALSE]), na.rm = TRUE)
    if (all(marker_reads == 0)) {
      stop("All ", length(present_mk), " marker gene(s) present in this object (",
           paste(present_mk, collapse = ", "), ") have zero counts in every replicate: ",
           "there is no signal to classify on. Check that the counts are raw and that ",
           "the marker genes were not filtered out.", call. = FALSE)
    }
    if (ncol(pb_counts) >= 2) {
      for (cl in c("male", "female")) {
        g <- if (cl == "male") male_genes else female_genes
        if (length(g) > 0 && all(marker_reads[g] == 0)) {
          warning(
            "All ", length(g), " ", cl, "-associated marker gene(s) present (",
            paste(g, collapse = ", "), ") have zero counts in every replicate. ",
            "Either the cohort is all ", if (cl == "male") "female" else "male", ", or these genes ",
            "were removed from the data without notice; in that case ",
            if (cl == "male") "female" else "male", " calls may be wrong (e.g. females ",
            "called M when XIST was removed). Check the data source.", call. = FALSE)
        }
      }
    }
  }

  # Single-sex datasets: if every marker of one class is missing from the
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
      "on ", present_class, "-associated signal alone (with automatic thresholds: ",
      if (male_absent) "F at >= 20 CPM, M below 2 CPM" else "M above 5 CPM, F at <= 1 CPM",
      "; see `absent_marker_class` in the results). This is valid if the genes are ",
      "really unexpressed (a single-sex cohort whose zero-count genes were filtered ",
      "out) or missing from the annotation (e.g. no XIST in a species' gene models). ",
      "If they were removed for another reason (gene symbol or species mismatch, ",
      "filtering, wrong assay), check the calls. Calls that rest on the absence of ",
      present_class, "-associated signal need enough depth to be informative.", hint,
      call. = FALSE
    )
  }
  
  # Dataset-wide presence check (a fully absent class is handled above).
  # With the female class absent, one male marker is accepted with a warning
  # (e.g. marmoset CellxGene data whose annotation has only KDM5D). The
  # single-class depth check still applies.
  if (female_absent && length(male_genes) >= 1 &&
      length(male_genes) < min_male_markers_in_dataset) {
    warning(
      "Only ", length(male_genes), " of ", sum(markers$class == "male"), " male-associated ",
      "marker gene(s) (", paste(male_genes, collapse = ", "), ") present and no ",
      "female-associated markers: classifying on ",
      if (length(male_genes) == 1) "this one gene" else "these genes",
      ". Calls rest on a single locus, so check them against other evidence ",
      "where you can.", hint,
      call. = FALSE
    )
  } else if (!male_absent && length(male_genes) < min_male_markers_in_dataset) {
    stop(
      "Only ", length(male_genes), " of ", sum(markers$class == "male"), " male-associated ",
      "marker gene(s) are present as measured features in this object ",
      "(need at least ", min_male_markers_in_dataset, "), so there is no male-associated signal. ",
      "Check that the gene symbols and species match, and, for a Seurat or ",
      "SingleCellExperiment object, that use_assay names the right assay.", hint,
      call. = FALSE
    )
  }
  if (!female_absent && length(female_genes) < min_female_markers_in_dataset) {
    stop(
      "Only ", length(female_genes), " of ", sum(markers$class == "female"), " female-associated ",
      "marker gene(s) are present as measured features in this object ",
      "(need at least ", min_female_markers_in_dataset, "), so there is no female-associated signal. ",
      "Check that the gene symbols and species match, and, for a Seurat or ",
      "SingleCellExperiment object, that use_assay names the right assay.", hint,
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
  
  # Per-replicate marker check. With one class absent, a replicate of the
  # absent sex has no marker detected (a female without XIST in the gene
  # models shows no Y genes), so the check is skipped; predictSex() checks
  # depth instead (.singleClassDepthGate()).
  genes_ok <- if (male_absent || female_absent) rep(TRUE, length(n_total_present))
              else n_total_present >= min_markers_in_replicate
  
  # Cell counts given with a pseudobulked input: check them (NA = bulk, not
  # checked). Otherwise bulk data (one column per replicate) is not checked.
  if (n_cells_given) {
    cells_ok <- is.na(n_cells_vec) | n_cells_vec >= min_cells
  } else {
    is_bulk_like <- all(n_cells_vec == 1)
    cells_ok <- if (is_bulk_like) TRUE else (n_cells_vec >= min_cells)
  }
  
  # Depth-based gate
  depth_ok <- library_size >= min_total_signal
  
  evidence_ok <- genes_ok &
    cells_ok &
    depth_ok
  
  tibble::tibble(
    replicate = colnames(cpm_mat),
    male_signal = unname(male_signal),
    female_signal = unname(female_signal),
    n_cells = n_cells_vec,
    library_size = unname(library_size),
    n_male_genes_present = unname(n_male_present),
    n_female_genes_present = unname(n_female_present),
    n_total_genes_present = unname(n_total_present),
    n_male_genes_measured = length(male_genes),
    n_female_genes_measured = length(female_genes),
    evidence_ok = unname(evidence_ok),
    absent_marker_class = absent_class
  )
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
# IterableMatrix) into a feature x replicate pseudobulk. Only marker rows are
# summed; library sizes use all rows.

.pseudobulkMatrix <- function(counts, 
                              replicate_labels, 
                              marker_genes,
                              n_cells = NULL,
                              aliases = NULL) {
  if (is.null(replicate_labels)) {
    stop("replicate_labels is required: a vector of length ncol(object) that ",
         "assigns each column (cell) to a replicate. If the matrix already has ",
         "one column per replicate, pass colnames(object).", call. = FALSE)
  }
  if (length(replicate_labels) != ncol(counts)) {
    stop("replicate_labels must have length ncol(object)", call. = FALSE)
  }
  
  reps <- factor(replicate_labels)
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
    as.integer(table(reps)[rep_levels])
  } else {
    # columns are already pseudobulks: sum their cell counts per replicate
    # (NA, i.e. a bulk column, makes the replicate NA)
    as.numeric(tapply(n_cells, reps, function(x) if (anyNA(x)) NA_real_ else sum(x))[rep_levels])
  }
  
  list(counts = pb_counts, library_size = library_size, n_cells = n_cells_out,
       case_matches = case_matches)
}

# Retrieve matrix from object ---------------------------
#
# Dispatches on object type (Seurat, SingleCellExperiment, matrix)

.getMatrix <- function(object, 
                       markers, 
                       replicate_labels = NULL, 
                       use_assay = NULL,
                       use_layer = NULL, 
                       min_cells = 10, 
                       min_total_signal = 0,
                       min_male_markers_in_dataset = 2, 
                       min_female_markers_in_dataset = 1, 
                       min_markers_in_replicate = 1,
                       n_cells = NULL) {
  if (inherits(object, "MarchRProject")) {
    .getMatrix.MarchR(object, markers, replicate_labels, use_assay, min_cells, min_total_signal,
                      min_male_markers_in_dataset, min_female_markers_in_dataset, min_markers_in_replicate)
  } else if (methods::is(object, "Seurat")) {
    .getMatrix.Seurat(object, markers, replicate_labels, use_assay, use_layer,
                      min_cells, min_total_signal, min_male_markers_in_dataset, min_female_markers_in_dataset,
                      min_markers_in_replicate, n_cells)
  } else if (methods::is(object, "SummarizedExperiment")) {
    .getMatrix.SingleCellExperiment(object, markers, replicate_labels, use_assay,
                                    min_cells, min_total_signal, min_male_markers_in_dataset, min_female_markers_in_dataset,
                                    min_markers_in_replicate, n_cells)
  } else {
    .getMatrix.matrix(object, markers, replicate_labels,
                      min_cells, min_total_signal, min_male_markers_in_dataset, min_female_markers_in_dataset,
                      min_markers_in_replicate, n_cells)
  }
}

# Validate n_cells (cells behind each column of an already-pseudobulked
# input) ---------------------------
#
# Returns a numeric vector in column order: a named vector is matched to
# colnames(counts), an unnamed one is taken in column order. NA = a bulk
# column with no cell count (never gated by min_cells).

.resolveNCells <- function(n_cells, counts) {
  if (is.null(n_cells)) return(NULL)
  if (!is.numeric(n_cells) && !all(is.na(n_cells))) {
    stop("n_cells_per_replicate must be numeric (cells behind each column of the input; NA for bulk).", call. = FALSE)
  }
  if (!is.null(names(n_cells)) && !is.null(colnames(counts))) {
    missing <- setdiff(colnames(counts), names(n_cells))
    if (length(missing) > 0) {
      stop("n_cells_per_replicate is named, but has no value for column(s): ",
           paste(utils::head(missing, 5), collapse = ", "), call. = FALSE)
    }
    n_cells <- n_cells[colnames(counts)]
  }
  if (length(n_cells) != ncol(counts)) {
    stop("n_cells_per_replicate must have one value per column of the input (", ncol(counts),
         "), got ", length(n_cells), ".", call. = FALSE)
  }
  n_cells <- as.numeric(unname(n_cells))
  if (any(n_cells < 0, na.rm = TRUE)) stop("n_cells_per_replicate must not be negative.", call. = FALSE)
  n_cells
}

.getMatrix.matrix <- function(object, 
                              markers, 
                              replicate_labels,
                              min_cells, 
                              min_total_signal, 
                              min_male_markers_in_dataset, 
                              min_female_markers_in_dataset,
                              min_markers_in_replicate,
                              n_cells = NULL) {
  n_cells <- .resolveNCells(n_cells, object)
  if (!is.null(n_cells) && is.null(replicate_labels)) {
    if (is.null(colnames(object))) {
      stop("n_cells_per_replicate was given for an input without column names. ",
           "Also give replicate_labels (one per column).", call. = FALSE)
    }
    replicate_labels <- colnames(object)
  }
  pb <- .pseudobulkMatrix(object, replicate_labels, markers$gene, n_cells = n_cells,
                          aliases = markers[["aliases"]])
  .summariseRNA(pb$counts, pb$library_size, markers, n_cells_vec = pb$n_cells,
                min_cells = min_cells, min_total_signal = min_total_signal,
                min_male_markers_in_dataset = min_male_markers_in_dataset, min_female_markers_in_dataset = min_female_markers_in_dataset,
                min_markers_in_replicate = min_markers_in_replicate,
                n_cells_given = !is.null(n_cells), case_matches = pb$case_matches)
}

.getMatrix.Seurat <- function(object, 
                              markers, 
                              replicate_labels, 
                              use_assay, 
                              use_layer,
                              min_cells, 
                              min_total_signal, 
                              min_male_markers_in_dataset, 
                              min_female_markers_in_dataset,
                              min_markers_in_replicate,
                              n_cells = NULL) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required to use a Seurat object as input", call. = FALSE)
  }
  if (is.null(use_assay)) {
    use_assay <- Seurat::DefaultAssay(object)
  }
  if (is.null(use_layer)) {
    use_layer <- "counts"
  }
  reps <- if (is.character(replicate_labels) && length(replicate_labels) == 1 &&
              replicate_labels %in% colnames(object[[]])) {
    object[[]][[replicate_labels]]
  } else {
    replicate_labels
  }
  n_cells <- .resolveMetadataColumn(object, n_cells)
  counts <- Seurat::GetAssayData(object, assay = use_assay, layer = use_layer)
  .getMatrix.matrix(counts, markers, reps, min_cells, min_total_signal, min_male_markers_in_dataset,
                    min_female_markers_in_dataset, min_markers_in_replicate, n_cells)
}

.getMatrix.SingleCellExperiment <- function(object, 
                                            markers, 
                                            replicate_labels, 
                                            use_assay,
                                            min_cells,
                                            min_total_signal, 
                                            min_male_markers_in_dataset, 
                                            min_female_markers_in_dataset,
                                            min_markers_in_replicate,
                                            n_cells = NULL) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required to use a SingleCellExperiment or ",
         "SummarizedExperiment object as input", call. = FALSE)
  }
  if (is.null(use_assay)) {
    available <- SummarizedExperiment::assayNames(object)
    use_assay <- if ("counts" %in% available || length(available) == 0) "counts" else available[1]
  }
  # A SummarizedExperiment that is not a SingleCellExperiment holds bulk
  # samples: one replicate per column unless told otherwise
  if (is.null(replicate_labels) && !methods::is(object, "SingleCellExperiment")) {
    replicate_labels <- colnames(object)
  }
  reps <- if (is.character(replicate_labels) && length(replicate_labels) == 1 &&
              replicate_labels %in% colnames(SummarizedExperiment::colData(object))) {
    SummarizedExperiment::colData(object)[[replicate_labels]]
  } else {
    replicate_labels
  }
  n_cells <- .resolveMetadataColumn(object, n_cells)
  counts <- SummarizedExperiment::assay(object, use_assay)
  .getMatrix.matrix(counts, markers, reps, min_cells, min_total_signal, min_male_markers_in_dataset,
                    min_female_markers_in_dataset, min_markers_in_replicate, n_cells)
}

# MarchR project: the RNA counts of each dataset (BPCells matrices, genes x
# cells, rows named by gene ID) are pseudobulked by replicate, then summed
# across datasets. Default replicate: the dataset. Gene symbols from the
# feature metadata, where present, are added to the marker aliases.
.getMatrix.MarchR <- function(object, markers, replicate_labels, use_assay, min_cells, min_total_signal,
                              min_male_markers_in_dataset, min_female_markers_in_dataset,
                              min_markers_in_replicate) {
  .requireBPCells()
  if (!is.null(replicate_labels) && !(is.character(replicate_labels) && length(replicate_labels) == 1)) {
    stop("For a MarchR project, replicate_labels must be a cell metadata column name.", call. = FALSE)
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
    reps <- if (is.null(replicate_labels)) {
      rep(ds, ncol(m))
    } else {
      if (!replicate_labels %in% names(meta)) {
        stop("Column '", replicate_labels, "' not found in the MarchR cell metadata.", call. = FALSE)
      }
      as.character(meta[[replicate_labels]][match(.cellKey(colnames(m)), .cellKey(rownames(meta)))])
    }
    keep <- which(!is.na(reps))
    .pseudobulkMatrix(m[, keep], reps[keep], markers$gene, aliases = markers[["aliases"]])
  })
  # sum the per-dataset pseudobulks by replicate
  reps <- unique(unlist(lapply(pbs, function(p) colnames(p$counts))))
  genes <- unique(unlist(lapply(pbs, function(p) rownames(p$counts))))
  counts <- matrix(0, length(genes), length(reps), dimnames = list(genes, reps))
  library_size <- n_cells <- stats::setNames(numeric(length(reps)), reps)
  for (p in pbs) {
    counts[rownames(p$counts), colnames(p$counts)] <- counts[rownames(p$counts), colnames(p$counts)] + p$counts
    library_size[colnames(p$counts)] <- library_size[colnames(p$counts)] + p$library_size[colnames(p$counts)]
    n_cells[colnames(p$counts)] <- n_cells[colnames(p$counts)] + p$n_cells
  }
  .summariseRNA(counts, library_size, markers, n_cells_vec = n_cells, min_cells = min_cells,
                min_total_signal = min_total_signal, min_male_markers_in_dataset = min_male_markers_in_dataset,
                min_female_markers_in_dataset = min_female_markers_in_dataset,
                min_markers_in_replicate = min_markers_in_replicate)
}

# MarchR project, RNA: reported_sex as a cell metadata column name, reduced
# to one value per replicate (named by replicate)
.marchrReportedSex <- function(object, reported_sex, replicate_labels, use_assay) {
  if (!(is.character(reported_sex) && length(reported_sex) == 1)) {
    stop("For a MarchR project, reported_sex must be a cell metadata column name or a vector ",
         "named by replicate.", call. = FALSE)
  }
  if (is.null(use_assay)) use_assay <- "GeneExpressionMatrix"
  assays <- .marchr("get_assay_names", object, as_list = TRUE)
  datasets <- names(assays)[vapply(assays, function(a) use_assay %in% a, logical(1))]
  per_cell <- do.call(rbind, lapply(datasets, function(ds) {
    meta <- as.data.frame(.marchr("get_cell_metadata", object, dataset_names = ds))
    if (!reported_sex %in% names(meta)) {
      stop("Column '", reported_sex, "' not found in the MarchR cell metadata.", call. = FALSE)
    }
    reps <- if (is.null(replicate_labels)) rep(ds, nrow(meta)) else as.character(meta[[replicate_labels]])
    data.frame(replicate = reps, reported_sex = as.character(meta[[reported_sex]]), stringsAsFactors = FALSE)
  }))
  reps <- unique(stats::na.omit(per_cell$replicate))
  stats::setNames(.collapsePerCellToReplicate(per_cell$reported_sex, per_cell$replicate, reps), reps)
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
                        "\nIf you encounter a bug please report : https://github.com/CorcesLab/seq2sex/issues")
}


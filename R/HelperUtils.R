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
# Internal helper for extractATAC()'s cell_metadata path. Same logic as
# .summariseATAC() above, just grouped by replicate_label instead of
# collapsing every fragment into one row. hits is one row per
# fragment-region overlap that survived the barcode join to cell_metadata
# (barcode, region_id, class, replicate_label).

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
# (chrom, length, n_mapped, n_unmapped). The male/female signals are
# mean mapped-reads-per-base across each class's contigs.
#
# evidence_ok is FALSE when female_signal is 0: chrX coverage should
# essentially never be zero in real WGS data (including in males), so a zero
# means a broken/empty/wrong-build input, not a real "no female signal"
# result. This matters especially because WGS defaults to pseudocount = 0,
# where male / 0 would otherwise give an infinite ratio and a confident
# "M" call.

.summariseWGS <- function(idx,
                          markers,
                          replicate_name,
                          bam_file = replicate_name) {
  merged <- merge(markers, idx, by = "chrom")
  if (nrow(merged) == 0) {
    stop("None of the marker chroms were found in ", bam_file,
         "'s header -- check that markers' genome_build matches this BAM.", call. = FALSE)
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
                          min_markers_in_replicate = 1) {
  cpm_mat <- sweep(pb_counts, 2, library_size, "/") * 1e6
  
  male_genes <- intersect(markers$gene[markers$class == "male"], rownames(cpm_mat))
  female_genes <- intersect(markers$gene[markers$class == "female"], rownames(cpm_mat))
  
  # Single-sex datasets: if EVERY marker of one class is absent from the
  # object (e.g. no Y-linked genes in an all-female dataset, because
  # zero-count features were dropped), that class is treated as zero signal
  # rather than an error -- with a warning, since absence is only informative
  # if the genes were really measured. Only one class absent is supported;
  # both absent means there is nothing to classify on.
  male_absent <- length(male_genes) == 0
  female_absent <- length(female_genes) == 0
  absent_class <- NA_character_
  if (male_absent && female_absent) {
    stop("None of the male- or female-associated marker genes are present as ",
         "measured features in this object -- check that gene symbols/species ",
         "match, and (for Seurat/SCE) that use_assay points at the right assay.",
         call. = FALSE)
  }
  if (male_absent || female_absent) {
    absent_class <- if (male_absent) "male" else "female"
    present_class <- if (male_absent) "female" else "male"
    warning(
      "None of the ", sum(markers$class == absent_class), " ", absent_class,
      "-associated marker gene(s) are present as measured features in this ",
      "object. Treating ", absent_class, "-associated signal as zero, so every ",
      "replicate will be called ", if (male_absent) "female" else "male",
      " (or ambiguous/insufficient_evidence) based on ", present_class,
      "-associated signal alone. This is only valid if the dataset truly contains ",
      "no ", absent_class, " samples (e.g. a single-sex cohort whose zero-count ",
      "genes were filtered out). If the markers are missing for another reason ",
      "(gene symbol or species mismatch, features removed by filtering, wrong ",
      "assay), predictions will be wrong. Automatic threshold calibration is ",
      "skipped and default thresholds are used. See `absent_marker_class` in ",
      "the results.",
      call. = FALSE
    )
  }
  
  # Dataset-wide presence check (a class entirely absent is handled above)
  if (!male_absent && length(male_genes) < min_male_markers_in_dataset) {
    stop(
      "Only ", length(male_genes), " of ", sum(markers$class == "male"), " male-associated ",
      "marker gene(s) are present as measured features in this object ",
      "(need at least ", min_male_markers_in_dataset, "). There is no male-associated signal to ",
      "compute without them -- check that gene symbols/species match, and ",
      "(for Seurat/SCE) that use_assay points at the right assay.",
      call. = FALSE
    )
  }
  if (!female_absent && length(female_genes) < min_female_markers_in_dataset) {
    stop(
      "Only ", length(female_genes), " of ", sum(markers$class == "female"), " female-associated ",
      "marker gene(s) are present as measured features in this object ",
      "(need at least ", min_female_markers_in_dataset, "). There is no female-associated signal to ",
      "compute without them -- check that gene symbols/species match, and ",
      "(for Seurat/SCE) that use_assay points at the right assay.",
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
  
  # Per-replicate expression check
  genes_ok <- n_total_present >= min_markers_in_replicate
  
  # Bulk matrix skips min_cells gate
  is_bulk_like <- all(n_cells_vec == 1)
  cells_ok <- if (is_bulk_like) TRUE else (n_cells_vec >= min_cells)
  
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
    evidence_ok = unname(evidence_ok),
    absent_marker_class = absent_class
  )
}

# Generate pseudobulk matrix ---------------------------
#
# Aggregate a feature x column matrix (any of base matrix, dgCMatrix, or a
# BPCells IterableMatrix) into a feature x replicate pseudobulk, keeping
# only marker genes in the expensive step

.pseudobulkMatrix <- function(counts, 
                              replicate_labels, 
                              marker_genes) {
  if (is.null(replicate_labels)) {
    stop("replicate_labels is required -- a vector of length ncol(object) ",
         "assigning each column to a pseudobulk replicate. For an ",
         "already-bulk matrix (one column per replicate), pass ",
         "colnames(object) or any other 1:1 mapping.", call. = FALSE)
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
  
  present_genes <- intersect(marker_genes, rownames(counts))
  if (length(present_genes) == 0) {
    stop("None of the marker genes were found in object's row names -- ",
         "check that gene symbols match (and, for Seurat/SCE, that ",
         "use_assay points at the right assay).", call. = FALSE)
  }
  
  pb_counts <- as.matrix(counts[present_genes, , drop = FALSE] %*% indicator)
  n_cells <- as.integer(table(reps)[rep_levels])
  
  list(counts = pb_counts, library_size = library_size, n_cells = n_cells)
}

# Retrieve matrix from object ---------------------------
#
# Grabs matrix depending on object type

.getMatrix <- function(object, 
                       markers, 
                       replicate_labels = NULL, 
                       use_assay = NULL,
                       use_layer = NULL, 
                       min_cells = 10, 
                       min_total_signal = 0,
                       min_male_markers_in_dataset = 2, 
                       min_female_markers_in_dataset = 1, 
                       min_markers_in_replicate = 1) {
  if (methods::is(object, "Seurat")) {
    .getMatrix.Seurat(object, markers, replicate_labels, use_assay, use_layer,
                      min_cells, min_total_signal, min_male_markers_in_dataset, min_female_markers_in_dataset,
                      min_markers_in_replicate)
  } else if (methods::is(object, "SingleCellExperiment")) {
    .getMatrix.SingleCellExperiment(object, markers, replicate_labels, use_assay,
                                    min_cells, min_total_signal, min_male_markers_in_dataset, min_female_markers_in_dataset,
                                    min_markers_in_replicate)
  } else {
    .getMatrix.matrix(object, markers, replicate_labels,
                      min_cells, min_total_signal, min_male_markers_in_dataset, min_female_markers_in_dataset,
                      min_markers_in_replicate)
  }
}

.getMatrix.matrix <- function(object, 
                              markers, 
                              replicate_labels,
                              min_cells, 
                              min_total_signal, 
                              min_male_markers_in_dataset, 
                              min_female_markers_in_dataset,
                              min_markers_in_replicate) {
  pb <- .pseudobulkMatrix(object, replicate_labels, markers$gene)
  .summariseRNA(pb$counts, pb$library_size, markers, n_cells_vec = pb$n_cells,
                min_cells = min_cells, min_total_signal = min_total_signal,
                min_male_markers_in_dataset = min_male_markers_in_dataset, min_female_markers_in_dataset = min_female_markers_in_dataset,
                min_markers_in_replicate = min_markers_in_replicate)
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
                              min_markers_in_replicate) {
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
  counts <- Seurat::GetAssayData(object, assay = use_assay, layer = use_layer)
  .getMatrix.matrix(counts, markers, reps, min_cells, min_total_signal, min_male_markers_in_dataset,
                    min_female_markers_in_dataset, min_markers_in_replicate)
}

.getMatrix.SingleCellExperiment <- function(object, 
                                            markers, 
                                            replicate_labels, 
                                            use_assay,
                                            min_cells,
                                            min_total_signal, 
                                            min_male_markers_in_dataset, 
                                            min_female_markers_in_dataset,
                                            min_markers_in_replicate) {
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
  .getMatrix.matrix(counts, markers, reps, min_cells, min_total_signal, min_male_markers_in_dataset,
                    min_female_markers_in_dataset, min_markers_in_replicate)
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


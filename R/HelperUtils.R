# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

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

# ATAC signal summary ---------------------------
#
# Internal helper for extractATAC().

.summariseATAC <- function(counts, sample_name, min_total_signal,
                            min_female_regions_detected, min_male_regions_detected) {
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

  evidence_ok <- total_signal >= min_total_signal &
    n_female_regions_detected >= min_female_regions_detected &
    n_male_regions_detected >= min_male_regions_detected

  tibble::tibble(
    sample = sample_name,
    male_signal = male_signal,
    female_signal = female_signal,
    total_signal = total_signal,
    n_female_regions_detected = n_female_regions_detected,
    n_male_regions_detected = n_male_regions_detected,
    evidence_ok = evidence_ok
  )
}

# RNA-seq signal summary + per-object-type matrix builders ---------------------------
#
# Internal helpers for extractRNA(). .summariseRNA() is the shared step every
# object type funnels through; .getMatrix() dispatches to it.
#
# NOTE ON CONVENTION: this mirrors CHOIR's actual .getMatrix() and
# permuteDE's getPseudobulk(), verified against their real source:
#   - .getMatrix() is a plain function, NOT a real S3 generic. It checks
#     methods::is(object, "Seurat") / "SingleCellExperiment" / else "matrix"
#     and calls the matching .getMatrix.<Type>() directly -- the
#     generic.class-style names are a labeling convention only, matching
#     CHOIR, which does not use UseMethod() for these either.
#   - Object type is never a caller-supplied argument -- it's detected from
#     the object itself.
#   - There is no separate "bulk" vs "cell" matrix type. Both go through
#     .pseudobulkMatrix(), and replicate_col decides whether any real
#     aggregation happens (many-to-one) or it's a no-op (1:1, i.e. bulk).
#   - BPCells (IterableMatrix) needs no dedicated branch, same as in
#     permuteDE -- it's just the generic matrix fallback. What actually
#     makes it practical is .pseudobulkMatrix() subsetting to marker genes
#     BEFORE the aggregation multiply (see its comment below), which
#     permuteDE can't do since DE testing needs every gene.

.summariseRNA <- function(pb_counts, library_size, markers, n_cells_vec,
                           min_cells = 10, min_library_size = 0,
                           min_male_genes = 2, min_female_genes = 1,
                           min_total_genes_present = 1) {
  # CPM without a library-size *factor* adjustment is just arithmetic --
  # count / total_count * 1e6 -- so no edgeR dependency needed here.
  cpm_mat <- sweep(pb_counts, 2, library_size, "/") * 1e6

  male_genes <- intersect(markers$gene[markers$class == "male"], rownames(cpm_mat))
  female_genes <- intersect(markers$gene[markers$class == "female"], rownames(cpm_mat))

  # Dataset-wide PRESENCE check (once per call, not per sample) -- this is
  # about whether the marker genes exist as measured FEATURES at all,
  # nothing to do with their expression values. If fewer than
  # min_male_genes/min_female_genes marker genes of a class are even present as
  # rows, there's no signal to compute for that class on ANY sample --
  # this halts immediately rather than warning, since there's genuinely
  # nothing to proceed with. This is deliberately separate from (and
  # checked before) the per-sample expression-detection gate below, which
  # only runs once we know the rows themselves exist.
  if (length(male_genes) < min_male_genes) {
    stop(
      "Only ", length(male_genes), " of ", sum(markers$class == "male"), " male-associated ",
      "marker gene(s) are present as measured features in this object ",
      "(need at least ", min_male_genes, "). There is no male-associated signal to ",
      "compute without them -- check that gene symbols/species match, and ",
      "(for Seurat/SCE) that use_assay points at the right assay.",
      call. = FALSE
    )
  }
  if (length(female_genes) < min_female_genes) {
    stop(
      "Only ", length(female_genes), " of ", sum(markers$class == "female"), " female-associated ",
      "marker gene(s) are present as measured features in this object ",
      "(need at least ", min_female_genes, "). There is no female-associated signal to ",
      "compute without them -- check that gene symbols/species match, and ",
      "(for Seurat/SCE) that use_assay points at the right assay.",
      call. = FALSE
    )
  }

  male_mat <- cpm_mat[male_genes, , drop = FALSE]
  female_mat <- cpm_mat[female_genes, , drop = FALSE]

  # These no longer need a nrow == 0 fallback -- the stop() calls above
  # already guarantee both male_mat and female_mat have at least one row
  # by the time execution reaches here.
  n_male_present <- colSums(male_mat > 0, na.rm = TRUE)
  n_female_present <- colSums(female_mat > 0, na.rm = TRUE)
  male_signal <- colMeans(male_mat, na.rm = TRUE)
  female_signal <- colMeans(female_mat, na.rm = TRUE)
  n_total_present <- n_male_present + n_female_present

  # Per-sample EXPRESSION check -- given the marker rows are known to
  # exist (guaranteed above), does THIS sample show enough detection of
  # them, from either class combined, to trust its own ratio? Deliberately
  # does NOT require a minimum from both classes independently -- a sample
  # with plenty of male-marker detection and zero female-marker detection
  # passes this fine, since zero female expression is exactly what's
  # expected for a confidently-male sample. This only fails a sample with
  # near-total dropout at the marker loci specifically, regardless of
  # which class, and unlike the dataset-wide check above, a failure here
  # does not stop anything -- it only changes that sample's own
  # evidence_ok, which classifySex() turns into an "insufficient_evidence"
  # label rather than skipping the sample.
  genes_ok <- n_total_present >= min_total_genes_present

  # A bulk matrix (replicate_col already 1:1 with columns) will have
  # n_cells == 1 for every single replicate, by construction -- "at least
  # N cells per replicate" isn't a meaningful check in that case (there's
  # no notion of "cells" contributing noise at all, it's already a directly
  # sequenced sample), so the gate is skipped entirely rather than failing
  # every bulk sample on a technicality. It only applies once real
  # many-to-one aggregation has actually happened for at least one
  # replicate.
  is_bulk_like <- all(n_cells_vec == 1)
  cells_ok <- if (is_bulk_like) TRUE else (n_cells_vec >= min_cells)

  # Depth-based gate, the RNA-seq analogue of ATAC's min_total_signal --
  # applies equally well to bulk and pseudobulked cell data, since "how
  # many total reads/counts went into this replicate" is a meaningful
  # question either way, unlike a cell/nucleus count.
  depth_ok <- library_size >= min_library_size

  evidence_ok <- genes_ok &
    cells_ok &
    depth_ok

  tibble::tibble(
    sample = colnames(cpm_mat),
    male_signal = unname(male_signal),
    female_signal = unname(female_signal),
    n_cells = n_cells_vec,
    library_size = unname(library_size),
    n_male_genes_present = unname(n_male_present),
    n_female_genes_present = unname(n_female_present),
    n_total_genes_present = unname(n_total_present),
    evidence_ok = unname(evidence_ok)
  )
}

# Aggregate a feature x column matrix (any of base matrix, dgCMatrix, or a
# BPCells IterableMatrix) into a feature x replicate pseudobulk, keeping
# only marker genes in the expensive step. Two things are deliberately
# ordered this way, following getPseudobulk()'s pattern in permuteDE:
#
#   1. Library size is computed from the FULL matrix (Matrix::colSums(),
#      a cheap reduction BPCells implements natively) BEFORE any
#      subsetting -- CPM needs total counts across every gene as its
#      denominator, not just the markers, or the result isn't really CPM.
#   2. Only THEN do we subset to marker genes and run the expensive
#      aggregation multiply. Unlike permuteDE (which needs every gene for
#      DE testing and therefore chunks by row to stay memory-safe), sex
#      prediction only needs ~10 genes -- so there's no reason to ever
#      aggregate the full feature set. This is the main thing that makes
#      a huge on-disk BPCells matrix or a full-atlas SCE practical to run
#      this on at all.
#
# The replicate-indicator matrix uses Matrix::sparseMatrix() rather than
# stats::model.matrix() -- the dense version doesn't multiply efficiently
# (or, for some backends, correctly) against a BPCells IterableMatrix;
# this mirrors getPseudobulk()'s own construction exactly.
.pseudobulkMatrix <- function(counts, replicate_col, marker_genes) {
  if (is.null(replicate_col)) {
    stop("replicate_col is required -- a vector of length ncol(object) ",
         "assigning each column to a pseudobulk replicate. For an ",
         "already-bulk matrix (one column per sample), pass ",
         "colnames(object) or any other 1:1 mapping.", call. = FALSE)
  }
  if (length(replicate_col) != ncol(counts)) {
    stop("replicate_col must have length ncol(object)", call. = FALSE)
  }

  reps <- factor(replicate_col)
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

.getMatrix <- function(object, markers, replicate_col = NULL, use_assay = NULL,
                        use_layer = NULL, min_cells = 10, min_library_size = 0,
                        min_male_genes = 2, min_female_genes = 1, min_total_genes_present = 1) {
  if (methods::is(object, "Seurat")) {
    .getMatrix.Seurat(object, markers, replicate_col, use_assay, use_layer,
                       min_cells, min_library_size, min_male_genes, min_female_genes,
                       min_total_genes_present)
  } else if (methods::is(object, "SingleCellExperiment")) {
    .getMatrix.SingleCellExperiment(object, markers, replicate_col, use_assay,
                                     min_cells, min_library_size, min_male_genes, min_female_genes,
                                     min_total_genes_present)
  } else {
    .getMatrix.matrix(object, markers, replicate_col,
                       min_cells, min_library_size, min_male_genes, min_female_genes,
                       min_total_genes_present)
  }
}

.getMatrix.matrix <- function(object, markers, replicate_col,
                               min_cells, min_library_size, min_male_genes, min_female_genes,
                               min_total_genes_present) {
  pb <- .pseudobulkMatrix(object, replicate_col, markers$gene)
  .summariseRNA(pb$counts, pb$library_size, markers, n_cells_vec = pb$n_cells,
                min_cells = min_cells, min_library_size = min_library_size,
                min_male_genes = min_male_genes, min_female_genes = min_female_genes,
                min_total_genes_present = min_total_genes_present)
}

.getMatrix.Seurat <- function(object, markers, replicate_col, use_assay, use_layer,
                               min_cells, min_library_size, min_male_genes, min_female_genes,
                               min_total_genes_present) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required to use a Seurat object as input", call. = FALSE)
  }
  if (is.null(use_assay)) {
    use_assay <- Seurat::DefaultAssay(object)
  }
  if (is.null(use_layer)) {
    use_layer <- "counts"
  }
  reps <- if (is.character(replicate_col) && length(replicate_col) == 1 &&
              replicate_col %in% colnames(object[[]])) {
    object[[]][[replicate_col]]
  } else {
    replicate_col
  }
  # Works whether this layer is a plain dgCMatrix or a BPCells-backed
  # IterableMatrix -- Seurat v5 assays can be backed by either, and
  # .pseudobulkMatrix() doesn't care which.
  counts <- Seurat::GetAssayData(object, assay = use_assay, layer = use_layer)
  .getMatrix.matrix(counts, markers, reps, min_cells, min_library_size, min_male_genes,
                     min_female_genes, min_total_genes_present)
}

.getMatrix.SingleCellExperiment <- function(object, markers, replicate_col, use_assay,
                                             min_cells, min_library_size, min_male_genes, min_female_genes,
                                             min_total_genes_present) {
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
  .getMatrix.matrix(counts, markers, reps, min_cells, min_library_size, min_male_genes,
                     min_female_genes, min_total_genes_present)
}

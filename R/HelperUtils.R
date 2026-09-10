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
                            min_x_regions_detected, min_y_regions_detected) {
  agg <- stats::aggregate(n_frags ~ class, data = counts, FUN = sum)
  get_class <- function(cls) {
    v <- agg$n_frags[agg$class == cls]
    if (length(v) == 0) 0 else v
  }

  y_signal <- get_class("y")
  x_signal <- get_class("x")
  total_signal <- sum(counts$n_frags[!is.na(counts$class)])

  n_x_regions_detected <- sum(counts$class == "x" & counts$n_frags > 0, na.rm = TRUE)
  n_y_regions_detected <- sum(counts$class == "y" & counts$n_frags > 0, na.rm = TRUE)

  evidence_ok <- total_signal >= min_total_signal &
    n_x_regions_detected >= min_x_regions_detected &
    n_y_regions_detected >= min_y_regions_detected

  tibble::tibble(
    sample = sample_name,
    y_signal = y_signal,
    x_signal = x_signal,
    total_signal = total_signal,
    n_x_regions_detected = n_x_regions_detected,
    n_y_regions_detected = n_y_regions_detected,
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

.summariseRNA <- function(pb_counts, library_size, markers, n_nuclei_vec = NULL,
                           min_nuclei = 10, min_y_genes = 2, min_x_genes = 1) {
  # CPM without a library-size *factor* adjustment is just arithmetic --
  # count / total_count * 1e6 -- so no edgeR dependency needed here.
  cpm_mat <- sweep(pb_counts, 2, library_size, "/") * 1e6

  y_genes <- intersect(markers$gene[markers$class == "y"], rownames(cpm_mat))
  x_genes <- intersect(markers$gene[markers$class == "x"], rownames(cpm_mat))

  y_mat <- cpm_mat[y_genes, , drop = FALSE]
  x_mat <- cpm_mat[x_genes, , drop = FALSE]

  n_y_present <- if (nrow(y_mat) == 0) rep(0L, ncol(cpm_mat)) else colSums(y_mat > 0, na.rm = TRUE)
  n_x_present <- if (nrow(x_mat) == 0) rep(0L, ncol(cpm_mat)) else colSums(x_mat > 0, na.rm = TRUE)
  y_signal <- if (nrow(y_mat) == 0) rep(NA_real_, ncol(cpm_mat)) else colMeans(y_mat, na.rm = TRUE)
  x_signal <- if (nrow(x_mat) == 0) rep(NA_real_, ncol(cpm_mat)) else colMeans(x_mat, na.rm = TRUE)

  if (is.null(n_nuclei_vec)) n_nuclei_vec <- rep(NA_integer_, ncol(cpm_mat))

  evidence_ok <- n_y_present >= min_y_genes &
    n_x_present >= min_x_genes &
    (is.na(n_nuclei_vec) | n_nuclei_vec >= min_nuclei)

  tibble::tibble(
    sample = colnames(cpm_mat),
    y_signal = y_signal,
    x_signal = x_signal,
    n_nuclei = n_nuclei_vec,
    n_y_genes_present = n_y_present,
    n_x_genes_present = n_x_present,
    evidence_ok = evidence_ok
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
  n_per_rep <- as.integer(table(reps)[rep_levels])

  list(counts = pb_counts, library_size = library_size, n_nuclei_vec = n_per_rep)
}

.getMatrix <- function(object, markers, replicate_col = NULL, use_assay = NULL,
                        use_layer = NULL, min_nuclei = 10, min_y_genes = 2, min_x_genes = 1) {
  if (methods::is(object, "Seurat")) {
    .getMatrix.Seurat(object, markers, replicate_col, use_assay, use_layer,
                       min_nuclei, min_y_genes, min_x_genes)
  } else if (methods::is(object, "SingleCellExperiment")) {
    .getMatrix.SingleCellExperiment(object, markers, replicate_col, use_assay,
                                     min_nuclei, min_y_genes, min_x_genes)
  } else {
    .getMatrix.matrix(object, markers, replicate_col,
                       min_nuclei, min_y_genes, min_x_genes)
  }
}

.getMatrix.matrix <- function(object, markers, replicate_col,
                               min_nuclei, min_y_genes, min_x_genes) {
  pb <- .pseudobulkMatrix(object, replicate_col, markers$gene)
  .summariseRNA(pb$counts, pb$library_size, markers, n_nuclei_vec = pb$n_nuclei_vec,
                min_nuclei = min_nuclei, min_y_genes = min_y_genes,
                min_x_genes = min_x_genes)
}

.getMatrix.Seurat <- function(object, markers, replicate_col, use_assay, use_layer,
                               min_nuclei, min_y_genes, min_x_genes) {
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
  .getMatrix.matrix(counts, markers, reps, min_nuclei, min_y_genes, min_x_genes)
}

.getMatrix.SingleCellExperiment <- function(object, markers, replicate_col, use_assay,
                                             min_nuclei, min_y_genes, min_x_genes) {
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
  .getMatrix.matrix(counts, markers, reps, min_nuclei, min_y_genes, min_x_genes)
}

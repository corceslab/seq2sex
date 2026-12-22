# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

# ATAC signal summary ---------------------------
#
# Every ATAC route builds a marker region x replicate count matrix (rows in
# the order of markers) and summarises it here. A region is detected when its
# count is above zero.

.summariseATACCounts <- function(pb,
                                 markers,
                                 replicate_names,
                                 min_marker_reads_per_replicate) {
  pb <- as.matrix(pb)
  if (ncol(pb) == 0) pb <- matrix(0, nrow(markers), length(replicate_names))
  cls <- markers$class
  male <- !is.na(cls) & cls == "male"
  female <- !is.na(cls) & cls == "female"
  male_signal <- colSums(pb[male, , drop = FALSE])
  female_signal <- colSums(pb[female, , drop = FALSE])
  marker_reads <- colSums(pb[!is.na(cls), , drop = FALSE])
  n_female_regions_detected <- as.integer(colSums(pb[female, , drop = FALSE] > 0))
  n_male_regions_detected <- as.integer(colSums(pb[male, , drop = FALSE] > 0))
  n_total_regions_detected <- n_female_regions_detected + n_male_regions_detected

  tibble::tibble(
    replicate = as.character(replicate_names),
    male_signal = unname(male_signal),
    female_signal = unname(female_signal),
    marker_reads = unname(marker_reads),
    n_female_regions_detected = n_female_regions_detected,
    n_male_regions_detected = n_male_regions_detected,
    n_total_regions_detected = n_total_regions_detected,
    evidence_ok = unname(marker_reads >= min_marker_reads_per_replicate & marker_reads > 0)
  )
}

# One replicate from a per-region table (chrom, start, end, class, n_frags)
.summariseATAC <- function(counts,
                           replicate_name,
                           min_marker_reads_per_replicate) {
  .summariseATACCounts(matrix(as.numeric(counts$n_frags), ncol = 1), counts, replicate_name, min_marker_reads_per_replicate)
}

# Region x cell counts -> region x replicate counts. reps: the replicate of
# each column; levels: the replicates, in output order.
.pseudobulkRegions <- function(mat, reps, levels = unique(reps)) {
  ind <- Matrix::sparseMatrix(i = seq_along(reps), j = match(reps, levels), x = 1,
                              dims = c(length(reps), length(levels)))
  as.matrix(mat %*% ind)
}

# Overlap pairs (marker row index, replicate) -> region x replicate counts.
# n: the count of each pair (default 1).
.regionCountsFromHits <- function(region, replicate, levels, n_regions, n = rep(1, length(region))) {
  keep <- !is.na(region) & !is.na(replicate) & replicate %in% levels
  out <- matrix(0, n_regions, length(levels))
  if (any(keep)) {
    m <- Matrix::sparseMatrix(i = region[keep], j = match(replicate[keep], levels), x = n[keep],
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
# an infinite ratio and an "M" call. It is also FALSE below min_marker_reads_per_replicate
# reads on chrX and chrY together (an almost empty file).

.summariseWGS <- function(idx,
                          markers,
                          replicate_name,
                          bam_file = replicate_name,
                          min_marker_reads_per_replicate = 500) {
  # "chrX" in the markers also matches "X" in the file, and the other way round
  markers <- as.data.frame(markers)
  markers$chrom <- .matchChromNames(markers$chrom, idx$chrom)
  merged <- merge(markers[!is.na(markers$chrom), , drop = FALSE], idx, by = "chrom")
  if (nrow(merged) == 0) {
    stop("None of the marker chromosomes were found in the header of ", bam_file,
         ". Check that the file was aligned to a genome of the species given, with the sex ",
         "chromosomes included.", call. = FALSE)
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
    marker_reads = sum(merged$n_mapped),
    evidence_ok = female_signal > 0 & sum(merged$n_mapped) >= min_marker_reads_per_replicate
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
                          min_marker_reads_per_replicate = 20,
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
  
  # Reads on the marker genes. With one class absent, a replicate of the
  # absent sex has almost none (a female without XIST in the gene models
  # shows no Y genes), so the minimum is not applied; predictSex() checks
  # depth instead (.singleMarkerClassDepthGate()).
  marker_reads <- colSums(pb_counts[c(male_genes, female_genes), , drop = FALSE])
  evidence_ok <- if (male_absent || female_absent) rep(TRUE, ncol(cpm_mat))
                 else marker_reads >= min_marker_reads_per_replicate & marker_reads > 0
  
  tibble::tibble(
    replicate = colnames(cpm_mat),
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
  # Columns (cells) without a replicate label are left out
  if (anyNA(replicate_labels)) {
    keep <- which(!is.na(replicate_labels))
    if (length(keep) == 0) stop("Every replicate label is NA.", call. = FALSE)
    message(ncol(counts) - length(keep), " of ", ncol(counts), " columns (cells or replicates) have no ",
            "replicate label (NA) and are left out.")
    counts <- counts[, keep, drop = FALSE]
    replicate_labels <- replicate_labels[keep]
    if (!is.null(n_cells)) n_cells <- n_cells[keep]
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
    as.numeric(table(reps)[rep_levels])
  } else {
    # columns are already pseudobulks: sum their cell counts per replicate
    # (NA, i.e. a bulk column, makes the replicate NA)
    as.numeric(tapply(n_cells, reps, function(x) if (anyNA(x)) NA_real_ else sum(x))[rep_levels])
  }
  
  list(counts = pb_counts, library_size = library_size, n_cells = n_cells_out,
       case_matches = case_matches)
}

# RNA input -> pseudobulk ---------------------------
#
# The step shared by extractRNA(), getMarkerCPM() and plotMarkerGenes(): any
# supported RNA input (a path, Seurat, SingleCellExperiment,
# SummarizedExperiment, MarchR project or matrix) becomes a marker x
# replicate pseudobulk. Returns the .pseudobulkMatrix() list plus
# markers (with any aliases added) and cell_replicates (the
# replicate of each column; NULL for a MarchR project), used to reduce
# per-cell values such as reported_sex to one per replicate.
#
# Bulk inputs (count files and SummarizedExperiment objects that are not a
# SingleCellExperiment) get n_cells NA (no cell count).

.rnaPseudobulk <- function(object,
                           markers,
                           replicate_labels = NULL,
                           use_assay = NULL,
                           use_layer = NULL) {
  if (inherits(object, "MarchRProject")) {
    .warnIfUnused(use_layer, "use_layer", "for a MarchR project")
    return(.pseudobulkMarchR(object, markers, replicate_labels, use_assay))
  }
  bulk <- FALSE
  if (is.character(object) && length(object) == 1) {
    rd <- .readRNAFile(object)
    if (is.null(replicate_labels)) {
      replicate_labels <- rd$replicate_labels
    } else if (length(replicate_labels) == 1) {
      if (rd$kind == "bulk" && ncol(rd$counts) > 1) {
        stop(object, " holds ", ncol(rd$counts), " replicates, so replicate_labels needs one value per replicate ",
             "(or none, to use the column names).", call. = FALSE)
      }
      replicate_labels <- rep(replicate_labels, ncol(rd$counts))
    }
    bulk <- rd$kind == "bulk"
    counts <- rd$counts
  } else if (methods::is(object, "Seurat")) {
    counts <- .seuratLayerCounts(object, use_assay, use_layer)
    replicate_labels <- .metadataLabels(object, replicate_labels)
  } else if (methods::is(object, "SummarizedExperiment")) {
    .warnIfUnused(use_layer, "use_layer", "for a SingleCellExperiment or SummarizedExperiment (use use_assay)")
    counts <- .summarizedExperimentCounts(object, use_assay)
    # A SummarizedExperiment that is not a SingleCellExperiment holds bulk
    # data: one replicate per column unless told otherwise
    bulk <- !methods::is(object, "SingleCellExperiment")
    if (is.null(replicate_labels) && bulk) replicate_labels <- colnames(object)
    replicate_labels <- .metadataLabels(object, replicate_labels)
  } else {
    .warnIfUnused(use_assay, "use_assay", "for a matrix")
    .warnIfUnused(use_layer, "use_layer", "for a matrix")
    counts <- object
  }

  n_cells <- if (bulk) rep(NA_real_, ncol(counts)) else NULL

  pb <- .pseudobulkMatrix(counts, replicate_labels, markers$gene, n_cells = n_cells,
                          aliases = markers[["aliases"]])
  # Every replicate is a single column: the input is already one column per
  # replicate (a bulk matrix or a pseudobulk built outside seq2sex), so the
  # number of cells behind each replicate is not known
  if (!bulk && length(pb$n_cells) > 0 && all(pb$n_cells %in% 1)) {
    message("Each replicate is a single column of the input, so the columns are taken to be replicates ",
            "already (not cells) and n_cells is NA.")
    pb$n_cells <- rep(NA_real_, length(pb$n_cells))
  }
  c(pb, list(markers = markers, cell_replicates = replicate_labels))
}

# replicate_labels as a metadata column name, or a vector. A single name
# that is not a column is an error (rather than a label for every cell),
# unless the object has one column.
.metadataLabels <- function(object, labels) {
  if (is.character(labels) && length(labels) == 1 && ncol(object) > 1 && !.hasMetadataColumn(object, labels)) {
    stop("replicate_labels = \"", labels, "\" is not a column of the cell metadata. Give a column name, ",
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
# extractRNA()'s work: pseudobulk any RNA input, then summarise it

.getMatrix <- function(object, 
                       markers, 
                       replicate_labels = NULL, 
                       use_assay = NULL,
                       use_layer = NULL, 
                       min_marker_reads_per_replicate = 20) {
  pb <- .rnaPseudobulk(object, markers, replicate_labels, use_assay, use_layer)
  .summariseRNA(pb$counts, pb$library_size, pb$markers, n_cells_vec = pb$n_cells,
                min_marker_reads_per_replicate = min_marker_reads_per_replicate,
                case_matches = pb$case_matches)
}

# MarchR project: the RNA counts of each dataset (BPCells matrices, genes x
# cells, rows named by gene ID) are pseudobulked by replicate, then summed
# across datasets. Default replicate: the dataset. Gene symbols from the
# feature metadata, where present, are added to the marker aliases.
.pseudobulkMarchR <- function(object, markers, replicate_labels, use_assay) {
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
  list(counts = counts, library_size = library_size, n_cells = unname(n_cells), case_matches = character(0),
       markers = markers, cell_replicates = NULL)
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
                        "\nIf you encounter a bug please report : https://github.com/corceslab/seq2sex/issues")
}


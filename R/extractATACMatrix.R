#' Extract ATAC signal from a peak or tile count matrix
#'
#' Sums the counts of the matrix features (peaks or genome tiles) that
#' overlap the male and female marker regions, and returns one pseudobulk row
#' per replicate in the same form as `extractATAC()`. Use it when only a count
#' matrix is available, without fragment files.
#'
#' @param object the counts, features (peaks or tiles) x cells or samples, as
#'   one of:
#'   \itemize{
#'     \item a path: a Cell Ranger ATAC or ARC matrix folder
#'     (`filtered_peak_bc_matrix`, or a folder holding it), `.h5` file or
#'     `.mtx`/`.mtx.gz` file (with its features or `peaks.bed` file and
#'     barcodes file next to it); an AnnData `.h5ad` file (e.g. a SnapATAC
#'     cell x bin matrix); or a table with one feature per row and one column
#'     per cell (`.tsv`, `.csv`, gzipped or not, e.g. a UCSC Cell Browser
#'     `exprMatrix.tsv.gz`);
#'     \item a `matrix`, `dgCMatrix` or BPCells `IterableMatrix`;
#'     \item a `SummarizedExperiment` (e.g. from `ArchR::getMatrixFromProject()`)
#'     or `SingleCellExperiment`;
#'     \item a Seurat object (e.g. a Signac object without fragment files).
#'   }
#'   Features are read from the region names (`chr1-1000-1500`,
#'   `chr1:1000-1500`, `chr1_1000_1500`) or, for a `SummarizedExperiment`,
#'   from its row ranges.
#' @param markers a markers tibble from `getSexMarkers(assay = "ATAC", ...)`,
#'   with columns `chrom`, `start`, `end`, `class`. The genome build must
#'   match the one the matrix features use.
#' @param replicate_labels which replicate each cell (column) belongs to: a
#'   cell metadata column name (object metadata, or `cell_metadata` for a
#'   path), or a vector with one value per column. Default `NULL`: for a path,
#'   one replicate named after the file or folder; for a Seurat object or
#'   `SingleCellExperiment`, one replicate for all cells (`"all_cells"`); for
#'   a plain matrix or other `SummarizedExperiment`, one replicate per column.
#' @param reported_sex optional reported sex, given like `replicate_labels`,
#'   reduced to one value per replicate and returned as a `reported_sex`
#'   column.
#' @param cell_metadata for a path only: optional data frame with one row per
#'   cell, holding the columns named by `barcode_labels`, `replicate_labels`
#'   and `reported_sex`.
#' @param barcode_labels with `cell_metadata`: the column holding the cell
#'   barcodes, matched to the matrix column names. Default: the row names of
#'   `cell_metadata`.
#' @param use_assay for a Seurat object or `SummarizedExperiment`: the assay
#'   to read (default: the active assay, or `"counts"`, or the first one). For
#'   an `.h5ad` file: a layer name (default: `X`).
#' @param min_total_signal,min_markers_in_replicate as in `extractATAC()`.
#'
#' @return a tibble with one row per replicate, with the columns of
#'   `extractATAC()`.
#'
#' @details
#' **What is counted.** For each marker region, the counts of every feature
#' that overlaps it are added up; a wide peak or tile also takes in signal
#' next to the region. So the signal is on a different scale from fragment
#' counts: peak matrices from Signac count fragments, ArchR peak matrices
#' count insertions (about two per fragment), and tile matrices are often
#' binary (a cell has signal in a tile or not), so their signal is the number
#' of cells. `predictSex()` therefore sets the thresholds from the data where
#' it can, and warns when it has to use the default thresholds.
#'
#' **Tile matrices with filtered tiles.** Some pipelines remove the tiles with
#' the highest coverage, treating them as artifacts. In female samples these
#' include the most female-specific tiles (the XIST promoter and parts of
#' FIRRE), so the female signal of such a matrix is low and can even be higher
#' in males than in females. The male signal (chrY) is not affected, so the
#' calls still separate the sexes, mainly on the male signal. If the
#' `female_signal` of known female samples is unexpectedly low, check whether
#' the tiles holding the female regions are missing from the matrix.
#'
#' **Matrices without chrY.** Some pipelines remove chrY, so the male signal
#' cannot be measured. For human and mouse data with the markers from
#' `getSexMarkers()`, a peak matrix without chrY features is then called from
#' the female regions alone (the XIST/Xist promoter and FIRRE/Firre). Their
#' counts depend on depth, so they are scaled to the counts on a whole
#' reference chromosome (human chr21, mouse chr19): `female_signal` is the
#' female-region count per million reference counts, and `male_signal` is 0.
#' Two columns are added: `female_counts` (the raw count) and
#' `reference_counts` (the reference chromosome count), and
#' `absent_marker_class` is `"male"`. A replicate with fewer than 50,000
#' reference counts is `"insufficient_evidence"`. `predictSex()` then uses its
#' own cutoffs (see `male_threshold` there). This is not done for tile
#' matrices, where the female regions do not separate the sexes well, for
#' other species, or with your own markers.
#'
#' **Checks.** It stops when the features are not genomic regions (e.g. a
#' gene activity matrix), when the matrix has no features on the chromosome
#' of one marker class and no call from chrX alone is possible (see above),
#' and when the values are not whole numbers (normalized data; give the raw
#' counts).
#'
#' Only the rows that overlap a marker region are read into memory, so large
#' files are read in one pass without loading the whole matrix.
#'
#' @examples
#' \dontrun{
#' markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")
#' extractATACMatrix("sample1/outs/filtered_peak_bc_matrix.h5", markers)
#' extractATACMatrix(peak_matrix_se, markers, replicate_labels = "donor")
#' }
#'
#' @export
extractATACMatrix <- function(object,
                              markers,
                              replicate_labels = NULL,
                              reported_sex = NULL,
                              cell_metadata = NULL,
                              barcode_labels = NULL,
                              use_assay = NULL,
                              min_total_signal = 50,
                              min_markers_in_replicate = 1) {
  # The reference chromosome is read too, for a call from chrX alone when the
  # matrix has no chrY features
  read_markers <- .withChrXOnlyReference(markers)
  if (is.character(object)) {
    if (length(object) != 1) stop("Give one matrix file or folder at a time.", call. = FALSE)
    rd <- .readATACMatrixFile(object, read_markers, use_assay)
    name <- .sampleNameFromPath(object)
    meta <- .matrixCellMetadata(rd$cells, cell_metadata, barcode_labels)
    if (is.null(cell_metadata)) {
      for (x in list(replicate_labels, reported_sex)) {
        if (is.character(x) && length(x) == 1 && length(rd$cells) != 1) {
          stop("A column name was given for replicate_labels or reported_sex, but no cell_metadata.",
               call. = FALSE)
        }
      }
    }
    default <- rep(name, length(rd$cells))
  } else {
    rd <- .readATACMatrixObject(object, read_markers, use_assay)
    meta <- rd$meta
    default <- if (methods::is(object, "Seurat") || methods::is(object, "SingleCellExperiment")) {
      rep("all_cells", length(rd$cells))
    } else {
      rd$cells
    }
  }
  chrX_only <- .checkMatrixFeatures(rd, read_markers)
  cells <- .cellTable(rd$cells, meta, replicate_labels, reported_sex, default)
  keep <- match(cells$cell, rd$cells)
  region_counts <- rd$A %*% rd$counts[, keep, drop = FALSE]
  is_ref <- read_markers$class == "reference"
  result <- if (chrX_only) {
    .summariseChrXOnly(region_counts, read_markers, cells$replicate)
  } else {
    .summariseRegionCounts(region_counts[!is_ref, , drop = FALSE], read_markers[!is_ref, , drop = FALSE],
                           cells$replicate, min_total_signal, min_markers_in_replicate)
  }
  if ("reported_sex" %in% names(cells)) {
    result$reported_sex <- .collapsePerCellToReplicate(cells$reported_sex, cells$replicate, result$replicate)
  }
  result
}

# Matrix paths: everything extractATAC() reads that is not a fragment file or
# BAM: folders, .h5, .h5ad, .mtx, and tables whose first line is not a
# fragment (chrom, start, end, barcode)
.isATACMatrixPath <- function(path) {
  if (length(path) != 1 || !is.character(path)) return(FALSE)
  if (dir.exists(path)) return(TRUE)
  if (grepl("\\.(h5|h5ad|mtx|mtx\\.gz)$", path, ignore.case = TRUE)) return(TRUE)
  if (!grepl("\\.(tsv|csv|txt)(\\.b?gz)?$", path, ignore.case = TRUE) || !file.exists(path)) return(FALSE)
  first <- tryCatch(readLines(path, n = 5, warn = FALSE), error = function(e) character(0))
  first <- first[!startsWith(first, "#")]
  if (length(first) == 0) return(FALSE)
  !grepl("^[^\t]+\t[0-9]+\t[0-9]+\t[^\t]+", first[1])
}

# Feature coordinates ---------------------------

.plainChrom <- function(x) toupper(sub("^chr", "", as.character(x), ignore.case = TRUE))

# "chr1-100-200", "chr1:100-200", "chr1_100_200", also after "gene|" or
# before ",annotation"
.parseFeatureCoords <- function(x) {
  x <- sub("^.*\\|", "", as.character(x))
  x <- sub("[,[:space:]].*$", "", gsub('"', "", x))
  m <- regmatches(x, regexec("^(.+?)[:_-]([0-9]+)[-_]([0-9]+)$", x, perl = TRUE))
  ok <- lengths(m) == 4
  get <- function(k) vapply(m, function(v) if (length(v) == 4) v[k] else NA_character_, character(1))
  data.frame(chrom = ifelse(ok, .plainChrom(get(2)), NA_character_),
             start = suppressWarnings(as.numeric(get(3))), end = suppressWarnings(as.numeric(get(4))),
             stringsAsFactors = FALSE)
}

# Features overlapping any marker region (logical, one per feature)
.overlapsMarkers <- function(coords, markers) {
  keep <- logical(nrow(coords))
  mchrom <- .plainChrom(markers$chrom)
  for (ch in unique(mchrom)) {
    on <- which(coords$chrom == ch)
    if (!length(on)) next
    for (i in which(mchrom == ch)) {
      keep[on] <- keep[on] | (coords$start[on] <= markers$end[i] & coords$end[on] >= markers$start[i])
    }
  }
  keep
}

# Marker region x kept feature indicator (sparse)
.markerFeatureMatrix <- function(coords, markers) {
  mchrom <- .plainChrom(markers$chrom)
  ij <- lapply(seq_len(nrow(markers)), function(i) {
    j <- which(coords$chrom == mchrom[i] & coords$start <= markers$end[i] & coords$end >= markers$start[i])
    if (length(j)) cbind(i, j) else NULL
  })
  ij <- do.call(rbind, ij)
  if (is.null(ij)) ij <- matrix(integer(0), 0, 2)
  Matrix::sparseMatrix(i = ij[, 1], j = ij[, 2], x = 1, dims = c(nrow(markers), nrow(coords)))
}

# What a reader returns: the kept features (coords, counts: kept features x
# cells, sparse), the cell names, and facts about all features for the checks
.matrixResult <- function(coords_all, keep, counts, cells, markers, meta = NULL) {
  coords <- coords_all[keep, , drop = FALSE]
  ref <- markers[markers$class == "reference", , drop = FALSE]
  tiles <- if (nrow(ref)) .looksLikeTiles(coords[.overlapsMarkers(coords, ref), , drop = FALSE]) else NA
  list(coords = coords, counts = counts, cells = cells, meta = meta, tiles = tiles,
       A = .markerFeatureMatrix(coords, markers),
       n_features = nrow(coords_all), n_parsed = sum(!is.na(coords_all$chrom)),
       chroms = unique(stats::na.omit(coords_all$chrom)),
       example = "")
}

.checkMatrixFeatures <- function(rd, markers) {
  if (rd$n_features == 0) stop("The matrix has no features.", call. = FALSE)
  if (rd$n_parsed < 0.5 * rd$n_features) {
    stop("The matrix features are not genomic regions (", rd$n_parsed, " of ", rd$n_features,
         " parse as chrom-start-end", if (nzchar(rd$example)) paste0("; e.g. '", rd$example, "'"),
         "). A peak or tile matrix is needed; a gene activity matrix cannot be used here.", call. = FALSE)
  }
  chrX_only <- FALSE
  for (cl in c("female", "male")) {
    chr <- unique(.plainChrom(markers$chrom[markers$class == cl]))
    if (length(chr) && !any(chr %in% rd$chroms)) {
      ref <- markers[markers$class == "reference", , drop = FALSE]
      if (cl == "male" && nrow(ref) && .plainChrom(ref$chrom[1]) %in% rd$chroms && !isTRUE(rd$tiles)) {
        chrX_only <- TRUE
        next
      }
      why <- if (cl != "male") "" else if (isTRUE(rd$tiles)) {
        paste0(" (chrY is often removed during processing). A call from chrX alone is only possible from a ",
               "peak matrix, not a tile matrix")
      } else if (nrow(ref)) {
        " (chrY is often removed during processing)"
      } else {
        paste0(" (chrY is often removed during processing). A call from chrX alone is only possible for ",
               "human or mouse data with the shipped markers")
      }
      stop("The matrix has no features on chr", paste(chr, collapse = "/chr"), ", so the ", cl,
           " marker signal cannot be measured", why, ". Sex cannot be called from this matrix.", call. = FALSE)
    }
  }
  v <- if (methods::is(rd$counts, "sparseMatrix")) rd$counts@x else as.numeric(rd$counts)
  v <- v[v != 0 & !is.na(v)]
  if (length(v) && mean(abs(v - round(v)) < 1e-6) < 0.95) {
    stop("The matrix values are not whole numbers, so they look normalized. Give the raw counts.",
         call. = FALSE)
  }
  chrX_only
}

# Call from chrX alone ---------------------------
#
# A matrix without chrY features cannot give a male signal. For human and
# mouse data with the shipped markers, sex is then called from the female
# regions alone (XIST/Xist promoter, FIRRE/Firre), scaled to the counts on a
# whole small autosome (human chr21, mouse chr19): female_signal =
# female-region counts per million reference counts. Peak matrices: human
# females about 20x males (524 donors with reported sex); mouse 2,000 vs 70
# (one kidney dataset, 2 F / 3 M samples), so the mouse cutoffs are set wide.
# Tile matrices do not separate this way and are refused.
#   min_reference_counts: fewer reference counts -> insufficient_evidence
#   male_below / female_from: default cutoffs on female_signal
#   min_female_centre, offset: two-group calibration (ThresholdUtils.R)
.CHRX_ONLY <- list(
  human = list(reference = "chr21", min_reference_counts = 50000, male_below = 1500, female_from = 5500,
               min_female_centre = 3000, offset = 100),
  mouse = list(reference = "chr19", min_reference_counts = 50000, male_below = 200, female_from = 1000,
               min_female_centre = 500, offset = 10)
)

# Species whose reference chromosome is in the markers (from getSexMarkers())
.chrXOnlySpecies <- function(markers) {
  ref <- .plainChrom(markers$chrom[markers$class == "reference"][1])
  hit <- names(.CHRX_ONLY)[vapply(.CHRX_ONLY, function(p) .plainChrom(p$reference) == ref, logical(1))]
  if (!is.null(attr(markers, "species")) && attr(markers, "species") %in% hit) attr(markers, "species") else hit[1]
}

# Adds a "reference" row (the whole reference chromosome) to the shipped
# markers of a supported species; other markers are returned unchanged
.withChrXOnlyReference <- function(markers) {
  species <- attr(markers, "species")
  chrom <- if (!is.null(species) && species %in% names(.CHRX_ONLY)) .CHRX_ONLY[[species]]$reference else NULL
  if (is.null(chrom) || "reference" %in% markers$class) return(markers)
  ref <- markers[1, , drop = FALSE]
  ref[1, ] <- NA
  ref$chrom <- chrom; ref$start <- 0; ref$end <- 1e10; ref$class <- "reference"
  out <- rbind(markers, ref)
  attr(out, "species") <- species
  out
}

# One row per replicate, in the form of .summariseATAC(), with the male
# class marked absent and female_signal scaled to the reference chromosome
.summariseChrXOnly <- function(mat, markers, reps) {
  levels <- unique(reps)
  ind <- Matrix::sparseMatrix(i = seq_along(reps), j = match(reps, levels), x = 1,
                              dims = c(length(reps), length(levels)))
  pb <- as.matrix(mat %*% ind)
  fem <- markers$class == "female"
  female_counts <- colSums(pb[fem, , drop = FALSE])
  reference_counts <- pb[markers$class == "reference", ]
  n_female <- colSums(pb[fem, , drop = FALSE] > 0)
  tibble::tibble(
    replicate = levels,
    male_signal = 0,
    female_signal = ifelse(reference_counts > 0, 1e6 * female_counts / reference_counts, NA_real_),
    total_signal = female_counts,
    n_female_regions_detected = as.integer(n_female),
    n_male_regions_detected = 0L,
    n_total_regions_detected = as.integer(n_female),
    female_counts = female_counts,
    reference_counts = reference_counts,
    evidence_ok = reference_counts >= .CHRX_ONLY[[.chrXOnlySpecies(markers)]]$min_reference_counts,
    absent_marker_class = "male"
  )
}

# Genome tiles: features laid on a grid, so the gaps between consecutive
# starts are whole multiples of one step. Peaks, even fixed-width ones, are not.
.looksLikeTiles <- function(coords) {
  if (is.null(coords) || nrow(coords) < 20) return(FALSE)
  st <- sort(unique(coords$start))
  gaps <- diff(st)
  if (length(gaps) < 10) return(FALSE)
  tab <- table(gaps)
  step <- as.numeric(names(tab)[which.max(tab)])
  step > 0 && mean(gaps %% step == 0) > 0.9
}

# In-memory objects ---------------------------

.readATACMatrixObject <- function(object, markers, use_assay) {
  meta <- NULL
  coords_all <- NULL
  if (methods::is(object, "Seurat")) {
    assay <- .seuratMatrixAssay(object, use_assay)
    counts <- SeuratObject::GetAssayData(object, assay = assay, layer = "counts")
    meta <- object[[]]
  } else if (methods::is(object, "SummarizedExperiment")) {
    an <- SummarizedExperiment::assayNames(object)
    a <- if (!is.null(use_assay)) use_assay else if ("counts" %in% an) "counts" else if (length(an)) an[1] else 1
    counts <- SummarizedExperiment::assay(object, a, withDimnames = TRUE)
    meta <- as.data.frame(SummarizedExperiment::colData(object))
    coords_all <- .coordsFromRowData(object)
  } else if (is.matrix(object) || methods::is(object, "Matrix") || methods::is(object, "IterableMatrix")) {
    counts <- object
  } else {
    stop("object must be a path, a matrix, a SummarizedExperiment or a Seurat object.", call. = FALSE)
  }
  if (is.null(coords_all)) {
    if (is.null(rownames(counts))) stop("The matrix has no row names to read regions from.", call. = FALSE)
    coords_all <- .parseFeatureCoords(rownames(counts))
  }
  cells <- colnames(counts)
  if (is.null(cells)) cells <- as.character(seq_len(ncol(counts)))
  keep <- .overlapsMarkers(coords_all, markers)
  sub <- counts[which(keep), , drop = FALSE]
  sub <- if (is.matrix(sub)) Matrix::Matrix(sub, sparse = TRUE) else methods::as(sub, "dgCMatrix")
  rd <- .matrixResult(coords_all, keep, sub, cells, markers, meta)
  rd$example <- if (!is.null(rownames(counts))) rownames(counts)[1] else ""
  rd
}

# Seurat assay for the matrix: use_assay, else a ChromatinAssay, else the
# active assay
.seuratMatrixAssay <- function(object, use_assay) {
  if (!is.null(use_assay)) return(use_assay)
  assays <- names(object@assays)
  chrom <- assays[vapply(assays, function(a) methods::is(object[[a]], "ChromatinAssay"), logical(1))]
  default <- SeuratObject::DefaultAssay(object)
  if (default %in% chrom || length(chrom) == 0) default else chrom[1]
}

# A Signac object with fragment files attached is read from its fragments;
# otherwise from its peak matrix
.seuratHasFragments <- function(object, use_assay) {
  if (!requireNamespace("Signac", quietly = TRUE)) return(FALSE)
  assay <- .seuratMatrixAssay(object, use_assay)
  methods::is(object[[assay]], "ChromatinAssay") && length(Signac::Fragments(object[[assay]])) > 0
}

# Regions of a SummarizedExperiment: row ranges, or chrom/start/end columns
# of the row data (ArchR tile matrices: seqnames and start), or NULL to fall
# back to the row names
.coordsFromRowData <- function(object) {
  if (methods::is(object, "RangedSummarizedExperiment")) {
    rr <- SummarizedExperiment::rowRanges(object)
    if (methods::is(rr, "GRanges") && length(rr) == nrow(object) &&
        any(nzchar(as.character(GenomicRanges::seqnames(rr))))) {
      return(data.frame(chrom = .plainChrom(GenomicRanges::seqnames(rr)), start = GenomicRanges::start(rr),
                        end = GenomicRanges::end(rr), stringsAsFactors = FALSE))
    }
  }
  rd <- as.data.frame(SummarizedExperiment::rowData(object))
  chrom_col <- intersect(c("chrom", "seqnames", "chr", "chromosome"), names(rd))
  if (length(chrom_col) && "start" %in% names(rd)) {
    start <- as.numeric(rd$start)
    end <- if ("end" %in% names(rd)) as.numeric(rd$end) else {
      step <- stats::median(diff(start)[diff(start) > 0])
      start + step - 1
    }
    return(data.frame(chrom = .plainChrom(rd[[chrom_col[1]]]), start = start, end = end, stringsAsFactors = FALSE))
  }
  NULL
}

# Cell metadata for a matrix file, one row per matrix column
.matrixCellMetadata <- function(cells, cell_metadata, barcode_labels) {
  if (is.null(cell_metadata)) return(data.frame(row.names = seq_along(cells)))
  cell_metadata <- as.data.frame(cell_metadata)
  bc <- if (is.null(barcode_labels)) rownames(cell_metadata) else if (length(barcode_labels) == 1 &&
                                                                       barcode_labels %in% names(cell_metadata)) {
    as.character(cell_metadata[[barcode_labels]])
  } else {
    stop("barcode_labels must be a column of cell_metadata (or NULL to use its row names).", call. = FALSE)
  }
  row <- match(cells, bc)
  if (all(is.na(row))) {
    stop("None of the matrix cell barcodes (e.g. '", cells[1], "') match the barcodes in cell_metadata (e.g. '",
         bc[1], "').", call. = FALSE)
  }
  out <- cell_metadata[row, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Files ---------------------------

.readATACMatrixFile <- function(path, markers, use_assay = NULL) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  if (dir.exists(path)) return(.readATACMtx(.findMtxInFolder(path), markers))
  if (grepl("\\.h5ad$", path, ignore.case = TRUE)) return(.readATACH5ad(path, markers, use_assay))
  if (grepl("\\.h5$", path, ignore.case = TRUE)) return(.readATACH5(path, markers))
  if (grepl("\\.mtx(\\.gz)?$", path, ignore.case = TRUE)) return(.readATACMtx(path, markers))
  .readATACDense(path, markers)
}

.findMtxInFolder <- function(path) {
  subs <- c("filtered_peak_bc_matrix", "raw_peak_bc_matrix")
  for (d in c(path, file.path(path, subs), file.path(path, "outs", subs))) {
    hit <- .findFirst(d, c("matrix.mtx.gz", "matrix.mtx"))
    if (nzchar(hit)) return(hit)
  }
  stop("No matrix.mtx found in ", path, " (or its filtered_peak_bc_matrix folder).", call. = FALSE)
}

# The features and barcodes files next to a .mtx file, with the same prefix
# (counts_matrix.mtx -> counts_features.tsv) or without one
.mtxCompanion <- function(mtx, what) {
  dir <- dirname(mtx)
  prefix <- sub("[._]?(matrix|data)$", "", sub("\\.mtx(\\.gz)?$", "", basename(mtx), ignore.case = TRUE),
                ignore.case = TRUE)
  names <- if (what == "features") c("features", "peaks", "genes", "regions") else "barcodes"
  files <- list.files(dir)
  for (pre in unique(c(if (nzchar(prefix)) prefix, ""))) {
    pat <- paste0("^", gsub("([.])", "\\\\\\1", pre), "[._]?(", paste(names, collapse = "|"),
                  ")\\.(tsv|csv|txt|bed)(\\.gz)?$")
    hit <- grep(pat, files, value = TRUE, ignore.case = TRUE)
    if (length(hit)) return(file.path(dir, hit[1]))
  }
  ""
}

# Features file: BED-like (chrom, start, end) or one region name per line
# (first column; Cell Ranger: id, name, "Peaks")
.readFeatureFile <- function(path) {
  sep <- if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
  d <- utils::read.table(path, sep = sep, header = FALSE, quote = "\"", comment.char = "",
                         colClasses = "character", fill = TRUE)
  num <- function(x) !is.na(suppressWarnings(as.numeric(x)))
  if (ncol(d) >= 3 && mean(num(d[[2]])) > 0.9 && mean(num(d[[3]])) > 0.9) {
    coords <- data.frame(chrom = .plainChrom(d[[1]]), start = as.numeric(d[[2]]), end = as.numeric(d[[3]]),
                         stringsAsFactors = FALSE)
    return(list(coords = coords, names = paste0(d[[1]], ":", d[[2]], "-", d[[3]]),
                types = NULL))
  }
  list(coords = .parseFeatureCoords(d[[1]]), names = d[[1]],
       types = if (ncol(d) >= 3) d[[3]] else NULL)
}

.readATACMtx <- function(mtx, markers) {
  feat_file <- .mtxCompanion(mtx, "features")
  if (!nzchar(feat_file)) stop("No features (or peaks.bed) file found next to ", mtx, ".", call. = FALSE)
  feat <- .readFeatureFile(feat_file)
  bc_file <- .mtxCompanion(mtx, "barcodes")
  con <- if (grepl("\\.gz$", mtx)) gzfile(mtx, "r") else file(mtx, "r")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1)
  pattern <- grepl("pattern", header, ignore.case = TRUE)
  repeat {
    l <- readLines(con, n = 1)
    if (!startsWith(l, "%")) break
  }
  dims <- as.numeric(strsplit(trimws(l), "[[:space:]]+")[[1]])
  n_feat <- length(feat$names)
  # 10x: features x cells; some tools write cells x features
  by_row <- dims[1] == n_feat
  if (!by_row && dims[2] != n_feat) {
    stop("The matrix (", dims[1], " x ", dims[2], ") does not match its ", n_feat, " features in ", feat_file, ".",
         call. = FALSE)
  }
  n_cells <- if (by_row) dims[2] else dims[1]
  keep <- .overlapsMarkers(feat$coords, markers)
  if (!is.null(feat$types) && any(feat$types == "Peaks")) keep <- keep & feat$types == "Peaks"
  kept_idx <- which(keep)
  new_row <- integer(n_feat); new_row[kept_idx] <- seq_along(kept_idx)
  what <- if (pattern) list(0L, 0L) else list(0L, 0L, 0)
  ii <- jj <- integer(0); xx <- numeric(0)
  repeat {
    chunk <- scan(con, what = what, nmax = 5e6, quiet = TRUE)
    if (length(chunk[[1]]) == 0) break
    f <- if (by_row) chunk[[1]] else chunk[[2]]
    cidx <- if (by_row) chunk[[2]] else chunk[[1]]
    hit <- new_row[f] > 0
    ii <- c(ii, new_row[f[hit]]); jj <- c(jj, cidx[hit])
    xx <- c(xx, if (pattern) rep(1, sum(hit)) else chunk[[3]][hit])
  }
  counts <- Matrix::sparseMatrix(i = ii, j = jj, x = xx, dims = c(length(kept_idx), n_cells))
  cells <- if (nzchar(bc_file)) utils::read.table(bc_file, header = FALSE, sep = "\t", quote = "",
                                                   colClasses = "character", comment.char = "")[[1]]
           else paste0("cell_", seq_len(n_cells))
  if (length(cells) != n_cells) cells <- paste0("cell_", seq_len(n_cells))
  rd <- .matrixResult(feat$coords, keep, counts, cells, markers)
  rd$example <- feat$names[1]
  rd
}

# Table with one feature per row: first column the region, then one column
# per cell, header = cell names. Read in chunks, keeping marker rows only.
.readATACDense <- function(path, markers) {
  sep <- if (grepl("\\.csv(\\.b?gz)?$", path, ignore.case = TRUE)) "," else "\t"
  con <- if (grepl("\\.b?gz$", path)) gzfile(path, "r") else file(path, "r")
  on.exit(close(con), add = TRUE)
  header <- gsub('"', "", strsplit(readLines(con, n = 1), sep, fixed = TRUE)[[1]])
  n_total <- 0; n_parsed <- 0; chroms <- character(0); example <- ""
  kept_coords <- list(); kept_rows <- list()
  n_cells <- length(header) - 1
  # Reference-chromosome rows (call from chrX alone) are summed as they are
  # read, so they are not all held in memory
  ref <- markers[markers$class == "reference", , drop = FALSE]
  regions <- markers[markers$class != "reference", , drop = FALSE]
  ref_sum <- numeric(n_cells); ref_coords <- list()
  parse_rows <- function(rows) {
    t(vapply(strsplit(rows, sep, fixed = TRUE), function(v) suppressWarnings(as.numeric(v[-1])), numeric(n_cells)))
  }
  repeat {
    lines <- readLines(con, n = 20000)
    if (length(lines) == 0) break
    first <- sub(paste0(sep, ".*$"), "", lines)
    if (!nzchar(example)) example <- gsub('"', "", first[1])
    co <- .parseFeatureCoords(first)
    n_total <- n_total + length(lines)
    n_parsed <- n_parsed + sum(!is.na(co$chrom))
    chroms <- union(chroms, unique(stats::na.omit(co$chrom)))
    k <- .overlapsMarkers(co, regions)
    if (any(k)) {
      kept_coords[[length(kept_coords) + 1]] <- co[k, , drop = FALSE]
      kept_rows[[length(kept_rows) + 1]] <- lines[k]
    }
    if (nrow(ref)) {
      kr <- .overlapsMarkers(co, ref) & !k
      if (any(kr)) {
        v <- parse_rows(lines[kr])
        if (n_cells == 1) v <- matrix(v, ncol = 1)
        ref_sum <- ref_sum + colSums(v, na.rm = TRUE)
        ref_coords[[length(ref_coords) + 1]] <- co[kr, , drop = FALSE]
      }
    }
  }
  coords <- do.call(rbind, kept_coords)
  if (is.null(coords)) coords <- data.frame(chrom = character(0), start = numeric(0), end = numeric(0))
  rows <- unlist(kept_rows)
  vals <- if (length(rows)) parse_rows(rows) else matrix(numeric(0), 0, n_cells)
  if (n_cells == 1) vals <- matrix(vals, ncol = 1)
  ref_coords <- do.call(rbind, ref_coords)
  tiles <- if (nrow(ref)) .looksLikeTiles(ref_coords) else NA
  if (!is.null(ref_coords)) {
    # One row holding the reference-chromosome sum
    coords <- rbind(coords, data.frame(chrom = ref_coords$chrom[1], start = min(ref_coords$start),
                                       end = max(ref_coords$end), stringsAsFactors = FALSE))
    vals <- rbind(vals, ref_sum)
  }
  counts <- Matrix::Matrix(vals, sparse = TRUE)
  # Each row counts once: marker rows for the marker regions, the summed row
  # for the reference
  A <- .markerFeatureMatrix(coords, markers)
  if (!is.null(ref_coords) && nrow(ref)) {
    n <- nrow(coords)
    A[markers$class == "reference", ] <- 0
    A[markers$class != "reference", n] <- 0
    A[which(markers$class == "reference"), n] <- 1
  }
  rd <- list(coords = coords, counts = counts, cells = header[-1], meta = NULL, A = A,
             n_features = n_total, n_parsed = n_parsed, chroms = chroms, example = example, tiles = tiles)
  rd
}

# HDF5 ---------------------------

.requireHdf5r <- function(what) {
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("Package 'hdf5r' is required to read ", what, ". Install it with install.packages(\"hdf5r\").",
         call. = FALSE)
  }
}

# Entries of a compressed sparse matrix (data / indices / indptr) whose minor
# index is one of `wanted` (0-based). Returns major (1-based), minor (0-based)
# and value, reading the indices in blocks.
.sparseH5Select <- function(g, wanted, block = 5e7) {
  indptr <- as.numeric(g[["indptr"]][])
  nnz <- indptr[length(indptr)]
  ind <- g[["indices"]]; dat <- g[["data"]]
  major <- integer(0); minor <- integer(0); val <- numeric(0)
  start <- 1
  while (start <= nnz) {
    end <- min(nnz, start + block - 1)
    idx <- ind[start:end]
    hit <- which(idx %in% wanted)
    if (length(hit)) {
      pos <- start + hit - 1
      major <- c(major, findInterval(pos - 1, indptr))
      minor <- c(minor, idx[hit])
      val <- c(val, as.numeric(dat[pos]))
    }
    start <- end + 1
  }
  list(major = major, minor = minor, val = val)
}

# Cell Ranger ATAC / ARC .h5: features x cells (CSC), peaks only
.readATACH5 <- function(path, markers) {
  .requireHdf5r("a Cell Ranger .h5 file")
  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  g <- h5[[if (h5$exists("matrix")) "matrix" else h5$ls()$name[1]]]
  f <- g[["features"]]
  ids <- f[["id"]][]
  types <- if (f$exists("feature_type")) f[["feature_type"]][] else NULL
  coords <- .parseFeatureCoords(ids)
  keep <- .overlapsMarkers(coords, markers)
  if (!is.null(types) && any(types == "Peaks")) {
    coords[types != "Peaks", ] <- NA
    keep <- keep & types == "Peaks"
  }
  shape <- g[["shape"]][]
  kept_idx <- which(keep)
  s <- .sparseH5Select(g, kept_idx - 1)
  counts <- Matrix::sparseMatrix(i = match(s$minor + 1, kept_idx), j = s$major, x = s$val,
                                 dims = c(length(kept_idx), shape[2]))
  rd <- .matrixResult(coords, keep, counts, g[["barcodes"]][], markers)
  rd$example <- ids[1]
  rd
}

# AnnData .h5ad: cells x features (CSR or CSC, or dense)
.readATACH5ad <- function(path, markers, layer = NULL) {
  .requireHdf5r("an .h5ad file")
  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  col <- function(grp, nm) {
    x <- grp[[nm]]
    if (inherits(x, "H5Group")) as.character(x[["categories"]][][x[["codes"]][] + 1]) else x[]
  }
  index_of <- function(grp) {
    if (!inherits(grp, "H5Group")) stop("This .h5ad file uses an old AnnData layout that cannot be read; ",
                                        "save it again with a recent anndata.", call. = FALSE)
    nm <- if (grp$attr_exists("_index")) hdf5r::h5attr(grp, "_index") else "_index"
    if (grp$exists(nm)) col(grp, nm) else if (grp$exists("index")) col(grp, "index") else NULL
  }
  var <- h5[["var"]]
  features <- index_of(var)
  cells <- if (h5$exists("obs")) index_of(h5[["obs"]]) else NULL
  chrom_col <- intersect(c("chrom", "chr", "seqnames", "chromosome"), names(var))
  coords <- if (length(chrom_col) && all(c("start", "end") %in% names(var))) {
    data.frame(chrom = .plainChrom(col(var, chrom_col[1])), start = as.numeric(col(var, "start")),
               end = as.numeric(col(var, "end")), stringsAsFactors = FALSE)
  } else .parseFeatureCoords(features)
  keep <- .overlapsMarkers(coords, markers)
  kept_idx <- which(keep)
  xpath <- if (is.null(layer)) "X" else paste0("layers/", layer)
  if (!h5$exists(xpath)) stop("No '", xpath, "' in ", path, ".", call. = FALSE)
  x <- h5[[xpath]]
  n_feat <- nrow(coords)
  if (is.null(cells)) {
    n <- if (inherits(x, "H5Group")) {
      if (x$attr_exists("shape")) hdf5r::h5attr(x, "shape")[1] else length(x[["indptr"]][]) - 1
    } else setdiff(x$dims, n_feat)[1]
    cells <- paste0("cell_", seq_len(n))
  }
  n_cells <- length(cells)
  counts <- if (inherits(x, "H5Group")) {
    enc <- if (x$attr_exists("encoding-type")) hdf5r::h5attr(x, "encoding-type")
           else if (x$attr_exists("h5sparse_format")) paste0(hdf5r::h5attr(x, "h5sparse_format"), "_matrix") else "csr_matrix"
    if (enc == "csr_matrix") {
      # rows = cells, indices = features
      s <- .sparseH5Select(x, kept_idx - 1)
      Matrix::sparseMatrix(i = match(s$minor + 1, kept_idx), j = s$major, x = s$val,
                           dims = c(length(kept_idx), n_cells))
    } else {
      # CSC: one slice of indptr per feature
      indptr <- as.numeric(x[["indptr"]][])
      parts <- lapply(seq_along(kept_idx), function(k) {
        j <- kept_idx[k]; a <- indptr[j] + 1; b <- indptr[j + 1]
        if (b < a) return(NULL)
        cbind(k, x[["indices"]][a:b] + 1, as.numeric(x[["data"]][a:b]))
      })
      p <- do.call(rbind, parts)
      if (is.null(p)) p <- matrix(numeric(0), 0, 3)
      Matrix::sparseMatrix(i = p[, 1], j = p[, 2], x = p[, 3], dims = c(length(kept_idx), n_cells))
    }
  } else {
    d <- x$dims
    full <- x[, ]
    if (d[1] == n_cells && d[2] == n_feat) full <- t(full)
    Matrix::Matrix(full[kept_idx, , drop = FALSE], sparse = TRUE)
  }
  rd <- .matrixResult(coords, keep, counts, cells, markers)
  rd$example <- features[1]
  rd
}

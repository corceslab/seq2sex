#' Extract ATAC signal from a Signac, ArchR, MarchR or BPCells object
#'
#' Counts fragments in the male and female marker regions for the cells of a
#' Signac object (a Seurat object with a `ChromatinAssay`), an ArchR or
#' MarchR project, or a BPCells fragments object, and returns one pseudobulk
#' row per sample in the same form as `extractATAC()`.
#'
#' @param object one of: a Seurat object with a Signac `ChromatinAssay`
#'   whose fragment files are attached (`Signac::Fragments()`); an
#'   `ArchRProject`; a `MarchRProject`; or a BPCells fragments object
#'   (`IterableFragments`, e.g. from `BPCells::open_fragments_dir()`).
#' @param markers a markers tibble from `getSexMarkers(assay = "ATAC", ...)`,
#'   with columns `chrom`, `start`, `end`, `class`.
#' @param sample_labels which sample each cell belongs to: a cell
#'   metadata column name, or a vector with one value per cell. Default
#'   `NULL`: for Signac, one sample per fragment file, named after the
#'   file or its folder; for ArchR, the `Sample` column (one sample per
#'   Arrow file); for MarchR, one sample per dataset; for a BPCells
#'   fragments object, one sample for all cells. For MarchR, give a column
#'   name; for a BPCells fragments object, a vector with one value per cell in
#'   the order of `BPCells::cellNames()`.
#' @param reported_sex optional reported sex: a cell metadata column name or
#'   a vector with one value per cell, reduced to one value per sample and
#'   returned as a `reported_sex` column.
#' @param use_assay for Signac: the `ChromatinAssay` to read. Default `NULL`
#'   uses the default assay if it is a `ChromatinAssay`, otherwise the first
#'   one. For MarchR: the fragments name (default: the first fragments of
#'   each dataset).
#' @param min_marker_reads_per_sample as in `extractATAC()`: fragments in the marker
#'   regions needed for a call (default 50).
#'
#' @return a tibble with one row per sample, with the columns of
#'   `extractATAC()`, including `autosomal_reference_counts` (the fragments on
#'   human chr21 or mouse chr19 from the same cells, for the built-in markers;
#'   `NA` when the fragments have no such chromosome).
#'
#' @details
#' **Signac.** The fragment files must still be at the paths stored in the
#' object, with their tabix index (`.tbi`). They are read with the
#' Rsamtools package (installed with Signac), so `bedtools` and `tabix` are
#' not needed. Only the object's cells are counted, so cells removed during
#' quality control are left out. A fragment object made without a cell list
#' is read with the object's cell names as the barcodes in the file.
#'
#' **ArchR.** Fragments are read from the project's Arrow files with
#' `ArchR::getFragmentsFromProject()`, so the ArchR package must be
#' installed and the Arrow files must be at the paths stored in the project.
#'
#' **MarchR and BPCells.** Fragments are counted with
#' `BPCells::peak_matrix()` (a fragment counts for a region when it overlaps
#' it), so the BPCells package must be installed, and the MarchR package for
#' a MarchR project. MarchR cell metadata is matched to the fragments by cell
#' barcode within each dataset; cells without metadata (e.g. removed during
#' quality control) are left out.
#'
#' Marker chromosome names (`"chrX"`) also match `"X"` in the data.
#'
#' @examples
#' \dontrun{
#' markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")
#' extractATACObject(signac_object, markers, sample_labels = "donor")
#' extractATACObject(archr_project, markers)
#' extractATACObject(marchr_project, markers, sample_labels = "donor")
#' frags <- BPCells::open_fragments_dir("fragments_dir")
#' extractATACObject(frags, markers, sample_labels = donor_of_each_cell)
#' }
#'
#' @export
extractATACObject <- function(object,
                              markers,
                              sample_labels = NULL,
                              reported_sex = NULL,
                              use_assay = NULL,
                              min_marker_reads_per_sample = 50) {
  .checkMinMarkerReads(min_marker_reads_per_sample)
  if (.isMatrixLike(object) ||
      (methods::is(object, "Seurat") && !.seuratHasFragments(object, use_assay))) {
    if (methods::is(object, "Seurat")) {
      message(format(Sys.time(), "%Y-%m-%d %X"), " : No fragment files attached to the object: reading its ",
              "count matrix instead (see ?extractATACMatrix).")
    }
    return(extractATACMatrix(object, markers, sample_labels = sample_labels, reported_sex = reported_sex,
                             use_assay = use_assay, min_marker_reads_per_sample = min_marker_reads_per_sample))
  }
  if (methods::is(object, "IterableFragments") || inherits(object, "MarchRProject")) {
    return(.extractATACBPCells(object, markers, sample_labels, reported_sex, use_assay,
                               min_marker_reads_per_sample))
  }
  ref_chrom <- .autosomalReferenceChrom(markers)
  if (methods::is(object, "ArchRProject")) {
    cells <- .archrCellTable(object, sample_labels, reported_sex)
    hits <- .archrHits(object, markers, cells$cell)
    cell_ref <- if (!is.null(ref_chrom)) .archrReferenceCounts(object, ref_chrom, cells$cell)
  } else if (methods::is(object, "Seurat")) {
    sig <- .signacFragments(object, use_assay)
    cells <- .signacCellTable(object, sig, sample_labels, reported_sex)
    hits <- .signacHits(sig, markers, cells$cell)
    cell_ref <- if (!is.null(ref_chrom)) .signacReferenceCounts(sig, ref_chrom, cells$cell)
  } else {
    stop("object must be a Seurat object with a Signac ChromatinAssay, an ArchRProject, a MarchRProject or a ",
         "BPCells fragments object.", call. = FALSE)
  }

  sample_levels <- unique(cells$sample)
  pb <- .regionCountsFromHits(hits$region, cells$sample[match(hits$cell, cells$cell)], sample_levels,
                              nrow(markers))
  result <- .summariseATACCounts(pb, markers, sample_levels, min_marker_reads_per_sample)
  if (!is.null(ref_chrom)) {
    ref <- .sumBySample(cell_ref[cells$cell], cells$sample, sample_levels)
    result <- tibble::add_column(result, autosomal_reference_counts = ref, .before = "evidence_ok")
  }
  if ("reported_sex" %in% names(cells)) {
    result$reported_sex <- .collapsePerCellToSample(cells$reported_sex, cells$sample, result$sample)
  }
  result
}

# Per-cell table for every ATAC route ---------------------------
#
# Returns cell, sample and, if given, reported_sex (all character), with
# the cells that have no sample left out.
#   - from_cell_metadata = TRUE: meta is the user's cell_metadata, one row per
#     cell. The cell barcodes come from barcode_labels (default: the
#     "barcode" column, else the row names); labels left NULL fall back to the
#     "sample" and "reported_sex" columns; vectors have one value per row.
#   - from_cell_metadata = FALSE: meta is the object's own metadata, one row
#     per cell in the order of `cells`; vectors have one value per cell.
# default_samples is used when no sample labels are found (NULL: they
# are required); a single value applies to every cell.
.atacCellTable <- function(cells, meta, sample_labels, reported_sex, default_samples = NULL,
                           barcode_labels = NULL, from_cell_metadata = FALSE) {
  if (from_cell_metadata) {
    meta <- as.data.frame(meta)
    use_row_names <- is.null(barcode_labels) && !"barcode" %in% names(meta) && .row_names_info(meta) > 0
    cells <- if (use_row_names) rownames(meta) else {
      .resolveCellMetadataColumn(meta, barcode_labels, "barcode", "barcode_labels", required = TRUE)
    }
    reps <- .resolveCellMetadataColumn(meta, sample_labels, "sample", "sample_labels",
                                       required = is.null(default_samples))
    rs <- .resolveCellMetadataColumn(meta, reported_sex, "reported_sex", "reported_sex", required = FALSE)
    if (anyDuplicated(stats::na.omit(cells))) {
      stop("barcode values must be unique: each barcode should identify one cell.", call. = FALSE)
    }
  } else {
    resolve <- function(x, what) {
      if (is.null(x)) return(NULL)
      if (is.character(x) && length(x) == 1 && x %in% names(meta)) return(meta[[x]])
      if (length(x) != length(cells)) {
        stop(what, " must be a cell metadata column name or a vector with one value per cell (",
             length(cells), " cells), got length ", length(x), ".", call. = FALSE)
      }
      x
    }
    reps <- resolve(sample_labels, "sample_labels")
    rs <- resolve(reported_sex, "reported_sex")
  }
  if (is.null(reps)) reps <- rep_len(as.character(default_samples), length(cells))
  out <- data.frame(cell = as.character(cells), sample = as.character(reps), stringsAsFactors = FALSE)
  if (!is.null(rs)) out$reported_sex <- as.character(rs)
  out[!is.na(out$cell) & !is.na(out$sample), , drop = FALSE]
}

# Signac ---------------------------

.signacFragments <- function(object, use_assay) {
  for (p in c("Signac", "Rsamtools")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("Package '", p, "' is required to read a Signac object.", call. = FALSE)
    }
  }
  assays <- names(object@assays)
  chrom_assays <- assays[vapply(assays, function(a) methods::is(object[[a]], "ChromatinAssay"), logical(1))]
  if (is.null(use_assay)) {
    default <- SeuratObject::DefaultAssay(object)
    use_assay <- if (default %in% chrom_assays) default else chrom_assays[1]
  }
  if (length(chrom_assays) == 0 || is.na(use_assay) || !use_assay %in% chrom_assays) {
    stop("No Signac ChromatinAssay found in the object", if (!is.null(use_assay) && !is.na(use_assay))
      paste0(" under the name '", use_assay, "'"), ".", call. = FALSE)
  }
  frags <- Signac::Fragments(object[[use_assay]])
  if (length(frags) == 0) {
    stop("The ChromatinAssay '", use_assay, "' has no fragment files attached. Add them with ",
         "Signac::CreateFragmentObject() and Signac::Fragments(), or give the fragment files to ",
         "predictSex() with cell_metadata.", call. = FALSE)
  }
  lapply(frags, function(f) {
    path <- Signac::GetFragmentData(f, slot = "path")
    if (!file.exists(path)) stop("Fragment file not found: ", path, call. = FALSE)
    if (!file.exists(paste0(path, ".tbi"))) stop("No tabix index (.tbi) for ", path, call. = FALSE)
    # cells: names are the object's cell names, values the barcodes in the
    # file. A fragment object made without a cell list holds the object's
    # cells under their own names.
    cells <- Signac::GetFragmentData(f, slot = "cells")
    if (is.null(cells)) cells <- stats::setNames(colnames(object), colnames(object))
    list(path = path, cells = cells)
  })
}

.signacCellTable <- function(object, sig, sample_labels, reported_sex) {
  cell_names <- colnames(object)
  # default: one sample per fragment file
  file_of_cell <- rep(NA_character_, length(cell_names))
  for (s in sig) {
    nm <- .sampleNameFromPath(s$path)
    file_of_cell[cell_names %in% names(s$cells)] <- nm
  }
  .atacCellTable(cell_names, object[[]], sample_labels, reported_sex, file_of_cell)
}

# Fragment-region overlaps from each fragment file: object cell name and
# region (the marker row)
.signacHits <- function(sig, markers, keep_cells) {
  hits <- lapply(sig, function(s) {
    tbx <- Rsamtools::TabixFile(s$path)
    file_chroms <- Rsamtools::seqnamesTabix(tbx)
    chrom <- .matchChromNames(markers$chrom, file_chroms)
    ok <- !is.na(chrom)
    if (!any(ok)) {
      stop("None of the marker chromosomes were found in ", s$path,
           ". Check that genome_build matches the genome the data were aligned to.", call. = FALSE)
    }
    gr <- GenomicRanges::GRanges(chrom[ok], IRanges::IRanges(markers$start[ok] + 1, markers$end[ok]))
    lines <- Rsamtools::scanTabix(tbx, param = gr)
    cell_of_barcode <- stats::setNames(names(s$cells), unname(s$cells))
    rows <- lapply(seq_along(lines), function(i) {
      if (length(lines[[i]]) == 0) return(NULL)
      barcode <- vapply(strsplit(lines[[i]], "\t", fixed = TRUE), `[`, character(1), 4)
      cell <- unname(cell_of_barcode[barcode])
      data.frame(cell = cell, region = which(ok)[i], stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  })
  hits <- do.call(rbind, hits)
  if (is.null(hits)) hits <- data.frame(cell = character(0), region = integer(0))
  hits[!is.na(hits$cell) & hits$cell %in% keep_cells, , drop = FALSE]
}

# ArchR ---------------------------

.archrCellTable <- function(object, sample_labels, reported_sex) {
  meta <- as.data.frame(object@cellColData)
  cell_names <- rownames(meta)
  if (is.null(sample_labels)) sample_labels <- "Sample"
  .atacCellTable(cell_names, meta, sample_labels, reported_sex)
}

.archrHits <- function(object, markers, keep_cells) {
  archr <- "ArchR" # not on CRAN or Bioconductor, so not listed in DESCRIPTION
  if (!requireNamespace(archr, quietly = TRUE)) {
    stop("Package 'ArchR' is required to read an ArchR project (https://www.archrproject.com).", call. = FALSE)
  }
  get_frags <- getExportedValue(archr, "getFragmentsFromProject")
  # The marker chromosomes in the project's naming ("chrX" or "X")
  chrom <- .archrChromNames(object, markers$chrom)
  ok <- !is.na(chrom)
  if (!any(ok)) {
    stop("None of the marker chromosomes (", paste(unique(markers$chrom), collapse = ", "),
         ") were found in the ArchR project. Check that genome_build matches the genome the data were ",
         "aligned to.", call. = FALSE)
  }
  regions <- GenomicRanges::GRanges(chrom[ok], IRanges::IRanges(markers$start[ok] + 1, markers$end[ok]))
  frags <- get_frags(ArchRProj = object, subsetBy = regions, cellNames = keep_cells)
  frags <- frags[vapply(frags, length, integer(1)) > 0]
  if (length(frags) == 0) {
    return(data.frame(cell = character(0), region = integer(0)))
  }
  .hitsFromFragments(unlist(methods::as(frags, "GRangesList"), use.names = FALSE), markers)
}

# Chromosome names as written in an ArchR project ("chrX" or "X"), NA for
# chromosomes not in it. The project's chromosomes come from its genome
# annotation; if they cannot be read, the names are used as given.
.archrChromNames <- function(object, chrom) {
  sizes <- tryCatch(getExportedValue("ArchR", "getChromSizes")(object), error = function(e) NULL)
  project_chroms <- if (methods::is(sizes, "GRanges")) as.character(GenomicRanges::seqnames(sizes)) else NULL
  if (!length(project_chroms)) return(chrom)
  .matchChromNames(chrom, unique(project_chroms))
}

# Fragment GRanges (cell name in the RG column) x marker regions -> one row
# per overlap: cell and region (the marker row)
.hitsFromFragments <- function(frags, markers) {
  file_chroms <- as.character(unique(GenomicRanges::seqnames(frags)))
  chrom <- .matchChromNames(markers$chrom, file_chroms)
  ok <- !is.na(chrom)
  regions <- GenomicRanges::GRanges(chrom[ok], IRanges::IRanges(markers$start[ok] + 1, markers$end[ok]))
  ov <- GenomicRanges::findOverlaps(frags, regions, ignore.strand = TRUE)
  data.frame(cell = as.character(frags$RG[S4Vectors::queryHits(ov)]),
             region = which(ok)[S4Vectors::subjectHits(ov)], stringsAsFactors = FALSE)
}

# Autosomal reference counts for ATAC objects ---------------------------
#
# The fragments on a whole small autosome (human chr21, mouse chr19) of each
# cell, as for fragment files (see extractATAC()). Read in windows so that
# the whole chromosome is never held in memory at once; a fragment counts in
# the window that holds its start.

.REFERENCE_WINDOW <- 1e7      # bp read at a time
.REFERENCE_MAX_POS <- 3e8     # past the end of any reference chromosome

# The reference chromosome for the markers' species, or NULL
.autosomalReferenceChrom <- function(markers) {
  ref <- .withChrXOnlyReference(markers)
  if (!any(ref$class %in% "reference")) return(NULL)
  ref$chrom[ref$class %in% "reference"][1]
}

# Per-cell values -> per-sample sums (NA if any cell's value is NA)
.sumBySample <- function(values, reps, levels) {
  out <- tapply(as.numeric(values), factor(reps, levels = levels),
                function(x) if (anyNA(x)) NA_real_ else sum(x))
  out[is.na(names(out))] <- NA_real_
  unname(as.numeric(out[levels]))
}

# Signac: count the reference fragments of each cell in each fragment file.
# Cells of a file without the reference chromosome get NA.
.signacReferenceCounts <- function(sig, ref_chrom, keep_cells) {
  out <- stats::setNames(rep(0, length(keep_cells)), keep_cells)
  for (s in sig) {
    tbx <- Rsamtools::TabixFile(s$path)
    chrom <- .matchChromNames(ref_chrom, Rsamtools::seqnamesTabix(tbx))
    file_cells <- intersect(names(s$cells), keep_cells)
    if (is.na(chrom)) {
      out[file_cells] <- NA_real_
      next
    }
    cell_of_barcode <- stats::setNames(names(s$cells), unname(s$cells))
    counts <- .tabixWindowCounts(tbx, chrom, cell_of_barcode)
    hit <- intersect(names(counts), keep_cells)
    out[hit] <- out[hit] + counts[hit]
  }
  out
}

# Fragments per cell on one chromosome of a tabix-indexed fragment file
.tabixWindowCounts <- function(tbx, chrom, cell_of_barcode) {
  acc <- numeric(0)
  for (ws in seq(0, .REFERENCE_MAX_POS - .REFERENCE_WINDOW, by = .REFERENCE_WINDOW)) {
    gr <- GenomicRanges::GRanges(chrom, IRanges::IRanges(ws + 1, ws + .REFERENCE_WINDOW))
    lines <- Rsamtools::scanTabix(tbx, param = gr)[[1]]
    if (length(lines) == 0) next
    parts <- strsplit(lines, "\t", fixed = TRUE)
    start <- as.numeric(vapply(parts, `[`, character(1), 2))
    barcode <- vapply(parts, `[`, character(1), 4)[start >= ws]
    cell <- unname(cell_of_barcode[barcode])
    tab <- table(cell[!is.na(cell)])
    if (length(tab) == 0) next
    new <- setdiff(names(tab), names(acc))
    acc[new] <- 0
    acc[names(tab)] <- acc[names(tab)] + as.numeric(tab)
  }
  acc
}

# ArchR: the same, read from the Arrow files window by window. No fragments
# on the chromosome at all is taken to mean the chromosome is missing (NA).
.archrReferenceCounts <- function(object, ref_chrom, keep_cells) {
  get_frags <- getExportedValue("ArchR", "getFragmentsFromProject")
  ref_chrom <- .archrChromNames(object, ref_chrom)
  if (is.na(ref_chrom)) return(stats::setNames(rep(NA_real_, length(keep_cells)), keep_cells))
  read_window <- function(gr) {
    frags <- get_frags(ArchRProj = object, subsetBy = gr, cellNames = keep_cells)
    frags <- frags[vapply(frags, length, integer(1)) > 0]
    if (length(frags) == 0) return(NULL)
    unlist(methods::as(frags, "GRangesList"), use.names = FALSE)
  }
  .grangesWindowCounts(read_window, ref_chrom, keep_cells)
}

# Fragments per cell on one chromosome, from a function that returns the
# fragments (GRanges, cell name in RG) overlapping a window
.grangesWindowCounts <- function(read_window, chrom, keep_cells) {
  out <- stats::setNames(rep(0, length(keep_cells)), keep_cells)
  for (ws in seq(0, .REFERENCE_MAX_POS - .REFERENCE_WINDOW, by = .REFERENCE_WINDOW)) {
    frags <- read_window(GenomicRanges::GRanges(chrom, IRanges::IRanges(ws + 1, ws + .REFERENCE_WINDOW)))
    if (is.null(frags) || length(frags) == 0) next
    cell <- as.character(frags$RG[GenomicRanges::start(frags) >= ws + 1])
    tab <- table(cell[cell %in% keep_cells])
    out[names(tab)] <- out[names(tab)] + as.numeric(tab)
  }
  if (sum(out) == 0) out[] <- NA_real_
  out
}

# MarchR and BPCells ---------------------------

# Calls an exported MarchR function (MarchR is installed from GitHub, so it
# is not listed in DESCRIPTION)
.marchr <- function(fn, ...) {
  pkg <- "MarchR"
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package 'MarchR' is required to read a MarchR project (https://greenleaflab.github.io/MarchR/).",
         call. = FALSE)
  }
  getExportedValue(pkg, fn)(...)
}

.requireBPCells <- function() {
  if (!requireNamespace("BPCells", quietly = TRUE)) {
    stop("Package 'BPCells' is required to read BPCells or MarchR data (https://bnprks.github.io/BPCells/).",
         call. = FALSE)
  }
}

# Barcode without a "dataset#" prefix, to match cells across MarchR objects
.cellKey <- function(x) sub("^.*#", "", x)

# MarchR: one entry per dataset with its fragments and per-cell table
.marchrDatasets <- function(object, frags_name, sample_labels, reported_sex) {
  for (x in list(sample_labels, reported_sex)) {
    if (!is.null(x) && !(is.character(x) && length(x) == 1)) {
      stop("For a MarchR project, sample_labels and reported_sex must be cell metadata column names.",
           call. = FALSE)
    }
  }
  frag_names <- .marchr("get_fragment_names", object, as_list = TRUE)
  frag_names <- frag_names[vapply(frag_names, length, integer(1)) > 0]
  if (length(frag_names) == 0) stop("The MarchR project has no fragments.", call. = FALSE)
  lapply(names(frag_names), function(ds) {
    fname <- if (!is.null(frags_name)) frags_name else frag_names[[ds]][1]
    frags <- .marchr("get_fragments", object, dataset_name = ds, frags_name = fname)
    meta <- as.data.frame(.marchr("get_cell_metadata", object, dataset_names = ds))
    cells <- BPCells::cellNames(frags)
    row <- match(.cellKey(cells), .cellKey(rownames(meta)))
    col <- function(x) if (is.null(x)) NULL else {
      if (!x %in% names(meta)) stop("Column '", x, "' not found in the MarchR cell metadata.", call. = FALSE)
      as.character(meta[[x]][row])
    }
    reps <- col(sample_labels)
    if (is.null(reps)) reps <- rep(ds, length(cells))
    # cells without metadata (e.g. removed in quality control) are left out
    reps[is.na(row)] <- NA
    tab <- data.frame(cell = cells, sample = reps, stringsAsFactors = FALSE)
    rs <- col(reported_sex)
    if (!is.null(rs)) tab$reported_sex <- rs
    list(frags = frags, cells = tab)
  })
}

.extractATACBPCells <- function(object, markers, sample_labels, reported_sex, use_assay,
                                min_marker_reads_per_sample) {
  .requireBPCells()
  parts <- if (inherits(object, "MarchRProject")) {
    .marchrDatasets(object, use_assay, sample_labels, reported_sex)
  } else {
    cells <- BPCells::cellNames(object)
    list(list(frags = object,
              cells = .atacCellTable(cells, data.frame(row.names = cells), sample_labels, reported_sex,
                                     "all_cells")))
  }
  read_markers <- .withFragmentReference(markers)
  counts <- lapply(parts, function(p) {
    m <- .regionCountsBPCells(p$frags, read_markers)
    keep <- !is.na(p$cells$sample[match(colnames(m), p$cells$cell)])
    m[, keep, drop = FALSE]
  })
  cells <- do.call(rbind, lapply(parts, function(p) p$cells[!is.na(p$cells$sample), , drop = FALSE]))
  reps <- unlist(lapply(seq_along(parts), function(i) {
    p <- parts[[i]]
    p$cells$sample[match(colnames(counts[[i]]), p$cells$cell)]
  }))
  levels <- unique(reps)
  ref_found <- any(vapply(parts, function(p) {
    !is.na(.matchChromNames(read_markers$chrom[read_markers$class %in% "reference"][1], BPCells::chrNames(p$frags)))
  }, logical(1)))
  result <- .summariseWithReference(.pseudobulkRegions(do.call(cbind, counts), reps, levels), read_markers,
                                    levels, min_marker_reads_per_sample, reference_found = ref_found)
  if ("reported_sex" %in% names(cells)) {
    result$reported_sex <- .collapsePerCellToSample(cells$reported_sex, cells$sample, result$sample)
  }
  result
}

# Marker region x cell fragment counts (sparse), rows in markers order
.regionCountsBPCells <- function(frags, markers) {
  chrom <- .matchChromNames(markers$chrom, BPCells::chrNames(frags))
  ok <- which(!is.na(chrom))
  if (length(ok) == 0) {
    stop("None of the marker chromosomes were found in the fragments. Check that genome_build matches ",
         "the genome the data were aligned to.", call. = FALSE)
  }
  ranges <- data.frame(chr = chrom[ok], start = markers$start[ok], end = markers$end[ok])
  ord <- order(match(ranges$chr, BPCells::chrNames(frags)), ranges$start, ranges$end)
  pm <- BPCells::peak_matrix(frags, ranges[ord, ], mode = "overlaps", zero_based_coords = TRUE)
  pm <- methods::as(pm, "dgCMatrix")
  out <- Matrix::Matrix(0, nrow = nrow(markers), ncol = ncol(pm), sparse = TRUE,
                        dimnames = list(NULL, colnames(pm)))
  out[ok[ord], ] <- pm
  out
}


# Objects that extractATACObject() reads (count matrices go on to
# extractATACMatrix())
.isATACObject <- function(x) {
  methods::is(x, "Seurat") || methods::is(x, "ArchRProject") ||
    methods::is(x, "IterableFragments") || inherits(x, "MarchRProject") || .isMatrixLike(x)
}

.isMatrixLike <- function(x) {
  is.matrix(x) || methods::is(x, "Matrix") || methods::is(x, "IterableMatrix") ||
    methods::is(x, "SummarizedExperiment")
}

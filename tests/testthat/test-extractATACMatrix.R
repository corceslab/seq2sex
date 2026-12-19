# ATAC from peak or tile count matrices: in memory and in every file format.
# The reference is the same counts read from the sample fragment file with
# BPCells.

atac_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
atac_markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")

# Cells x features counts of the sample fragments in a set of features
# (the marker regions, plus filler features elsewhere so most rows are not
# markers)
sample_peak_matrix <- function() {
  fr <- read.delim(gzfile(file.path(atac_dir, "ATAC.fragments.tsv.bgz")), header = FALSE,
                   col.names = c("chr", "start", "end", "cell_id", "n"))
  meta <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  feats <- rbind(data.frame(chr = atac_markers$chrom, start = atac_markers$start, end = atac_markers$end),
                 data.frame(chr = c("chr1", "chr2", "chrX", "chrY"), start = c(1e6, 2e6, 1e6, 5e6),
                            end = c(1e6, 2e6, 1e6, 5e6) + 500))
  cells <- meta$barcode
  m <- matrix(0, nrow(feats), length(cells), dimnames = list(paste0(feats$chr, "-", feats$start, "-", feats$end), cells))
  for (i in seq_len(nrow(feats))) {
    hit <- fr$chr == feats$chr[i] & fr$start < feats$end[i] & fr$end > feats$start[i]
    tab <- table(factor(fr$cell_id[hit], levels = cells))
    m[i, ] <- as.numeric(tab)
  }
  list(counts = Matrix::Matrix(m, sparse = TRUE), feats = feats, meta = meta)
}

ref_signal <- function(pm) {
  # one region per marker: counts equal the fragments overlapping each marker
  extractATACMatrix(pm$counts, atac_markers, replicate_labels = pm$meta$replicate)
}

test_that("a peak matrix gives the fragment counts of the marker regions", {
  skip_if_not_installed("BPCells")
  pm <- sample_peak_matrix()
  sig <- ref_signal(pm)
  fr <- read.delim(gzfile(file.path(atac_dir, "ATAC.fragments.tsv.bgz")), header = FALSE,
                   col.names = c("chr", "start", "end", "cell_id", "n"))
  frags <- BPCells::convert_to_fragments(fr[, 1:4], zero_based_coords = TRUE)
  cells <- BPCells::cellNames(frags)
  bp <- extractATACObject(frags, atac_markers,
                          replicate_labels = pm$meta$replicate[match(cells, pm$meta$barcode)])
  bp <- bp[match(sig$replicate, bp$replicate), ]
  expect_equal(sig$male_signal, bp$male_signal)
  expect_equal(sig$female_signal, bp$female_signal)
})

test_that("region names in several styles, and row ranges, are read", {
  pm <- sample_peak_matrix()
  ref <- ref_signal(pm)
  for (style in c(":", "_")) {
    m <- pm$counts
    rownames(m) <- if (style == ":") paste0(pm$feats$chr, ":", pm$feats$start, "-", pm$feats$end)
                   else paste0(pm$feats$chr, "_", pm$feats$start, "_", pm$feats$end)
    expect_equal(extractATACMatrix(m, atac_markers, replicate_labels = pm$meta$replicate), ref)
  }
  # chromosome names without "chr"
  m <- pm$counts
  rownames(m) <- sub("^chr", "", rownames(m))
  expect_equal(extractATACMatrix(m, atac_markers, replicate_labels = pm$meta$replicate), ref)

  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("GenomicRanges")
  m <- pm$counts
  rownames(m) <- paste0("peak", seq_len(nrow(m)))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(PeakMatrix = m),
    rowRanges = GenomicRanges::GRanges(pm$feats$chr, IRanges::IRanges(pm$feats$start, pm$feats$end)),
    colData = S4Vectors::DataFrame(donor = pm$meta$replicate, sex = pm$meta$reported_sex))
  sig <- extractATACObject(se, atac_markers, replicate_labels = "donor", reported_sex = "sex")
  expect_equal(sig[, names(ref)], ref)
  expect_true("reported_sex" %in% names(sig))
})

test_that("a Seurat object without fragment files is read from its counts", {
  skip_if_not_installed("SeuratObject")
  pm <- sample_peak_matrix()
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(
    pm$counts, assay = "peaks", meta.data = data.frame(donor = pm$meta$replicate, row.names = pm$meta$barcode)))
  expect_message(sig <- extractATACObject(obj, atac_markers, replicate_labels = "donor"), "count matrix")
  expect_equal(sig$male_signal, ref_signal(pm)$male_signal[match(sig$replicate, ref_signal(pm)$replicate)])
})

new_dir <- function() {
  d <- tempfile("atac_matrix_"); dir.create(d); d
}

# Writes the sample peak matrix in each file format into a folder
write_formats <- function(pm, dir) {
  m <- pm$counts
  ids <- paste0(pm$feats$chr, ":", pm$feats$start, "-", pm$feats$end)
  # Cell Ranger ATAC folder: features with a type column, gzipped
  cr <- file.path(dir, "s1", "outs", "filtered_peak_bc_matrix"); dir.create(cr, recursive = TRUE)
  Matrix::writeMM(methods::as(m, "CsparseMatrix"), file.path(cr, "matrix.mtx"))
  R.utils_gzip <- function(f) { con <- gzfile(paste0(f, ".gz"), "w"); writeLines(readLines(f), con); close(con); unlink(f) }
  R.utils_gzip(file.path(cr, "matrix.mtx"))
  writeLines(paste(ids, ids, "Peaks", sep = "\t"), gzfile(file.path(cr, "features.tsv.gz")))
  writeLines(colnames(m), gzfile(file.path(cr, "barcodes.tsv.gz")))
  # Prefixed triplet with a peaks.bed-style features file, cells x features orientation
  tr <- file.path(dir, "s2"); dir.create(tr)
  Matrix::writeMM(Matrix::t(methods::as(m, "CsparseMatrix")), file.path(tr, "counts_matrix.mtx"))
  write.table(format(pm$feats, scientific = FALSE, trim = TRUE), file.path(tr, "counts_features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = FALSE)
  writeLines(colnames(m), file.path(tr, "counts_barcodes.tsv"))
  # Dense table (UCSC Cell Browser style), gzipped
  con <- gzfile(file.path(dir, "exprMatrix.tsv.gz"), "w")
  writeLines(paste(c("gene", colnames(m)), collapse = "\t"), con)
  dm <- as.matrix(m)
  writeLines(paste(paste0(pm$feats$chr, "-", pm$feats$start, "-", pm$feats$end),
                   apply(dm, 1, paste, collapse = "\t"), sep = "\t"), con)
  close(con)
  if (requireNamespace("hdf5r", quietly = TRUE)) {
    cs <- methods::as(m, "CsparseMatrix")
    # Cell Ranger .h5 (features x cells, CSC)
    h <- hdf5r::H5File$new(file.path(dir, "filtered_peak_bc_matrix.h5"), mode = "w")
    g <- h$create_group("matrix")
    g[["data"]] <- as.integer(cs@x); g[["indices"]] <- cs@i; g[["indptr"]] <- cs@p
    g[["shape"]] <- dim(cs); g[["barcodes"]] <- colnames(m)
    f <- g$create_group("features"); f[["id"]] <- ids; f[["name"]] <- ids
    f[["feature_type"]] <- rep("Peaks", length(ids))
    h$close_all()
    # AnnData, cells x features: CSR (= the CSC of features x cells)
    for (enc in c("csr_matrix", "csc_matrix")) {
      h <- hdf5r::H5File$new(file.path(dir, paste0(enc, ".h5ad")), mode = "w")
      v <- h$create_group("var"); v[["_index"]] <- ids; hdf5r::h5attr(v, "_index") <- "_index"
      o <- h$create_group("obs"); o[["_index"]] <- colnames(m); hdf5r::h5attr(o, "_index") <- "_index"
      x <- h$create_group("X")
      sp <- if (enc == "csr_matrix") cs else methods::as(Matrix::t(cs), "CsparseMatrix")
      x[["data"]] <- sp@x; x[["indices"]] <- sp@i; x[["indptr"]] <- sp@p
      hdf5r::h5attr(x, "encoding-type") <- enc
      h$close_all()
    }
  }
  dir
}

test_that("every matrix file format gives the same signal", {
  pm <- sample_peak_matrix()
  ref <- extractATACMatrix(pm$counts, atac_markers, replicate_labels = rep("x", ncol(pm$counts)))
  dir <- write_formats(pm, new_dir())
  paths <- c(file.path(dir, "s1"), file.path(dir, "s1", "outs", "filtered_peak_bc_matrix", "matrix.mtx.gz"),
             file.path(dir, "s2", "counts_matrix.mtx"), file.path(dir, "exprMatrix.tsv.gz"))
  if (requireNamespace("hdf5r", quietly = TRUE)) {
    paths <- c(paths, file.path(dir, c("filtered_peak_bc_matrix.h5", "csr_matrix.h5ad", "csc_matrix.h5ad")))
  }
  for (p in paths) {
    expect_true(seq2sex:::.isATACMatrixPath(p), info = p)
    sig <- extractATAC(p, atac_markers)
    expect_equal(sig$male_signal, ref$male_signal, info = p)
    expect_equal(sig$female_signal, ref$female_signal, info = p)
  }
  # a fragment file is not a matrix
  expect_false(seq2sex:::.isATACMatrixPath(file.path(atac_dir, "ATAC.fragments.tsv.bgz")))

  # pooled file split by donor with cell_metadata
  meta <- pm$meta
  by_donor <- extractATAC(file.path(dir, "exprMatrix.tsv.gz"), atac_markers, cell_metadata = meta,
                          barcode_labels = "barcode", replicate_labels = "replicate", reported_sex = "reported_sex")
  donor_ref <- ref_signal(pm)
  by_donor <- by_donor[match(donor_ref$replicate, by_donor$replicate), ]
  expect_equal(by_donor$male_signal, donor_ref$male_signal)
  expect_true(all(c("M", "F") %in% substr(toupper(by_donor$reported_sex), 1, 1)))
})

test_that("predictSex calls sex from matrix files and objects", {
  pm <- sample_peak_matrix()
  dir <- write_formats(pm, new_dir())
  res <- predictSex(file.path(dir, "exprMatrix.tsv.gz"), modality = "ATAC", species = "human",
                    genome_build = "hg38", cell_metadata = pm$meta, barcode_labels = "barcode",
                    replicate_labels = "replicate", reported_sex = "reported_sex",
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE)
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)
  expect_true(all(res$results$predicted_sex %in% c("M", "F")))

  # an object with fewer than 6 replicates and no reported sex: default thresholds, with a warning
  few <- pm$meta$replicate %in% unique(pm$meta$replicate)[1:3]
  expect_warning(predictSex(pm$counts[, few], modality = "ATAC", species = "human", genome_build = "hg38",
                            replicate_labels = pm$meta$replicate[few], verbose = FALSE),
                 "peak or tile count matrix")
})

test_that("matrices that cannot give a call are refused", {
  pm <- sample_peak_matrix()
  no_y <- pm$counts[!grepl("^chrY", rownames(pm$counts)), ]
  expect_error(extractATACMatrix(no_y, atac_markers, replicate_labels = pm$meta$replicate), "no features on chrY")
  genes <- pm$counts
  rownames(genes) <- paste0("GENE", seq_len(nrow(genes)))
  expect_error(extractATACMatrix(genes, atac_markers, replicate_labels = pm$meta$replicate), "not genomic regions")
  norm <- pm$counts
  norm@x <- norm@x / 3.7
  expect_error(extractATACMatrix(norm, atac_markers, replicate_labels = pm$meta$replicate), "whole numbers")
})

test_that("hg19 ATAC markers ship with the same regions", {
  h19 <- getSexMarkers("human", "ATAC", genome_build = "hg19")
  expect_equal(nrow(h19), nrow(atac_markers))
  expect_equal(h19$class, atac_markers$class)
  expect_equal(h19$end - h19$start, atac_markers$end - atac_markers$start)
})

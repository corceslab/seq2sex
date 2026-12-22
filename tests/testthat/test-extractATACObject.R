# ATAC from Signac objects and ArchR projects.

atac_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
atac_markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")

test_that("fragment overlaps are counted per region (ArchR fragment form)", {
  skip_if_not_installed("GenomicRanges")
  m <- atac_markers[c(which(atac_markers$class == "female")[1], which(atac_markers$class == "male")[1]), ]
  frags <- GenomicRanges::GRanges(c(m$chrom[1], m$chrom[1], m$chrom[2], "chr1"),
                                  IRanges::IRanges(c(m$start[1] + 10, m$start[1] + 20, m$start[2] + 5, 100), width = 100),
                                  RG = c("s1#A", "s1#B", "s2#C", "s1#A"))
  hits <- seq2sex:::.hitsFromFragments(frags, m)
  expect_equal(sort(hits$cell), c("s1#A", "s1#B", "s2#C"))
  expect_equal(sum(m$class[hits$region] == "female"), 2)
})

test_that("a Signac object gives the same calls as its fragment file", {
  skip_if_not_installed("Signac")
  skip_if_not_installed("Rsamtools")
  meta <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  frag_path <- file.path(atac_dir, "ATAC.fragments.tsv.bgz")
  cells <- paste0("cell_", meta$barcode) # object cell names differ from the file barcodes
  counts <- Matrix::sparseMatrix(i = c(1, 2), j = c(1, 2), x = 1, dims = c(2, nrow(meta)),
                                 dimnames = list(c("chr1-1000-2000", "chr1-5000-6000"), cells))
  frag <- Signac::CreateFragmentObject(frag_path, cells = stats::setNames(meta$barcode, cells),
                                       validate.fragments = FALSE, verbose = FALSE)
  assay <- suppressWarnings(Signac::CreateChromatinAssay(counts, sep = c("-", "-"), fragments = frag))
  md <- data.frame(donor = meta$replicate, sex = meta$reported_sex, row.names = cells)
  obj <- SeuratObject::CreateSeuratObject(assay, assay = "peaks", meta.data = md)

  sig <- extractATACObject(obj, atac_markers, replicate_labels = "donor", reported_sex = "sex")
  expect_setequal(sig$replicate, unique(meta$replicate))
  expect_true(all(sig$marker_reads > 0))

  res <- predictSex(obj, modality = "ATAC", species = "human", genome_build = "hg38",
                    replicate_labels = "donor", reported_sex = "sex", male_threshold = 0.5,
                    female_threshold = 0.1, verbose = FALSE)
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)
  expect_true(all(res$results$predicted_sex %in% c("M", "F")))

  # without replicate_labels: one replicate per fragment file
  one <- suppressWarnings(extractATACObject(obj, atac_markers))
  expect_equal(one$replicate, "ATAC")
  expect_equal(one$marker_reads, sum(sig$marker_reads))
})

test_that("objects that are not Signac, ArchR, MarchR or BPCells are refused", {
  expect_error(extractATACObject(data.frame(a = 1), atac_markers), "MarchRProject")
})

# BPCells fragments built from the sample fragment file
sample_bpcells_fragments <- function() {
  fr <- read.delim(gzfile(file.path(atac_dir, "ATAC.fragments.tsv.bgz")), header = FALSE,
                   col.names = c("chr", "start", "end", "cell_id", "n"))
  BPCells::convert_to_fragments(fr[, 1:4], zero_based_coords = TRUE)
}

test_that("BPCells fragments give the same counts as the fragment file read by Signac", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("Signac")
  skip_if_not_installed("Rsamtools")
  meta <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  frags <- sample_bpcells_fragments()
  cells <- BPCells::cellNames(frags)
  donor <- meta$replicate[match(cells, meta$barcode)]
  sex <- meta$reported_sex[match(cells, meta$barcode)]
  sig <- extractATACObject(frags, atac_markers, replicate_labels = donor, reported_sex = sex)
  expect_setequal(sig$replicate, unique(meta$replicate))

  counts <- Matrix::sparseMatrix(i = c(1, 2), j = c(1, 2), x = 1, dims = c(2, nrow(meta)),
                                 dimnames = list(c("chr1-1000-2000", "chr1-5000-6000"), meta$barcode))
  frag <- Signac::CreateFragmentObject(file.path(atac_dir, "ATAC.fragments.tsv.bgz"), cells = meta$barcode,
                                       validate.fragments = FALSE, verbose = FALSE)
  assay <- suppressWarnings(Signac::CreateChromatinAssay(counts, sep = c("-", "-"), fragments = frag))
  obj <- SeuratObject::CreateSeuratObject(assay, assay = "peaks",
                                          meta.data = data.frame(donor = meta$replicate, row.names = meta$barcode))
  ref <- extractATACObject(obj, atac_markers, replicate_labels = "donor")
  ref <- ref[match(sig$replicate, ref$replicate), ]
  expect_equal(sig$male_signal, ref$male_signal)
  expect_equal(sig$female_signal, ref$female_signal)

  res <- predictSex(frags, modality = "ATAC", species = "human", genome_build = "hg38",
                    replicate_labels = donor, reported_sex = sex, male_threshold = 0.5,
                    female_threshold = 0.1, verbose = FALSE)
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)

  # without replicate_labels: all cells as one replicate
  one <- extractATACObject(frags, atac_markers)
  expect_equal(one$replicate, "all_cells")
  expect_equal(one$marker_reads, sum(sig$marker_reads))
})

# A stand-in for a MarchR project: two datasets, each with BPCells fragments
# and cell metadata with "dataset#barcode" cell names
mock_marchr <- function(frags, meta) {
  cells <- BPCells::cellNames(frags)
  half <- split(cells, ifelse(seq_along(cells) <= length(cells) / 2, "run1", "run2"))
  md <- meta[match(cells, meta$barcode), ]
  rownames(md) <- paste0(ifelse(cells %in% half$run1, "run1", "run2"), "#", cells)
  list(
    get_fragment_names = function(proj, as_list = FALSE) list(run1 = "fragments", run2 = "fragments"),
    get_fragments = function(proj, dataset_name, frags_name) BPCells::select_cells(frags, half[[dataset_name]]),
    get_cell_metadata = function(proj, dataset_names) md[startsWith(rownames(md), paste0(dataset_names, "#")), ]
  )
}

test_that("a MarchR project is read dataset by dataset", {
  skip_if_not_installed("BPCells")
  meta <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  frags <- sample_bpcells_fragments()
  fns <- mock_marchr(frags, meta)
  local_mocked_bindings(.marchr = function(fn, ...) fns[[fn]](...))
  proj <- structure(list(), class = "MarchRProject")

  sig <- extractATACObject(proj, atac_markers, replicate_labels = "replicate", reported_sex = "reported_sex")
  cells <- BPCells::cellNames(frags)
  ref <- extractATACObject(frags, atac_markers, replicate_labels = meta$replicate[match(cells, meta$barcode)])
  ref <- ref[match(sig$replicate, ref$replicate), ]
  expect_equal(sig$male_signal, ref$male_signal)
  expect_equal(sig$female_signal, ref$female_signal)
  expect_true("reported_sex" %in% names(sig))

  # default: one replicate per dataset
  by_ds <- extractATACObject(proj, atac_markers)
  expect_setequal(by_ds$replicate, c("run1", "run2"))
  expect_equal(sum(by_ds$marker_reads), sum(sig$marker_reads))

  res <- predictSex(proj, modality = "ATAC", species = "human", genome_build = "hg38",
                    replicate_labels = "replicate", reported_sex = "reported_sex",
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE)
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)
  expect_error(extractATACObject(proj, atac_markers, replicate_labels = "nope"), "not found in the MarchR")
})

# Autosomal reference counts ---------------------------

# Fragments: two cells with marker fragments, and chr21 fragments (one
# crossing a 10 Mb window boundary, counted once)
ref_frags <- function() {
  fem <- atac_markers[atac_markers$class == "female", ][1, ]
  data.frame(chr = c(fem$chrom, fem$chrom, "chr21", "chr21", "chr21", "chr21"),
             start = c(fem$start + 10, fem$start + 10, 100, 9999900, 20000000, 30000000),
             end = c(fem$start + 200, fem$start + 200, 300, 10000100, 20000200, 30000200),
             cell_id = c("c1", "c2", "c1", "c1", "c2", "c3"), stringsAsFactors = FALSE)
}

test_that("BPCells fragments report the chr21 fragments as autosomal_reference_counts", {
  skip_if_not_installed("BPCells")
  fr <- ref_frags()
  frags <- BPCells::convert_to_fragments(fr[order(fr$chr, fr$start), ], zero_based_coords = TRUE)
  sig <- extractATACObject(frags, atac_markers, replicate_labels = c(c1 = "a", c2 = "b", c3 = "b")[BPCells::cellNames(frags)],
                           min_marker_reads_per_replicate = 0)
  expect_equal(sig$autosomal_reference_counts[match(c("a", "b"), sig$replicate)], c(2, 2))
  # no chr21 in the fragments: NA
  no_ref <- fr[fr$chr != "chr21", ]
  frags2 <- BPCells::convert_to_fragments(no_ref, zero_based_coords = TRUE)
  expect_true(is.na(extractATACObject(frags2, atac_markers, min_marker_reads_per_replicate = 0)$autosomal_reference_counts))
})

test_that("Signac fragment files are counted on chr21 cell by cell, window by window", {
  skip_if_not_installed("Rsamtools")
  skip_if(Sys.which("tabix") == "" || Sys.which("bgzip") == "", "tabix/bgzip not found")
  write_frags <- function(fr) {
    f <- tempfile(fileext = ".tsv")
    fr <- fr[order(fr$chr, fr$start), ]
    fr$start <- as.integer(fr$start); fr$end <- as.integer(fr$end)  # no 1e+07 in the file
    utils::write.table(cbind(fr, n = 1L), f, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    system2("bgzip", c("-f", shQuote(f)))
    system2("tabix", c("-p", "bed", shQuote(paste0(f, ".gz"))))
    paste0(f, ".gz")
  }
  fr <- ref_frags()
  # object cell names differ from the file's barcodes
  sig <- list(list(path = write_frags(fr), cells = c(A = "c1", B = "c2", C = "c3")))
  expect_equal(.signacReferenceCounts(sig, "chr21", c("A", "B", "C")), c(A = 2, B = 1, C = 1))
  sig2 <- list(list(path = write_frags(fr[fr$chr != "chr21", ]), cells = c(A = "c1", B = "c2")))
  expect_true(all(is.na(.signacReferenceCounts(sig2, "chr21", c("A", "B")))))
})

test_that("ArchR-style fragments are counted on chr21 cell by cell, window by window", {
  skip_if_not_installed("GenomicRanges")
  fr <- ref_frags()
  gr <- GenomicRanges::GRanges(fr$chr, IRanges::IRanges(fr$start + 1, fr$end), RG = fr$cell_id)
  read_window <- function(w) suppressWarnings(IRanges::subsetByOverlaps(gr, w))
  expect_equal(.grangesWindowCounts(read_window, "chr21", c("c1", "c2", "c3")), c(c1 = 2, c2 = 1, c3 = 1))
  expect_true(all(is.na(.grangesWindowCounts(read_window, "chr19", c("c1", "c2")))))
})

test_that("per-cell values are summed per replicate, NA if any cell is NA", {
  expect_equal(.sumByReplicate(c(1, 2, NA, 4), c("a", "a", "b", "c"), c("a", "b", "c")), c(3, NA, 4))
})

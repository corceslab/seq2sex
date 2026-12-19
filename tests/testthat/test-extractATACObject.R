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
  expect_equal(sum(hits$class == "female"), 2)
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
  expect_true(all(sig$total_signal > 0))

  res <- predictSex(obj, modality = "ATAC", species = "human", genome_build = "hg38",
                    replicate_labels = "donor", reported_sex = "sex", male_threshold = 0.5,
                    female_threshold = 0.1, verbose = FALSE)
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)
  expect_true(all(res$results$predicted_sex %in% c("M", "F")))

  # without replicate_labels: one replicate per fragment file
  one <- suppressWarnings(extractATACObject(obj, atac_markers))
  expect_equal(one$replicate, "ATAC")
  expect_equal(one$total_signal, sum(sig$total_signal))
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
  expect_equal(one$total_signal, sum(sig$total_signal))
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
  expect_equal(sum(by_ds$total_signal), sum(sig$total_signal))

  res <- predictSex(proj, modality = "ATAC", species = "human", genome_build = "hg38",
                    replicate_labels = "replicate", reported_sex = "reported_sex",
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE)
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)
  expect_error(extractATACObject(proj, atac_markers, replicate_labels = "nope"), "not found in the MarchR")
})

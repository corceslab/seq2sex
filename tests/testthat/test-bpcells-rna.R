# RNA counts stored on disk with BPCells (plain matrices, SingleCellExperiment
# assays, MarchR projects) give the same signal as in-memory matrices.

bp_rna_data <- function() {
  set.seed(1)
  genes <- c("XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "USP9Y", "EIF1AY", "ZFY", "RPS4Y1", "NLGN4Y",
             paste0("G", 1:100))
  donor <- rep(paste0("d", 1:8), each = 30)
  male <- donor %in% paste0("d", 1:4)
  m <- matrix(rpois(length(genes) * length(donor), 2), length(genes),
              dimnames = list(genes, paste0("c", seq_along(donor))))
  m[c("XIST", "TSIX"), male] <- 0
  m[setdiff(genes[1:10], c("XIST", "TSIX")), !male] <- 0
  sp <- methods::as(m, "dgCMatrix")
  dir <- tempfile("bpcells_")
  bp <- BPCells::write_matrix_dir(BPCells::convert_matrix_type(sp, "uint32_t"), dir)
  list(sp = sp, bp = bp, donor = donor, sex = ifelse(male, "male", "female"))
}

test_that("BPCells matrices give the same signal as in-memory matrices", {
  skip_if_not_installed("BPCells")
  d <- bp_rna_data()
  mk <- getSexMarkers("human", "RNA")
  ref <- extractRNA(d$sp, mk, replicate_labels = d$donor)
  expect_equal(extractRNA(d$bp, mk, replicate_labels = d$donor), ref)
  # stored row-major (cells read across genes)
  bpt <- BPCells::transpose_storage_order(d$bp, tmpdir = tempfile("bpcells_t_"))
  expect_equal(BPCells::storage_order(bpt), "row")
  expect_equal(extractRNA(bpt, mk, replicate_labels = d$donor), ref)
})

test_that("a SingleCellExperiment with a BPCells counts assay works", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("SingleCellExperiment")
  d <- bp_rna_data()
  mk <- getSexMarkers("human", "RNA")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = d$bp))
  sce$donor <- d$donor
  expect_equal(extractRNA(sce, mk, replicate_labels = "donor"),
               extractRNA(d$sp, mk, replicate_labels = d$donor))
})

test_that("a Seurat object with a BPCells counts layer works", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("SeuratObject")
  d <- bp_rna_data()
  mk <- getSexMarkers("human", "RNA")
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(d$bp, meta.data = data.frame(donor = d$donor, row.names = colnames(d$bp))))
  expect_true(methods::is(SeuratObject::LayerData(obj, "counts"), "IterableMatrix"))
  expect_equal(extractRNA(obj, mk, replicate_labels = "donor"),
               extractRNA(d$sp, mk, replicate_labels = d$donor))
})

# A stand-in for a MarchR project with two datasets; genes are named by
# gene ID, with symbols in the feature metadata
mock_marchr_rna <- function(d) {
  ids <- paste0("ENSG", sprintf("%05d", seq_len(nrow(d$bp))))
  bp <- d$bp
  rownames(bp) <- ids
  cells <- colnames(bp)
  run <- ifelse(seq_along(cells) <= length(cells) / 2, "run1", "run2")
  md <- data.frame(donor = d$donor, sex = d$sex, row.names = paste0(run, "#", cells))
  fm <- data.frame(gene_symbol = rownames(d$sp), row.names = ids)
  list(
    get_assay_names = function(proj, as_list = FALSE) list(run1 = "GeneExpressionMatrix", run2 = "GeneExpressionMatrix"),
    get_matrix = function(proj, dataset_name, assay_name) {
      m <- bp[, run == dataset_name]
      colnames(m) <- paste0(dataset_name, "#", colnames(m))
      m
    },
    get_cell_metadata = function(proj, dataset_names) md[startsWith(rownames(md), paste0(dataset_names, "#")), ],
    get_feature_metadata = function(proj, assay_names) fm
  )
}

test_that("a MarchR project's RNA counts are read dataset by dataset", {
  skip_if_not_installed("BPCells")
  d <- bp_rna_data()
  fns <- mock_marchr_rna(d)
  local_mocked_bindings(.marchr = function(fn, ...) fns[[fn]](...))
  proj <- structure(list(), class = "MarchRProject")
  mk <- getSexMarkers("human", "RNA")

  ref <- extractRNA(d$sp, mk, replicate_labels = d$donor)
  sig <- extractRNA(proj, mk, replicate_labels = "donor")
  sig <- sig[match(ref$replicate, sig$replicate), ]
  rownames(sig) <- NULL
  expect_equal(sig$male_signal, ref$male_signal)
  expect_equal(sig$female_signal, ref$female_signal)

  by_ds <- extractRNA(proj, mk)
  expect_setequal(by_ds$replicate, c("run1", "run2"))

  res <- predictSex(proj, modality = "RNA", species = "human", replicate_labels = "donor",
                    reported_sex = "sex", male_threshold = 1, female_threshold = 0.1, verbose = FALSE)
  expect_equal(res$results$reported_sex[match(c("d1", "d8"), res$results$replicate)], c("male", "female"))
  expect_equal(sum(res$results$sex_mismatch, na.rm = TRUE), 0)
  expect_error(extractRNA(proj, mk, replicate_labels = "nope"), "not found in the MarchR")
})

# ---------------------------------------------------------------------------
# Tests for extractRNA() and its internal .getMatrix()/.pseudobulkMatrix()
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Bulk matrix input
# ---------------------------------------------------------------------------

test_that("extractRNA computes correct CPM-based signal from a bulk matrix", {
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  output <- extractRNA(object = counts, markers = markers,
                        replicate_labels = colnames(counts))

  expected <- expectedRNASignal()
  expect_equal(output$replicate, expected$replicate)
  expect_equal(output$male_signal, expected$male_signal)
  expect_equal(output$female_signal, expected$female_signal)
  expect_equal(output$n_male_genes_present, expected$n_male_genes_present)
  expect_equal(output$n_female_genes_present, expected$n_female_genes_present)
  expect_equal(output$n_total_genes_present, expected$n_total_genes_present)
})

test_that("bulk matrix: min_cells gate is skipped automatically (n_cells = 1 everywhere)", {
  # A bulk matrix with replicate_labels = colnames(object) means every column
  # is a unique factor level, so n_cells is 1 for every sample -- this is
  # detected automatically, and the min_cells gate is skipped entirely
  # rather than failing every bulk sample by construction. min_markers_in_replicate
  # is set to 0 here to isolate this gate from marker-detection entirely
  # (min_male_markers_in_dataset/min_female_markers_in_dataset are dataset-wide presence checks,
  # not part of evidence_ok, so they don't need overriding for this).
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  output <- extractRNA(object = counts, markers = markers,
                        replicate_labels = colnames(counts),
                        min_markers_in_replicate = 0)

  expect_equal(output$n_cells, rep(1L, 4))
  expect_true(all(output$evidence_ok))
})

test_that("min_total_signal gate applies to bulk data (unlike min_cells)", {
  # Every sample in this fixture has library_size == 1000 by construction.
  # Unlike min_cells, min_total_signal is never auto-skipped -- sequencing
  # depth is a meaningful concept for bulk data too. min_markers_in_replicate
  # = 0 isolates this gate from marker-detection, same reasoning as above.
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  output_pass <- extractRNA(object = counts, markers = markers,
                             replicate_labels = colnames(counts),
                             min_total_signal = 500, min_markers_in_replicate = 0)
  expect_equal(output_pass$library_size, rep(1000, 4))
  expect_true(all(output_pass$evidence_ok))

  output_fail <- extractRNA(object = counts, markers = markers,
                             replicate_labels = colnames(counts),
                             min_total_signal = 2000, min_markers_in_replicate = 0)
  expect_true(all(!output_fail$evidence_ok))
})

test_that("bulk matrix passes evidence gating by default", {
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  output <- extractRNA(object = counts, markers = markers,
                        replicate_labels = colnames(counts))

  expect_equal(output$n_total_genes_present, c(2L, 2L, 1L, 1L))
  expect_true(all(output$evidence_ok))
})

test_that("dataset-wide presence check doesn't error when both classes are present as rows", {
  # This fixture has both Y marker genes and the X marker gene present as
  # rows (regardless of their expression values, which vary by sample) --
  # the dataset-wide presence check should pass without error.
  counts <- makeTestCounts()
  markers <- makeTestMarkers()

  expect_error(
    extractRNA(object = counts, markers = markers, replicate_labels = colnames(counts)),
    NA
  )
})

test_that("single-sex dataset (markers present as rows, just not expressed) proceeds normally, with a warning", {
  # All 4 samples look female-like: geneY1/geneY2 are rows, but zero in
  # every sample. They still count as measured (no single-class rule), and
  # no sample is penalised on evidence_ok; a warning says the male class is
  # all zero, in case the genes were filtered out rather than unexpressed.
  counts <- matrix(
    c(
      0,   0,   0,   0,    # geneY1 -- present as a row, always zero
      0,   0,   0,   0,    # geneY2 -- present as a row, always zero
      100, 120, 90,  110,  # geneX1
      900, 880, 910, 890   # geneOther
    ),
    nrow = 4, byrow = TRUE,
    dimnames = list(c("geneY1", "geneY2", "geneX1", "geneOther"), paste0("f", 1:4))
  )
  markers <- makeTestMarkers()

  expect_warning(
    output <- extractRNA(object = counts, markers = markers, replicate_labels = colnames(counts)),
    "male-associated marker gene\\(s\\) present \\(geneY1, geneY2\\) have zero counts"
  )

  expect_true(all(is.na(output$absent_marker_class)))
  expect_equal(output$n_male_genes_measured, rep(2L, 4))
  expect_equal(output$n_male_genes_present, rep(0L, 4))
  expect_equal(output$n_female_genes_present, rep(1L, 4))
  expect_true(all(output$evidence_ok))
})

test_that("a female class at zero in every replicate (XIST removed from the data) warns but still counts as measured", {
  counts <- matrix(
    c(
      80,  90,  0,   0,    # geneY1
      40,  50,  0,   1,    # geneY2
      0,   0,   0,   0,    # geneX1 -- filtered, all zero
      1e6, 1e6, 1e6, 1e6  # geneOther
    ),
    nrow = 4, byrow = TRUE,
    dimnames = list(c("geneY1", "geneY2", "geneX1", "geneOther"), c("m1", "m2", "f1", "f2"))
  )
  expect_warning(
    output <- extractRNA(object = counts, markers = makeTestMarkers(), replicate_labels = colnames(counts)),
    "were removed from the data"
  )
  expect_true(all(is.na(output$absent_marker_class)))
  expect_equal(output$n_female_genes_measured, rep(1L, 4))
})

test_that("zero reads on every marker in every replicate is an error", {
  counts <- matrix(
    c(0, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0,  900, 880, 910, 890),
    nrow = 4, byrow = TRUE,
    dimnames = list(c("geneY1", "geneY2", "geneX1", "geneOther"), paste0("s", 1:4))
  )
  expect_error(
    extractRNA(object = counts, markers = makeTestMarkers(), replicate_labels = colnames(counts)),
    "zero counts in every replicate"
  )
})

test_that("an all-zero class in a single replicate does not warn", {
  counts <- matrix(
    c(0, 0, 100, 900),
    nrow = 4, dimnames = list(c("geneY1", "geneY2", "geneX1", "geneOther"), "f1")
  )
  expect_no_warning(
    output <- extractRNA(object = counts, markers = makeTestMarkers(), replicate_labels = "f1")
  )
  expect_true(is.na(output$absent_marker_class))
  expect_equal(output$n_male_genes_measured, 2L)
})

test_that("a male marker class entirely missing as rows is treated as zero signal, with a warning", {
  # geneY1/geneY2 don't exist as rows AT ALL here -- not zero-valued, just
  # structurally absent (e.g. a female-only dataset with zero-count genes
  # filtered out). Male-associated signal is set to 0 and a warning is issued.
  counts <- matrix(
    c(
      100, 120, 90,  110,  # geneX1
      900, 880, 910, 890   # geneOther
    ),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("geneX1", "geneOther"), paste0("f", 1:4))
  )
  markers <- makeTestMarkers()  # still references geneY1/geneY2, which aren't rows here

  expect_warning(
    output <- extractRNA(object = counts, markers = markers, replicate_labels = colnames(counts)),
    "male-associated"
  )
  expect_equal(output$male_signal, rep(0, 4))
  expect_false(anyNA(output$male_signal))
  expect_equal(output$female_signal, c(100000, 120000, 90000, 110000))
  expect_equal(output$n_male_genes_present, rep(0L, 4))
  expect_equal(output$absent_marker_class, rep("male", 4))
  expect_true(all(output$evidence_ok))
})

test_that("a female marker class entirely missing as rows is treated as zero signal, with a warning", {
  counts <- matrix(
    c(
      100, 90,  110, 95,   # geneY1
      50,  60,  55,  65,   # geneY2
      850, 850, 835, 840   # geneOther
    ),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("geneY1", "geneY2", "geneOther"), paste0("m", 1:4))
  )
  markers <- makeTestMarkers()  # still references geneX1, which isn't a row here

  expect_warning(
    output <- extractRNA(object = counts, markers = markers, replicate_labels = colnames(counts)),
    "female-associated"
  )
  expect_equal(output$female_signal, rep(0, 4))
  expect_false(anyNA(output$female_signal))
  expect_equal(output$n_female_genes_present, rep(0L, 4))
  expect_equal(output$absent_marker_class, rep("female", 4))
})

test_that("absent_marker_class is NA when both classes are present", {
  counts <- makeTestCounts()
  output <- extractRNA(object = counts, markers = makeTestMarkers(), replicate_labels = colnames(counts))
  expect_true(all(is.na(output$absent_marker_class)))
})

test_that("both marker classes entirely missing still errors", {
  counts <- matrix(
    c(900, 880, 910, 890,
      100, 120,  90, 110),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("geneOther", "geneOther2"), paste0("s", 1:4))
  )
  expect_error(
    extractRNA(object = counts, markers = makeTestMarkers(), replicate_labels = colnames(counts)),
    "None of the marker genes"
  )
})

test_that("dataset-wide check is about row presence, not row count -- partial male-marker presence still errors if below min_male_markers_in_dataset", {
  # Only 1 of the 2 male marker genes is present as a row (geneY2 missing
  # entirely) -- below the default min_male_markers_in_dataset = 2, so this should
  # still error, even though it's not a *total* absence of male markers.
  counts <- makeTestCounts()
  counts_partial <- counts[rownames(counts) != "geneY2", , drop = FALSE]
  markers <- makeTestMarkers()

  expect_error(
    extractRNA(object = counts_partial, markers = markers, replicate_labels = colnames(counts_partial)),
    "Only 1 of 2 male-associated"
  )
})

test_that("min_markers_in_replicate catches per-sample total marker dropout", {
  # Zero out both Y markers for s1 specifically -- total dropout for this
  # one sample only. The dataset as a whole clearly still has both classes
  # detected (s2 still shows Y, s3/s4 show X), so this is testing the
  # per-sample gate in isolation from the dataset-wide one.
  counts <- makeTestCounts()
  counts["geneY1", "s1"] <- 0
  counts["geneY2", "s1"] <- 0
  markers <- makeTestMarkers()

  output <- extractRNA(object = counts, markers = markers, replicate_labels = colnames(counts))

  expect_equal(output$n_total_genes_present[output$replicate == "s1"], 0L)
  expect_false(output$evidence_ok[output$replicate == "s1"])
  # s2 is unaffected and should still pass
  expect_true(output$evidence_ok[output$replicate == "s2"])
})

# ---------------------------------------------------------------------------
# Cell matrix input (many-to-one aggregation)
# ---------------------------------------------------------------------------

test_that("extractRNA aggregates a cell matrix into replicates correctly", {
  counts <- makeTestCellCounts()
  markers <- makeTestMarkers()
  reps <- makeTestCellReplicates()

  output <- extractRNA(object = counts, markers = markers,
                        replicate_labels = reps, min_cells = 1)

  expected <- expectedRNASignalCell()
  expect_equal(output$replicate, expected$replicate)
  expect_equal(output$male_signal, expected$male_signal)
  expect_equal(output$female_signal, expected$female_signal)
  expect_equal(output$n_cells, expected$n_cells)
  expect_equal(output$n_male_genes_present, expected$n_male_genes_present)
  expect_equal(output$n_female_genes_present, expected$n_female_genes_present)
  expect_equal(output$n_total_genes_present, expected$n_total_genes_present)
})

test_that("min_cells gate still applies to real (non-bulk) aggregation", {
  # Unlike the bulk case above, this fixture has real many-to-one
  # aggregation (2 cells per replicate), so n_cells is not uniformly 1 --
  # the auto-skip does NOT kick in, and min_cells is enforced normally.
  # min_markers_in_replicate = 0 isolates this from marker-detection.
  counts <- makeTestCellCounts()
  markers <- makeTestMarkers()
  reps <- makeTestCellReplicates()

  output_default <- extractRNA(object = counts, markers = markers, replicate_labels = reps,
                                min_markers_in_replicate = 0)
  expect_equal(output_default$n_cells, c(2L, 2L))
  expect_true(all(!output_default$evidence_ok))  # blocked by n_cells (2 < 10)

  output_relaxed <- extractRNA(object = counts, markers = markers,
                                replicate_labels = reps, min_cells = 2,
                                min_markers_in_replicate = 0)
  expect_true(all(output_relaxed$evidence_ok))
})

# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------

test_that("extractRNA errors clearly when replicate_labels is missing", {
  counts <- makeTestCounts()
  expect_error(
    extractRNA(object = counts, markers = makeTestMarkers()),
    "replicate_labels is required"
  )
})

test_that("extractRNA errors clearly when replicate_labels length doesn't match", {
  counts <- makeTestCounts()
  expect_error(
    extractRNA(object = counts, markers = makeTestMarkers(),
               replicate_labels = c("a", "b")),
    "must have length ncol"
  )
})

test_that("extractRNA errors clearly when no marker genes are present", {
  counts <- makeTestCounts()
  bad_markers <- tibble::tibble(gene = c("notReal1", "notReal2"), class = c("male", "female"))
  expect_error(
    extractRNA(object = counts, markers = bad_markers,
               replicate_labels = colnames(counts)),
    "None of the marker genes were found"
  )
})

# ---------------------------------------------------------------------------
# SingleCellExperiment input
# ---------------------------------------------------------------------------

test_that("extractRNA works with SingleCellExperiment input", {
  testthat::skip_if_not_installed("SingleCellExperiment")
  testthat::skip_if_not_installed("SummarizedExperiment")
  testthat::skip_if_not_installed("S4Vectors")

  counts <- makeTestCellCounts()
  col_data <- S4Vectors::DataFrame(replicate = makeTestCellReplicates(),
                                    row.names = colnames(counts))
  object <- suppressWarnings(
    SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts),
                                                colData = col_data)
  )

  output <- extractRNA(object = object, markers = makeTestMarkers(),
                        replicate_labels = "replicate", min_cells = 1)

  expected <- expectedRNASignalCell()
  expect_equal(output$replicate, expected$replicate)
  expect_equal(output$male_signal, expected$male_signal)
  expect_equal(output$female_signal, expected$female_signal)
})

# ---------------------------------------------------------------------------
# Seurat input
# ---------------------------------------------------------------------------

test_that("extractRNA works with Seurat input", {
  testthat::skip_if_not_installed("Seurat")

  counts <- makeTestCellCounts()
  object <- suppressWarnings(
    Seurat::CreateSeuratObject(counts = counts,
                                meta.data = data.frame(replicate = makeTestCellReplicates(),
                                                        row.names = colnames(counts)))
  )

  output <- extractRNA(object = object, markers = makeTestMarkers(),
                        replicate_labels = "replicate", min_cells = 1)

  expected <- expectedRNASignalCell()
  expect_equal(output$replicate, expected$replicate)
  expect_equal(output$male_signal, expected$male_signal)
  expect_equal(output$female_signal, expected$female_signal)
})

test_that("extractRNA works with a BPCells-backed Seurat object", {
  
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("BPCells")
  testthat::skip_if_not_installed("Matrix")

  counts <- Matrix::Matrix(makeTestCellCounts(), sparse = TRUE)

  tmp_dir <- tempfile("bpcells_counts_")
  BPCells::write_matrix_dir(mat = counts, dir = tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  counts_bp <- BPCells::open_matrix_dir(tmp_dir)

  object <- suppressWarnings(
    Seurat::CreateSeuratObject(counts = counts_bp,
                                meta.data = data.frame(replicate = makeTestCellReplicates(),
                                                        row.names = colnames(counts)))
  )

  output <- extractRNA(object = object, markers = makeTestMarkers(),
                        replicate_labels = "replicate", min_cells = 1)

  expected <- expectedRNASignalCell()
  expect_equal(output$replicate, expected$replicate)
  expect_equal(output$male_signal, expected$male_signal)
  expect_equal(output$female_signal, expected$female_signal)
  expect_equal(output$n_cells, expected$n_cells)
})

test_that("extractRNA respects an explicit replicate_labels vector for Seurat input", {
  testthat::skip_if_not_installed("Seurat")

  counts <- makeTestCellCounts()
  object <- suppressWarnings(Seurat::CreateSeuratObject(counts = counts))

  # replicate_labels supplied directly as a vector rather than a metadata
  # column name -- should work identically.
  output <- extractRNA(object = object, markers = makeTestMarkers(),
                        replicate_labels = makeTestCellReplicates(), min_cells = 1)

  expect_equal(output$replicate, c("rep1", "rep2"))
})

# ---------------------------------------------------------------------------
# Internal .getMatrix()/.pseudobulkMatrix() dispatch
# ---------------------------------------------------------------------------
#
# Confirms .getMatrix() routes to the right method rather
# than relying only on end-to-end output matching.

test_that(".getMatrix dispatches a plain matrix to .getMatrix.matrix", {
  counts <- makeTestCounts()
  output <- seq2sex:::.getMatrix(object = counts, markers = makeTestMarkers(),
                                  replicate_labels = colnames(counts))
  expect_equal(output$replicate, expectedRNASignal()$replicate)
})

test_that(".pseudobulkMatrix errors informatively when replicate_labels is NULL", {
  counts <- makeTestCounts()
  expect_error(
    seq2sex:::.pseudobulkMatrix(counts, NULL, makeTestMarkers()$gene),
    "replicate_labels is required"
  )
})

test_that(".pseudobulkMatrix computes library size from the full matrix, not just markers", {
  # Verifies the ordering that makes BPCells/huge-matrix support practical:
  # library size must reflect ALL genes (including non-markers), computed
  # before subsetting -- if it were computed only from marker genes, CPM
  # values would be wrong (too large, since the denominator would be tiny).
  counts <- makeTestCounts()
  pb <- seq2sex:::.pseudobulkMatrix(counts, colnames(counts), makeTestMarkers()$gene)
  expect_equal(unname(pb$library_size), rep(1000, 4))
  # Only marker genes should be in the returned counts matrix
  expect_setequal(rownames(pb$counts), c("geneY1", "geneY2", "geneX1"))
})

# Marker aliases (e.g. marmoset NCBI LOC IDs) ---------------------------

test_that("a marker missing by name is matched through its alias and reported under its name", {
  counts <- matrix(c(900, 5, 0, 0,    # LOC_X (an XIST alias)
                     0, 0, 200, 150,  # LOC_Y (a UTY alias)
                     40, 30, 35, 45,  # KDM5D
                     1e5, 1e5, 1e5, 1e5),
                   nrow = 4, byrow = TRUE,
                   dimnames = list(c("LOC_X", "LOC_Y", "KDM5D", "GAPDH"), paste0("s", 1:4)))
  markers <- tibble::tibble(gene = c("XIST", "UTY", "KDM5D"), class = c("female", "male", "male"),
                            aliases = c("LOC_X", "LOC_Z;LOC_Y", NA))
  out <- extractRNA(counts, markers, replicate_labels = colnames(counts), min_cells = 1)
  expect_equal(out$n_female_genes_measured, rep(1L, 4))
  expect_equal(out$n_male_genes_measured, rep(2L, 4))
  expect_true(out$female_signal[1] > 1000)
  cpm <- getMarkerCPM(counts, markers, replicate_labels = colnames(counts))
  expect_setequal(unique(cpm$gene), c("XIST", "UTY", "KDM5D"))
})

test_that("a marker's own name wins over its alias", {
  rows <- seq2sex:::.resolveMarkerRows(c("XIST", "UTY"), c("LOC_X", "LOC_Y"), c("XIST", "LOC_X", "LOC_Y"))
  expect_equal(rows, c(XIST = "XIST", UTY = "LOC_Y"))
})

test_that("shipped marmoset markers match NCBI LOC features", {
  m <- getSexMarkers("marmoset", "RNA")
  expect_equal(m$aliases[m$gene == "XIST"], "LOC100894676")
  rows <- seq2sex:::.resolveMarkerRows(m$gene, m$aliases, c("LOC100894676", "LOC118150930", "KDM5D", "LOC118150934"))
  expect_setequal(names(rows), c("XIST", "DDX3Y", "KDM5D", "RPS4Y1"))
})

test_that("shipped rat markers match Ensembl IDs of unnamed chrY genes", {
  m <- getSexMarkers("rat", "RNA")
  ids <- c("ENSRNOG00000057231", "ENSRNOG00000060496", "ENSRNOG00000060617", "ENSRNOG00000060048")
  rows <- seq2sex:::.resolveMarkerRows(m$gene, m$aliases, ids)
  # Ddx3y (57231) and Uty (60617) were dropped in 0.2.2: their IDs no longer match a marker
  expect_setequal(names(rows), c("Kdm5d", "Eif2s3y"))
  expect_false(any(c("Ddx3y", "Uty") %in% m$gene))
})

test_that("naming a shipped marker in male_markers keeps its alias", {
  m <- getSexMarkers("marmoset", "RNA")
  o <- seq2sex:::.overrideMarkers(m, "RNA", female_markers = "XIST", male_markers = c("UTY", "KDM5D", "geneNew"))
  expect_equal(o$aliases[o$gene == "XIST"], "LOC100894676")
  expect_true(is.na(o$aliases[o$gene == "geneNew"]))
})

test_that("every shipped RNA marker file has an aliases column with Ensembl IDs (0.2.2)", {
  for (sp in c("human", "mouse", "rat", "chimp", "macaque", "marmoset")) {
    m <- getSexMarkers(sp, "RNA")
    expect_true("aliases" %in% names(m), info = sp)
    expect_true(any(grepl("^ENS", m$aliases)), info = sp)
  }
  m <- getSexMarkers("macaque", "RNA")
  expect_equal(m$aliases[m$gene == "XIST"], "ENSMMUG00000049951")
})

test_that("an Ensembl alias matches a versioned feature, and an exact name still wins", {
  m <- getSexMarkers("macaque", "RNA")
  rows <- seq2sex:::.resolveMarkerRows(m$gene, m$aliases, c("ENSMMUG00000049951.2", "DDX3Y", "ENSMFAG00000063076"))
  expect_equal(rows[["XIST"]], "ENSMMUG00000049951.2")
  expect_equal(rows[["DDX3Y"]], "DDX3Y")
  expect_equal(rows[["KDM5D"]], "ENSMFAG00000063076")
  expect_false("RPS4Y1" %in% names(rows))
  # a versioned ID that is not an alias does not match
  rows <- seq2sex:::.resolveMarkerRows("XIST", "ENSMMUG00000049951", "ENSMMUG000000499512.1")
  expect_length(rows, 0)
})

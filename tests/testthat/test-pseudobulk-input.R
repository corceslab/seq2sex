# ---------------------------------------------------------------------------
# seq2sex 0.2.0: pooled ATAC with per-cell vectors, n_cells for
# already-pseudobulked RNA input, and signal-table input
# ---------------------------------------------------------------------------

# Pooled ATAC with vectors (bug fix) ---------------------------

test_that("predictSex accepts per-cell barcode_labels/replicate_labels vectors for one pooled ATAC file", {
  captured_args <- NULL
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      captured_args <<- list(...)
      tibble::tibble(replicate = c("d1", "d2"), male_signal = c(500, 1),
                     female_signal = c(10, 500), evidence_ok = TRUE,
                     reported_sex = c("M", "F"))
    },
    .package = "seq2sex"
  )
  out <- predictSex(verbose = FALSE, input = "pooled.tsv.gz", modality = "ATAC",
                    species = "human", genome_build = "hg38",
                    barcode_labels = c("a", "b", "c"), replicate_labels = c("d1", "d1", "d2"),
                    reported_sex = c("M", "M", "F"))
  expect_equal(captured_args$replicate_labels, c("d1", "d1", "d2"))
  expect_equal(captured_args$barcode_labels, c("a", "b", "c"))
  expect_equal(captured_args$reported_sex, c("M", "M", "F"))
  expect_equal(out$results$predicted_sex, c("M", "F"))
  expect_equal(out$results$sex_mismatch, c(FALSE, FALSE))
})

test_that("a non-pooled single ATAC file still needs a single replicate_labels value", {
  expect_error(
    predictSex(verbose = FALSE, input = "one.tsv.gz", modality = "ATAC",
               species = "human", genome_build = "hg38", replicate_labels = c("a", "b")),
    "must be a single value"
  )
})

test_that("batch mode passes pooled-ATAC per-cell vectors whole to every file", {
  seen <- list()
  testthat::local_mocked_bindings(
    extractATAC = function(frag_file, markers, ...) {
      a <- list(...)
      seen[[frag_file]] <<- a$replicate_labels
      tibble::tibble(replicate = paste0(frag_file, c("_d1", "_d2")), male_signal = c(500, 1),
                     female_signal = c(10, 500), evidence_ok = TRUE)
    },
    .package = "seq2sex"
  )
  out <- predictSex(verbose = FALSE, input = c("f1", "f2", "f3"), modality = "ATAC",
                    species = "human", genome_build = "hg38",
                    barcode_labels = c("a", "b"), replicate_labels = c("d1", "d2"))
  expect_equal(seen$f1, c("d1", "d2"))
  expect_equal(seen$f3, c("d1", "d2"))
  expect_equal(nrow(out$results), 6)
})

# n_cells for already-pseudobulked RNA ---------------------------

# a pseudobulk with marker rows + one __other__ row, one column per replicate
makePseudobulk <- function() {
  m <- makeTestCounts()[c("geneY1", "geneY2", "geneX1"), ]
  rbind(m, `__other__` = 1000 - colSums(m))
}

test_that("without n_cells a pseudobulk is treated as bulk and not gated by min_cells", {
  sig <- extractRNA(makePseudobulk(), makeTestMarkers(), replicate_labels = paste0("s", 1:4))
  expect_true(all(sig$evidence_ok))
  expect_equal(sig$n_cells, rep(1L, 4))
})

test_that("n_cells_per_replicate gates already-pseudobulked columns with min_cells", {
  sig <- extractRNA(makePseudobulk(), makeTestMarkers(),
                    n_cells_per_replicate = c(s1 = 50, s2 = 3, s3 = 12, s4 = NA), min_cells = 10)
  expect_equal(sig$replicate, paste0("s", 1:4))
  expect_equal(sig$n_cells, c(50, 3, 12, NA))
  expect_equal(sig$evidence_ok, c(TRUE, FALSE, TRUE, TRUE))   # NA = bulk, not gated
  expect_equal(sig$library_size, rep(1000, 4))
  expect_equal(sig$male_signal, expectedRNASignal()$male_signal)
})

test_that("n_cells_per_replicate is matched by name and summed when replicate_labels pools columns", {
  sig <- extractRNA(makePseudobulk(), makeTestMarkers(),
                    replicate_labels = c("m", "m", "f", "f"),
                    n_cells_per_replicate = c(s4 = 4, s3 = 4, s2 = 6, s1 = 5), min_cells = 9)
  expect_equal(sig$replicate, c("f", "m"))
  expect_equal(sig$n_cells, c(8, 11))
  expect_equal(sig$evidence_ok, c(FALSE, TRUE))
})

test_that("n_cells_per_replicate is validated", {
  pb <- makePseudobulk()
  expect_error(extractRNA(pb, makeTestMarkers(), n_cells_per_replicate = c(1, 2)), "one value per column")
  expect_error(extractRNA(pb, makeTestMarkers(), n_cells_per_replicate = c(s1 = 1, s2 = 2, s3 = 3, sX = 4)),
               "no value for column")
  expect_error(extractRNA(pb, makeTestMarkers(), n_cells_per_replicate = c(1, -2, 3, 4)), "negative")
  expect_error(extractRNA(pb, makeTestMarkers(), n_cells_per_replicate = letters[1:4]), "numeric")
})

test_that("predictSex passes n_cells_per_replicate through and labels low-cell replicates insufficient_evidence", {
  out <- predictSex(verbose = FALSE, input = makePseudobulk(), modality = "RNA", species = "human",
                    female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
                    n_cells_per_replicate = c(50, 3, 12, 40))
  expect_equal(out$results$predicted_sex, c("M", "insufficient_evidence", "F", "F"))
  expect_equal(out$results$n_cells, c(50, 3, 12, 40))
})

test_that("n_cells_per_replicate warns outside RNA", {
  testthat::local_mocked_bindings(
    extractWGS = function(...) tibble::tibble(replicate = "a", male_signal = 1, female_signal = 2,
                                              evidence_ok = TRUE),
    .package = "seq2sex"
  )
  expect_warning(predictSex(verbose = FALSE, input = "a.bam", modality = "WGS", species = "human",
                            n_cells_per_replicate = 5), "n_cells_per_replicate")
})

# Signal-table input ---------------------------

makeSignalTable <- function() {
  tibble::tibble(
    replicate = paste0("r", 1:6),
    male_signal = c(400, 350, 500, 0, 1, 2),
    female_signal = c(2, 1, 0, 300, 450, 380),
    evidence_ok = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
    n_cells = c(100, 5, 80, 60, NA, 90)
  )
}

test_that("predictSex classifies a signal table without reading markers", {
  out <- predictSex(verbose = FALSE, input = makeSignalTable(), modality = "ATAC",
                    species = "mouse_lemur", genome_build = "anything")   # no ATAC file needed
  expect_equal(out$results$replicate, paste0("r", 1:6))
  expect_equal(out$results$predicted_sex, c("M", "M", "M", "F", "F", "insufficient_evidence"))
  expect_true(all(c("ratio", "n_cells") %in% names(out$results)))
})

test_that("a signal table's n_cells column is gated by min_cells (default 10 for RNA)", {
  rna <- predictSex(verbose = FALSE, input = makeSignalTable(), modality = "RNA", species = "human")
  expect_equal(rna$results$predicted_sex[2], "insufficient_evidence")   # 5 cells
  expect_equal(rna$results$predicted_sex[5], "F")                       # NA cells: not gated
  atac <- predictSex(verbose = FALSE, input = makeSignalTable(), modality = "ATAC",
                     species = "human", genome_build = "hg38")
  expect_equal(atac$results$predicted_sex[2], "M")                      # ATAC: off by default
  atac10 <- predictSex(verbose = FALSE, input = makeSignalTable(), modality = "ATAC",
                       species = "human", genome_build = "hg38", min_cells = 10)
  expect_equal(atac10$results$predicted_sex[2], "insufficient_evidence")
})

test_that("a signal table takes reported_sex from a column, a column name, or a named vector", {
  st <- makeSignalTable()
  st$reported_sex <- c("male", "male", "female", "female", "female", "male")
  a <- predictSex(verbose = FALSE, input = st, modality = "ATAC", species = "human", genome_build = "hg38")
  expect_equal(a$results$sex_mismatch, c(FALSE, FALSE, TRUE, FALSE, FALSE, NA))   # insufficient_evidence: no call, NA
  st$donor_sex <- st$reported_sex; st$reported_sex <- NULL
  b <- predictSex(verbose = FALSE, input = st, modality = "ATAC", species = "human",
                  genome_build = "hg38", reported_sex = "donor_sex")
  expect_equal(b$results$sex_mismatch, a$results$sex_mismatch)
  c <- predictSex(verbose = FALSE, input = makeSignalTable(), modality = "ATAC", species = "human",
                  genome_build = "hg38", reported_sex = c(r3 = "F", r1 = "M"))
  expect_equal(c$results$reported_sex, c("M", NA, "F", NA, NA, NA))
})

test_that("a joint signal table is calibrated across all its rows", {
  set.seed(1)
  st <- tibble::tibble(replicate = paste0("r", 1:20),
                       male_signal = c(stats::rpois(10, 300), stats::rpois(10, 3)),
                       female_signal = c(stats::rpois(10, 3), stats::rpois(10, 300)),
                       reported_sex = rep(c("M", "F"), each = 10))
  out <- predictSex(verbose = FALSE, input = st, modality = "ATAC", species = "human", genome_build = "hg38")
  expect_equal(out$parameters$threshold_method, "reported_sex_calibration")
  expect_equal(out$results$predicted_sex, rep(c("M", "F"), each = 10))
})

test_that("a signal table is validated and replaces earlier classification columns", {
  st <- makeSignalTable()
  st$predicted_sex <- "old"; st$ratio <- -1
  out <- predictSex(verbose = FALSE, input = st, modality = "ATAC", species = "human", genome_build = "hg38")
  expect_equal(sum(names(out$results) == "predicted_sex"), 1)
  expect_false("old" %in% out$results$predicted_sex)
  dup <- makeSignalTable(); dup$replicate[2] <- "r1"
  expect_error(predictSex(verbose = FALSE, input = dup, modality = "ATAC", species = "human",
                          genome_build = "hg38"), "unique")
  neg <- makeSignalTable(); neg$male_signal[1] <- -1
  expect_error(predictSex(verbose = FALSE, input = neg, modality = "ATAC", species = "human",
                          genome_build = "hg38"), "negative")
})

test_that("a signal table warns about extraction-only arguments", {
  expect_warning(predictSex(verbose = FALSE, input = makeSignalTable(), modality = "RNA",
                            species = "human", min_total_signal = 10), "min_total_signal")
  expect_warning(predictSex(verbose = FALSE, input = makeSignalTable(), modality = "RNA",
                            species = "human", replicate_labels = "x"), "replicate_labels")
})

test_that("batch-mode rows with an extraction error keep NA calls in a signal table", {
  st <- makeSignalTable()
  st$error <- c(NA, NA, NA, NA, NA, "file missing")
  st$male_signal[6] <- NA; st$female_signal[6] <- NA
  out <- predictSex(verbose = FALSE, input = st, modality = "ATAC", species = "human", genome_build = "hg38")
  expect_true(is.na(out$results$predicted_sex[6]))
})

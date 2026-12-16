# ---------------------------------------------------------------------------
# seq2sex 0.2.0: new species, mouse ATAC markers, counts_type, case hints
# ---------------------------------------------------------------------------

test_that("bonobo and orangutan are refused with the reason (0.2.2)", {
  expect_error(getSexMarkers("bonobo", "RNA"), "Bonobo is not supported")
  expect_error(getSexMarkers("orangutan", "RNA"), "Orangutan is not supported")
  expect_false(any(c("bonobo_RNA.tsv", "orangutan_RNA.tsv") %in%
                   list.files(system.file("extdata", "markers", package = "seq2sex"))))
})

test_that("macaque markers have no ZFY (0.2.2)", {
  expect_false("ZFY" %in% getSexMarkers("macaque", "RNA")$gene)
})

test_that("mouse ATAC markers ship for mm39 and mm10, with the same regions apart from the Xist shift", {
  mm39 <- getSexMarkers(species = "mouse", assay = "ATAC", genome_build = "mm39")
  mm10 <- getSexMarkers(species = "mouse", assay = "ATAC", genome_build = "mm10")
  expect_equal(nrow(mm39), 5)  # Zfy1 / Zfy2 dropped in 0.2.3
  expect_equal(mm39$class, c("female", rep("male", 4)))
  expect_equal(mm39$chrom, c("chrX", rep("chrY", 4)))
  expect_false(any(mm39$start %in% c(796408, 2169408)))
  expect_true(all(mm39$end - mm39$start == 2001))
  expect_equal(mm10[mm10$chrom == "chrY", ], mm39[mm39$chrom == "chrY", ])  # chrY unchanged GRCm38 -> GRCm39
  expect_equal(mm10$start[1] - mm39$start[1], 956394)
})

test_that("ATAC markers for a species/build that has none still fail clearly", {
  expect_error(getSexMarkers(species = "mouse", assay = "ATAC", genome_build = "mm9"), "No marker reference")
})

# counts_type ---------------------------

makeNormTable <- function(n = 4) {
  tibble::tibble(replicate = paste0("r", seq_len(n)),
                 male_signal = rep(c(500, 0), length.out = n),
                 female_signal = rep(c(0, 500), length.out = n))
}

test_that("raw and raw_fractional input keep the default-threshold calls", {
  for (ct in c("raw", "raw_fractional")) {
    out <- predictSex(verbose = FALSE, input = makeNormTable(), modality = "RNA",
                      species = "human", counts_type = ct)
    expect_equal(out$results$predicted_sex, c("M", "F", "M", "F"))
    expect_equal(out$parameters$threshold_method, "default")
    expect_equal(out$parameters$counts_type, ct)
  }
})

test_that("normalized input gets no calls from the default thresholds", {
  for (ct in c("linear_normalized", "log_normalized")) {
    expect_warning(
      out <- predictSex(verbose = FALSE, input = makeNormTable(), modality = "RNA",
                        species = "human", counts_type = ct,
                        reported_sex = c(r1 = "M", r2 = "F")),
      "uncalibrated"
    )
    expect_equal(out$results$predicted_sex, rep("uncalibrated", 4))
    expect_true(all(is.na(out$results$sex_mismatch)))
    expect_true(all(is.finite(out$results$ratio)))
    expect_equal(out$parameters$threshold_method, "uncalibrated")
    expect_true(is.na(out$parameters$male_threshold))
  }
})

test_that("normalized input keeps insufficient_evidence and allows manual thresholds", {
  st <- makeNormTable(); st$evidence_ok <- c(TRUE, TRUE, TRUE, FALSE)
  out <- suppressWarnings(predictSex(verbose = FALSE, input = st, modality = "RNA", species = "human",
                                     counts_type = "log_normalized"))
  expect_equal(out$results$predicted_sex[4], "insufficient_evidence")
  man <- predictSex(verbose = FALSE, input = makeNormTable(), modality = "RNA", species = "human",
                    counts_type = "linear_normalized", male_threshold = 1, female_threshold = 0.1)
  expect_equal(man$results$predicted_sex, c("M", "F", "M", "F"))
  expect_equal(man$parameters$threshold_method, "manual")
})

test_that("normalized input calibrated on reported sex gives calls", {
  st <- tibble::tibble(replicate = paste0("r", 1:8),
                       male_signal = c(300, 280, 350, 310, 1, 0, 2, 1),
                       female_signal = c(1, 0, 2, 1, 400, 380, 420, 390))
  rs <- stats::setNames(rep(c("M", "F"), each = 4), st$replicate)
  out <- predictSex(verbose = FALSE, input = st, modality = "RNA", species = "human",
                    counts_type = "log_normalized", reported_sex = rs)
  expect_equal(out$parameters$threshold_method, "reported_sex_calibration")
  expect_equal(out$results$predicted_sex, rep(c("M", "F"), each = 4))
})

test_that("counts_type warns for ATAC/WGS files and min_total_signal on normalized input", {
  testthat::local_mocked_bindings(
    extractWGS = function(...) tibble::tibble(replicate = "a", male_signal = 1, female_signal = 2,
                                              evidence_ok = TRUE),
    .package = "seq2sex"
  )
  expect_warning(out <- predictSex(verbose = FALSE, input = "a.bam", modality = "WGS",
                                   species = "human", counts_type = "log_normalized"),
                 "always raw")
  expect_equal(out$parameters$counts_type, "raw")
  counts <- makeTestCounts()
  expect_warning(
    predictSex(verbose = FALSE, input = counts, modality = "RNA", species = "human",
               female_markers = "geneX1", male_markers = c("geneY1", "geneY2"),
               replicate_labels = colnames(counts), counts_type = "linear_normalized",
               min_total_signal = 100, male_threshold = 1, female_threshold = 0.1),
    "not a sequencing"
  )
  expect_error(predictSex(input = makeNormTable(), modality = "RNA", species = "human",
                          counts_type = "scaled"))
})

test_that("uncalibrated has a palette colour and is not a mismatch in plots", {
  expect_true("uncalibrated" %in% names(seq2sexPalette()))
  expect_equal(.mismatchCategory("uncalibrated", "M"), "uncalibrated")
  expect_true(is.na(.isSexMismatch("uncalibrated", "F")))
})

# case hints ---------------------------

test_that("matching stays exact, and a case-only match is explained", {
  counts <- makeTestCounts()
  rownames(counts) <- c("Xist", "Ddx3y", "Kdm5d", "Gapdh", "Actb")   # mouse-style symbols
  expect_error(
    extractRNA(counts, getSexMarkers("human", "RNA"), replicate_labels = colnames(counts)),
    "different letter case \\(XIST as Xist"
  )
  # mouse markers on the same matrix match exactly, no hint
  sig <- extractRNA(counts, getSexMarkers("mouse", "RNA"), replicate_labels = colnames(counts))
  expect_equal(nrow(sig), 4)
})

test_that("the case hint also reaches the single-sex warning and the too-few-markers error", {
  counts <- makeTestCounts()
  rownames(counts) <- c("XIST", "Ddx3y", "Kdm5d", "Gapdh", "Actb")
  # XIST matches exactly; both Y markers only by case -> male class absent
  expect_warning(
    extractRNA(counts, getSexMarkers("human", "RNA"), replicate_labels = colnames(counts)),
    "DDX3Y as Ddx3y"
  )
  rownames(counts) <- c("XIST", "DDX3Y", "Kdm5d", "Gapdh", "Actb")
  expect_error(
    extractRNA(counts, getSexMarkers("human", "RNA"), replicate_labels = colnames(counts)),
    "KDM5D as Kdm5d"
  )
})

test_that(".caseHint is empty when nothing matches by case", {
  expect_identical(.caseHint(.caseMatches(c("XIST"), c("GAPDH"))), "")
})

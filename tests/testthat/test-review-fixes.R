# Behaviour added for 1.1.0: reported-sex parsing, sample order, warnings, stored thresholds, normalized absence calls

own <- function(...) predictSex(..., male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))

test_that("RNA samples keep the order they first appear in, so unnamed donor_labels match", {
  counts <- makeTestCounts()[, c("s3", "s1", "s4", "s2")]
  res <- suppressWarnings(own(counts, modality = "RNA", species = "human", sample_labels = colnames(counts),
                              donor_labels = c("d3", "d1", "d4", "d2"), verbose = FALSE))
  expect_equal(res$results$sample, c("s3", "s1", "s4", "s2"))
  expect_equal(res$results$donor, c("d3", "d1", "d4", "d2"))
})

test_that("a named reported_sex that matches no sample, or only some, warns", {
  counts <- makeTestCounts()
  expect_warning(own(counts, modality = "RNA", species = "human", sample_labels = colnames(counts),
                     reported_sex = c(S1 = "M", S2 = "M"), verbose = FALSE),
                 "None of the 4 sample names")
  expect_warning(own(counts, modality = "RNA", species = "human", sample_labels = colnames(counts),
                     reported_sex = c(s1 = "M", s2 = "M"), verbose = FALSE),
                 "2 of 4 samples have no entry in reported_sex")
})

test_that("a batch with failed files warns how many failed", {
  expect_warning(predictSex(c("/no/a.bam", "/no/b.bam"), modality = "WGS", verbose = FALSE), "All 2 files failed")
})

test_that("the results table carries the thresholds and pseudocount it was called with", {
  counts <- makeTestCounts()
  res <- own(counts, modality = "RNA", species = "human", sample_labels = colnames(counts),
             male_threshold = 3, female_threshold = 0.2, verbose = FALSE)
  expect_equal(attr(res$results, "male_threshold"), 3)
  expect_equal(attr(res$results, "female_threshold"), 0.2)
  expect_equal(attr(res$results, "pseudocount"), 1)
  r <- seq2sex:::.resolvePredictSexInput(res$results, NULL, NULL)
  expect_equal(c(r$male_threshold, r$female_threshold, r$pseudocount), c(3, 0.2, 1))
})

test_that("classifySex checks its thresholds and pseudocount", {
  expect_error(classifySex(1, 1, male_threshold = NA), "single number")
  expect_error(classifySex(1, 1, male_threshold = c(2, 3)), "single number")
  expect_error(classifySex(1, 1, pseudocount = -1), "pseudocount")
})

test_that("a numeric data frame is read as a count matrix; other data frames stop clearly", {
  counts <- makeTestCounts()
  res <- own(as.data.frame(counts), modality = "RNA", species = "human", sample_labels = colnames(counts),
             verbose = FALSE)
  expect_equal(nrow(res$results), 4)
  df <- data.frame(gene = rownames(counts), counts)
  expect_error(own(df, modality = "RNA", species = "human", verbose = FALSE), "not all of its columns are numbers")
})

test_that("on normalized input, calls that rest on the absent marker class become insufficient_evidence", {
  set.seed(1)
  m <- matrix(rpois(20 * 500, 1), 500, 20, dimnames = list(c("XIST", "TSIX", paste0("g", 1:498)), paste0("s", 1:20)))
  m["XIST", 1:10] <- 0
  m["XIST", 11:20] <- 200
  res <- suppressWarnings(predictSex(m, modality = "RNA", species = "human", sample_labels = colnames(m),
                                     counts_type = "normalized", verbose = FALSE))
  expect_false(any(res$results$predicted_sex == "M"))
  expect_true(all(res$results$predicted_sex[1:10] == "insufficient_evidence"))
  expect_match(res$parameters$threshold_note, "on normalized input their depth cannot be checked")
  expect_null(attributes(res$results$predicted_sex))
})

test_that("a WGS file without chrY in its header is not called, with a warning", {
  idx <- data.frame(chrom = c("chr1", "chrX"), length = c(248956422, 156040895), n_mapped = c(1e6, 3e5),
                    n_unmapped = 0)
  markers <- getSexMarkers("human", "WGS")
  expect_warning(out <- seq2sex:::.summariseWGS(idx, markers, "s", "s.bam"), "male marker chromosomes")
  expect_false(out$evidence_ok)
})

test_that("WGS marker counts are named by the markers, whatever the file calls its chromosomes", {
  idx <- data.frame(chrom = c("X", "Y"), length = c(156040895, 57227415), n_mapped = c(3e5, 1e5), n_unmapped = 0)
  out <- seq2sex:::.summariseWGS(idx, getSexMarkers("human", "WGS"), "s", "s.bam")
  expect_setequal(attr(out, "marker_counts")$feature, c("chrX", "chrY"))
})

test_that("getSexMarkers takes modality", {
  expect_equal(getSexMarkers("human", modality = "RNA"), getSexMarkers("human", "RNA"))
  expect_false("assay" %in% names(formals(getSexMarkers)))
})

test_that("extractRNA adds reported_sex from a metadata column or a per-sample vector", {
  data(sample_data)
  markers <- getSexMarkers("human", modality = "RNA")
  a <- extractRNA(sample_data, markers, sample_labels = "sample", reported_sex = "reported_sex")
  expect_true(all(a$reported_sex %in% c("M", "F", "male", "female")))
  b <- extractRNA(sample_data, markers, sample_labels = "sample",
                  reported_sex = stats::setNames(a$reported_sex, a$sample))
  expect_equal(b$reported_sex, a$reported_sex)
  expect_false(is.null(attr(b, "marker_counts")))
})

test_that("a one-sample file takes one reported_sex value", {
  r <- tibble::tibble(sample = "s", male_signal = 1, female_signal = 2)
  expect_equal(seq2sex:::.withOneReportedSex(r, "female")$reported_sex, "female")
  expect_error(seq2sex:::.withOneReportedSex(r, c("F", "M")), "one value")
})

test_that("own ATAC regions with a repeated or non-text name keep one label each", {
  m <- tibble::tibble(chrom = "chrX", start = c(99, 299), end = c(200, 400), class = "female",
                      name = c("FIRRE", "FIRRE"))
  expect_equal(seq2sex:::.atacFeatureNames(m), c("FIRRE (chrX:100-200)", "FIRRE (chrX:300-400)"))
  own_m <- seq2sex:::.overrideMarkers(getSexMarkers("human", "ATAC", genome_build = "hg38"), "ATAC",
                                      female_markers = data.frame(chrom = "chrX", start = 1, end = 100, name = 7L),
                                      male_markers = NULL)
  expect_type(own_m$name, "character")
})

test_that("plotMarkers lists ambiguous calls apart from mismatches", {
  df <- data.frame(sample = c("a", "b"), reported_sex = c("M", "F"), predicted_sex = c("F", "ambiguous"),
                   mismatch = c(TRUE, TRUE))
  sub <- seq2sex:::.mismatchSubtitle(df)
  expect_match(sub, "Mismatch: a")
  expect_match(sub, "Ambiguous call: b")
})

test_that("plotMarkers takes an RNA object and markers by position", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("tidyr")
  counts <- makeTestCounts()
  p <- plotMarkers(counts, makeTestMarkers(), sample_labels = colnames(counts), verbose = FALSE)
  expect_s3_class(p, "ggplot")
  p2 <- plotMarkers(as.data.frame(counts), markers = makeTestMarkers(), sample_labels = colnames(counts),
                    verbose = FALSE)
  expect_equal(p2$data$value, p$data$value)
})

test_that("the RNA and WGS extractors take reported_sex next to the sample arguments, as extractATAC does", {
  expect_equal(names(formals(extractWGS))[3], "reported_sex")
  expect_equal(names(formals(extractRNABam))[3], "reported_sex")
  expect_equal(names(formals(extractRNA))[4], "reported_sex")
  expect_error(extractWGS("missing.bam", getSexMarkers("human", "WGS"), reported_sex = c("F", "M")), "one value")
})

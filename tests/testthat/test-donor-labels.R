# donor_labels: which donor each replicate comes from, and whether the calls
# of a donor's replicates agree.

donor_signal <- function() {
  data.frame(replicate = c("a1", "a2", "b1", "b2", "c1", "d1", "d2"),
             male_signal = c(500, 400, 2, 3, 1, 600, 5),
             female_signal = c(5, 4, 300, 200, 150, 6, 400),
             donor = c("A", "A", "B", "B", "C", "D", "D"))
}

test_that("a signal-table column gives the donors, and a donor with M and F calls is flagged", {
  expect_warning(
    r <- predictSex(donor_signal(), modality = "ATAC", donor_labels = "donor",
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE),
    "1 donor\\(s\\) have replicates called both M and F: D")
  expect_equal(r$results$donor, c("A", "A", "B", "B", "C", "D", "D"))
  d <- r$donors
  expect_equal(d$donor, c("A", "B", "C", "D"))
  expect_equal(d$n_replicates, c(2L, 2L, 1L, 2L))
  expect_equal(d$donor_sex, c("M", "F", "F", "conflicting"))
  expect_equal(d$calls_agree, c(TRUE, TRUE, NA, FALSE))
})

test_that("a named vector works, and unlisted replicates get an NA donor", {
  sig <- donor_signal()[1:4, 1:3]
  map <- c(a1 = "A", a2 = "A", b1 = "B")
  expect_warning(r <- predictSex(sig, modality = "ATAC", donor_labels = map, verbose = FALSE),
                 "1 replicate\\(s\\) are not in donor_labels")
  expect_equal(r$results$donor, c("A", "A", "B", NA))
  expect_equal(r$donors$n_replicates, c(2L, 1L))
})

test_that("without donor_labels the output is unchanged", {
  r <- predictSex(donor_signal(), modality = "ATAC", verbose = FALSE)
  expect_equal(names(r), c("results", "parameters"))
})

test_that("one replicate per donor is noted, not flagged", {
  expect_message(predictSex(donor_signal()[c(1, 3, 5), ], modality = "ATAC", donor_labels = "donor"),
                 "Each donor has one replicate")
})

test_that("ambiguous and uncalled replicates are counted but do not make a conflict", {
  sig <- data.frame(replicate = c("x1", "x2", "x3"), male_signal = c(500, 30, 0),
                    female_signal = c(5, 100, 0), evidence_ok = c(TRUE, TRUE, FALSE))
  r <- predictSex(sig, modality = "ATAC", donor_labels = c(x1 = "X", x2 = "X", x3 = "X"),
                  male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE)
  expect_equal(r$results$predicted_sex, c("M", "ambiguous", "insufficient_evidence"))
  expect_equal(unlist(r$donors[, c("n_M", "n_F", "n_ambiguous", "n_not_called")], use.names = FALSE),
               c(1L, 0L, 1L, 1L))
  expect_equal(r$donors$donor_sex, "M")
  expect_true(is.na(r$donors$calls_agree))
})

test_that("a replicate listed under two donors is an error", {
  expect_error(predictSex(donor_signal(), modality = "ATAC", donor_labels = c(a1 = "A", a1 = "B"),
                          verbose = FALSE),
               "Each replicate must come from one donor")
  expect_error(predictSex(donor_signal(), modality = "ATAC", donor_labels = "no_such_column", verbose = FALSE),
               "donor_labels must be a column of the signal table")
})

test_that("per-cell donor labels are read next to the replicate labels", {
  meta <- data.frame(replicate = c("r1", "r1", "r2", "r3"), donor = c("A", "A", "A", "B"))
  map <- seq2sex:::.resolveDonorLabels("donor", data.frame(replicate = c("r1", "r2", "r3")), NULL,
                                       "replicate", meta)
  expect_equal(map, c(r1 = "A", r2 = "A", r3 = "B"))
  meta$donor[2] <- "B"
  expect_error(seq2sex:::.addDonors(tibble::tibble(replicate = "r1", predicted_sex = "M"),
                                    seq2sex:::.resolveDonorLabels("donor", data.frame(replicate = "r1"), NULL,
                                                                  "replicate", meta), FALSE),
               "more than one")
})

test_that("batch mode matches an unnamed donor_labels to the files by position", {
  res <- data.frame(replicate = c("f1", "f2", "f3"))
  expect_equal(seq2sex:::.resolveDonorLabels(c("A", "A", "B"), res, c("f1.tsv.gz", "f2.tsv.gz", "f3.tsv.gz"),
                                             NULL, NULL, n_files = 3),
               c(f1 = "A", f2 = "A", f3 = "B"))
})

test_that("predictSex reads donor_labels from Seurat metadata", {
  testthat::skip_if_not_installed("Seurat")
  counts <- makeTestCellCounts()
  object <- suppressWarnings(Seurat::CreateSeuratObject(
    counts = counts,
    meta.data = data.frame(replicate = makeTestCellReplicates(), donor = "D1", row.names = colnames(counts))))
  expect_warning(
    r <- predictSex(object, modality = "RNA", species = "human", replicate_labels = "replicate",
                    donor_labels = "donor", min_cells = 1, male_markers = c("geneY1", "geneY2"),
                    female_markers = "geneX1", male_threshold = 1, female_threshold = 0.1, verbose = FALSE),
    "D1")
  expect_equal(r$results$donor, c("D1", "D1"))
  expect_equal(r$donors$calls_agree, FALSE)
})

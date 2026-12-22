# Peak matrices without chrY features: sex is called from the female regions
# alone, scaled to the counts on chr21.

atac_markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")

# Donors x 40 cells; females have ~20x the female-region signal of males.
# tiles = TRUE lays the chr21 features on a 500 bp grid.
chrx_matrix <- function(sex, tiles = FALSE, ref_rate = 15, seed = 1) {
  set.seed(seed)
  fem <- atac_markers[atac_markers$class == "female", ]
  st <- if (tiles) seq(5e6, by = 500, length.out = 300) else sort(sample(5e6:4.6e7, 300))
  feats <- c(sprintf("chrX-%d-%d", fem$start + 10, fem$start + 400),
             sprintf("chr21-%d-%d", st, st + if (tiles) 499 else 500), "chr1-100-600")
  donor <- rep(paste0("d", seq_along(sex)), each = 40)
  cell_sex <- rep(sex, each = 40)
  m <- matrix(0, length(feats), length(donor), dimnames = list(feats, paste0("c", seq_along(donor))))
  nf <- nrow(fem)
  for (j in seq_along(donor)) {
    m[nf + 1:300, j] <- stats::rpois(300, ref_rate)
    m[1:nf, j] <- stats::rpois(nf, if (cell_sex[j] == "F") 3 else 0.15)
  }
  list(counts = Matrix::Matrix(m, sparse = TRUE), donor = donor, sex = sex)
}

test_that("a peak matrix without chrY is called from chrX alone", {
  x <- chrx_matrix(rep(c("F", "M"), each = 4))
  sig <- extractATACMatrix(x$counts, atac_markers, replicate_labels = x$donor)
  expect_true(all(c("female_counts", "autosomal_reference_counts") %in% names(sig)))
  expect_equal(sig$absent_marker_class, rep("male", 8))
  expect_equal(sig$female_signal, 1e6 * sig$female_counts / sig$autosomal_reference_counts)

  r <- predictSex(x$counts, modality = "ATAC", species = "human", genome_build = "hg38",
                  replicate_labels = x$donor, reported_sex = setNames(x$sex, paste0("d", 1:8)), verbose = FALSE)
  expect_equal(r$results$predicted_sex, x$sex)
  expect_false(any(r$results$sex_mismatch))
  expect_equal(r$parameters$threshold_method, "auto_detected")
  expect_match(r$parameters$threshold_note, "female regions alone")
})

test_that("few replicates use the default chrX-only cutoffs, conservatively", {
  x <- chrx_matrix(c("F", "M"))
  r <- predictSex(x$counts, modality = "ATAC", species = "human", genome_build = "hg38",
                  replicate_labels = x$donor, verbose = FALSE)
  expect_equal(r$parameters$threshold_method, "default")
  sig <- r$results$female_signal
  expected <- ifelse(sig >= 5500, "F", ifelse(sig < 1500, "M", "ambiguous"))
  expect_equal(r$results$predicted_sex, expected)
})

test_that("shallow replicates are insufficient_evidence", {
  x <- chrx_matrix(rep(c("F", "M"), each = 4), ref_rate = 1)  # ~12,000 chr21 counts per donor
  r <- predictSex(x$counts, modality = "ATAC", species = "human", genome_build = "hg38",
                  replicate_labels = x$donor, verbose = FALSE)
  expect_true(all(r$results$predicted_sex == "insufficient_evidence"))
})

test_that("one sex only is not split into two groups", {
  x <- chrx_matrix(rep("M", 8))
  r <- predictSex(x$counts, modality = "ATAC", species = "human", genome_build = "hg38",
                  replicate_labels = x$donor, verbose = FALSE)
  expect_equal(r$parameters$threshold_method, "default")
  expect_true(all(r$results$predicted_sex == "M"))
})

test_that("chrX-only calls are refused where they are not supported", {
  # tile matrix
  x <- chrx_matrix(rep(c("F", "M"), each = 4), tiles = TRUE)
  expect_error(extractATACMatrix(x$counts, atac_markers, replicate_labels = x$donor), "not a tile matrix")
  # thresholds by hand
  x <- chrx_matrix(rep(c("F", "M"), each = 4))
  expect_error(predictSex(x$counts, modality = "ATAC", species = "human", genome_build = "hg38",
                          replicate_labels = x$donor, male_threshold = 0.5, female_threshold = 0.1,
                          verbose = FALSE), "Leave male_threshold and female_threshold unset")
  # markers without the reference (own markers)
  own <- atac_markers
  attr(own, "species") <- NULL
  expect_error(extractATACMatrix(x$counts, own, replicate_labels = x$donor), "only possible for human")
  # mouse
  mm <- getSexMarkers("mouse", "ATAC", genome_build = "mm39")
  rownames(x$counts)[1] <- sprintf("chrX-%d-%d", mm$start[mm$class == "female"][1], mm$end[mm$class == "female"][1])
  expect_error(extractATACMatrix(x$counts, mm, replicate_labels = x$donor), "no features on chrY")
})

test_that("a matrix with chrY is called as before and reports the chr21 counts", {
  x <- chrx_matrix(rep(c("F", "M"), each = 4))
  y <- x$counts
  rownames(y)[nrow(y)] <- sprintf("chrY-%d-%d", atac_markers$start[atac_markers$class == "male"][1],
                                  atac_markers$end[atac_markers$class == "male"][1])
  sig <- extractATACMatrix(y, atac_markers, replicate_labels = x$donor)
  expect_true("autosomal_reference_counts" %in% names(sig))
  expect_true(all(sig$autosomal_reference_counts > 0))
  expect_false("absent_marker_class" %in% names(sig))
})

test_that("a dense table without chrY gives the same chrX-only signal", {
  x <- chrx_matrix(rep(c("F", "M"), each = 4))
  f <- tempfile(fileext = ".tsv.gz")
  m <- as.matrix(x$counts)
  con <- gzfile(f, "w")
  writeLines(paste(c("feature", colnames(m)), collapse = "\t"), con)
  writeLines(paste(rownames(m), apply(m, 1, paste, collapse = "\t"), sep = "\t"), con)
  close(con)
  meta <- data.frame(donor = x$donor, row.names = colnames(m))
  a <- extractATACMatrix(f, atac_markers, replicate_labels = "donor", cell_metadata = meta)
  b <- extractATACMatrix(x$counts, atac_markers, replicate_labels = x$donor)
  expect_equal(a$autosomal_reference_counts, b$autosomal_reference_counts)
  expect_equal(a$female_signal, b$female_signal)
})

test_that("a mouse peak matrix without chrY is called from chrX alone, against chr19", {
  mm <- getSexMarkers("mouse", "ATAC", genome_build = "mm10")
  expect_equal(sum(mm$class == "female"), 3)
  fem <- mm[mm$class == "female", ]
  set.seed(2)
  st <- sort(sample(5e6:6e7, 300))
  feats <- c(sprintf("chrX-%d-%d", fem$start + 10, fem$start + 400), sprintf("chr19-%d-%d", st, st + 500))
  sex <- rep(c("F", "M"), each = 4)
  donor <- rep(paste0("d", 1:8), each = 40)
  m <- matrix(0, length(feats), length(donor), dimnames = list(feats, paste0("c", seq_along(donor))))
  for (j in seq_along(donor)) {
    m[3 + 1:300, j] <- stats::rpois(300, 15)
    m[1:3, j] <- stats::rpois(3, if (sex[(j - 1) %/% 40 + 1] == "F") 3 else 0.1)
  }
  x <- Matrix::Matrix(m, sparse = TRUE)
  r <- predictSex(x, modality = "ATAC", species = "mouse", genome_build = "mm10", replicate_labels = donor,
                  verbose = FALSE)
  expect_equal(r$results$predicted_sex, sex)
  expect_equal(r$parameters$threshold_method, "auto_detected")
  # two replicates only: default mouse cutoffs (M below 200, F from 1,000)
  r2 <- predictSex(x[, 1:80], modality = "ATAC", species = "mouse", genome_build = "mm10",
                   replicate_labels = donor[1:80], verbose = FALSE)
  s <- r2$results$female_signal
  expect_equal(r2$results$predicted_sex, ifelse(s >= 1000, "F", ifelse(s < 200, "M", "ambiguous")))
})

test_that("a matrix without chrY needs 50,000 reference counts per replicate", {
  mk <- .withChrXOnlyReference(atac_markers)
  ref <- which(mk$class == "reference")
  fem <- which(mk$class == "female")
  # one cell per replicate: just under and just at the minimum
  m <- matrix(0, nrow(mk), 2, dimnames = list(NULL, c("c1", "c2")))
  m[fem, ] <- 10
  m[ref, ] <- c(49999, 50000)
  out <- .summariseChrXOnly(Matrix::Matrix(m, sparse = TRUE), mk, c("under", "at"))
  expect_equal(out$replicate, c("under", "at"))
  expect_equal(out$autosomal_reference_counts, c(49999, 50000))
  expect_equal(out$evidence_ok, c(FALSE, TRUE))
})

# Batch mode, threshold routing and helper fixes in predictSex()

# RNA count tables in a temporary folder: one column per replicate, male replicates
# without female marker counts and female replicates without male marker counts
write_count_table <- function(path, replicates, male, seed = 1) {
  set.seed(seed)
  mk <- getSexMarkers("human", "RNA")
  genes <- c(mk$gene, paste0("G", 1:200))
  m <- vapply(seq_along(replicates), function(j) {
    v <- stats::rpois(length(genes), 50)
    v[genes %in% mk$gene[mk$class == if (male[j]) "female" else "male"]] <- 0
    as.numeric(v)
  }, numeric(length(genes)))
  colnames(m) <- replicates
  utils::write.table(data.frame(gene_id = genes, gene_name = genes, m, check.names = FALSE), path,
                     sep = "\t", quote = FALSE, row.names = FALSE)
  path
}

count_dir <- function() {
  d <- file.path(tempdir(), paste0("core_fixes_", sample.int(1e6, 1)))
  dir.create(d)
  d
}

# ---------------------------------------------------------------------------
# B4: manual thresholds are checked before anything is read
# ---------------------------------------------------------------------------

test_that("invalid manual thresholds stop before any file is read", {
  files <- c("/no/such/a.bam", "/no/such/b.bam")
  expect_error(predictSex(files, modality = "WGS", male_threshold = 0.1, female_threshold = 1, verbose = FALSE),
               "male_threshold greater than female_threshold")
  expect_error(predictSex(files, modality = "WGS", male_threshold = NA_real_, female_threshold = 0.1,
                          verbose = FALSE), "positive numbers")
  expect_error(predictSex(files, modality = "WGS", male_threshold = 1, female_threshold = 0, verbose = FALSE),
               "positive numbers")
})

# ---------------------------------------------------------------------------
# B3: replicate names in batch mode
# ---------------------------------------------------------------------------

test_that("batch mode stops before reading when files would share a replicate name", {
  expect_error(predictSex(c("/no/a/S1.bam", "/no/b/S1.bam"), modality = "WGS", verbose = FALSE),
               "same replicate name \\('S1'\\).*replicate_labels")
  expect_error(predictSex(c("/no/a.bam", "/no/b.bam"), modality = "WGS", replicate_labels = c("x", "x"),
                          verbose = FALSE), "same replicate name")
})

test_that("batch error rows are named like the replicates of files that were read", {
  r <- predictSex(c("/no/S1/outs/S1.tsv.gz", "/no/S2.bam"), modality = "WGS", verbose = FALSE)
  expect_equal(r$results$replicate, c(seq2sex:::.replicateNameFromPath("/no/S1/outs/S1.tsv.gz"), "S2"))
  expect_true(all(!is.na(r$results$error)))
  expect_equal(names(r$results)[ncol(r$results)], "error")
})

# ---------------------------------------------------------------------------
# A5: a parallel job that returns no table still gets a row
# ---------------------------------------------------------------------------

test_that("a parallel job that returns NULL or an error object gets an error row", {
  skip_if_not_installed("pbmcapply")
  d <- count_dir()
  f1 <- write_count_table(file.path(d, "s1.tsv"), "s1", TRUE)
  local_mocked_bindings(pbmclapply = function(X, FUN, ...) {
    list(FUN(X[[1]]), NULL, structure("Error : boom\n", class = "try-error"))
  }, .package = "pbmcapply")
  r <- suppressWarnings(predictSex(c(f1, file.path(d, "s2.tsv"), file.path(d, "s3.tsv")), modality = "RNA",
                                   n_cores = 2, verbose = FALSE))
  expect_equal(nrow(r$results), 3)
  expect_equal(r$results$replicate, c("s1", "s2", "s3"))
  expect_true(is.na(r$results$error[1]))
  expect_match(r$results$error[2], "stopped without a result")
  expect_match(r$results$error[3], "boom")
})

# ---------------------------------------------------------------------------
# B2: reported_sex in batch mode
# ---------------------------------------------------------------------------

test_that("batch mode takes a named reported_sex for files with several replicates", {
  d <- count_dir()
  a <- write_count_table(file.path(d, "a.counts.tsv"), c("A1", "A2"), c(TRUE, FALSE), seed = 2)
  b <- write_count_table(file.path(d, "b.counts.tsv"), c("B1", "B2"), c(FALSE, TRUE), seed = 3)
  r <- predictSex(c(a, b), modality = "RNA", reported_sex = c(B2 = "M", A1 = "M", A2 = "M", B1 = "F"),
                  verbose = FALSE)
  expect_equal(r$results$replicate, c("A1", "A2", "B1", "B2"))
  expect_equal(r$results$reported_sex, c("M", "M", "F", "M"))
  expect_equal(r$results$predicted_sex, c("M", "F", "F", "M"))
  expect_equal(r$results$sex_mismatch, c(FALSE, TRUE, FALSE, FALSE))
})

test_that("batch mode matches an unnamed reported_sex by file, for files with one replicate", {
  d <- count_dir()
  a <- write_count_table(file.path(d, "a.counts.tsv"), "A", TRUE, seed = 2)
  b <- write_count_table(file.path(d, "b.counts.tsv"), c("B1", "B2"), c(FALSE, TRUE), seed = 3)
  c1 <- write_count_table(file.path(d, "c.counts.tsv"), "C", FALSE, seed = 4)
  expect_warning(
    r <- predictSex(c(a, b, c1), modality = "RNA", reported_sex = c("M", "F", "M"), verbose = FALSE),
    "one value per file, but 1 file\\(s\\) gave more than one replicate"
  )
  expect_equal(r$results$replicate, c("A", "B1", "B2", "C"))
  expect_equal(r$results$reported_sex, c("M", NA, NA, "M"))
  expect_equal(r$results$sex_mismatch, c(FALSE, NA, NA, TRUE))
})

# ---------------------------------------------------------------------------
# A6: a file that gives several replicates keeps their names
# ---------------------------------------------------------------------------

test_that("a length-1 replicate_labels does not rename every replicate of a matrix file", {
  local_mocked_bindings(extractATAC = function(...) {
    tibble::tibble(replicate = c("c1", "c2"), male_signal = c(100, 0), female_signal = c(5, 200),
                   evidence_ok = TRUE)
  })
  expect_warning(
    r <- predictSex("/no/such/matrix.h5", modality = "ATAC", genome_build = "hg38", replicate_labels = "S",
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE),
    "replicate_labels.*gave 2 replicates"
  )
  expect_equal(r$results$replicate, c("c1", "c2"))
})

# ---------------------------------------------------------------------------
# A11: a single marker class in some replicates only
# ---------------------------------------------------------------------------

test_that("replicates with and without a marker class cannot share thresholds", {
  st <- data.frame(replicate = paste0("r", 1:8), male_signal = c(100, 120, 90, 1, 1, 2, 0, 80),
                   female_signal = c(1, 2, 1, 900, 800, 1000, 700, 0),
                   absent_marker_class = c(rep(NA, 7), "female"))
  expect_error(predictSex(st, modality = "RNA", verbose = FALSE),
               "1 of 8 replicates have no female marker genes.*separate")
  st$absent_marker_class[1] <- "male"
  expect_error(predictSex(st, modality = "RNA", verbose = FALSE),
               "some replicates have no female marker genes and others have no male marker genes")
  # Manual thresholds cannot mix them either
  expect_error(predictSex(st, modality = "RNA", male_threshold = 1, female_threshold = 0.1, verbose = FALSE),
               "cannot share thresholds")
})

test_that("a failed batch row does not stop single-marker-class or chrX-only thresholds", {
  st <- data.frame(replicate = paste0("r", 1:4), male_signal = c(100, 0, 50, NA), female_signal = c(0, 0, 0, NA),
                   absent_marker_class = c("female", "female", "female", NA), error = c(NA, NA, NA, "failed"))
  r <- predictSex(st, modality = "RNA", verbose = FALSE)
  expect_equal(r$parameters$threshold_method, "default")
  expect_equal(r$parameters$markers_used, "male_only")
})

# ---------------------------------------------------------------------------
# B1: chrX-only batch with a failed file
# ---------------------------------------------------------------------------

test_that("a chrX-only batch with a failed file is still called from chrX alone", {
  st <- data.frame(replicate = paste0("r", 1:8), male_signal = 0,
                   female_signal = c(100, 120, 90, 6000, 7000, 8000, 6500, NA),
                   autosomal_reference_counts = c(rep(1e5, 7), NA), absent_marker_class = c(rep("male", 7), NA),
                   error = c(rep(NA, 7), "failed"))
  r <- predictSex(st, modality = "ATAC", verbose = FALSE)
  expect_equal(r$parameters$threshold_method, "auto_detected")
  expect_equal(r$parameters$markers_used, "female_only")
  expect_equal(r$results$predicted_sex, c("M", "M", "M", "F", "F", "F", "F", NA))
  expect_error(predictSex(st, modality = "ATAC", male_threshold = 1, female_threshold = 0.1, verbose = FALSE),
               "no chrY features")
})

# ---------------------------------------------------------------------------
# C1: zero ratios (pseudocount 0) are used for calibration
# ---------------------------------------------------------------------------

test_that("replicates with a ratio of 0 are kept for calibration", {
  st <- data.frame(replicate = paste0("r", 1:12), male_signal = c(rep(0, 6), rep(0.9, 6)),
                   female_signal = c(rep(1, 6), rep(0.5, 6)), reported_sex = rep(c("F", "M"), each = 6))
  r <- predictSex(st, modality = "WGS", verbose = FALSE)
  expect_equal(r$parameters$threshold_method, "auto_detected")
  expect_equal(r$results$predicted_sex, rep(c("F", "M"), each = 6))
  # With a positive pseudocount nothing changes
  th <- seq2sex:::.chooseThresholds(c(rep(0, 6), rep(90, 6)), c(rep(100, 6), rep(50, 6)), rep(NA, 12), 1,
                                    c(male = 0.5, female = 0.2), TRUE, 1.0, "both")
  expect_equal(th$method, "auto_detected")
})

# ---------------------------------------------------------------------------
# C2: disagreeing reported sex warns also when it named the groups
# ---------------------------------------------------------------------------

test_that("the disagreeing reported sex warning is given when reported sex names the groups", {
  st <- data.frame(replicate = paste0("r", 1:12),
                   male_signal = c(rep(50, 6), rep(500000, 6)) * c(1, 1.1, 0.9, 1.05, 0.95, 1), female_signal = 1000)
  st$reported_sex <- c("F", "F", "F", "F", "M", "M", "M", "M", "M", "F", NA, NA)
  muffle_unusual <- function(w) if (grepl("unusual", conditionMessage(w))) invokeRestart("muffleWarning")
  expect_warning(withCallingHandlers(r <- predictSex(st, modality = "ATAC", verbose = FALSE),
                                     warning = muffle_unusual), "only 7 of 10")
  expect_equal(r$parameters$threshold_method, "auto_detected")
  expect_match(r$parameters$threshold_note, "Only 7 of 10")
})

# ---------------------------------------------------------------------------
# C3: the pseudocount actually used is recorded
# ---------------------------------------------------------------------------

test_that("parameters$pseudocount records the pseudocount used", {
  st <- data.frame(replicate = paste0("r", 1:3), male_signal = c(100, 0, 50), female_signal = 0,
                   absent_marker_class = "female")
  expect_warning(r <- predictSex(st, modality = "RNA", pseudocount = 0, verbose = FALSE), "pseudocount 1 is used")
  expect_equal(r$parameters$pseudocount, 1)
  chrx <- data.frame(replicate = paste0("r", 1:3), male_signal = 0, female_signal = c(100, 8000, 9000),
                     autosomal_reference_counts = 1e5, absent_marker_class = "male")
  expect_warning(r <- predictSex(chrx, modality = "ATAC", pseudocount = 0, verbose = FALSE),
                 "pseudocount 0 cannot be used when sex is called from chrX alone")
  expect_equal(r$parameters$pseudocount, 1)
  expect_equal(r$results$predicted_sex, c("M", "F", "F"))
  r <- predictSex(st, modality = "RNA", verbose = FALSE)
  expect_equal(r$parameters$pseudocount, 1)
})

# ---------------------------------------------------------------------------
# C4 / C15: parameters that cannot be used
# ---------------------------------------------------------------------------

# Warnings given before the call stops (the fake objects below cannot be read)
warnings_before_error <- function(expr) {
  w <- character(0)
  withCallingHandlers(tryCatch(expr, error = function(e) NULL),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  w
}

test_that("normalized counts_type is ignored with a warning for ATAC input", {
  fake <- structure(list(), class = "MarchRProject")
  w <- warnings_before_error(
    predictSex(fake, modality = "ATAC", genome_build = "hg38", counts_type = "normalized", verbose = FALSE))
  expect_true(any(grepl("applies only to RNA count input", w)))
})

test_that("use_layer warns unless the RNA input is a Seurat object", {
  cnt <- makeTestCounts()
  expect_warning(
    tryCatch(predictSex(cnt, modality = "RNA", use_layer = "data", replicate_labels = colnames(cnt),
                        verbose = FALSE), error = function(e) NULL),
    "'use_layer' is not used unless input is a Seurat object"
  )
})

# ---------------------------------------------------------------------------
# C9: own ATAC markers are compared by region
# ---------------------------------------------------------------------------

test_that("own ATAC markers may share a chromosome, but not a region", {
  shipped <- getSexMarkers("human", "ATAC", genome_build = "hg38")
  fem <- data.frame(chrom = "chrX", start = 73800000, end = 73900000)
  mal <- data.frame(chrom = "chrX", start = 1e8, end = 1.1e8)
  m <- seq2sex:::.overrideMarkers(shipped, "ATAC", fem, mal)
  expect_equal(sort(unique(m$class)), c("female", "male"))
  expect_error(seq2sex:::.overrideMarkers(shipped, "ATAC", fem, fem), "chrX:73800000-73900000")
})

# ---------------------------------------------------------------------------
# C10: single input and batch mode end the same way
# ---------------------------------------------------------------------------

test_that("batch mode reports the thresholds before 'Done.'", {
  d <- count_dir()
  a <- write_count_table(file.path(d, "a.counts.tsv"), "A", TRUE, seed = 2)
  b <- write_count_table(file.path(d, "b.counts.tsv"), "B", FALSE, seed = 3)
  msgs <- character(0)
  withCallingHandlers(predictSex(c(a, b), modality = "RNA", verbose = TRUE),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_match(msgs[length(msgs)], "Done in")
  expect_match(msgs[length(msgs) - 1], "Thresholds \\(")
  expect_equal(sum(grepl("Done in", msgs)), 1)
})

test_that("males and females about 10x apart in WGS are auto-detected, and labels do not move the thresholds", {
  # WGS-like ratios: males about 1, females about 0.1 (usually 10-fold apart)
  ratio <- c(1.09, 0.098, 0.114, 0.105, 0.943, 0.070, 0.903, 0.903)
  choose <- function(rs) seq2sex:::.chooseThresholds(ratio, rep(1, 8), rs, 0, c(male = 0.5, female = 0.2), TRUE,
                                                     1.0, "both")
  expect_silent(th <- choose(rep(NA, 8)))
  expect_equal(th$method, "auto_detected")
  expect_true(th$male_threshold < 0.903 && th$female_threshold >= 0.114)
  # Only the females reported: the same thresholds
  th2 <- choose(c(NA, "F", "F", "F", NA, "F", NA, NA))
  expect_equal(c(th2$male_threshold, th2$female_threshold), c(th$male_threshold, th$female_threshold))
})

# min_marker_reads_per_replicate ---------------------------------------------------------------------------

test_that("min_marker_reads_per_replicate must be a single number, 0 or more", {
  expect_error(seq2sex:::.checkMinMarkerReads(-1), "0 or more")
  expect_error(seq2sex:::.checkMinMarkerReads(c(1, 2)), "single number")
  expect_error(seq2sex:::.checkMinMarkerReads("a"), "single number")
  expect_silent(seq2sex:::.checkMinMarkerReads(0))
})

test_that("RNA replicates need min_marker_reads_per_replicate counts on the marker genes, whatever their cell count", {
  hs <- getSexMarkers(species = "human", assay = "RNA")
  genes <- c("XIST", "RPS4Y1", "DDX3Y", "OTHER")
  # three replicates of 2 cells: 40, 10 and 0 marker counts
  m <- matrix(c(20, 0, 0, 500,  20, 0, 0, 500,
                5, 0, 0, 500,   5, 0, 0, 500,
                0, 0, 0, 500,   0, 0, 0, 500), nrow = 4, dimnames = list(genes, paste0("c", 1:6)))
  reps <- rep(c("a", "b", "c"), each = 2)
  out <- suppressWarnings(extractRNA(m, hs, replicate_labels = reps))
  expect_equal(out$marker_reads, c(40, 10, 0))
  expect_equal(out$n_cells, c(2, 2, 2))
  expect_equal(out$evidence_ok, c(TRUE, FALSE, FALSE))
  out <- suppressWarnings(extractRNA(m, hs, replicate_labels = reps, min_marker_reads_per_replicate = 5))
  expect_equal(out$evidence_ok, c(TRUE, TRUE, FALSE))
})

test_that("predictSex uses 20 marker reads for RNA by default and passes min_marker_reads_per_replicate on", {
  data(sample_data, package = "seq2sex", envir = environment())
  res <- suppressWarnings(suppressMessages(predictSex(sample_data, modality = "RNA", species = "human",
                                                     replicate_labels = "replicate", min_marker_reads_per_replicate = 1e9)))
  expect_true(all(res$results$predicted_sex == "insufficient_evidence"))
  expect_true("marker_reads" %in% names(res$results))
})

test_that("the single-marker-class depth check needs 10 expected reads", {
  res <- tibble::tibble(replicate = c("a", "b"), library_size = c(1e5, 1e5), n_male_genes_measured = c(3L, 3L))
  # 1e5 / 1e6 * 5 CPM * 3 genes = 1.5 expected reads
  expect_equal(seq2sex:::.singleMarkerClassDepthGate(res, c("F", "M"), "female"), c("insufficient_evidence", "M"))
})

test_that("a WGS replicate needs min_marker_reads_per_replicate reads on chrX and chrY", {
  idx <- data.frame(chrom = c("chrX", "chrY"), length = c(156040895, 57227415), n_mapped = c(300, 20),
                    n_unmapped = 0)
  wgs <- getSexMarkers(species = "human", assay = "WGS")
  out <- seq2sex:::.summariseWGS(idx, wgs, "s1")
  expect_equal(out$marker_reads, 320)
  expect_false(out$evidence_ok)
  expect_true(seq2sex:::.summariseWGS(idx, wgs, "s1", min_marker_reads_per_replicate = 100)$evidence_ok)
})

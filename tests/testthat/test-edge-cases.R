# Edge cases: own markers for species without shipped markers, fragment files
# without an index, manual thresholds with an absent marker class, plot
# categories and defaults, tools, use_assay for matrix files, shared defaults.

edge_tool_works <- function(tool) {
  isTRUE(tryCatch(suppressWarnings(system2(tool, "--version", stdout = FALSE, stderr = FALSE)) == 0,
                  error = function(e) FALSE))
}
edge_skip_without_bedtools <- function() {
  skip_if_not(edge_tool_works("bedtools"), "bedtools not available")
  skip_if(Sys.which("tabix") == "" || Sys.which("bgzip") == "", "tabix/bgzip not found")
}

# A small sorted fragment file (chrom, start, end, barcode, count), bgzipped
# and indexed if index = TRUE
edge_fragments <- function(frags, index = TRUE) {
  dir <- tempfile("frags")
  dir.create(dir)
  txt <- file.path(dir, "sample1.fragments.tsv")
  frags <- frags[order(frags[[1]], frags[[2]]), ]
  utils::write.table(frags, txt, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  system2("bgzip", c("-f", shQuote(txt)))
  gz <- paste0(txt, ".gz")
  if (index) system2("tabix", c("-p", "bed", shQuote(gz)))
  gz
}

edge_regions <- function(chrom, start, end) data.frame(chrom = chrom, start = start, end = end)

# Three fragments in the chrX region (1000-2000) and, with chrY, three in the
# chrY region (5000-6000)
edge_frags <- function(chroms = c("chrX", "chrY")) {
  x <- data.frame(chrom = "chrX", start = c(1100, 1500, 1700), end = c(1300, 1600, 1800),
                  barcode = "A", n = 1, stringsAsFactors = FALSE)
  y <- data.frame(chrom = "chrY", start = c(5100, 5500, 5700), end = c(5300, 5600, 5800),
                  barcode = "A", n = 1, stringsAsFactors = FALSE)
  if ("chrY" %in% chroms) rbind(x, y) else x
}

# Markers with the "species" attribute, as getSexMarkers() gives for human
# ATAC, so that the chr21 reference is read
edge_human_markers <- function() {
  m <- tibble::tibble(chrom = c("chrX", "chrY"), start = c(1000, 5000), end = c(2000, 6000),
                      class = c("female", "male"))
  attr(m, "species") <- "human"
  m
}

# 1. Own markers for species and builds without shipped markers ---------------------------

test_that("WGS for a species without shipped WGS markers runs when both marker sets are given", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  bam <- system.file("extdata", "sample_data", "WGS", "HG00096.chrXY.subset.bam", package = "seq2sex")
  res <- predictSex(bam, modality = "WGS", species = "chimp", female_markers = "chrX",
                    male_markers = "chrY", male_threshold = 0.5, female_threshold = 0.2, verbose = FALSE)
  expect_equal(nrow(res$results), 1)
  expect_true(res$results$predicted_sex %in% c("M", "F", "ambiguous"))
})

test_that("only one marker set for a species without shipped markers gives a clear error", {
  expect_error(
    predictSex("/no/such.bam", modality = "WGS", species = "chimp", male_markers = "chrY", verbose = FALSE),
    "Only male_markers was given.*no chimp WGS markers.*both female_markers and male_markers"
  )
})

test_that("ATAC with both marker sets needs no genome_build and works for any species", {
  edge_skip_without_bedtools()
  f <- edge_fragments(edge_frags())
  res <- predictSex(f, modality = "ATAC", species = "rat",
                    female_markers = edge_regions("chrX", 1000, 2000),
                    male_markers = edge_regions("chrY", 5000, 6000),
                    male_threshold = 0.5, female_threshold = 0.1,
                    min_marker_reads_per_sample = 0, verbose = FALSE)
  expect_equal(res$results$female_signal, 3)
  expect_equal(res$results$male_signal, 3)
  expect_null(res$parameters$genome_build)
})

test_that("ATAC with one marker set and no genome_build says what is needed", {
  expect_error(
    predictSex("/no/such.tsv.gz", modality = "ATAC", species = "human",
               male_markers = edge_regions("chrY", 5000, 6000), verbose = FALSE),
    "genome_build is required.*give both female_markers and male_markers"
  )
})

# 2. Fragment files without an index ---------------------------

test_that("an unindexed fragment file without the reference chromosome gives NA reference counts", {
  edge_skip_without_bedtools()
  for (index in c(TRUE, FALSE)) {
    f <- edge_fragments(edge_frags(), index = index)
    sig <- extractATAC(f, edge_human_markers(), min_marker_reads_per_sample = 0)
    expect_true(is.na(sig$autosomal_reference_counts))
  }
  # With chr21 present the reference is counted, with or without an index
  frags <- rbind(edge_frags(), data.frame(chrom = "chr21", start = c(100, 200), end = c(150, 250),
                                          barcode = "A", n = 1))
  for (index in c(TRUE, FALSE)) {
    sig <- extractATAC(edge_fragments(frags, index = index), edge_human_markers(),
                       min_marker_reads_per_sample = 0)
    expect_equal(sig$autosomal_reference_counts, 2)
  }
})

test_that("an unindexed fragment file without any marker chromosome stops", {
  edge_skip_without_bedtools()
  f <- edge_fragments(data.frame(chrom = "chr1", start = 10, end = 50, barcode = "A", n = 1), index = FALSE)
  expect_error(extractATAC(f, edge_human_markers()), "None of the marker chromosomes")
  empty <- tempfile(fileext = ".tsv.gz")
  writeLines(character(0), gzfile(empty))
  expect_error(extractATAC(empty, edge_human_markers()), "None of the marker chromosomes")
})

test_that("an unindexed fragment file without chrY warns, as an indexed one does", {
  edge_skip_without_bedtools()
  for (index in c(TRUE, FALSE)) {
    f <- edge_fragments(edge_frags("chrX"), index = index)
    expect_warning(extractATAC(f, edge_human_markers(), min_marker_reads_per_sample = 0),
                   "None of the male marker chromosomes")
  }
})

# 3. Manual thresholds, pseudocount 0 and an absent marker class ---------------------------

test_that("manual thresholds with pseudocount 0 and an absent marker class use pseudocount 1", {
  sig <- data.frame(sample = c("a", "b"), male_signal = c(50, 0), female_signal = 0,
                    absent_marker_class = "female")
  expect_warning(
    res <- predictSex(sig, modality = "RNA", male_threshold = 11, female_threshold = 2,
                      pseudocount = 0, verbose = FALSE),
    "pseudocount 1 is used"
  )
  expect_true(all(is.finite(res$results$ratio)))
  expect_equal(res$results$ratio, c(51, 1))
  expect_equal(res$results$predicted_sex, c("M", "F"))
  expect_equal(res$parameters$pseudocount, 1)
})

# 4. Plot categories ---------------------------

test_that("an uncalibrated call on a reported mixed sample is not colored as a mismatch", {
  expect_equal(seq2sex:::.mismatchCategory("uncalibrated", "mixed"), "uncalibrated")
  expect_true(is.na(seq2sex:::.isSexMismatch("uncalibrated", "mixed")))
  expect_equal(seq2sex:::.mismatchCategory("M", "mixed"), "mismatch")
})

# 5. Own markers drop the chrX-only reference ---------------------------

test_that("overriding one marker class drops the reference used for calls from chrX alone", {
  shipped <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")
  expect_true("reference" %in% seq2sex:::.withChrXOnlyReference(shipped)$class)
  own <- seq2sex:::.overrideMarkers(shipped, "ATAC", NULL, edge_regions("chrY", 5000, 6000))
  expect_null(attr(own, "species"))
  expect_false("reference" %in% seq2sex:::.withChrXOnlyReference(own)$class)
})

# 6. Plot default thresholds follow the modality ---------------------------

test_that("plots fall back to the default thresholds of the results' modality", {
  tab <- tibble::tibble(sample = "a", ratio = 1, predicted_sex = "ambiguous")
  r <- seq2sex:::.resolvePredictSexInput(tab, NULL, NULL)
  expect_equal(c(r$male_threshold, r$female_threshold), c(2, 0.1))
  attr(tab, "modality") <- "WGS"
  r <- seq2sex:::.resolvePredictSexInput(tab, NULL, NULL)
  expect_equal(c(r$male_threshold, r$female_threshold), c(0.5, 0.2))
  tab2 <- tibble::tibble(sample = "a", ratio = 1, predicted_sex = "ambiguous", modality = "ATAC")
  r <- seq2sex:::.resolvePredictSexInput(tab2, NULL, NULL)
  expect_equal(c(r$male_threshold, r$female_threshold), c(0.5, 0.1))
})

test_that("predictSex() results carry their modality", {
  sig <- data.frame(sample = c("a", "b"), male_signal = c(50, 0), female_signal = c(0, 50))
  res <- predictSex(sig, modality = "WGS", verbose = FALSE)
  expect_equal(attr(res$results, "modality"), "WGS")
})

# 7. Tools ---------------------------

test_that("checkDependencies('ATAC') lists each tool and the input it is for", {
  old <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = old), add = TRUE)
  Sys.setenv(PATH = tempfile("empty"))
  expect_error(checkDependencies("ATAC"),
               "bedtools \\(for fragment files\\).*tabix \\(for indexed fragment files\\).*samtools \\(for BAM/CRAM files\\)")
})

test_that("an unindexed fragment file needs bedtools only, an ATAC BAM file samtools only", {
  asked <- list()
  testthat::local_mocked_bindings(
    .requireTools = function(tools, what) { asked[[length(asked) + 1]] <<- tools; stop("stop here") },
    .package = "seq2sex"
  )
  f <- tempfile(fileext = ".tsv.gz")
  file.create(f)
  expect_error(extractATAC(f, edge_human_markers()), "stop here")
  file.create(paste0(f, ".tbi"))
  expect_error(extractATAC(f, edge_human_markers()), "stop here")
  expect_error(extractATAC(tempfile(fileext = ".bam"), edge_human_markers()), "stop here")
  expect_equal(asked, list("bedtools", c("bedtools", "tabix"), "samtools"))
})

# 8. use_assay for ATAC matrix files ---------------------------

test_that("use_assay reaches extractATACMatrix() for an .h5ad file given to predictSex()", {
  got <- "not called"
  testthat::local_mocked_bindings(
    extractATACMatrix = function(object, markers, ..., use_assay = NULL) {
      got <<- use_assay
      tibble::tibble(sample = "s1", male_signal = 100, female_signal = 5, evidence_ok = TRUE)
    },
    .package = "seq2sex"
  )
  expect_no_warning(
    predictSex("/no/such/matrix.h5ad", modality = "ATAC", genome_build = "hg38", use_assay = "raw_counts",
               male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE)
  )
  expect_equal(got, "raw_counts")
})

test_that("use_assay is still flagged as unused for an ATAC fragment file", {
  expect_warning(
    try(predictSex("/no/such/sample.fragments.tsv.gz", modality = "ATAC", genome_build = "hg38",
                   use_assay = "peaks", verbose = FALSE), silent = TRUE),
    "use_assay"
  )
})

# 12. getSexMarkers() lists only marker files ---------------------------

test_that("the missing-marker error lists only marker files", {
  err <- tryCatch(getSexMarkers(species = "rat", modality = "WGS"), error = conditionMessage)
  expect_match(err, "Available marker files")
  expect_no_match(err, "README")
})

# 18. Shared defaults ---------------------------

test_that("the defaults shown in the function signatures match the shared constants", {
  reads <- seq2sex:::.DEFAULT_MIN_MARKER_READS_PER_SAMPLE
  expect_equal(formals(extractRNA)$min_marker_reads_per_sample, reads[["RNA"]])
  expect_equal(formals(extractRNABam)$min_marker_reads_per_sample, reads[["RNA"]])
  expect_equal(formals(extractATAC)$min_marker_reads_per_sample, reads[["ATAC"]])
  expect_equal(formals(extractATACMatrix)$min_marker_reads_per_sample, reads[["ATAC"]])
  expect_equal(formals(extractATACObject)$min_marker_reads_per_sample, reads[["ATAC"]])
  expect_equal(formals(extractWGS)$min_marker_reads_per_sample, reads[["WGS"]])
  rna <- seq2sex:::.DEFAULT_THRESHOLDS$RNA
  expect_equal(c(formals(classifySex)$male_threshold, formals(classifySex)$female_threshold),
               unname(rna[c("male", "female")]))
})

# 20. ArchR chromosome names ---------------------------

test_that("ArchR marker chromosome names are used as given when the project's cannot be read", {
  expect_equal(seq2sex:::.archrChromNames(NULL, c("chrX", "chrY")), c("chrX", "chrY"))
})

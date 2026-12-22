# ATAC input handling: chromosome naming, barcode checks, overlap rules,
# cell metadata for matrix files, replicate names, Seurat v5 layers, BAM
# fragments.

atac_markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")

tool_works <- function(tool) {
  isTRUE(tryCatch(suppressWarnings(system2(tool, "--version", stdout = FALSE, stderr = FALSE)) == 0,
                  error = function(e) FALSE))
}
skip_without_bedtools <- function() {
  skip_if_not(tool_works("bedtools"), "bedtools not available")
  skip_if(Sys.which("tabix") == "" || Sys.which("bgzip") == "", "tabix/bgzip not found")
}

# A small sorted fragment file (chrom, start, end, barcode, count), bgzipped
# and indexed if index = TRUE
write_fragments <- function(frags, index = TRUE) {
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

two_markers <- data.frame(chrom = c("chrX", "chrY"), start = c(1000, 5000), end = c(2000, 6000),
                          class = c("female", "male"), stringsAsFactors = FALSE)
frag_table <- function(chrom_x = "chrX", chrom_y = "chrY") {
  data.frame(chrom = c(chrom_x, chrom_x, chrom_y, chrom_x),
             start = c(1100, 1500, 5100, 9000), end = c(1300, 1700, 5300, 9200),
             barcode = c("AAAC-1", "AAAG-1", "AAAT-1", "AAAC-1"), n = 1, stringsAsFactors = FALSE)
}

# Fragment files ---------------------------

test_that("fragment files with X/Y chromosome names are counted (with and without an index)", {
  skip_without_bedtools()
  for (index in c(TRUE, FALSE)) {
    f <- write_fragments(frag_table("X", "Y"), index = index)
    sig <- extractATAC(f, two_markers, min_marker_reads_per_replicate = 0)
    expect_equal(sig$female_signal, 2)
    expect_equal(sig$male_signal, 1)
  }
})

test_that("an indexed fragment file without any marker chromosome stops with a clear message", {
  skip_if(Sys.which("tabix") == "" || Sys.which("bgzip") == "", "tabix/bgzip not found")
  f <- write_fragments(data.frame(chrom = "chr1", start = 10, end = 50, barcode = "A", n = 1))
  expect_error(seq2sex:::.fragmentRegionCounts(f, two_markers), "None of the marker chromosomes")
})

test_that("the file's chromosome naming is used for the marker regions", {
  skip_if(Sys.which("tabix") == "" || Sys.which("bgzip") == "", "tabix/bgzip not found")
  f <- write_fragments(frag_table("X", "Y"))
  expect_equal(seq2sex:::.fragmentFileChroms(f, c("chrX", "chrY", "chr7"), has_index = TRUE), c("X", "Y", NA))
  # without an index the naming is read from the first fragments
  expect_equal(seq2sex:::.fragmentFileChroms(f, c("chrX", "chrY"), has_index = FALSE), c("X", "Y"))
  f2 <- write_fragments(frag_table(), index = FALSE)
  expect_equal(seq2sex:::.fragmentFileChroms(f2, c("X", "chrY"), has_index = FALSE), c("chrX", "chrY"))
})

test_that("a fragment overlapping two regions counts once per region, with or without an index", {
  skip_without_bedtools()
  adjacent <- data.frame(chrom = c("chrX", "chrX", "chrY"), start = c(1000, 2000, 5000), end = c(2000, 3000, 6000),
                         class = c("female", "female", "male"), stringsAsFactors = FALSE)
  frags <- data.frame(chrom = c("chrX", "chrY"), start = c(1900, 5100), end = c(2100, 5200),
                      barcode = c("A", "B"), n = 1, stringsAsFactors = FALSE)
  with_index <- extractATAC(write_fragments(frags), adjacent, min_marker_reads_per_replicate = 0)
  without <- extractATAC(write_fragments(frags, index = FALSE), adjacent, min_marker_reads_per_replicate = 0)
  expect_equal(with_index$female_signal, 2)
  expect_equal(with_index$n_female_regions_detected, 2L)
  expect_equal(with_index[, -1], without[, -1])
})

test_that("marker coordinates are written without scientific notation", {
  bed <- NULL
  testthat::local_mocked_bindings(
    .fragmentFileChroms = function(frag_file, chrom, has_index) chrom,
    .runPipeline = function(cmd, stdout = "") {
      path <- regmatches(cmd, regexpr("-b '[^']+'", cmd))
      bed <<- readLines(gsub("^-b '|'$", "", path))
      out <- regmatches(cmd, regexpr("> '[^']+'$", cmd))
      file.create(gsub("^> '|'$", "", out))
      0L
    },
    .package = "seq2sex"
  )
  f <- tempfile(fileext = ".tsv.gz")
  writeLines("chrX\t1\t2\tA", gzfile(f))
  m <- data.frame(chrom = "chrX", start = 131000000, end = 131500000, class = "female")
  suppressWarnings(seq2sex:::.fragmentRegionCounts(f, m))
  expect_equal(bed, "chrX\t131000000\t131500000\t1")
})

test_that("fragment-file replicates are named like other files", {
  testthat::local_mocked_bindings(
    checkDependencies = function(...) invisible(TRUE),
    .fragmentRegionCounts = function(...) data.frame(barcode = "A", region = 1L, n = 60),
    .package = "seq2sex"
  )
  dir <- file.path(tempfile(), "donor7", "outs")
  dir.create(dir, recursive = TRUE)
  f <- file.path(dir, "fragments.tsv.gz")
  file.create(f)
  expect_equal(extractATAC(f, two_markers)$replicate, "donor7")
  g <- file.path(dir, "donor8_atac_fragments.tsv.gz")
  file.create(g)
  expect_equal(extractATAC(g, two_markers)$replicate, "donor8")
})

# Pooled fragment files ---------------------------

pooled_hits <- data.frame(barcode = c("AAAC-1", "AAAG-1", "AAAT-1", "AAAC-1", "NOTACELL-1"),
                          region = c(1L, 1L, 2L, 2L, 1L), n = c(3, 2, 4, 1, 1), stringsAsFactors = FALSE)

test_that("the pooled route sums fragments per replicate and region", {
  testthat::local_mocked_bindings(.fragmentRegionCounts = function(...) pooled_hits, .package = "seq2sex")
  meta <- data.frame(barcode = c("AAAC-1", "AAAG-1", "AAAT-1"), replicate = c("d1", "d1", "d2"),
                     reported_sex = c("F", "F", "M"))
  sig <- seq2sex:::.extractATACByReplicate("x.tsv.gz", two_markers, meta, NULL, NULL, NULL, 0)
  expect_equal(sig$replicate, c("d1", "d2"))
  expect_equal(sig$female_signal, c(5, 0))
  expect_equal(sig$male_signal, c(1, 4))
  expect_equal(sig$reported_sex, c("F", "M"))
})

test_that("the pooled route stops when no barcode matches cell_metadata, and warns when few do", {
  testthat::local_mocked_bindings(.fragmentRegionCounts = function(...) pooled_hits, .package = "seq2sex")
  prefixed <- data.frame(barcode = paste0("s1#", c("AAAC-1", "AAAG-1", "AAAT-1")), replicate = "d1")
  expect_error(seq2sex:::.extractATACByReplicate("x.tsv.gz", two_markers, prefixed, NULL, NULL, NULL, 0),
               "None of the barcodes.*s1#AAAC-1")
  few <- pooled_hits
  few$n[few$barcode == "NOTACELL-1"] <- 1000
  testthat::local_mocked_bindings(.fragmentRegionCounts = function(...) few, .package = "seq2sex")
  meta <- data.frame(barcode = "AAAT-1", replicate = "d1")
  expect_warning(seq2sex:::.extractATACByReplicate("x.tsv.gz", two_markers, meta, NULL, NULL, NULL, 0),
                 "Only 0.4% of the fragments")
})

test_that("the pooled route drops cells without a replicate and returns character replicates", {
  testthat::local_mocked_bindings(.fragmentRegionCounts = function(...) pooled_hits, .package = "seq2sex")
  meta <- data.frame(barcode = c("AAAC-1", "AAAG-1", "AAAT-1"), replicate = factor(c("d1", NA, "d2")))
  sig <- seq2sex:::.extractATACByReplicate("x.tsv.gz", two_markers, meta, NULL, NULL, NULL, 0)
  expect_type(sig$replicate, "character")
  expect_equal(sig$replicate, c("d1", "d2"))
  expect_equal(sig$female_signal, c(3, 0))
})

test_that("the pooled route takes barcodes from the row names when there is no barcode column", {
  testthat::local_mocked_bindings(.fragmentRegionCounts = function(...) pooled_hits, .package = "seq2sex")
  meta <- data.frame(replicate = c("d1", "d1", "d2"), row.names = c("AAAC-1", "AAAG-1", "AAAT-1"))
  sig <- seq2sex:::.extractATACByReplicate("x.tsv.gz", two_markers, meta, NULL, NULL, NULL, 0)
  expect_equal(sig$female_signal, c(5, 0))
})

# Count matrices ---------------------------

test_that("features that only touch a marker region are not counted", {
  m <- data.frame(chrom = "chrX", start = 1000, end = 2000, class = "female")
  coords <- seq2sex:::.parseFeatureCoords(c("chrX-500-1000", "chrX-1000-1500", "chrX-1500-2000", "chrX-2000-2500",
                                            "chrX-1999-2001"))
  expect_equal(as.numeric(seq2sex:::.markerFeatureMatrix(coords, m)[1, ]), c(0, 1, 1, 0, 1))
  expect_equal(seq2sex:::.overlapsMarkers(coords, m), c(FALSE, TRUE, TRUE, FALSE, TRUE))
})

test_that("ArchR-style tiles (rowData start only) run to the next start", {
  skip_if_not_installed("SummarizedExperiment")
  st <- seq(0, by = 500, length.out = 40)
  se <- SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(1, length(st), 2)),
    rowData = S4Vectors::DataFrame(seqnames = "chrX", start = st))
  co <- seq2sex:::.coordsFromRowData(se)
  expect_equal(co$end, st + 500)
  # row ranges are 1-based: the start is moved to BED form
  rr <- SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(1, 2, 2)), rowRanges = GenomicRanges::GRanges("chrX", IRanges::IRanges(c(1001, 2001), width = 500)))
  expect_equal(seq2sex:::.coordsFromRowData(rr)$start, c(1000, 2000))
})

small_matrix_file <- function() {
  feats <- c(sprintf("%s-%d-%d", atac_markers$chrom, atac_markers$start, atac_markers$end))
  cells <- paste0("BC", 1:6)
  set.seed(1)
  mat <- matrix(stats::rpois(length(feats) * 6, 5), length(feats), 6, dimnames = list(feats, cells))
  f <- tempfile(fileext = ".tsv")
  utils::write.table(cbind(region = feats, as.data.frame(mat)), f, sep = "\t", quote = FALSE, row.names = FALSE)
  list(path = f, mat = mat, cells = cells)
}

test_that("a matrix file uses the cell_metadata defaults, like a fragment file", {
  x <- small_matrix_file()
  cm <- data.frame(barcode = x$cells, replicate = rep(c("D1", "D2"), each = 3), reported_sex = rep(c("M", "F"), each = 3))
  ref <- extractATACMatrix(x$mat, atac_markers, replicate_labels = cm$replicate, reported_sex = cm$reported_sex)
  expect_equal(extractATAC(x$path, atac_markers, cell_metadata = cm), ref)
  expect_equal(extractATACMatrix(x$path, atac_markers, cell_metadata = cm), ref)
  # a barcode vector with cell_metadata, and vectors without it
  expect_equal(extractATAC(x$path, atac_markers, cell_metadata = cm[, c("replicate", "reported_sex")],
                           barcode_labels = cm$barcode), ref)
  expect_equal(extractATAC(x$path, atac_markers, barcode_labels = cm$barcode, replicate_labels = cm$replicate,
                           reported_sex = cm$reported_sex), ref)
  # cells missing from cell_metadata are left out
  part <- extractATAC(x$path, atac_markers, cell_metadata = cm[1:4, ])
  expect_equal(part$marker_reads,
               c(ref$marker_reads[1], sum(x$mat[atac_markers$class %in% c("male", "female"), 4])))
  # without a replicate column: one replicate named after the file
  one <- extractATAC(x$path, atac_markers, cell_metadata = cm[, "barcode", drop = FALSE])
  expect_equal(one$replicate, seq2sex:::.replicateNameFromPath(x$path))
  expect_error(extractATAC(x$path, atac_markers, cell_metadata = data.frame(barcode = "nope", replicate = "D1")),
               "None of the matrix cell barcodes")
})

test_that("a SummarizedExperiment with a Sample column has one replicate per Sample value by default", {
  skip_if_not_installed("SummarizedExperiment")
  x <- small_matrix_file()
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = x$mat),
                                                   colData = S4Vectors::DataFrame(Sample = rep(c("S1", "S2"), each = 3)))
  sig <- extractATACMatrix(se, atac_markers)
  expect_equal(sig$replicate, c("S1", "S2"))
  # without it, one replicate per column
  se$Sample <- NULL
  expect_equal(nrow(extractATACMatrix(se, atac_markers)), 6)
})

test_that("a Seurat v5 object with split counts layers is read", {
  skip_if_not_installed("SeuratObject")
  x <- small_matrix_file()
  so <- suppressWarnings(SeuratObject::CreateSeuratObject(
    SeuratObject::CreateAssay5Object(counts = methods::as(x$mat, "dgCMatrix")), assay = "peaks"))
  so$donor <- rep(c("A", "B"), each = 3)
  ref <- extractATACMatrix(so, atac_markers, replicate_labels = "donor")
  split_so <- suppressWarnings(split(so, f = so$donor))
  expect_true(length(SeuratObject::Layers(split_so[["peaks"]], search = "counts")) > 1)
  expect_equal(extractATACMatrix(split_so, atac_markers, replicate_labels = "donor"), ref)
})

test_that("a multiome matrix with more genes than peaks is read", {
  dir <- tempfile("mtx")
  dir.create(dir)
  peaks <- sprintf("%s:%d-%d", atac_markers$chrom, atac_markers$start, atac_markers$end)
  genes <- sprintf("ENSG%011d", seq_len(3 * length(peaks)))
  feats <- c(genes, peaks)
  set.seed(2)
  mat <- Matrix::rsparsematrix(length(feats), 4, 0.5, rand.x = function(n) stats::rpois(n, 5) + 1)
  Matrix::writeMM(methods::as(mat, "CsparseMatrix"), file.path(dir, "matrix.mtx"))
  utils::write.table(data.frame(feats, feats, rep(c("Gene Expression", "Peaks"), c(length(genes), length(peaks)))),
                     file.path(dir, "features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  writeLines(paste0("BC", 1:4), file.path(dir, "barcodes.tsv"))
  sig <- extractATACMatrix(dir, atac_markers)
  peak_rows <- length(genes) + seq_along(peaks)
  expect_equal(sig$marker_reads, sum(mat[peak_rows, ]))
})

# BAM files ---------------------------

test_that("an ATAC BAM counts each read pair once, by the span of the fragment", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  dir <- tempfile("bam")
  dir.create(dir)
  sam <- file.path(dir, "atac.sam")
  read <- function(name, flag, pos, mpos, tlen) {
    paste(name, flag, "chrX", pos, 60, "50M", "=", mpos, tlen, strrep("A", 50), strrep("I", 50), sep = "\t")
  }
  # Region chrX:1000-2000 (BED). p1: both mates inside. p2: only the second
  # mate inside. p3: neither mate inside, the fragment spans the region start.
  # p4: outside. s1: a single-end read inside.
  lines <- c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrX\tLN:100000", "@SQ\tSN:chrY\tLN:100000",
             read("p1", 99, 1101, 1301, 250), read("p1", 147, 1301, 1101, -250),
             read("p2", 163, 1901, 2101, 250), read("p2", 83, 2101, 1901, -250),
             read("p3", 99, 851, 1101, 300), read("p3", 147, 1101, 851, -300),
             read("p3b", 99, 701, 951, 300), read("p3b", 147, 951, 701, -300),
             read("p4", 99, 5001, 5201, 250), read("p4", 147, 5201, 5001, -250),
             read("s1", 0, 1501, 0, 0))
  writeLines(lines, sam)
  bam <- file.path(dir, "donor1.bam")
  system2("samtools", c("sort", "-o", shQuote(bam), shQuote(sam)), stdout = FALSE, stderr = FALSE)
  system2("samtools", c("index", shQuote(bam)), stdout = FALSE, stderr = FALSE)
  # p3b: 700-1000, touches the region start without overlapping it
  expect_equal(seq2sex:::.samtoolsFragmentCount(bam, "chrX", 1000, 2000, 10), 4)
  sig <- extractATAC(bam, two_markers, min_marker_reads_per_replicate = 0)
  expect_equal(sig$replicate, "donor1")
  expect_equal(sig$female_signal, 4)
  expect_equal(sig$male_signal, 0)
  # 4 marker fragments: enough for a minimum of 4, not of 5
  expect_true(extractATAC(bam, two_markers, min_marker_reads_per_replicate = 4)$evidence_ok)
  expect_false(extractATAC(bam, two_markers, min_marker_reads_per_replicate = 5)$evidence_ok)
})

# Reference chromosome counts (sequencing depth) ---------------------------

human_two_markers <- two_markers
attr(human_two_markers, "species") <- "human"

test_that("fragment files report the fragments on chr21 as autosomal_reference_counts", {
  skip_without_bedtools()
  old <- options(scipen = 100) # whole-number coordinates in the test file
  on.exit(options(old))
  frags <- rbind(frag_table(),
                 data.frame(chrom = "chr21", start = c(100L, 5000000L, 40000000L), end = c(300L, 5000200L, 40000150L),
                            barcode = c("AAAC-1", "AAAG-1", "AAAT-1"), n = 1))
  for (index in c(TRUE, FALSE)) {
    sig <- extractATAC(write_fragments(frags, index = index), human_two_markers, min_marker_reads_per_replicate = 0)
    expect_equal(sig$autosomal_reference_counts, 3)
    expect_equal(sig$female_signal, 2)
    expect_equal(sig$male_signal, 1)
    expect_equal(sig$marker_reads, 3)
  }
  # Pooled: per replicate, from the same cells only
  meta <- data.frame(barcode = c("AAAC-1", "AAAG-1", "AAAT-1"), replicate = c("d1", "d1", "d2"))
  sig <- extractATAC(write_fragments(frags), human_two_markers, cell_metadata = meta, min_marker_reads_per_replicate = 0)
  expect_equal(sig$autosomal_reference_counts[match(c("d1", "d2"), sig$replicate)], c(2, 1))
})

test_that("autosomal_reference_counts is NA when the file has no chr21, and absent for markers without a species", {
  skip_without_bedtools()
  f <- write_fragments(frag_table())
  sig <- extractATAC(f, human_two_markers, min_marker_reads_per_replicate = 0)
  expect_true(is.na(sig$autosomal_reference_counts))
  expect_equal(sig$female_signal, 2)
  expect_false("autosomal_reference_counts" %in% names(extractATAC(f, two_markers, min_marker_reads_per_replicate = 0)))
})

test_that("an ATAC BAM reports read pairs and single-end reads on chr21 as autosomal_reference_counts", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  dir <- tempfile("bam")
  dir.create(dir)
  sam <- file.path(dir, "atac.sam")
  read <- function(name, flag, chrom, pos, mpos, tlen, mapq = 60) {
    paste(name, flag, chrom, pos, mapq, "50M", "=", mpos, tlen, strrep("A", 50), strrep("I", 50), sep = "\t")
  }
  lines <- c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrX\tLN:100000", "@SQ\tSN:chrY\tLN:100000",
             "@SQ\tSN:chr21\tLN:100000",
             read("x1", 99, "chrX", 1101, 1301, 250), read("x1", 147, "chrX", 1301, 1101, -250),
             read("r1", 99, "chr21", 101, 301, 250), read("r1", 147, "chr21", 301, 101, -250),
             read("r2", 163, "chr21", 501, 701, 250), read("r2", 83, "chr21", 701, 501, -250),
             read("r3", 0, "chr21", 901, 0, 0),
             read("r4", 99, "chr21", 1101, 1301, 250, mapq = 5), read("r4", 147, "chr21", 1301, 1101, -250, mapq = 5),
             read("r5", 1024, "chr21", 1501, 0, 0))
  writeLines(lines, sam)
  bam <- file.path(dir, "donor1.bam")
  system2("samtools", c("sort", "-o", shQuote(bam), shQuote(sam)), stdout = FALSE, stderr = FALSE)
  system2("samtools", c("index", shQuote(bam)), stdout = FALSE, stderr = FALSE)
  # r1, r2 (pairs, once each) and r3 (single-end); r4 low mapping quality, r5 duplicate
  sig <- extractATAC(bam, human_two_markers, min_marker_reads_per_replicate = 0)
  expect_equal(sig$autosomal_reference_counts, 3)
  expect_equal(sig$female_signal, 1)
})

test_that("an indexed fragment file without chrY warns that its male signal is zero", {
  skip_without_bedtools()
  frags <- frag_table()
  frags <- frags[frags$chrom != "chrY", ]
  expect_warning(sig <- extractATAC(write_fragments(frags, index = TRUE), two_markers,
                                    min_marker_reads_per_replicate = 0),
                 "None of the male marker chromosomes \\(chrY\\)")
  expect_equal(sig$male_signal, 0)
  # with chrY present there is no such warning
  expect_no_warning(extractATAC(write_fragments(frag_table(), index = TRUE), two_markers,
                                min_marker_reads_per_replicate = 0))
})

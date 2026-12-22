# ---------------------------------------------------------------------------
# extractATAC()'s cell_metadata path (pooled, multi-donor fragment files)
# ---------------------------------------------------------------------------
#
# bedtools/tabix cannot be assumed installed, so the validation in
# .extractATACByReplicate() and .resolveCellMetadataColumn() is called
# directly, not through extractATAC() (which runs checkDependencies() first).
# Bad cell_metadata should fail before any shell command runs.

# ---------------------------------------------------------------------------
# Constructing cell_metadata from barcode_labels/replicate_labels vectors
# directly, without cell_metadata ever being supplied
# ---------------------------------------------------------------------------
#
# This step runs before checkDependencies(), so the error cases need no
# tools. In the success cases checkDependencies() is mocked to a no-op and
# .extractATACByReplicate() is mocked to capture its arguments, so only the
# construction of cell_metadata is tested. The extraction itself through
# bedtools/tabix is not covered here.

test_that("extractATAC errors when only barcode_labels (not replicate_labels) is given without cell_metadata", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers, barcode_labels = c("bc1", "bc2")),
    "both barcode_labels and replicate_labels must be supplied"
  )
})

test_that("extractATAC errors when only replicate_labels (not barcode_labels) is given without cell_metadata", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers, replicate_labels = c("d1", "d2")),
    "both barcode_labels and replicate_labels must be supplied"
  )
})

test_that("extractATAC errors when barcode_labels/replicate_labels vectors differ in length", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers,
                barcode_labels = c("bc1", "bc2", "bc3"),
                replicate_labels = c("d1", "d2")),
    "same length"
  )
})

test_that("extractATAC errors when reported_sex vector length doesn't match barcode_labels/replicate_labels", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers,
                barcode_labels = c("bc1", "bc2"),
                replicate_labels = c("d1", "d2"),
                reported_sex = c("M", "F", "F")),
    "reported_sex must be the same length"
  )
})

test_that("extractATAC constructs cell_metadata internally from barcode_labels/replicate_labels vectors", {
  captured_args <- NULL
  testthat::local_mocked_bindings(
    checkDependencies = function(...) invisible(TRUE),
    .extractATACByReplicate = function(frag_file, markers, cell_metadata, barcode_labels,
                                       replicate_labels, reported_sex, ...) {
      captured_args <<- list(cell_metadata = cell_metadata, barcode_labels = barcode_labels,
                             replicate_labels = replicate_labels, reported_sex = reported_sex)
      tibble::tibble(replicate = c("d1", "d2"))
    },
    .package = "seq2sex"
  )
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  extractATAC("nonexistent.frag.tsv.gz", markers,
              barcode_labels = c("bc1", "bc2"),
              replicate_labels = c("d1", "d2"))

  expect_equal(
    captured_args$cell_metadata,
    data.frame(barcode = c("bc1", "bc2"), replicate = c("d1", "d2"), stringsAsFactors = FALSE)
  )
  # barcode_labels/replicate_labels get rewritten to reference the
  # internally-constructed cell_metadata's own column names
  expect_equal(captured_args$barcode_labels, "barcode")
  expect_equal(captured_args$replicate_labels, "replicate")
  expect_null(captured_args$reported_sex)
})

test_that("extractATAC's internally-constructed cell_metadata includes reported_sex when given as a vector", {
  captured_args <- NULL
  testthat::local_mocked_bindings(
    checkDependencies = function(...) invisible(TRUE),
    .extractATACByReplicate = function(frag_file, markers, cell_metadata, barcode_labels,
                                       replicate_labels, reported_sex, ...) {
      captured_args <<- list(cell_metadata = cell_metadata, reported_sex = reported_sex)
      tibble::tibble(replicate = c("d1", "d2"))
    },
    .package = "seq2sex"
  )
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  extractATAC("nonexistent.frag.tsv.gz", markers,
              barcode_labels = c("bc1", "bc2"),
              replicate_labels = c("d1", "d2"),
              reported_sex = c("M", "F"))

  expect_equal(captured_args$cell_metadata$reported_sex, c("M", "F"))
  expect_equal(captured_args$reported_sex, "reported_sex")
})

test_that("extractATAC doesn't warn about barcode_labels/replicate_labels when constructing cell_metadata from vectors", {
  # These parameters ARE being used here, just not via an explicit
  # cell_metadata argument, so the "unused without cell_metadata" warnings
  # shouldn't fire
  testthat::local_mocked_bindings(
    checkDependencies = function(...) invisible(TRUE),
    .extractATACByReplicate = function(...) tibble::tibble(replicate = c("d1", "d2")),
    .package = "seq2sex"
  )
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_warning(
    extractATAC("nonexistent.frag.tsv.gz", markers,
                barcode_labels = c("bc1", "bc2"),
                replicate_labels = c("d1", "d2")),
    regexp = NA
  )
})

test_that("extractATAC's cell_metadata path errors when no barcode column exists and no barcode_labels given", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(replicate = "donor1")

  expect_error(
    seq2sex:::.extractATACByReplicate("nonexistent.frag.tsv.gz", markers, cell_metadata,
                                      barcode_labels = NULL, replicate_labels = NULL, reported_sex = NULL,
                                      min_marker_reads_per_replicate = 0),
    "no 'barcode' column"
  )
})

test_that("extractATAC's cell_metadata path errors when no replicate column exists and no replicate_labels given", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(barcode = "AAAA-1")

  expect_error(
    seq2sex:::.extractATACByReplicate("nonexistent.frag.tsv.gz", markers, cell_metadata,
                                      barcode_labels = NULL, replicate_labels = NULL, reported_sex = NULL,
                                      min_marker_reads_per_replicate = 0),
    "no 'replicate' column"
  )
})

test_that("extractATAC's cell_metadata path errors on duplicate barcodes", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(
    barcode = c("AAAA-1", "AAAA-1"),
    replicate = c("donor1", "donor2")
  )

  expect_error(
    seq2sex:::.extractATACByReplicate("nonexistent.frag.tsv.gz", markers, cell_metadata,
                                      barcode_labels = NULL, replicate_labels = NULL, reported_sex = NULL,
                                      min_marker_reads_per_replicate = 0),
    "must be unique"
  )
})

# ---------------------------------------------------------------------------
# .resolveCellMetadataColumn (internal helper, no external tools needed)
# ---------------------------------------------------------------------------

test_that(".resolveCellMetadataColumn falls back to the default column name when labels is NULL", {
  cell_metadata <- data.frame(barcode = c("a", "b"), replicate = c("d1", "d2"))

  result <- seq2sex:::.resolveCellMetadataColumn(cell_metadata, NULL, "barcode",
                                                 "barcode_labels", required = TRUE)

  expect_equal(result, c("a", "b"))
})

test_that(".resolveCellMetadataColumn errors when the default column is missing and required", {
  cell_metadata <- data.frame(replicate = c("d1", "d2"))

  expect_error(
    seq2sex:::.resolveCellMetadataColumn(cell_metadata, NULL, "barcode",
                                         "barcode_labels", required = TRUE),
    "no 'barcode' column"
  )
})

test_that(".resolveCellMetadataColumn returns NULL when the default column is missing but not required", {
  cell_metadata <- data.frame(barcode = c("a", "b"), replicate = c("d1", "d2"))

  result <- seq2sex:::.resolveCellMetadataColumn(cell_metadata, NULL, "reported_sex",
                                                 "reported_sex", required = FALSE)

  expect_null(result)
})

test_that(".resolveCellMetadataColumn accepts an explicit column name different from the default", {
  cell_metadata <- data.frame(barcode = c("a", "b"), donor_id = c("d1", "d2"))

  result <- seq2sex:::.resolveCellMetadataColumn(cell_metadata, "donor_id", "replicate",
                                                 "replicate_labels", required = TRUE)

  expect_equal(result, c("d1", "d2"))
})

test_that(".resolveCellMetadataColumn accepts a vector the same length as cell_metadata", {
  cell_metadata <- data.frame(barcode = c("a", "b", "c"))

  result <- seq2sex:::.resolveCellMetadataColumn(
    cell_metadata, c("d1", "d1", "d2"), "replicate", "replicate_labels", required = TRUE
  )

  expect_equal(result, c("d1", "d1", "d2"))
})

test_that(".resolveCellMetadataColumn errors when a vector's length doesn't match cell_metadata", {
  cell_metadata <- data.frame(barcode = c("a", "b", "c"))

  expect_error(
    seq2sex:::.resolveCellMetadataColumn(
      cell_metadata, c("d1", "d2"), "replicate", "replicate_labels", required = TRUE
    ),
    "same length as cell_metadata"
  )
})

# ---------------------------------------------------------------------------
# extractATAC()'s validation for barcode_labels/replicate_labels/reported_sex
# when cell_metadata is not supplied
# ---------------------------------------------------------------------------
#
# Without cell_metadata, barcode_labels and replicate_labels build it, so
# giving only one is an error. reported_sex alone is unused and only warns.
# All of this runs before checkDependencies(); the last test's tryCatch
# absorbs the later error from the missing file or tools, since only the
# warning is tested.

test_that("extractATAC errors when barcode_labels is supplied alone, without cell_metadata or replicate_labels", {
  # Without cell_metadata, both must be given: one alone is an error
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers, barcode_labels = "some_col"),
    "both barcode_labels and replicate_labels must be supplied"
  )
})

test_that("extractATAC errors when replicate_labels is supplied alone, without cell_metadata or barcode_labels", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers, replicate_labels = c("a", "b")),
    "both barcode_labels and replicate_labels must be supplied"
  )
})

test_that("extractATAC warns when reported_sex is supplied without cell_metadata", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")

  expect_warning(
    tryCatch(extractATAC("nonexistent.frag.tsv.gz", markers, reported_sex = c("M", "F")),
             error = function(e) NULL),
    "reported_sex"
  )
})

# ---------------------------------------------------------------------------
# .regionCountsFromHits + .summariseATACCounts (internal helpers, no external
# tools needed): the per-replicate summary of the pooled route
# ---------------------------------------------------------------------------

# Overlap hits (marker row, replicate) -> extractATAC()-style rows
summarise_hits <- function(region, replicate, levels, markers, min_marker_reads_per_replicate) {
  pb <- seq2sex:::.regionCountsFromHits(region, replicate, levels, nrow(markers))
  seq2sex:::.summariseATACCounts(pb, markers, levels, min_marker_reads_per_replicate)
}
hit_markers <- data.frame(chrom = c("chrY", "chrX", "chrX"), start = c(1, 1, 20), end = c(10, 10, 30),
                          class = c("male", "female", "female"), stringsAsFactors = FALSE)

test_that("per-replicate signal and region counts are computed from overlap hits", {
  result <- summarise_hits(region = c(1, 1, 2, 2, 3),
                           replicate = c("donor1", "donor1", "donor2", "donor2", "donor2"),
                           levels = c("donor1", "donor2"), hit_markers,
                           min_marker_reads_per_replicate = 0)

  expect_equal(result$replicate, c("donor1", "donor2"))
  expect_equal(result$male_signal, c(2, 0))
  expect_equal(result$female_signal, c(0, 3))
  # donor2 has 3 hits across 2 distinct female regions
  expect_equal(result$n_female_regions_detected, c(0, 2))
  expect_equal(result$n_male_regions_detected, c(1, 0))
})

test_that("a replicate with no hits at all gets a zero-signal row", {
  # A replicate with no marker fragments never has enough evidence, even
  # with min_marker_reads_per_replicate = 0
  result <- summarise_hits(1, "donor1", c("donor1", "donor_with_no_fragments"), hit_markers,
                           min_marker_reads_per_replicate = 0)

  no_frags_row <- result[result$replicate == "donor_with_no_fragments", ]
  expect_equal(no_frags_row$male_signal, 0)
  expect_equal(no_frags_row$female_signal, 0)
  expect_false(no_frags_row$evidence_ok)
})

test_that("evidence_ok fails when nothing is detected on either side", {
  result <- summarise_hits(integer(0), character(0), "donor1", hit_markers,
                           min_marker_reads_per_replicate = 0)
  expect_false(result$evidence_ok)
})

test_that("min_marker_reads_per_replicate gates on fragments in the marker regions", {
  result <- summarise_hits(c(1, 2), c("donor1", "donor1"), "donor1", hit_markers, min_marker_reads_per_replicate = 2)
  expect_true(result$evidence_ok)
  expect_equal(result$marker_reads, 2)
  result <- summarise_hits(1, "donor1", "donor1", hit_markers, min_marker_reads_per_replicate = 2)
  expect_false(result$evidence_ok)
})

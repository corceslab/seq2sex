# ---------------------------------------------------------------------------
# extractATAC()'s cell_metadata path (pooled, multi-donor fragment files)
# ---------------------------------------------------------------------------
#
# Actually shelling out to bedtools/tabix needs real binaries and a real
# fragment file, which can't be assumed available here (same constraint
# noted in test-predictSex.R's batch-mode tests). The tests below avoid
# that entirely: the sample_name/cell_metadata conflict check runs before
# extractATAC() ever calls checkDependencies(), and the column/duplicate
# validation lives in .extractATACByReplicate(), called directly here
# rather than through the exported extractATAC() wrapper (which does call
# checkDependencies() first). Both are real, meaningful checks on their
# own -- a bad cell_metadata input should fail fast and clearly, not
# partway through a shell command, or only in environments with bedtools
# installed.

test_that("extractATAC errors if sample_name and cell_metadata are both supplied", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(barcode = "AAAA-1", replicate_label = "donor1")

  expect_error(
    extractATAC("nonexistent.frag.tsv.gz", markers, sample_name = "manual_name",
                cell_metadata = cell_metadata),
    "sample_name and cell_metadata can't both be supplied"
  )
})

test_that("extractATAC's cell_metadata path errors when barcode column is missing", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(replicate_label = "donor1")

  expect_error(
    seq2sex:::.extractATACByReplicate("nonexistent.frag.tsv.gz", markers, cell_metadata,
                                      min_total_signal = 0, min_female_regions_detected = 1,
                                      min_male_regions_detected = 1),
    "missing required column.*barcode"
  )
})

test_that("extractATAC's cell_metadata path errors when replicate_label column is missing", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(barcode = "AAAA-1")

  expect_error(
    seq2sex:::.extractATACByReplicate("nonexistent.frag.tsv.gz", markers, cell_metadata,
                                      min_total_signal = 0, min_female_regions_detected = 1,
                                      min_male_regions_detected = 1),
    "missing required column.*replicate_label"
  )
})

test_that("extractATAC's cell_metadata path errors on duplicate barcodes", {
  markers <- data.frame(chrom = "chrX", start = 1, end = 100, class = "female")
  cell_metadata <- data.frame(
    barcode = c("AAAA-1", "AAAA-1"),
    replicate_label = c("donor1", "donor2")
  )

  expect_error(
    seq2sex:::.extractATACByReplicate("nonexistent.frag.tsv.gz", markers, cell_metadata,
                                      min_total_signal = 0, min_female_regions_detected = 1,
                                      min_male_regions_detected = 1),
    "duplicate values"
  )
})

# ---------------------------------------------------------------------------
# .summariseATACByReplicate (internal helper, no external tools needed)
# ---------------------------------------------------------------------------

test_that(".summariseATACByReplicate computes per-replicate signal and region counts", {
  hits <- data.frame(
    barcode = c("a", "a", "b", "b", "b"),
    region_id = c("chrY:1-10", "chrY:1-10", "chrX:1-10", "chrX:1-10", "chrX:20-30"),
    class = c("male", "male", "female", "female", "female"),
    replicate_label = c("donor1", "donor1", "donor2", "donor2", "donor2"),
    stringsAsFactors = FALSE
  )

  result <- seq2sex:::.summariseATACByReplicate(
    hits, replicate_labels = c("donor1", "donor2"),
    min_total_signal = 0, min_female_regions_detected = 1, min_male_regions_detected = 1
  )

  expect_equal(result$sample, c("donor1", "donor2"))
  expect_equal(result$male_signal, c(2, 0))
  expect_equal(result$female_signal, c(0, 3))
  # donor2 has 3 hits across 2 distinct female regions
  expect_equal(result$n_female_regions_detected, c(0, 2))
  expect_equal(result$n_male_regions_detected, c(1, 0))
})

test_that(".summariseATACByReplicate gives a zero-signal row for a replicate with no hits at all", {
  hits <- data.frame(
    barcode = "a", region_id = "chrY:1-10", class = "male",
    replicate_label = "donor1", stringsAsFactors = FALSE
  )

  result <- seq2sex:::.summariseATACByReplicate(
    hits, replicate_labels = c("donor1", "donor_with_no_fragments"),
    min_total_signal = 0, min_female_regions_detected = 1, min_male_regions_detected = 1
  )

  no_frags_row <- result[result$sample == "donor_with_no_fragments", ]
  expect_equal(no_frags_row$male_signal, 0)
  expect_equal(no_frags_row$female_signal, 0)
  expect_false(no_frags_row$evidence_ok)
})

test_that(".summariseATACByReplicate's evidence_ok requires just ONE class to clear its threshold, not both", {
  # 1 of 1 male region detected, 0 female regions detected -- this should
  # PASS, since the two region-count thresholds are OR'd, not AND'd. A
  # real single-sex donor correctly shows nothing on the other class's
  # regions; requiring both would penalize exactly the clearest calls.
  hits <- data.frame(
    barcode = "a", region_id = "chrY:1-10", class = "male",
    replicate_label = "donor1", stringsAsFactors = FALSE
  )

  result <- seq2sex:::.summariseATACByReplicate(
    hits, replicate_labels = "donor1",
    min_total_signal = 0, min_female_regions_detected = 1, min_male_regions_detected = 1
  )

  expect_true(result$evidence_ok)
})

test_that(".summariseATACByReplicate's evidence_ok fails only when NEITHER class clears its threshold", {
  hits <- data.frame(barcode = character(0), region_id = character(0),
                     class = character(0), replicate_label = character(0),
                     stringsAsFactors = FALSE)

  result <- seq2sex:::.summariseATACByReplicate(
    hits, replicate_labels = "donor1",
    min_total_signal = 0, min_female_regions_detected = 1, min_male_regions_detected = 1
  )

  expect_false(result$evidence_ok)
})

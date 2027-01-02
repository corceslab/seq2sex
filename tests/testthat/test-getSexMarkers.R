# ---------------------------------------------------------------------------
# Tests for getSexMarkers() and the shipped marker reference files
# ---------------------------------------------------------------------------
#
# These read the shipped files in inst/extdata/markers/, so they also check
# that the files are well-formed (a new species or build is a data-only
# change).

all_species <- c("human", "mouse", "chimp", "macaque", "marmoset", "rat")

skip_if_no_marker_files <- function() {
  testthat::skip_if(!nzchar(system.file("extdata", "markers", package = "seq2sex")),
                    "seq2sex's shipped marker files aren't available")
}

# ---------------------------------------------------------------------------
# RNA
# ---------------------------------------------------------------------------

test_that("every supported species ships a well-formed RNA marker file", {
  skip_if_no_marker_files()

  for (sp in all_species) {
    m <- getSexMarkers(species = sp, modality = "RNA")

    expect_s3_class(m, "tbl_df")
    expect_true(identical(names(m), c("gene", "class")) || identical(names(m), c("gene", "class", "aliases")), info = sp)
    expect_true(all(m$class %in% c("female", "male")), info = sp)
    expect_false(anyNA(m$gene) || any(m$gene == ""), info = sp)
    expect_false(anyDuplicated(m$gene) > 0, info = sp)
    # At least one female and two male marker genes per species
    expect_gte(sum(m$class == "female"), 1)
    expect_gte(sum(m$class == "male"), 2)
  }
})

test_that("human RNA markers are upper-case symbols and mouse markers are capitalized", {
  skip_if_no_marker_files()

  human <- getSexMarkers(species = "human", modality = "RNA")
  mouse <- getSexMarkers(species = "mouse", modality = "RNA")

  expect_true(all(human$gene == toupper(human$gene)))
  expect_true(all(grepl("^[A-Z][a-z0-9]+$", mouse$gene)))
  expect_true("XIST" %in% human$gene)
  expect_true("Xist" %in% mouse$gene)
})

# ---------------------------------------------------------------------------
# WGS
# ---------------------------------------------------------------------------

test_that("human and mouse ship well-formed WGS markers with both classes", {
  skip_if_no_marker_files()

  for (sp in c("human", "mouse")) {
    m <- getSexMarkers(species = sp, modality = "WGS")

    expect_named(m, c("chrom", "class"), info = sp)
    expect_true(all(m$class %in% c("female", "male")), info = sp)
    expect_true(all(c("female", "male") %in% m$class), info = sp)
    expect_false(any(m$chrom == ""), info = sp)
    # A contig can't be both a female and a male marker
    expect_length(intersect(m$chrom[m$class == "female"], m$chrom[m$class == "male"]), 0)
  }
})

# ---------------------------------------------------------------------------
# ATAC
# ---------------------------------------------------------------------------

test_that("human hg38 ships well-formed ATAC regions with both classes", {
  skip_if_no_marker_files()

  m <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")

  expect_named(m, c("chrom", "start", "end", "class", "name"))
  expect_false(anyNA(m$name))
  expect_false(anyDuplicated(m$name) > 0)
  expect_type(m$start, "integer")
  expect_type(m$end, "integer")
  expect_true(all(m$start < m$end))
  expect_true(all(c("female", "male") %in% m$class))
  expect_true(all(m$class %in% c("female", "male")))
})

test_that("human hg38 ATAC regions: XIST promoter + 12 FIRRE, 8 Y-gene promoters", {
  skip_if_no_marker_files()
  m <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")
  expect_equal(sum(m$class == "female"), 13)
  expect_equal(sum(m$class == "male"), 8)
  expect_true(all(m$chrom[m$class == "male"] == "chrY"))
  expect_true(all(m$chrom[m$class == "female"] == "chrX"))
  expect_true(73850472 %in% m$start)            # XIST promoter
  expect_true(12903867 %in% m$start)            # DDX3Y promoter (TSS +/- 1 kb)
  expect_false(12904391 %in% m$start)           # earlier, off-centre DDX3Y region
  expect_false(any(c(131802821, 131816843) %in% m$start))  # FIRRE_12 / FIRRE_13 not included
  expect_false(any(c(2802764, 7139993, 15590107, 21728796, 22736758) %in% m$start))  # non-promoter chrY regions not included
})

# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------

test_that("getSexMarkers requires genome_build for ATAC", {
  expect_error(getSexMarkers(species = "human", modality = "ATAC"), "genome_build is required")
})

test_that("getSexMarkers names the missing file when a species/assay/build isn't shipped", {
  skip_if_no_marker_files()

  # Human ships ATAC markers for hg38 and hg19 only
  expect_error(getSexMarkers(species = "chimp", modality = "ATAC", genome_build = "hg38"),
               "No marker reference found")
  expect_error(getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg18"),
               "No marker reference found")
  # Non-human/mouse species ship RNA markers only
  expect_error(getSexMarkers(species = "chimp", modality = "WGS"), "No marker reference found")
})

test_that("getSexMarkers rejects an unsupported species or assay", {
  expect_error(getSexMarkers(species = "dog", modality = "RNA"), "should be one of")
  expect_error(getSexMarkers(species = "human", modality = "proteomics"), "should be one of")
})

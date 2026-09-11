# ---------------------------------------------------------------------------
# Tests for predictSex()'s female_markers/male_markers override
# ---------------------------------------------------------------------------
#
# ATAC/WGS end-to-end calls need bedtools/samtools, which can't be assumed
# available here, so most of this exercises .overrideMarkers() directly
# (modality-agnostic, no external tools needed) plus one full RNA-seq
# end-to-end path -- rnaseq is pure R, so predictSex() can be driven all
# the way through. That RNA-seq test is also the only way to run
# predictSex() against the shared small test fixtures at all: the real
# shipped human_rnaseq.tsv genes (XIST, DDX3Y, ...) don't exist in
# makeTestCounts(), so without female_markers/male_markers the dataset-wide
# presence check would fail immediately -- overriding is the mechanism
# that makes testing predictSex() with synthetic data possible.

# ---------------------------------------------------------------------------
# End-to-end: rnaseq
# ---------------------------------------------------------------------------

test_that("predictSex applies female_markers/male_markers for rnaseq end-to-end", {
  counts <- makeTestCounts()

  results <- predictSex(
    input = counts,
    modality = "rnaseq",
    species = "human",
    replicate_col = colnames(counts),
    male_markers = c("geneY1", "geneY2"),
    female_markers = c("geneX1")
  )

  expect_equal(results$sample, c("s1", "s2", "s3", "s4"))
  expect_true(all(c("male_signal", "female_signal", "ratio", "sex") %in% names(results)))
  # s1/s2 are male-like (high male-associated signal, none female) in this
  # fixture; s3/s4 are the reverse -- see helper-test-data.R.
  expect_equal(results$sex[results$sample %in% c("s1", "s2")], c("M", "M"))
  expect_equal(results$sex[results$sample %in% c("s3", "s4")], c("F", "F"))
})

test_that("predictSex: overriding only one side keeps the shipped default for the other class", {
  # Only male_markers is overridden here -- female should fall back to the
  # shipped human reference (XIST/TSIX), which aren't present in this tiny
  # fixture matrix at all. That should fail the dataset-wide presence
  # check for female markers, which is exactly what demonstrates the
  # shipped default is genuinely still in effect, not silently dropped.
  counts <- makeTestCounts()

  expect_error(
    predictSex(
      input = counts,
      modality = "rnaseq",
      species = "human",
      replicate_col = colnames(counts),
      male_markers = c("geneY1", "geneY2")
    ),
    "female-associated"
  )
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- rnaseq shape
# ---------------------------------------------------------------------------

test_that(".overrideMarkers replaces both classes when both sides are supplied (rnaseq)", {
  shipped <- tibble::tibble(gene = c("XIST", "TSIX", "DDX3Y"), class = c("female", "female", "male"))

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "rnaseq",
    female_markers = c("MY_FEMALE_GENE"),
    male_markers = c("MY_MALE_GENE1", "MY_MALE_GENE2")
  )

  expect_setequal(overridden$gene[overridden$class == "female"], "MY_FEMALE_GENE")
  expect_setequal(overridden$gene[overridden$class == "male"], c("MY_MALE_GENE1", "MY_MALE_GENE2"))
  expect_false("XIST" %in% overridden$gene)
})

test_that(".overrideMarkers keeps shipped rows for the class not supplied (rnaseq)", {
  shipped <- tibble::tibble(gene = c("XIST", "TSIX", "DDX3Y"), class = c("female", "female", "male"))

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "rnaseq",
    female_markers = c("MY_FEMALE_GENE"), male_markers = NULL
  )

  expect_setequal(overridden$gene[overridden$class == "female"], "MY_FEMALE_GENE")
  expect_setequal(overridden$gene[overridden$class == "male"], "DDX3Y")
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- wgs shape
# ---------------------------------------------------------------------------

test_that(".overrideMarkers builds correct rows for wgs and preserves autosome_control", {
  shipped <- tibble::tibble(
    chrom = c("chrX", "chrY", "chr1", "chr2"),
    class = c("female", "male", "autosome_control", "autosome_control")
  )

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "wgs",
    female_markers = c("chrX_custom"), male_markers = c("chrY_custom")
  )

  expect_setequal(overridden$chrom[overridden$class == "female"], "chrX_custom")
  expect_setequal(overridden$chrom[overridden$class == "male"], "chrY_custom")
  # autosome_control rows are not classification markers -- always preserved
  expect_setequal(overridden$chrom[overridden$class == "autosome_control"], c("chr1", "chr2"))
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- atac shape
# ---------------------------------------------------------------------------

test_that(".overrideMarkers builds correct rows for atac and keeps the un-overridden class", {
  shipped <- tibble::tibble(
    chrom = c("chrX", "chrY"), start = c(1, 1), end = c(100, 100),
    class = c("female", "male")
  )
  custom_female <- data.frame(chrom = "chrX", start = 500, end = 600)

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "atac",
    female_markers = custom_female, male_markers = NULL
  )

  female_rows <- overridden[overridden$class == "female", ]
  expect_equal(nrow(female_rows), 1)
  expect_equal(female_rows$start, 500)
  expect_equal(female_rows$end, 600)
  # male_markers omitted -- shipped chrY row kept
  expect_equal(overridden$chrom[overridden$class == "male"], "chrY")
})

test_that(".overrideMarkers errors for atac when required columns are missing", {
  shipped <- tibble::tibble(
    chrom = c("chrX", "chrY"), start = c(1, 1), end = c(100, 100),
    class = c("female", "male")
  )
  bad_df <- data.frame(chrom = "chrX", pos = 500)  # missing start/end

  expect_error(
    seq2sex:::.overrideMarkers(shipped, modality = "atac",
                                female_markers = bad_df, male_markers = NULL),
    "chrom/start/end"
  )
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- shared validation
# ---------------------------------------------------------------------------

test_that(".overrideMarkers errors when a marker appears in both female_markers and male_markers", {
  shipped <- tibble::tibble(gene = c("geneA", "geneB"), class = c("female", "male"))

  expect_error(
    seq2sex:::.overrideMarkers(shipped, modality = "rnaseq",
                                female_markers = c("sharedGene"),
                                male_markers = c("sharedGene")),
    "both female_markers and male_markers"
  )
})

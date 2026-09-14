# ---------------------------------------------------------------------------
# Tests for predictSex()'s female_markers/male_markers override
# ---------------------------------------------------------------------------
#
# ATAC/WGS end-to-end calls need bedtools/samtools, which can't be assumed
# available here, so most of this exercises .overrideMarkers() directly
# (modality-agnostic, no external tools needed) plus one full RNA
# end-to-end path -- RNA is pure R, so predictSex() can be driven all
# the way through. That RNA test is also the only way to run
# predictSex() against the shared small test fixtures at all: the real
# shipped human_RNA.tsv genes (XIST, DDX3Y, ...) don't exist in
# makeTestCounts(), so without female_markers/male_markers the dataset-wide
# presence check would fail immediately -- overriding is the mechanism
# that makes testing predictSex() with synthetic data possible.

# ---------------------------------------------------------------------------
# End-to-end: RNA
# ---------------------------------------------------------------------------

test_that("predictSex applies female_markers/male_markers for RNA end-to-end", {
  counts <- makeTestCounts()

  results <- predictSex(
    input = counts,
    modality = "RNA",
    species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"),
    female_markers = c("geneX1")
  )$results

  expect_equal(results$sample, c("s1", "s2", "s3", "s4"))
  expect_true(all(c("male_signal", "female_signal", "ratio", "predicted_sex") %in% names(results)))
  # s1/s2 are male-like (high male-associated signal, none female) in this
  # fixture; s3/s4 are the reverse -- see helper-test-data.R.
  expect_equal(results$predicted_sex[results$sample %in% c("s1", "s2")], c("M", "M"))
  expect_equal(results$predicted_sex[results$sample %in% c("s3", "s4")], c("F", "F"))
})

# ---------------------------------------------------------------------------
# predictSex()'s list(results=, parameters=) output structure
# ---------------------------------------------------------------------------
#
# Mirrors permuteDE's runDE(), which returns a `parameters` list alongside
# its results the same way -- so the thresholds/pseudocount actually used
# travel with the output, rather than needing to be retyped (and risking
# drift from what was actually used) when passed on to a plotting function.

test_that("predictSex returns a list with results and parameters elements", {
  counts <- makeTestCounts()

  output <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
  )

  expect_named(output, c("results", "parameters"))
  expect_s3_class(output$results, "tbl_df")
  expect_type(output$parameters, "list")
})

test_that("predictSex's parameters element records resolved, not NULL, thresholds", {
  counts <- makeTestCounts()

  # male_threshold/female_threshold left NULL -- parameters should record
  # the modality-specific defaults that were actually resolved and used,
  # not NULL
  output <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
  )

  expect_equal(output$parameters$male_threshold, 1)
  expect_equal(output$parameters$female_threshold, 0.1)
  expect_equal(output$parameters$pseudocount, 1)
  expect_equal(output$parameters$modality, "RNA")
})

test_that("predictSex's parameters element records explicit threshold overrides", {
  counts <- makeTestCounts()

  output <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    male_threshold = 2, female_threshold = 0.05, pseudocount = 0
  )

  expect_equal(output$parameters$male_threshold, 2)
  expect_equal(output$parameters$female_threshold, 0.05)
  expect_equal(output$parameters$pseudocount, 0)
})

test_that("predictSex batch mode also returns list(results=, parameters=), with parameters shared across the batch", {
  output <- predictSex(
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", genome_build = "hg38", female_threshold = 0.3
  )

  expect_named(output, c("results", "parameters"))
  expect_equal(nrow(output$results), 2)
  expect_equal(output$parameters$female_threshold, 0.3)
  expect_equal(output$parameters$male_threshold, 0.5)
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
      modality = "RNA",
      species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2")
    ),
    "female-associated"
  )
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- RNA shape
# ---------------------------------------------------------------------------

test_that(".overrideMarkers replaces both classes when both sides are supplied (RNA)", {
  shipped <- tibble::tibble(gene = c("XIST", "TSIX", "DDX3Y"), class = c("female", "female", "male"))

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "RNA",
    female_markers = c("MY_FEMALE_GENE"),
    male_markers = c("MY_MALE_GENE1", "MY_MALE_GENE2")
  )

  expect_setequal(overridden$gene[overridden$class == "female"], "MY_FEMALE_GENE")
  expect_setequal(overridden$gene[overridden$class == "male"], c("MY_MALE_GENE1", "MY_MALE_GENE2"))
  expect_false("XIST" %in% overridden$gene)
})

test_that(".overrideMarkers keeps shipped rows for the class not supplied (RNA)", {
  shipped <- tibble::tibble(gene = c("XIST", "TSIX", "DDX3Y"), class = c("female", "female", "male"))

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "RNA",
    female_markers = c("MY_FEMALE_GENE"), male_markers = NULL
  )

  expect_setequal(overridden$gene[overridden$class == "female"], "MY_FEMALE_GENE")
  expect_setequal(overridden$gene[overridden$class == "male"], "DDX3Y")
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- WGS shape
# ---------------------------------------------------------------------------

test_that(".overrideMarkers builds correct rows for WGS when both sides are supplied", {
  shipped <- tibble::tibble(
    chrom = c("chrX", "chrY"),
    class = c("female", "male")
  )

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "WGS",
    female_markers = c("chrX_custom"), male_markers = c("chrY_custom")
  )

  expect_setequal(overridden$chrom[overridden$class == "female"], "chrX_custom")
  expect_setequal(overridden$chrom[overridden$class == "male"], "chrY_custom")
  # No third class exists anymore -- overriding both sides should leave
  # exactly these two rows, nothing else passed through
  expect_equal(nrow(overridden), 2)
})

# ---------------------------------------------------------------------------
# .overrideMarkers() -- ATAC shape
# ---------------------------------------------------------------------------

test_that(".overrideMarkers builds correct rows for ATAC and keeps the un-overridden class", {
  shipped <- tibble::tibble(
    chrom = c("chrX", "chrY"), start = c(1, 1), end = c(100, 100),
    class = c("female", "male")
  )
  custom_female <- data.frame(chrom = "chrX", start = 500, end = 600)

  overridden <- seq2sex:::.overrideMarkers(
    shipped, modality = "ATAC",
    female_markers = custom_female, male_markers = NULL
  )

  female_rows <- overridden[overridden$class == "female", ]
  expect_equal(nrow(female_rows), 1)
  expect_equal(female_rows$start, 500)
  expect_equal(female_rows$end, 600)
  # male_markers omitted -- shipped chrY row kept
  expect_equal(overridden$chrom[overridden$class == "male"], "chrY")
})

test_that(".overrideMarkers errors for ATAC when required columns are missing", {
  shipped <- tibble::tibble(
    chrom = c("chrX", "chrY"), start = c(1, 1), end = c(100, 100),
    class = c("female", "male")
  )
  bad_df <- data.frame(chrom = "chrX", pos = 500)  # missing start/end

  expect_error(
    seq2sex:::.overrideMarkers(shipped, modality = "ATAC",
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
    seq2sex:::.overrideMarkers(shipped, modality = "RNA",
                                female_markers = c("sharedGene"),
                                male_markers = c("sharedGene")),
    "both female_markers and male_markers"
  )
})

# ---------------------------------------------------------------------------
# predictSex()'s reported_sex / sex_mismatch check
# ---------------------------------------------------------------------------
#
# NOTE: the docs for .addSexMismatch() describe a "replicate_labels wasn't
# supplied" error for the metadata-column-name path. That path turns out
# to be unreachable in practice for modality = "RNA": extractRNA()'s own
# .pseudobulkMatrix() already requires replicate_labels and errors first,
# before predictSex() ever reaches .addSexMismatch(). Left as a defensive
# check in the code (harmless, and future-proofs against extractRNA()
# someday making replicate_labels optional), but there's no test for it here
# since there's no way to construct that scenario without hitting the
# earlier, unrelated error instead.

test_that("predictSex adds no reported_sex/sex_mismatch columns when reported_sex is omitted", {
  counts <- makeTestCounts()
  results <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
  )$results
  expect_false("reported_sex" %in% names(results))
  expect_false("sex_mismatch" %in% names(results))
})

test_that("predictSex flags a mismatch with an unnamed reported_sex vector, aligned by position", {
  counts <- makeTestCounts()
  # s1/s2 predicted M, s3/s4 predicted F (see helper-test-data.R) -- flip
  # s2's reported value on purpose to create one deliberate mismatch.
  results <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c("M", "F", "F", "F")
  )$results

  expect_equal(results$reported_sex, c("M", "F", "F", "F"))
  expect_equal(results$sex_mismatch, c(FALSE, TRUE, FALSE, FALSE))
})

test_that("predictSex errors when an unnamed reported_sex vector's length doesn't match the output", {
  counts <- makeTestCounts()
  expect_error(
    predictSex(
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
      reported_sex = c("M", "F")
    ),
    "same length as the output"
  )
})

test_that("predictSex matches a named reported_sex vector by sample, regardless of order", {
  counts <- makeTestCounts()
  results <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c(s3 = "F", s1 = "M", s4 = "F", s2 = "M")
  )$results

  expect_equal(results$reported_sex, c("M", "M", "F", "F"))
  expect_true(all(!results$sex_mismatch))
})

test_that("predictSex normalizes lenient reported_sex spellings for comparison, but stores them as-given", {
  counts <- makeTestCounts()
  results <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c("male", "male", "female", "female")
  )$results

  expect_equal(results$reported_sex, c("male", "male", "female", "female"))
  expect_true(all(!results$sex_mismatch))
})

test_that("predictSex marks sex_mismatch NA, not TRUE, when the call is insufficient_evidence", {
  # Zero out both male markers for s1 specifically -- total marker dropout
  # for that one sample (see test-extractRNA.R for the same pattern).
  counts <- makeTestCounts()
  counts["geneY1", "s1"] <- 0
  counts["geneY2", "s1"] <- 0

  results <- predictSex(
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c("M", "M", "F", "F")
  )$results

  expect_equal(results$predicted_sex[results$sample == "s1"], "insufficient_evidence")
  expect_true(is.na(results$sex_mismatch[results$sample == "s1"]))
  # Unaffected samples still get a real TRUE/FALSE
  expect_false(is.na(results$sex_mismatch[results$sample == "s2"]))
})

test_that("predictSex resolves reported_sex from a Seurat metadata column, collapsed to one value per replicate", {
  testthat::skip_if_not_installed("Seurat")

  counts <- makeTestCellCounts()
  reps <- makeTestCellReplicates()  # c("rep1", "rep1", "rep2", "rep2")
  reported <- c("M", "M", "F", "F")  # constant within each replicate

  object <- suppressWarnings(
    Seurat::CreateSeuratObject(
      counts = counts,
      meta.data = data.frame(replicate = reps, reported = reported,
                              row.names = colnames(counts))
    )
  )

  results <- predictSex(
    input = object, modality = "RNA", species = "human",
    replicate_labels = "replicate", min_cells = 1,
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = "reported"
  )$results

  expect_equal(results$reported_sex, c("M", "F"))
  expect_equal(results$predicted_sex, c("M", "F"))
  expect_true(all(!results$sex_mismatch))
})

test_that(".addSexMismatch marks sex_mismatch NA for ambiguous/insufficient_evidence calls (direct)", {
  output <- tibble::tibble(sample = c("a", "b", "c"), predicted_sex = c("M", "ambiguous", "insufficient_evidence"))

  out2 <- seq2sex:::.addSexMismatch(output, input = NULL, modality = "RNA",
                                     reported_sex = c("M", "F", "M"))

  expect_equal(out2$reported_sex, c("M", "F", "M"))
  expect_equal(out2$sex_mismatch, c(FALSE, NA, NA))
})

# ---------------------------------------------------------------------------
# predictSex() batch mode (ATAC/WGS with a vector input)
# ---------------------------------------------------------------------------
#
# Real ATAC/WGS extraction needs bedtools/samtools, which can't be assumed
# available here (same constraint noted in the file header above). These
# tests use nonexistent file paths on purpose: every per-file call is
# guaranteed to fail one way or another (missing external tool, missing
# file, or both), landing in the tryCatch error path -- which is enough to
# test the batch dispatch logic itself (length validation, per-file
# matching, one row per file with NAs on failure) without needing a real
# extraction to actually succeed.

test_that("predictSex batch mode errors when reported_sex length doesn't match input", {
  expect_error(
    predictSex(
      input = c("a.bam", "b.bam", "c.bam"), modality = "WGS", species = "human",
      genome_build = "hg38", reported_sex = c("M", "F")
    ),
    "same length as input"
  )
})

test_that("predictSex batch mode errors when replicate_labels length doesn't match input", {
  expect_error(
    predictSex(
      input = c("a.bam", "b.bam", "c.bam"), modality = "WGS", species = "human",
      genome_build = "hg38", replicate_labels = c("s1", "s2")
    ),
    "same length as input"
  )
})

test_that("predictSex batch mode returns one row per file, with NA values and an error column on failure", {
  results <- predictSex(
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", genome_build = "hg38"
  )$results

  expect_equal(nrow(results), 2)
  expect_true(all(c("sample", "male_signal", "female_signal", "ratio", "predicted_sex", "error") %in% names(results)))
  expect_true(all(is.na(results$predicted_sex)))
  expect_true(all(!is.na(results$error)))
})

test_that("predictSex batch mode uses replicate_labels for the sample name, even on failure", {
  results <- predictSex(
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", genome_build = "hg38",
    replicate_labels = c("donor1", "donor2")
  )$results

  expect_equal(results$sample, c("donor1", "donor2"))
})

test_that("predictSex batch mode falls back to file-derived sample names when replicate_labels is absent", {
  results <- predictSex(
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", genome_build = "hg38"
  )$results

  expect_equal(results$sample, c("nonexistent_a", "nonexistent_b"))
})

test_that("predictSex treats a length-1 vector input as non-batch, still validating replicate_labels length", {
  # Length 1 means is_batch is FALSE -- this should hit the single-input
  # "must be a single value" check before ever attempting file access, so
  # it doesn't depend on bedtools/samtools or the file existing.
  expect_error(
    predictSex(
      input = "single.bam", modality = "WGS", species = "human",
      genome_build = "hg38", replicate_labels = c("a", "b")
    ),
    "must be a single value"
  )
})

test_that("predictSex batch mode with n_cores > 1 requires pbmcapply", {
  testthat::skip_if(requireNamespace("pbmcapply", quietly = TRUE),
                    "pbmcapply is installed -- this test only applies when it's absent")
  expect_error(
    predictSex(
      input = c("a.bam", "b.bam"), modality = "WGS", species = "human",
      genome_build = "hg38", n_cores = 2
    ),
    "pbmcapply"
  )
})

test_that("predictSex batch mode with n_cores > 1 produces the same shape of result as serial", {
  testthat::skip_if_not_installed("pbmcapply")
  results <- predictSex(
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", genome_build = "hg38", n_cores = 2
  )$results

  expect_equal(nrow(results), 2)
  expect_true(all(is.na(results$predicted_sex)))
})

test_that("predictSex batch mode resolves markers once per call, not once per file", {
  # Regression test for a real inefficiency: an earlier version resolved
  # getSexMarkers()/.overrideMarkers() inside the per-file code path, so a
  # batch of N files re-read the shipped marker file (and rebuilt any
  # female_markers/male_markers override) N times, even though none of
  # that depends on which file is being processed. Requires a reasonably
  # recent testthat (local_mocked_bindings() needs >= 3.1.4) -- if this
  # test errors specifically on local_mocked_bindings() not existing,
  # that's an environment issue, not a real failure.
  call_count <- 0
  testthat::local_mocked_bindings(
    getSexMarkers = function(...) {
      call_count <<- call_count + 1
      tibble::tibble(chrom = c("chrX", "chrY"), class = c("female", "male"))
    },
    .package = "seq2sex"
  )

  predictSex(
    input = c("nonexistent_a.bam", "nonexistent_b.bam", "nonexistent_c.bam"),
    modality = "WGS", species = "human", genome_build = "hg38"
  )

  expect_equal(call_count, 1)
})

# ---------------------------------------------------------------------------
# predictSex() auto-detecting a reported_sex column baked into the
# extractor's output (extractATAC()'s cell_metadata path)
# ---------------------------------------------------------------------------
#
# extractATAC()'s cell_metadata path needs real bedtools/tabix and a real
# pooled fragment file, so extractATAC() itself is mocked here -- this
# tests .predictSexOne()'s auto-detection logic specifically, not the
# extraction itself (covered separately, at the validation level, in
# test-extractATAC.R).

test_that("predictSex auto-detects a reported_sex column baked into extractATAC()'s output", {
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      tibble::tibble(
        sample = c("donor1", "donor2"),
        male_signal = c(500, 1),
        female_signal = c(10, 500),
        reported_sex = c("F", "F")
      )
    },
    .package = "seq2sex"
  )

  output <- predictSex(
    input = "pooled.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38"
  )

  # donor1: reported F, predicted M (ratio ~45.5 clears ATAC's 0.5 male_threshold) -- mismatch
  # donor2: reported F, predicted F (ratio ~0.004) -- concordant
  expect_equal(output$results$reported_sex, c("F", "F"))
  expect_equal(output$results$sex_mismatch, c(TRUE, FALSE))
})

test_that("predictSex's own reported_sex argument overrides a baked-in reported_sex column", {
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      tibble::tibble(
        sample = c("donor1", "donor2"),
        male_signal = c(500, 1),
        female_signal = c(10, 500),
        reported_sex = c("F", "F")
      )
    },
    .package = "seq2sex"
  )

  output <- predictSex(
    input = "pooled.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38",
    reported_sex = c("M", "F")
  )

  expect_equal(output$results$reported_sex, c("M", "F"))
  expect_equal(output$results$sex_mismatch, c(FALSE, FALSE))
})

test_that("predictSex drops the extractor's raw reported_sex column, leaving only the resolved one", {
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      tibble::tibble(
        sample = c("donor1"),
        male_signal = 500,
        female_signal = 10,
        reported_sex = "F"
      )
    },
    .package = "seq2sex"
  )

  output <- predictSex(
    input = "pooled.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38"
  )

  # Exactly one reported_sex column -- not duplicated by binding it twice
  expect_equal(sum(names(output$results) == "reported_sex"), 1)
})

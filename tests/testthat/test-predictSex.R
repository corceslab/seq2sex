# ---------------------------------------------------------------------------
# Tests for predictSex() and its internal helpers (.overrideMarkers(),
# .addSexMismatch(), batch mode, unused-parameter warnings, single-sex
# datasets, and modality-specific pseudocounts)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# End-to-end: RNA
# ---------------------------------------------------------------------------

test_that("predictSex applies female_markers/male_markers for RNA end-to-end", {
  counts <- makeTestCounts()

  results <- predictSex(verbose = FALSE, 
    input = counts,
    modality = "RNA",
    species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"),
    female_markers = c("geneX1")
  )$results

  expect_equal(results$replicate, c("s1", "s2", "s3", "s4"))
  expect_true(all(c("male_signal", "female_signal", "ratio", "predicted_sex") %in% names(results)))
  # s1/s2 are male-like (high male-associated signal, none female) in this
  # fixture; s3/s4 are the reverse -- see helper-test-data.R.
  expect_equal(results$predicted_sex[results$replicate %in% c("s1", "s2")], c("M", "M"))
  expect_equal(results$predicted_sex[results$replicate %in% c("s3", "s4")], c("F", "F"))
})

# ---------------------------------------------------------------------------
# predictSex()'s list(results=, parameters=) output structure
# ---------------------------------------------------------------------------
#
# results and parameters are returned together so the thresholds/pseudocount
# actually used travel with the output, rather than needing to be retyped
# (and risking drift from what was actually used) when passed on to a
# plotting function.

test_that("predictSex returns a list with results and parameters elements", {
  counts <- makeTestCounts()

  output <- predictSex(verbose = FALSE, 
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
  output <- predictSex(verbose = FALSE, 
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

  output <- predictSex(verbose = FALSE, 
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
  output <- predictSex(verbose = FALSE, 
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", male_threshold = 0.5, female_threshold = 0.3
  )

  expect_named(output, c("results", "parameters"))
  expect_equal(nrow(output$results), 2)
  expect_equal(output$parameters$female_threshold, 0.3)
  expect_equal(output$parameters$male_threshold, 0.5)
})

test_that("predictSex: overriding only one side keeps the shipped default for the other class", {
  # Only male_markers is overridden here -- female should fall back to the
  # shipped human reference (XIST/TSIX), which aren't present in this tiny
  # fixture matrix at all. A marker class that is entirely absent from the
  # object is treated as zero signal with a warning (single-sex support),
  # so this shows up as an absent female class -- which is exactly what
  # demonstrates the shipped default is genuinely still in effect, not
  # silently dropped.
  counts <- makeTestCounts()

  expect_warning(
    output <- predictSex(verbose = FALSE, 
      input = counts,
      modality = "RNA",
      species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2")
    ),
    "female-associated"
  )
  expect_equal(output$results$absent_marker_class, rep("female", 4))
  expect_equal(output$results$female_signal, rep(0, 4))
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
  # Overriding both sides should leave exactly these two rows, nothing
  # else passed through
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

test_that("predictSex adds no reported_sex/sex_mismatch columns when reported_sex is omitted", {
  counts <- makeTestCounts()
  results <- predictSex(verbose = FALSE, 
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
  results <- predictSex(verbose = FALSE, 
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c("M", "F", "F", "F")
  )$results

  expect_equal(results$reported_sex, c("M", "F", "F", "F"))
  expect_equal(results$sex_mismatch, c(FALSE, TRUE, FALSE, FALSE))
})

test_that("predictSex errors when RNA's unnamed reported_sex vector doesn't match cell count", {
  # RNA's unnamed-vector form is checked against ncol(input) (cell count),
  # not nrow(output) (replicate count) -- see the per-cell-vector tests
  # later in this file for why. makeTestCounts() has 4 cells; this
  # vector has 2 values, matching neither cell count nor replicate count,
  # so it should hit the per-cell-length error specifically.
  counts <- makeTestCounts()
  expect_error(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
      reported_sex = c("M", "F")
    ),
    "one value per cell"
  )
})

test_that("predictSex matches a named reported_sex vector by sample, regardless of order", {
  counts <- makeTestCounts()
  results <- predictSex(verbose = FALSE, 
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
  results <- predictSex(verbose = FALSE, 
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c("male", "male", "female", "female")
  )$results

  expect_equal(results$reported_sex, c("male", "male", "female", "female"))
  expect_true(all(!results$sex_mismatch))
})

test_that("predictSex marks sex_mismatch TRUE, not NA, when the call is insufficient_evidence", {
  # Zero out both male markers for s1 specifically -- total marker dropout
  # for that one sample (see test-extractRNA.R for the same pattern).
  counts <- makeTestCounts()
  counts["geneY1", "s1"] <- 0
  counts["geneY2", "s1"] <- 0

  results <- predictSex(verbose = FALSE, 
    input = counts, modality = "RNA", species = "human",
    replicate_labels = colnames(counts),
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = c("M", "M", "F", "F")
  )$results

  expect_equal(results$predicted_sex[results$replicate == "s1"], "insufficient_evidence")
  # insufficient_evidence is no call, so there is nothing to compare with
  # the reported sex: NA, not TRUE (user decision 2026-12-07).
  expect_true(is.na(results$sex_mismatch[results$replicate == "s1"]))
  expect_false(is.na(results$sex_mismatch[results$replicate == "s2"]))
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

  results <- predictSex(verbose = FALSE, 
    input = object, modality = "RNA", species = "human",
    replicate_labels = "replicate", min_cells = 1,
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = "reported"
  )$results

  expect_equal(results$reported_sex, c("M", "F"))
  expect_equal(results$predicted_sex, c("M", "F"))
  expect_true(all(!results$sex_mismatch))
})

# ---------------------------------------------------------------------------
# predictSex()'s reported_sex as an unnamed per-cell vector (RNA only)
# ---------------------------------------------------------------------------
#
# Deliberately validated against ncol(input) (cell count), not nrow(output)
# (replicate count) -- an unnamed vector matching replicate count would
# require the caller to already know the post-pseudobulk row order, which
# isn't guaranteed. See also the .collapsePerCellToReplicate() tests below,
# which cover the actual collapsing/reordering logic this relies on.

test_that("predictSex resolves reported_sex from an unnamed per-cell vector, collapsed to one value per replicate", {
  testthat::skip_if_not_installed("Seurat")

  counts <- makeTestCellCounts()
  reps <- makeTestCellReplicates()  # c("rep1", "rep1", "rep2", "rep2")
  reported_per_cell <- c("M", "M", "F", "F")  # one value per CELL, not per replicate

  object <- suppressWarnings(
    Seurat::CreateSeuratObject(
      counts = counts,
      meta.data = data.frame(replicate = reps, row.names = colnames(counts))
    )
  )

  results <- predictSex(verbose = FALSE, 
    input = object, modality = "RNA", species = "human",
    replicate_labels = "replicate", min_cells = 1,
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = reported_per_cell
  )$results

  expect_equal(results$reported_sex, c("M", "F"))
  expect_equal(results$predicted_sex, c("M", "F"))
  expect_true(all(!results$sex_mismatch))
})

test_that("predictSex errors when RNA's unnamed reported_sex vector is per-replicate length instead of per-cell", {
  testthat::skip_if_not_installed("Seurat")

  counts <- makeTestCellCounts()
  reps <- makeTestCellReplicates()

  object <- suppressWarnings(
    Seurat::CreateSeuratObject(
      counts = counts,
      meta.data = data.frame(replicate = reps, row.names = colnames(counts))
    )
  )

  # 2 values (one per replicate) instead of 4 (one per cell) -- must be
  # rejected, not silently accepted and misaligned against the wrong cells
  expect_error(
    predictSex(verbose = FALSE, 
      input = object, modality = "RNA", species = "human",
      replicate_labels = "replicate", min_cells = 1,
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
      reported_sex = c("M", "F")
    ),
    "one value per cell"
  )
})

test_that("predictSex correctly pairs reported_sex with the right replicate even when label order is non-alphabetical", {
  # tapply()'s alphabetical collapsing order has no guaranteed relationship
  # to results$replicate's actual row order, so assigning by position would
  # risk pairing a value with the wrong replicate. Replicate names chosen
  # here so alphabetical order ("aaa_donor" first) and first-appearance
  # order ("zzz_donor" first) disagree, regardless of which convention
  # extractRNA() itself happens to use for row order.
  testthat::skip_if_not_installed("Seurat")

  counts <- makeTestCellCounts()
  reps <- c("zzz_donor", "zzz_donor", "aaa_donor", "aaa_donor")
  # cell1/cell2 (-> zzz_donor) are male-like; cell3/cell4 (-> aaa_donor) are
  # female-like, by construction (see makeTestCellCounts()) -- reported
  # values below are deliberately the OPPOSITE of each donor's real signal,
  # so both come back mismatched, but only if reported_sex is paired with
  # the CORRECT donor; a swap bug would misassign these silently.
  reported_per_cell <- c("F", "F", "M", "M")

  object <- suppressWarnings(
    Seurat::CreateSeuratObject(
      counts = counts,
      meta.data = data.frame(replicate = reps, row.names = colnames(counts))
    )
  )

  results <- predictSex(verbose = FALSE, 
    input = object, modality = "RNA", species = "human",
    replicate_labels = "replicate", min_cells = 1,
    male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"),
    reported_sex = reported_per_cell
  )$results

  expect_equal(results$reported_sex[results$replicate == "zzz_donor"], "F")
  expect_equal(results$reported_sex[results$replicate == "aaa_donor"], "M")
  expect_equal(results$predicted_sex[results$replicate == "zzz_donor"], "M")
  expect_equal(results$predicted_sex[results$replicate == "aaa_donor"], "F")
  expect_true(all(results$sex_mismatch))
})

# ---------------------------------------------------------------------------
# .collapsePerCellToReplicate() (internal helper, direct unit tests)
# ---------------------------------------------------------------------------

test_that(".collapsePerCellToReplicate collapses per-cell values to one per replicate, first value seen", {
  result <- seq2sex:::.collapsePerCellToReplicate(
    per_cell_values = c("M", "M", "F", "F"),
    per_cell_reps = c("rep1", "rep1", "rep2", "rep2"),
    replicate_order = c("rep1", "rep2")
  )

  expect_equal(result, c("M", "F"))
})

test_that(".collapsePerCellToReplicate takes the first value seen within a replicate, ignoring later ones", {
  # Second cell in rep1 disagrees on purpose -- only the first should be
  # used, matching tapply(..., function(x) x[1])
  result <- seq2sex:::.collapsePerCellToReplicate(
    per_cell_values = c("M", "F", "F"),
    per_cell_reps = c("rep1", "rep1", "rep2"),
    replicate_order = c("rep1", "rep2")
  )

  expect_equal(result, c("M", "F"))
})

test_that(".collapsePerCellToReplicate re-orders to match replicate_order, not tapply()'s alphabetical default", {
  # rep_z sorts AFTER rep_a alphabetically, but replicate_order asks for
  # rep_z first -- this is exactly the ordering bug being guarded against:
  # a naive tapply() result assigned by position would silently swap these.
  per_cell_values <- c("F", "F", "M", "M")
  per_cell_reps <- c("rep_z", "rep_z", "rep_a", "rep_a")

  result <- seq2sex:::.collapsePerCellToReplicate(
    per_cell_values, per_cell_reps, replicate_order = c("rep_z", "rep_a")
  )
  expect_equal(result, c("F", "M"))

  # And the reverse request order, to confirm this isn't coincidental
  result2 <- seq2sex:::.collapsePerCellToReplicate(
    per_cell_values, per_cell_reps, replicate_order = c("rep_a", "rep_z")
  )
  expect_equal(result2, c("M", "F"))
})

# ---------------------------------------------------------------------------
# .addSexMismatch()'s RNA per-cell-vector path (internal, direct unit tests)
# ---------------------------------------------------------------------------
#
# Uses a plain matrix as `input` (ncol() gives cell count directly, no
# Seurat/extractRNA() needed) to isolate .addSexMismatch()'s own logic from
# the rest of the extraction pipeline.

test_that(".addSexMismatch accepts an unnamed per-cell reported_sex vector for RNA", {
  input_matrix <- matrix(0, nrow = 2, ncol = 4, dimnames = list(NULL, paste0("cell", 1:4)))
  output <- tibble::tibble(replicate = c("rep1", "rep2"), predicted_sex = c("M", "F"))

  out2 <- seq2sex:::.addSexMismatch(
    output, input = input_matrix, modality = "RNA",
    reported_sex = c("M", "M", "F", "F"),
    replicate_labels = c("rep1", "rep1", "rep2", "rep2")
  )

  expect_equal(out2$reported_sex, c("M", "F"))
  expect_true(all(!out2$sex_mismatch))
})

test_that(".addSexMismatch errors when RNA's unnamed reported_sex vector length doesn't match ncol(input)", {
  input_matrix <- matrix(0, nrow = 2, ncol = 4, dimnames = list(NULL, paste0("cell", 1:4)))
  output <- tibble::tibble(replicate = c("rep1", "rep2"), predicted_sex = c("M", "F"))

  expect_error(
    seq2sex:::.addSexMismatch(
      output, input = input_matrix, modality = "RNA",
      reported_sex = c("M", "F"),  # length 2 (per-replicate), not 4 (per-cell)
      replicate_labels = c("rep1", "rep1", "rep2", "rep2")
    ),
    "one value per cell"
  )
})

test_that(".addSexMismatch errors when RNA's per-cell reported_sex vector is given without replicate_labels", {
  input_matrix <- matrix(0, nrow = 2, ncol = 4, dimnames = list(NULL, paste0("cell", 1:4)))
  output <- tibble::tibble(replicate = c("rep1", "rep2"), predicted_sex = c("M", "F"))

  expect_error(
    seq2sex:::.addSexMismatch(
      output, input = input_matrix, modality = "RNA",
      reported_sex = c("M", "M", "F", "F"),
      replicate_labels = NULL
    ),
    "replicate_labels"
  )
})

test_that(".addSexMismatch errors when an unnamed reported_sex vector's length doesn't match the output (generic, non-RNA path)", {
  output <- tibble::tibble(replicate = c("a", "b", "c"), predicted_sex = c("M", "F", "M"))

  expect_error(
    seq2sex:::.addSexMismatch(output, input = NULL, modality = "ATAC",
                              reported_sex = c("M", "F")),
    "same length as the output"
  )
})

test_that(".addSexMismatch marks ambiguous/insufficient_evidence calls as mismatches too, given a known reported_sex (direct)", {
  # modality = "ATAC" here specifically, not "RNA" -- RNA's unnamed-vector
  # form now goes through its own per-cell-length branch (checked against
  # ncol(input)), which would crash on input = NULL. ATAC/WGS still use
  # the generic nrow(output)-based fallback this test is actually meant
  # to exercise.
  output <- tibble::tibble(replicate = c("a", "b", "c"), predicted_sex = c("M", "ambiguous", "insufficient_evidence"))

  out2 <- seq2sex:::.addSexMismatch(output, input = NULL, modality = "ATAC",
                                     reported_sex = c("M", "F", "M"))

  expect_equal(out2$reported_sex, c("M", "F", "M"))
  # ambiguous disagrees with the reported sex (TRUE); insufficient_evidence
  # is no call, so NA (user decision 2026-12-07).
  expect_equal(out2$sex_mismatch, c(FALSE, TRUE, NA))
})

# ---------------------------------------------------------------------------
# .standardizeReportedSex -- shared helper; an unrecognized reported_sex
# value (an explicit "unknown"/"not reported" category, a blank string,
# etc.) must be treated as missing (NA), not as some other known sex
# ---------------------------------------------------------------------------

test_that(".standardizeReportedSex recognizes M/F, case-insensitively and by first letter", {
  result <- seq2sex:::.standardizeReportedSex(c("M", "female", "F", "Male", "m", "f"))
  expect_equal(result, c("M", "F", "F", "M", "M", "F"))
})

test_that(".standardizeReportedSex converts anything not recognizably M/F to NA", {
  result <- seq2sex:::.standardizeReportedSex(c("unknown", "not reported", "", "U", NA, "other"))
  expect_true(all(is.na(result)))
})

test_that(".addSexMismatch treats an unrecognized reported_sex value as missing, not as a mismatch", {
  output <- tibble::tibble(replicate = c("a", "b", "c"), predicted_sex = c("M", "F", "M"))

  out2 <- seq2sex:::.addSexMismatch(output, input = NULL, modality = "ATAC",
                                     reported_sex = c("M", "unknown", "F"))

  # The raw label is preserved in reported_sex itself...
  expect_equal(out2$reported_sex, c("M", "unknown", "F"))
  # ...but sex_mismatch treats "unknown" the same as if it were never
  # reported at all -- NA, not a mismatch just because "unknown" != "M"/"F"
  expect_equal(out2$sex_mismatch, c(FALSE, NA, TRUE))
})

test_that("predictSex reports how many replicates had an unrecognized reported_sex", {
  counts <- makeTestCounts()

  expect_message(
    predictSex(input = counts, modality = "RNA", species = "human",
              replicate_labels = colnames(counts),
              reported_sex = c("M", "unknown", "F", "F"),
              male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")),
    "Reported sex was not recognized as male or female for 1 of 4 replicate\\(s\\)"
  )
})

test_that("predictSex does not emit the unrecognized-reported-sex message when everything is recognized", {
  counts <- makeTestCounts()

  msgs <- testthat::capture_messages(
    predictSex(input = counts, modality = "RNA", species = "human",
              replicate_labels = colnames(counts),
              reported_sex = c("M", "M", "F", "F"),
              male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1"))
  )

  expect_false(any(grepl("not recognized", msgs)))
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
    predictSex(verbose = FALSE, 
      input = c("a.bam", "b.bam", "c.bam"), modality = "WGS", species = "human",
      reported_sex = c("M", "F")
    ),
    "same length as input"
  )
})

test_that("predictSex batch mode errors when replicate_labels length doesn't match input", {
  expect_error(
    predictSex(verbose = FALSE, 
      input = c("a.bam", "b.bam", "c.bam"), modality = "WGS", species = "human",
      replicate_labels = c("s1", "s2")
    ),
    "same length as input"
  )
})

test_that("predictSex batch mode returns one row per file, with NA values and an error column on failure", {
  results <- predictSex(verbose = FALSE, 
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human"
  )$results

  expect_equal(nrow(results), 2)
  expect_true(all(c("replicate", "male_signal", "female_signal", "ratio", "predicted_sex", "error") %in% names(results)))
  expect_true(all(is.na(results$predicted_sex)))
  expect_true(all(!is.na(results$error)))
})

test_that("predictSex batch mode uses replicate_labels for the sample name, even on failure", {
  results <- predictSex(verbose = FALSE, 
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human",
    replicate_labels = c("donor1", "donor2")
  )$results

  expect_equal(results$replicate, c("donor1", "donor2"))
})

test_that("predictSex batch mode falls back to file-derived sample names when replicate_labels is absent", {
  results <- predictSex(verbose = FALSE, 
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human"
  )$results

  expect_equal(results$replicate, c("nonexistent_a", "nonexistent_b"))
})

test_that("predictSex treats a length-1 vector input as non-batch, still validating replicate_labels length", {
  # Length 1 means is_batch is FALSE -- this should hit the single-input
  # "must be a single value" check before ever attempting file access, so
  # it doesn't depend on bedtools/samtools or the file existing.
  expect_error(
    predictSex(verbose = FALSE, 
      input = "single.bam", modality = "WGS", species = "human",
      replicate_labels = c("a", "b")
    ),
    "must be a single value"
  )
})

test_that("predictSex batch mode with n_cores > 1 requires pbmcapply", {
  testthat::skip_if(requireNamespace("pbmcapply", quietly = TRUE),
                    "pbmcapply is installed -- this test only applies when it's absent")
  expect_error(
    predictSex(verbose = FALSE, 
      input = c("a.bam", "b.bam"), modality = "WGS", species = "human",
      n_cores = 2
    ),
    "pbmcapply"
  )
})

test_that("predictSex batch mode with n_cores > 1 produces the same shape of result as serial", {
  testthat::skip_if_not_installed("pbmcapply")
  results <- predictSex(verbose = FALSE, 
    input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
    species = "human", n_cores = 2
  )$results

  expect_equal(nrow(results), 2)
  expect_true(all(is.na(results$predicted_sex)))
})

test_that("predictSex batch mode resolves markers once per call, not once per file", {
  # Requires testthat >= 3.1.4 for local_mocked_bindings(). An error here
  # specifically about local_mocked_bindings() not existing means the
  # installed testthat version is too old, not a failure in predictSex().
  call_count <- 0
  testthat::local_mocked_bindings(
    getSexMarkers = function(...) {
      call_count <<- call_count + 1
      tibble::tibble(chrom = c("chrX", "chrY"), class = c("female", "male"))
    },
    .package = "seq2sex"
  )

  predictSex(verbose = FALSE, 
    input = c("nonexistent_a.bam", "nonexistent_b.bam", "nonexistent_c.bam"),
    modality = "WGS", species = "human"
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

test_that("predictSex routes replicate_labels/reported_sex to extractATAC()'s cell_metadata resolution when cell_metadata is present", {
  captured_args <- NULL
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      captured_args <<- list(...)
      tibble::tibble(replicate = c("donor1", "donor2"), male_signal = c(500, 1), female_signal = c(10, 500))
    },
    .package = "seq2sex"
  )

  cm <- data.frame(barcode = c("a", "b"), replicate = c("donor1", "donor2"))

  output <- predictSex(verbose = FALSE, 
    input = "pooled.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38",
    cell_metadata = cm, replicate_labels = "replicate", reported_sex = "some_col"
  )

  # replicate_labels/reported_sex should have flowed to extractATAC()'s OWN
  # same-named cell_metadata-resolution parameters
  expect_equal(captured_args$replicate_labels, "replicate")
  expect_equal(captured_args$reported_sex, "some_col")
  expect_identical(captured_args$cell_metadata, cm)

  # The mocked extractATAC() output has no baked-in reported_sex column,
  # so after being consumed for cell_metadata resolution, reported_sex
  # should NOT also get reinterpreted by .addSexMismatch() using its
  # original (column-name-string) value -- no reported_sex/sex_mismatch
  # columns should appear at all here
  expect_false("reported_sex" %in% names(output$results))
  expect_false("sex_mismatch" %in% names(output$results))
})

test_that("predictSex's cell_metadata routing still picks up a baked-in reported_sex column afterward", {
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      tibble::tibble(
        replicate = c("donor1", "donor2"),
        male_signal = c(500, 1), female_signal = c(10, 500),
        reported_sex = c("F", "F")
      )
    },
    .package = "seq2sex"
  )

  cm <- data.frame(barcode = c("a", "b"), replicate = c("donor1", "donor2"),
                   reported_sex = c("F", "F"))

  output <- predictSex(verbose = FALSE, 
    input = "pooled.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38",
    cell_metadata = cm, replicate_labels = "replicate", reported_sex = "reported_sex"
  )

  # donor1: reported F, predicted M -- mismatch; donor2: reported F, predicted F -- concordant
  expect_equal(output$results$reported_sex, c("F", "F"))
  expect_equal(output$results$sex_mismatch, c(TRUE, FALSE))
})

test_that("predictSex auto-detects a reported_sex column baked into extractATAC()'s output", {
  testthat::local_mocked_bindings(
    extractATAC = function(...) {
      tibble::tibble(
        replicate = c("donor1", "donor2"),
        male_signal = c(500, 1),
        female_signal = c(10, 500),
        reported_sex = c("F", "F")
      )
    },
    .package = "seq2sex"
  )

  output <- predictSex(verbose = FALSE, 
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
        replicate = c("donor1", "donor2"),
        male_signal = c(500, 1),
        female_signal = c(10, 500),
        reported_sex = c("F", "F")
      )
    },
    .package = "seq2sex"
  )

  output <- predictSex(verbose = FALSE, 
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
        replicate = c("donor1"),
        male_signal = 500,
        female_signal = 10,
        reported_sex = "F"
      )
    },
    .package = "seq2sex"
  )

  output <- predictSex(verbose = FALSE, 
    input = "pooled.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38"
  )

  # Exactly one reported_sex column -- not duplicated by binding it twice
  expect_equal(sum(names(output$results) == "reported_sex"), 1)
})

# ---------------------------------------------------------------------------
# predictSex()'s unused-parameter warnings
# ---------------------------------------------------------------------------

test_that("predictSex warns when genome_build is supplied for modality = 'RNA'", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human", genome_build = "hg38",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    "genome_build"
  )
})

test_that("predictSex warns about genome_build for modality = 'WGS'", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", genome_build = "hg38"
    ),
    "genome_build"
  )
})

test_that("predictSex warns when n_cores > 1 is supplied outside batch mode", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts), n_cores = 4,
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    "n_cores"
  )
})

test_that("predictSex does not warn about n_cores when actually in batch mode", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", n_cores = 1
    ),
    regexp = NA
  )
})

# ---------------------------------------------------------------------------
# predictSex()'s post-hoc replicate_labels override (non-pooled ATAC/WGS)
# ---------------------------------------------------------------------------
#
# extractATAC()/extractWGS() always derive `replicate` from the file's own
# basename, with no name-override parameter of their own.
# replicate_labels, for a single non-pooled ATAC/WGS call, overrides
# that afterward inside .predictSexOne(), rather than being threaded into
# the extractor. Mocked here since real extraction needs bedtools/
# samtools and a real file.

test_that("predictSex overrides a WGS extractor's basename-derived replicate afterward, when replicate_labels is given", {
  testthat::local_mocked_bindings(
    extractWGS = function(bam_file, markers) {
      tibble::tibble(replicate = tools::file_path_sans_ext(basename(bam_file)),
                    male_signal = 500, female_signal = 10, evidence_ok = TRUE)
    },
    .package = "seq2sex"
  )

  output <- predictSex(verbose = FALSE, 
    input = "real_sample.bam", modality = "WGS", species = "human",
    replicate_labels = "donor42"
  )

  expect_equal(output$results$replicate, "donor42")
})

test_that("predictSex keeps the WGS extractor's basename-derived replicate when replicate_labels is not given", {
  testthat::local_mocked_bindings(
    extractWGS = function(bam_file, markers) {
      tibble::tibble(replicate = tools::file_path_sans_ext(basename(bam_file)),
                    male_signal = 500, female_signal = 10, evidence_ok = TRUE)
    },
    .package = "seq2sex"
  )

  output <- predictSex(verbose = FALSE, 
    input = "real_sample.bam", modality = "WGS", species = "human"
  )

  expect_equal(output$results$replicate, "real_sample")
})

test_that("predictSex overrides a non-pooled ATAC extractor's basename-derived replicate afterward, when replicate_labels is given", {
  testthat::local_mocked_bindings(
    extractATAC = function(frag_file, markers, ...) {
      tibble::tibble(replicate = sub("\\.tsv\\.gz$", "", basename(frag_file)),
                    male_signal = 500, female_signal = 10)
    },
    .package = "seq2sex"
  )

  output <- predictSex(verbose = FALSE, 
    input = "real_sample.frag.tsv.gz", modality = "ATAC", species = "human", genome_build = "hg38",
    replicate_labels = "donor42"
  )

  expect_equal(output$results$replicate, "donor42")
})

# ---------------------------------------------------------------------------
# predictSex()'s newly-explicit, modality-specific parameters
# ---------------------------------------------------------------------------
#
# use_assay/use_layer/min_cells/min_female_markers_in_dataset/
# min_male_markers_in_dataset (RNA-only) and cell_metadata/barcode_labels
# (ATAC-only), plus min_total_signal/min_markers_in_replicate (shared
# between ATAC and RNA, warned about only for WGS) are explicit, named
# parameters, each warned about when supplied for the wrong modality --
# same mechanism as the existing genome_build warnings, spot-checked here
# rather than exhaustively (all follow the identical .warnIfUnused() pattern).

test_that("predictSex warns when an RNA-only parameter is supplied for a non-RNA modality", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", min_cells = 5
    ),
    "min_cells"
  )
})

test_that("predictSex warns when an ATAC-only parameter is supplied for a non-ATAC modality", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts), barcode_labels = c("a", "b"),
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    "barcode_labels"
  )
})

test_that("predictSex does not warn about RNA-only parameters for modality = 'RNA'", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts), min_cells = 1,
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    regexp = NA
  )
})

# ---------------------------------------------------------------------------
# min_total_signal/min_markers_in_replicate are shared between ATAC and
# RNA, so warned about only for WGS, not "any non-ATAC modality" the way
# ATAC-only parameters are.
# ---------------------------------------------------------------------------

test_that("predictSex warns about min_total_signal for modality = 'WGS'", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", min_total_signal = 5
    ),
    "min_total_signal"
  )
})

test_that("predictSex does not warn about min_total_signal for modality = 'RNA'", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts), min_total_signal = 500,
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    regexp = NA
  )
})

test_that("predictSex warns about min_markers_in_replicate for modality = 'WGS'", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", min_markers_in_replicate = 2
    ),
    "min_markers_in_replicate"
  )
})

test_that("predictSex does not warn about min_markers_in_replicate for modality = 'RNA'", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts), min_markers_in_replicate = 1,
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    regexp = NA
  )
})

test_that("predictSex does not warn about min_markers_in_replicate for modality = 'ATAC'", {
  # min_markers_in_replicate gates ATAC's evidence check too -- this
  # confirms it's accepted silently for ATAC, not just tolerated as an
  # unused leftover.
  expect_warning(
    tryCatch(
      predictSex(verbose = FALSE, 
        input = "nonexistent.frag.tsv.gz", modality = "ATAC", species = "human",
        genome_build = "hg38", min_markers_in_replicate = 1
      ),
      error = function(e) NULL
    ),
    regexp = NA
  )
})

# ---------------------------------------------------------------------------
# min_female_markers_in_dataset/min_male_markers_in_dataset are RNA-only:
# unlike min_total_signal/min_markers_in_replicate above, ATAC has no
# per-replicate analogue for these (the parameter name specifically means
# a dataset-wide gene-presence check, which doesn't have an ATAC
# equivalent) -- so these warn for BOTH ATAC and WGS, not just WGS.
# ---------------------------------------------------------------------------

test_that("predictSex warns about min_female_markers_in_dataset for modality = 'WGS'", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", min_female_markers_in_dataset = 2
    ),
    "min_female_markers_in_dataset"
  )
})

test_that("predictSex warns about min_male_markers_in_dataset for modality = 'WGS'", {
  expect_warning(
    predictSex(verbose = FALSE, 
      input = c("nonexistent_a.bam", "nonexistent_b.bam"), modality = "WGS",
      species = "human", min_male_markers_in_dataset = 2
    ),
    "min_male_markers_in_dataset"
  )
})

test_that("predictSex warns about min_female_markers_in_dataset/min_male_markers_in_dataset for modality = 'ATAC'", {
  expect_warning(
    tryCatch(
      predictSex(verbose = FALSE, 
        input = "nonexistent.frag.tsv.gz", modality = "ATAC", species = "human",
        genome_build = "hg38", min_female_markers_in_dataset = 1
      ),
      error = function(e) NULL
    ),
    "min_female_markers_in_dataset"
  )
})

test_that("predictSex does not warn about min_female_markers_in_dataset/min_male_markers_in_dataset for modality = 'RNA'", {
  counts <- makeTestCounts()

  expect_warning(
    predictSex(verbose = FALSE, 
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts),
      min_female_markers_in_dataset = 1, min_male_markers_in_dataset = 2,
      male_markers = c("geneY1", "geneY2"), female_markers = c("geneX1")
    ),
    regexp = NA
  )
})


# Single-sex datasets (a whole marker class absent from the object) ---------------------------

test_that("predictSex on a female-only dataset missing all male markers warns and calls F", {
  counts <- matrix(
    c(
      100, 120, 90,  110,  # geneX1
      900, 880, 910, 890   # geneOther
    ),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("geneX1", "geneOther"), paste0("f", 1:4))
  )
  expect_warning(
    output <- predictSex(
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2"), female_markers = "geneX1",
      verbose = FALSE
    ),
    "male-associated"
  )
  expect_equal(output$results$predicted_sex, rep("F", 4))
  expect_equal(output$results$absent_marker_class, rep("male", 4))
})

test_that("a swapped sample in a single-sex dataset is flagged, not calibrated away", {
  counts <- matrix(
    c(
      100, 120, 90,  110, 100, 105, # geneX1
      900, 880, 910, 890, 900, 895  # geneOther
    ),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("geneX1", "geneOther"), paste0("f", 1:6))
  )
  # Mixed reported sex (3 M, 3 F) would normally trigger reported-sex
  # calibration; with a class absent it must be skipped
  reported <- c(f1 = "F", f2 = "F", f3 = "F", f4 = "M", f5 = "M", f6 = "M")
  suppressWarnings(
    output <- predictSex(
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts), reported_sex = reported,
      male_markers = c("geneY1", "geneY2"), female_markers = "geneX1",
      verbose = FALSE
    )
  )
  expect_equal(output$parameters$threshold_method, "single_class_default")
  expect_equal(output$results$predicted_sex, rep("F", 6))
  expect_equal(output$results$sex_mismatch, c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE))
})


# Modality-specific default pseudocount (WGS = 0, otherwise 1) ---------------------------

test_that("predictSex defaults pseudocount to 0 for WGS and records it", {
  testthat::local_mocked_bindings(
    extractWGS = function(bam_file, markers) {
      tibble::tibble(replicate = "s1", male_signal = 500, female_signal = 10, evidence_ok = TRUE)
    },
    .package = "seq2sex"
  )
  output <- predictSex(verbose = FALSE, input = "s1.bam", modality = "WGS", species = "human")
  expect_equal(output$parameters$pseudocount, 0)
  expect_equal(output$results$ratio, 50)   # 500 / 10, no pseudocount
})

test_that("an explicit pseudocount overrides the WGS default", {
  testthat::local_mocked_bindings(
    extractWGS = function(bam_file, markers) {
      tibble::tibble(replicate = "s1", male_signal = 500, female_signal = 10, evidence_ok = TRUE)
    },
    .package = "seq2sex"
  )
  output <- predictSex(verbose = FALSE, input = "s1.bam", modality = "WGS", species = "human",
                       pseudocount = 1)
  expect_equal(output$parameters$pseudocount, 1)
  expect_equal(output$results$ratio, 501 / 11)
})

test_that("predictSex rejects an invalid pseudocount", {
  expect_error(
    predictSex(verbose = FALSE, input = "s1.bam", modality = "WGS", species = "human",
               pseudocount = -1),
    "pseudocount must be"
  )
  expect_error(
    predictSex(verbose = FALSE, input = "s1.bam", modality = "WGS", species = "human",
               pseudocount = c(0, 1)),
    "pseudocount must be"
  )
})

test_that("a WGS sample flagged evidence_ok = FALSE (zero female signal) is insufficient_evidence", {
  testthat::local_mocked_bindings(
    extractWGS = function(bam_file, markers) {
      tibble::tibble(replicate = "s1", male_signal = 500, female_signal = 0, evidence_ok = FALSE)
    },
    .package = "seq2sex"
  )
  output <- predictSex(verbose = FALSE, input = "s1.bam", modality = "WGS", species = "human")
  expect_equal(output$results$predicted_sex, "insufficient_evidence")
})

test_that("predictSex on a mixed-sex matrix without the female markers calls both sexes", {
  set.seed(1)
  other <- rep(2e6, 6)
  y1 <- c(300, 280, 320, 0, 1, 0)
  y2 <- c(150, 160, 140, 0, 0, 1)
  counts <- rbind(geneY1 = y1, geneY2 = y2, geneOther = other)
  colnames(counts) <- paste0("s", 1:6)
  expect_warning(
    output <- predictSex(
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2"), female_markers = "XIST_missing",
      verbose = FALSE
    ),
    "female-associated"
  )
  expect_equal(output$parameters$threshold_method, "single_class_default")
  expect_equal(output$results$predicted_sex, c("M", "M", "M", "F", "F", "F"))
  expect_equal(output$results$n_male_genes_measured, rep(2L, 6))
})

test_that("one male marker and no female markers: classified on that gene, with a warning", {
  # e.g. marmoset CellxGene data whose annotation has KDM5D as its only marker
  counts <- matrix(
    c(
      150, 0,   120, 1,   # geneY1 (the only marker present)
      2e6, 2e6, 2e6, 2e6  # geneOther (depth)
    ),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("geneY1", "geneOther"), c("m1", "f1", "m2", "f2"))
  )
  w <- character(0)
  output <- withCallingHandlers(
    predictSex(
      input = counts, modality = "RNA", species = "human",
      replicate_labels = colnames(counts),
      male_markers = c("geneY1", "geneY2"), female_markers = "geneX1",
      verbose = FALSE
    ),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") }
  )
  expect_true(any(grepl("Only 1 of 2 male-associated marker gene\\(s\\) \\(geneY1\\)", w)))
  expect_equal(output$parameters$threshold_method, "single_class_default")
  calls <- setNames(output$results$predicted_sex, output$results$replicate)
  expect_equal(unname(calls[c("m1", "f1", "m2", "f2")]), c("M", "F", "M", "F"))
})

test_that("one male marker with female markers present still errors", {
  counts <- makeTestCounts()
  counts_partial <- counts[rownames(counts) != "geneY2", , drop = FALSE]
  expect_error(
    suppressWarnings(predictSex(
      input = counts_partial, modality = "RNA", species = "human",
      replicate_labels = colnames(counts_partial),
      male_markers = c("geneY1", "geneY2"), female_markers = "geneX1", verbose = FALSE
    )),
    "Only 1 of 2 male-associated"
  )
})

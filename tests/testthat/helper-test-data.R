# ---------------------------------------------------------------------------
# Shared test helpers for testthat scripts
# ---------------------------------------------------------------------------
#
# Modeled on permuteDE's helper-test-data.R: small, deterministic,
# hand-verifiable data rather than randomly generated -- every expected
# value in test-extractRNA.R was computed by hand from these fixtures, not
# just re-derived from the function under test.

# Marker reference used across tests ---------------------------
#
# Two male-associated genes, one female-associated gene, mirroring
# getSexMarkers()'s real column layout (gene, class). Two male genes
# matches the default min_male_genes = 2 evidence gate; one female gene
# matches the default min_female_genes = 1.
makeTestMarkers <- function() {
  tibble::tibble(
    gene = c("geneY1", "geneY2", "geneX1"),
    class = c("male", "male", "female")
  )
}

# Small deterministic bulk-like count matrix ---------------------------
#
# 4 samples/cells x 4 genes (2 markers + geneOther, a non-marker gene that
# still counts toward library size, + geneZero, expressed nowhere).
# Column totals are all exactly 1000, so CPM math is easy to verify by hand:
# samples 1-2 look "male-like" (high male-associated signal, no
# female-associated signal), samples 3-4 look "female-like" (the reverse).
makeTestCounts <- function() {
  matrix(
    c(
      # s1    s2    s3    s4
      100,  100,    0,    0,   # geneY1
       50,   60,    0,    0,   # geneY2
        0,    0,  200,  220,   # geneX1
      850,  840,  800,  780,   # geneOther
        0,    0,    0,    0    # geneZero
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(
      c("geneY1", "geneY2", "geneX1", "geneOther", "geneZero"),
      paste0("s", 1:4)
    )
  )
}

# Small deterministic cell-level count matrix ---------------------------
#
# 4 cells x same genes as makeTestCounts(), designed to be pseudobulked 2:1
# into 2 replicates (cell1+cell2 -> rep1, cell3+cell4 -> rep2). Each cell
# contributes exactly 500 total counts, so each replicate's library size
# comes out to 1000 -- same round-number setup as makeTestCounts(), and
# rep1/rep2's aggregated CPM values match s1/s3 from that fixture exactly,
# by construction, for easy cross-checking.
makeTestCellCounts <- function() {
  matrix(
    c(
      # c1   c2   c3   c4
      50,  50,   0,   0,   # geneY1
      25,  25,   0,   0,   # geneY2
       0,   0, 100, 100,   # geneX1
     425, 425, 400, 400,   # geneOther
       0,   0,   0,   0    # geneZero
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(
      c("geneY1", "geneY2", "geneX1", "geneOther", "geneZero"),
      paste0("cell", 1:4)
    )
  )
}

# Replicate labels matching makeTestCellCounts() ---------------------------
makeTestCellReplicates <- function() {
  c("rep1", "rep1", "rep2", "rep2")
}

# Hand-computed expected output for the aggregated cell fixture ---------------------------
expectedRNASignalCell <- function() {
  tibble::tibble(
    sample = c("rep1", "rep2"),
    male_signal = c(75000, 0),
    female_signal = c(0, 200000),
    n_cells = c(2L, 2L),
    n_male_genes_present = c(2L, 0L),
    n_female_genes_present = c(0L, 1L),
    n_total_genes_present = c(2L, 1L)
  )
}

# Hand-computed expected extractRNA()/.getMatrix() output ---------------------------
#
# Library size per sample/replicate is 1000 in both fixtures (by
# construction), so CPM = count * 1000. Values below were computed by hand
# from makeTestCounts(), not derived from the function under test.
expectedRNASignal <- function() {
  tibble::tibble(
    sample = c("s1", "s2", "s3", "s4"),
    male_signal = c(75000, 80000, 0, 0),         # mean(geneY1, geneY2) CPM
    female_signal = c(0, 0, 200000, 220000),     # geneX1 CPM
    n_male_genes_present = c(2L, 2L, 0L, 0L),
    n_female_genes_present = c(0L, 0L, 1L, 1L),
    n_total_genes_present = c(2L, 2L, 1L, 1L)
  )
}

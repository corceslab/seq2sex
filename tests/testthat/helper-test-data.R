# ---------------------------------------------------------------------------
# Shared test helpers for testthat scripts
# ---------------------------------------------------------------------------
#

# Marker reference used across tests ---------------------------
#
# Two male genes and one female gene, in getSexMarkers()'s layout (gene,
# class): the defaults min_male_markers_in_dataset = 2 and
# min_female_markers_in_dataset = 1 are just met.
makeTestMarkers <- function() {
  tibble::tibble(
    gene = c("geneY1", "geneY2", "geneX1"),
    class = c("male", "male", "female")
  )
}

# Small deterministic bulk-like count matrix ---------------------------
#
# 4 samples x 4 genes (2 markers, geneOther (a non-marker that counts toward
# library size) and geneZero (all zero)). Every column sums to 1000, so CPM
# is easy to check by hand. Samples 1-2 are male-like, 3-4 female-like.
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
# 4 cells x the genes of makeTestCounts(), pseudobulked 2:1 into rep1
# (cell1 + cell2) and rep2 (cell3 + cell4). Each cell has 500 counts, so each
# replicate's library is 1000 and rep1/rep2 match s1/s3 of makeTestCounts().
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
    replicate = c("rep1", "rep2"),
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
# Library size is 1000 in both fixtures, so CPM = count * 1000. Computed by
# hand from makeTestCounts(), not from the function under test.
expectedRNASignal <- function() {
  tibble::tibble(
    replicate = c("s1", "s2", "s3", "s4"),
    male_signal = c(75000, 80000, 0, 0),         # mean(geneY1, geneY2) CPM
    female_signal = c(0, 0, 200000, 220000),     # geneX1 CPM
    n_male_genes_present = c(2L, 2L, 0L, 0L),
    n_female_genes_present = c(0L, 0L, 1L, 1L),
    n_total_genes_present = c(2L, 2L, 1L, 1L)
  )
}

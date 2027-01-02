# Extract ATAC signal from a peak or tile count matrix

Sums the counts of features (peaks or tiles) that overlap the marker
regions. Use it when you have a count matrix but no fragment files.

## Usage

``` r
extractATACMatrix(
  object,
  markers,
  sample_labels = NULL,
  reported_sex = NULL,
  cell_metadata = NULL,
  barcode_labels = NULL,
  use_assay = NULL,
  min_marker_reads_per_sample = 50
)
```

## Arguments

- object:

  a features x cells (or samples) count matrix, as one of:

  - a path: a Cell Ranger ATAC/ARC matrix folder or `.h5`, an `.mtx`
    with its features and barcodes files, an `.h5ad` file, or a
    `.tsv`/`.csv` table with one feature per row;

  - a `matrix`, `dgCMatrix` or BPCells `IterableMatrix`;

  - a `SummarizedExperiment` or `SingleCellExperiment`;

  - a Seurat object (counts layer).

  Feature names must be regions (`chr1-1000-1500`, `chr1:1000-1500` or
  `chr1_1000_1500`), except for a `SummarizedExperiment` with row
  ranges.

- markers:

  markers from `getSexMarkers(modality = "ATAC", ...)`, for the genome
  build the matrix uses (columns `chrom`, `start`, `end`, `class` and
  optionally `name`).

- sample_labels:

  which sample each column belongs to: a metadata column name, or a
  vector with one value per column (per row of `cell_metadata`, if
  given). Columns with no sample are dropped. If `NULL`: the `"sample"`
  column of `cell_metadata`, else one sample for a path (named after it)
  or a Seurat object or `SingleCellExperiment` (`"all_cells"`), one per
  `Sample` value for a `SummarizedExperiment` that has one, and one per
  column otherwise.

- reported_sex:

  optional reported sex, given like `sample_labels` (default: a
  `"reported_sex"` column of `cell_metadata`).

- cell_metadata:

  for a path only: optional data frame with one row per cell, as in
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
  Columns not in it are dropped.

- barcode_labels:

  with `cell_metadata`: the column (or a vector) holding the barcodes
  that match the matrix column names. Default: the `"barcode"` column,
  or the row names.

- use_assay:

  the assay or layer to read. Seurat: default is the active assay if it
  is a `ChromatinAssay`, else the first `ChromatinAssay`.
  `SummarizedExperiment`: default `"counts"`. `.h5ad`: default `X`.

- min_marker_reads_per_sample:

  as in
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  (default 50). Not used for matrices without chrY.

## Value

a tibble with the columns of
[`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
Matrices without chrY have extra columns (see Details). The counts
behind the signal, one row per sample and marker, are attached as the
attribute `marker_counts` (see
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

## Details

**Signal scale.** A wide peak or tile also picks up signal next to a
region. ArchR peak matrices count insertions (about two per fragment)
and tile matrices often count cells.
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
sets thresholds from the data where it can.

**Large files.** Only the features that overlap a marker region are kept
in memory.

**Filtered tile matrices.** Some pipelines remove the highest-coverage
tiles, which in females include the most female-specific ones. Then
`female_signal` is low and calls rest on chrY. If known females have low
`female_signal`, check whether the tiles over the female regions are
missing.

**Matrices without chrY.** A human or mouse peak matrix with no chrY
features is called from the female regions alone (built-in markers only,
not tile matrices). `female_signal` is then the female-region count per
million counts on chr21 (human) or chr19 (mouse), and `male_signal` is
0. Extra columns are `female_counts` (raw count) and
`absent_marker_class` (`"male"`). Samples with under 50,000 reference
counts are `"insufficient_evidence"`.

**Errors.** Stops if the features are not genomic regions (such as a
gene activity matrix), if the values are not whole numbers (give raw
counts), or if one marker class has no features and a chrX-only call is
not possible.

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")
extractATACMatrix("sample1/outs/filtered_peak_bc_matrix.h5", markers)
extractATACMatrix(peak_matrix_se, markers, sample_labels = "donor")
} # }
```

# Extract ATAC signal from a peak or tile count matrix

Sums the counts of the matrix features (peaks or genome tiles) that
overlap the male and female marker regions, and returns one pseudobulk
row per sample in the same form as
[`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
Use it when only a count matrix is available, without fragment files.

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

  the counts, features (peaks or tiles) x cells or samples, as one of:

  - a path: a Cell Ranger ATAC or ARC matrix folder
    (`filtered_peak_bc_matrix`, or a folder holding it), `.h5` file or
    `.mtx`/`.mtx.gz` file (with its features or `peaks.bed` file and
    barcodes file next to it); an AnnData `.h5ad` file (e.g. a SnapATAC
    cell x bin matrix); or a table with one feature per row and one
    column per cell (`.tsv`, `.csv`, gzipped or not, e.g. a UCSC Cell
    Browser `exprMatrix.tsv.gz`);

  - a `matrix`, `dgCMatrix` or BPCells `IterableMatrix`;

  - a `SummarizedExperiment` (e.g. from `ArchR::getMatrixFromProject()`)
    or `SingleCellExperiment`;

  - a Seurat object (e.g. a Signac object without fragment files); the
    counts layer is read, and a Seurat v5 assay split into several
    counts layers is read as one.

  Features are read from the region names (`chr1-1000-1500`,
  `chr1:1000-1500`, `chr1_1000_1500`) or, for a `SummarizedExperiment`,
  from its row ranges.

- markers:

  a markers tibble from `getSexMarkers(assay = "ATAC", ...)`, with
  columns `chrom`, `start`, `end`, `class`. The genome build must match
  the one the matrix features use.

- sample_labels:

  which sample each cell (column) belongs to: a cell metadata column
  name (object metadata, or `cell_metadata` for a path), or a vector
  with one value per column (with `cell_metadata`: one value per row of
  it). Cells with a missing sample are left out. Default `NULL`:

  - a path with `cell_metadata`: its `"sample"` column, or one sample
    named after the file or folder if it has none;

  - a path without `cell_metadata`: one sample named after the file or
    folder;

  - a Seurat object or `SingleCellExperiment`: one sample for all cells
    (`"all_cells"`);

  - a `SummarizedExperiment` with a `Sample` column (e.g. from
    `ArchR::getMatrixFromProject()`): one sample per `Sample` value;

  - a plain matrix or other `SummarizedExperiment`: one sample per
    column.

- reported_sex:

  optional reported sex, given like `sample_labels`, reduced to one
  value per sample and returned as a `reported_sex` column. With
  `cell_metadata`, its `"reported_sex"` column is used if this is
  `NULL`.

- cell_metadata:

  for a path only: optional data frame with one row per cell, holding
  the cell barcodes and the columns named by `sample_labels` and
  `reported_sex`, as for a pooled fragment file in
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
  Matrix columns whose barcode is not in `cell_metadata` are left out.

- barcode_labels:

  with `cell_metadata`: the column holding the cell barcodes, or a
  vector with one barcode per row of `cell_metadata`, matched to the
  matrix column names. Default: the `"barcode"` column, or the row names
  of `cell_metadata` if there is no such column.

- use_assay:

  for a Seurat object: the assay to read (default: the active assay if
  it is a Signac `ChromatinAssay`, otherwise the first `ChromatinAssay`,
  or the active assay if there is none). For a `SummarizedExperiment`:
  the assay to read (default: `"counts"`, or the first one). For an
  `.h5ad` file: a layer name (default: `X`).

- min_marker_reads_per_sample:

  as in
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md):
  counts in the marker regions needed for a call (default 50). Not used
  for a call from chrX alone; see below.

## Value

a tibble with one row per sample, with the columns of
[`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).

## Details

**What is counted.** For each marker region, the counts of every feature
that overlaps it by at least one base are added up (feature names are
read as BED coordinates: 0-based start, end not included); a wide peak
or tile also takes in signal next to the region. So the signal is on a
different scale from fragment counts: peak matrices from Signac count
fragments, ArchR peak matrices count insertions (about two per
fragment), and tile matrices are often binary (a cell has signal in a
tile or not), so their signal is the number of cells.
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
therefore sets the thresholds from the data where it can, and warns when
it has to use the default thresholds.

**Tile matrices with filtered tiles.** Some pipelines remove the tiles
with the highest coverage, treating them as artifacts. In females these
include the most female-specific tiles (the XIST promoter and parts of
FIRRE), so the female signal of such a matrix is low and can even be
higher in males than in females. The male signal (chrY) is not affected,
so the calls still separate the sexes, mainly on the male signal. If the
`female_signal` of known female samples is unexpectedly low, check
whether the tiles holding the female regions are missing from the
matrix.

**Matrices without chrY.** Some pipelines remove chrY, so the male
signal cannot be measured. For human and mouse data with the markers
from
[`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md),
a peak matrix without chrY features is then called from the female
regions alone (the XIST/Xist promoter and FIRRE/Firre). Their counts
depend on depth, so they are scaled to the counts on a whole reference
chromosome (human chr21, mouse chr19): `female_signal` is the
female-region count per million reference counts, and `male_signal` is
0. Two columns are added: `female_counts` (the raw count) and
`autosomal_reference_counts` (the reference chromosome count), and
`absent_marker_class` is `"male"`. A sample with fewer than 50,000
reference counts is `"insufficient_evidence"`; this replaces
`min_marker_reads_per_sample`, which is not used here. A minimum on the
female-region counts would mark males (who have few such counts) as
having too little evidence, while the reference count measures the depth
of every sample alike.
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
then uses its own cutoffs (see `male_threshold` there). This is not done
for tile matrices, where the female regions do not separate the sexes
well, for other species, or with your own markers (`female_markers` or
`male_markers` in
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

**Checks.** It stops when the features are not genomic regions (e.g. a
gene activity matrix; in a multiome file only the peaks are counted),
when the matrix has no features on the chromosome of one marker class
and no call from chrX alone is possible (see above), and when the values
are not whole numbers (normalized data; give the raw counts).

Only the rows that overlap a marker region are read into memory, so
large files are read in one pass without loading the whole matrix.

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")
extractATACMatrix("sample1/outs/filtered_peak_bc_matrix.h5", markers)
extractATACMatrix(peak_matrix_se, markers, sample_labels = "donor")
} # }
```

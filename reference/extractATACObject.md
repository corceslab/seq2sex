# Extract ATAC signal from a Signac, ArchR, MarchR or BPCells object

Counts fragments in the marker regions for the cells of an object, with
the output of
[`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
A count matrix, or a Seurat object without fragment files, is passed to
[`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md).

## Usage

``` r
extractATACObject(
  object,
  markers,
  sample_labels = NULL,
  reported_sex = NULL,
  use_assay = NULL,
  min_marker_reads_per_sample = 50
)
```

## Arguments

- object:

  a Seurat object with a Signac `ChromatinAssay` and attached fragment
  files, an `ArchRProject`, a `MarchRProject`, or a BPCells
  `IterableFragments` object.

- markers:

  markers from `getSexMarkers(modality = "ATAC", ...)`.

- sample_labels:

  which sample each cell belongs to: a cell metadata column name
  (required form for MarchR), or a vector with one value per cell
  (required for BPCells, in the order of `BPCells::cellNames()`). If
  `NULL`: one sample per fragment file (Signac), `Sample` value (ArchR)
  or dataset (MarchR), or one for all cells (BPCells).

- reported_sex:

  optional reported sex, given like `sample_labels`.

- use_assay:

  Signac: the `ChromatinAssay` to read (default: the default assay if it
  is one, else the first). MarchR: the fragments name (default: the
  first of each dataset).

- min_marker_reads_per_sample:

  as in
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  (default 50).

## Value

a tibble with the columns of
[`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
The counts behind the signal, one row per sample and marker, are
attached as the attribute `marker_counts` (see
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

## Details

Only the object's cells are counted. Fragment files (Signac) or Arrow
files (ArchR) must still be at the paths stored in the object, and
Signac fragment files need their `.tbi` index. Signac objects need
Rsamtools, not `bedtools` or `tabix`. ArchR projects need ArchR. MarchR
and BPCells need BPCells (and MarchR).

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")
extractATACObject(signac_object, markers, sample_labels = "donor")
extractATACObject(archr_project, markers)
extractATACObject(marchr_project, markers, sample_labels = "donor")
frags <- BPCells::open_fragments_dir("fragments_dir")
extractATACObject(frags, markers, sample_labels = donor_of_each_cell)
} # }
```

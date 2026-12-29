# Extract ATAC signal from a Signac, ArchR, MarchR or BPCells object

Counts fragments in the male and female marker regions for the cells of
a Signac object (a Seurat object with a `ChromatinAssay`), an ArchR or
MarchR project, or a BPCells fragments object, and returns one
pseudobulk row per sample in the same form as
[`extractATAC()`](https://corceslab.github.io/seq2sex/reference/extractATAC.md).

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

  one of: a Seurat object with a Signac `ChromatinAssay` whose fragment
  files are attached (`Signac::Fragments()`); an `ArchRProject`; a
  `MarchRProject`; or a BPCells fragments object (`IterableFragments`,
  e.g. from `BPCells::open_fragments_dir()`).

- markers:

  a markers tibble from `getSexMarkers(assay = "ATAC", ...)`, with
  columns `chrom`, `start`, `end`, `class`.

- sample_labels:

  which sample each cell belongs to: a cell metadata column name, or a
  vector with one value per cell. Default `NULL`: for Signac, one sample
  per fragment file, named after the file or its folder; for ArchR, the
  `Sample` column (one sample per Arrow file); for MarchR, one sample
  per dataset; for a BPCells fragments object, one sample for all cells.
  For MarchR, give a column name; for a BPCells fragments object, a
  vector with one value per cell in the order of `BPCells::cellNames()`.

- reported_sex:

  optional reported sex: a cell metadata column name or a vector with
  one value per cell, reduced to one value per sample and returned as a
  `reported_sex` column.

- use_assay:

  for Signac: the `ChromatinAssay` to read. Default `NULL` uses the
  default assay if it is a `ChromatinAssay`, otherwise the first one.
  For MarchR: the fragments name (default: the first fragments of each
  dataset).

- min_marker_reads_per_sample:

  as in
  [`extractATAC()`](https://corceslab.github.io/seq2sex/reference/extractATAC.md):
  fragments in the marker regions needed for a call (default 50).

## Value

a tibble with one row per sample, with the columns of
[`extractATAC()`](https://corceslab.github.io/seq2sex/reference/extractATAC.md),
including `autosomal_reference_counts` (the fragments on human chr21 or
mouse chr19 from the same cells, for the built-in markers; `NA` when the
fragments have no such chromosome).

## Details

**Signac.** The fragment files must still be at the paths stored in the
object, with their tabix index (`.tbi`). They are read with the
Rsamtools package (installed with Signac), so `bedtools` and `tabix` are
not needed. Only the object's cells are counted, so cells removed during
quality control are left out. A fragment object made without a cell list
is read with the object's cell names as the barcodes in the file.

**ArchR.** Fragments are read from the project's Arrow files with
`ArchR::getFragmentsFromProject()`, so the ArchR package must be
installed and the Arrow files must be at the paths stored in the
project.

**MarchR and BPCells.** Fragments are counted with
`BPCells::peak_matrix()` (a fragment counts for a region when it
overlaps it), so the BPCells package must be installed, and the MarchR
package for a MarchR project. MarchR cell metadata is matched to the
fragments by cell barcode within each dataset; cells without metadata
(e.g. removed during quality control) are left out.

Marker chromosome names (`"chrX"`) also match `"X"` in the data.

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")
extractATACObject(signac_object, markers, sample_labels = "donor")
extractATACObject(archr_project, markers)
extractATACObject(marchr_project, markers, sample_labels = "donor")
frags <- BPCells::open_fragments_dir("fragments_dir")
extractATACObject(frags, markers, sample_labels = donor_of_each_cell)
} # }
```

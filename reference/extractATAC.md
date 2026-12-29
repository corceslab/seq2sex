# Extract ATAC signal

Counts fragments in the male and female marker regions of an ATAC
fragment file. A fragment counts for a region when it overlaps it by at
least one base, and once per region. With a tabix index (`.tbi`) only
the marker regions are read; without one the file is streamed.
Chromosome names are matched with or without the `"chr"` prefix. Needs
`bedtools` on `PATH`, and `tabix` too for an indexed file (see
[`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md)).
For a pooled, multi-donor file, give `cell_metadata` or
`barcode_labels`/`sample_labels` to get one pseudobulk row per sample.

## Usage

``` r
extractATAC(
  frag_file,
  markers,
  cell_metadata = NULL,
  barcode_labels = NULL,
  sample_labels = NULL,
  reported_sex = NULL,
  min_marker_reads_per_sample = 50,
  use_assay = NULL
)
```

## Arguments

- frag_file:

  path to an ATAC fragment file (bgzipped `*.tsv.gz`; gzip and plain
  text also work), or to an indexed BAM or CRAM file. Without
  `cell_metadata`, the sample is named after the file, without its
  extensions and a `fragments` suffix (`sample1.fragments.tsv.gz` gives
  `sample1`), or after its folder when the file name is generic
  (`sample1/outs/fragments.tsv.gz` gives `sample1`).

- markers:

  a markers tibble from `getSexMarkers(assay = "ATAC", ...)`, with
  columns `chrom`, `start`, `end`, `class`.

- cell_metadata:

  optional data frame with one row per cell, for a **pooled,
  multi-donor** fragment file; the fragments are split into one
  pseudobulk per sample. Barcodes in the fragment file that are not in
  `cell_metadata` are dropped, and so are cells with a missing sample.
  It stops if no barcode in the file is in `cell_metadata`, and warns if
  fewer than 10% of the fragments in the marker regions are. Not needed
  if `barcode_labels` and `sample_labels` are given as vectors.

- barcode_labels, sample_labels:

  each a column name in `cell_metadata`, or a vector with one value per
  cell. With `cell_metadata`, a vector must have one value per row of
  it, and a `NULL` falls back to the column `"barcode"` (or, if there is
  none, the row names of `cell_metadata`) or `"sample"`. Without
  `cell_metadata`, both must be given as vectors of the same length.
  Barcodes must be unique.

- reported_sex:

  optional reported sex per cell, in the same column-name-or-vector form
  as `barcode_labels`. Reduced to one value per sample (the first one
  seen, or `"mixed"`, with a warning, when the sample's cells carry more
  than one sex) and returned as a `reported_sex` column. If `NULL`, a
  `"reported_sex"` column in `cell_metadata` is used if there is one.
  Ignored, with a warning, for a single-donor file: give it to
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  instead.

- min_marker_reads_per_sample:

  minimum number of fragments in the marker regions (male and female
  together) for a sample to be called; below it the sample is
  `"insufficient_evidence"`. Default 50: with fewer fragments, chance
  alone can make a female look ambiguous or a single chrY fragment give
  a male call.

- use_assay:

  for an `.h5ad` matrix file only: the layer to read (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)).
  Default `NULL` reads `X`. Ignored, with a warning, for fragment, BAM
  and CRAM files.

## Value

a tibble with one row per sample and columns `sample`, `male_signal`,
`female_signal` (fragment counts), `marker_reads` (fragments in the
marker regions, male and female together), `n_female_regions_detected`,
`n_male_regions_detected`, `n_total_regions_detected`,
`autosomal_reference_counts`, `evidence_ok` (`marker_reads` at least
`min_marker_reads_per_sample`) and, if a reported sex was resolved,
`reported_sex`. `autosomal_reference_counts` is the number of fragments
on a whole small autosome (human chr21, mouse chr19) from the same
cells: a measure of sequencing depth, so that marker counts can be
compared between samples. It is given for the built-in human and mouse
markers only, and is `NA` when the file has no such chromosome.

## Details

An indexed BAM or CRAM file of aligned ATAC reads can be given instead
of a fragment file; it needs only `samtools`, not `bedtools` or `tabix`.
A properly paired read pair is one fragment, spanning both mates, and
counts for a region when that span overlaps it (fragments up to 1,000 bp
are found); a single-end read, or a read whose mate is not properly
paired, counts by its own alignment. Reads with mapping quality below
10, and unmapped, secondary, supplementary and duplicate-flagged reads,
are left out. The whole file is one sample, so a pooled file needs a
fragment file and `cell_metadata`.

A peak or tile count matrix (a Cell Ranger ATAC matrix folder or `.h5`
file, an `.mtx` file, an `.h5ad` file, or a table with one region per
row) can also be given; it is read by
[`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md),
with `cell_metadata`, `barcode_labels`, `sample_labels` and
`reported_sex` used as for a pooled fragment file (matched to the matrix
column names).

## Examples

``` r
# A pooled fragment file split into one pseudobulk per donor (needs
# bedtools and tabix)
if (nzchar(Sys.which("bedtools")) && nzchar(Sys.which("tabix"))) {
  atac_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
  cell_metadata <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  markers <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")
  extractATAC(file.path(atac_dir, "ATAC.fragments.tsv.bgz"), markers,
              cell_metadata = cell_metadata)
}
#> # A tibble: 8 × 10
#>   sample male_signal female_signal marker_reads n_female_regions_detected
#>   <chr>        <dbl>         <dbl>        <dbl>                     <int>
#> 1 S8               0         12053        12053                        13
#> 2 S3               0         13551        13551                        13
#> 3 S2             959           143         1102                        12
#> 4 S1            1219           165         1384                        12
#> 5 S4             961           257         1218                        13
#> 6 S5               0          4466         4466                        13
#> 7 S6               0           455          455                        13
#> 8 S7             151            56          207                         8
#> # ℹ 5 more variables: n_male_regions_detected <int>,
#> #   n_total_regions_detected <int>, autosomal_reference_counts <dbl>,
#> #   evidence_ok <lgl>, reported_sex <chr>
```

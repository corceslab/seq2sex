# Extract ATAC signal

Counts fragments in the male and female marker regions of an ATAC
fragment file. A fragment counts for a region when it overlaps it by at
least one base, and once per region. With a tabix index (`.tbi`) only
the marker regions are read; without one the file is streamed.
Chromosome names are matched with or without the `"chr"` prefix. Needs
`bedtools` and `tabix` on `PATH` (see
[`checkDependencies()`](https://corceslab.github.io/seq2sex/reference/checkDependencies.md)).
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
  min_marker_reads_per_sample = 50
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
  [`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)
  instead.

- min_marker_reads_per_sample:

  minimum number of fragments in the marker regions (male and female
  together) for a sample to be called; below it the sample is
  `"insufficient_evidence"`. Default 50: with fewer fragments, chance
  alone can make a female look ambiguous or a single chrY fragment give
  a male call.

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
of a fragment file; it needs `samtools` instead of `bedtools` and
`tabix`. A properly paired read pair is one fragment, spanning both
mates, and counts for a region when that span overlaps it (fragments up
to 1,000 bp are found); a single-end read, or a read whose mate is not
properly paired, counts by its own alignment. Reads with mapping quality
below 10, and unmapped, secondary, supplementary and duplicate-flagged
reads, are left out. The whole file is one sample, so a pooled file
needs a fragment file and `cell_metadata`.

A peak or tile count matrix (a Cell Ranger ATAC matrix folder or `.h5`
file, an `.mtx` file, an `.h5ad` file, or a table with one region per
row) can also be given; it is read by
[`extractATACMatrix()`](https://corceslab.github.io/seq2sex/reference/extractATACMatrix.md),
with `cell_metadata`, `barcode_labels`, `sample_labels` and
`reported_sex` used as for a pooled fragment file (matched to the matrix
column names).

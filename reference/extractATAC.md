# Extract ATAC signal

Counts fragments in the male and female marker regions of an ATAC
fragment file, BAM or CRAM file, or count matrix, giving one row per
sample. Most users call this through
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Usage

``` r
extractATAC(
  input,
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

- input:

  path to a fragment file (`*.tsv.gz`, gzipped or plain), an indexed BAM
  or CRAM file, or a count matrix. Without `cell_metadata`, the sample
  is named after the file (`sample1.fragments.tsv.gz` gives `sample1`),
  or its folder if the name is generic (`sample1/outs/fragments.tsv.gz`
  gives `sample1`).

- markers:

  markers from `getSexMarkers(modality = "ATAC", ...)`, with columns
  `chrom`, `start`, `end`, `class` and optionally `name`.

- sample_labels:

  the sample of each cell: a column of `cell_metadata` (default: the
  `"sample"` column), or a vector with one value per cell. Without
  `cell_metadata`, give it and `barcode_labels` as vectors.

- reported_sex:

  optional reported sex. For a pooled file, one value per cell, given
  like `sample_labels` (default: a `"reported_sex"` column of
  `cell_metadata`; see
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  for how cells are combined). For a file that is one sample, one value.
  Added as a `reported_sex` column.

- cell_metadata:

  optional data frame with one row per cell, to split a pooled file by
  sample. Barcodes not in it, and cells with no sample, are dropped.
  Stops if no barcode matches, and warns if under 10% of the
  marker-region fragments match.

- barcode_labels:

  the barcode of each cell: a column of `cell_metadata` (default: the
  `"barcode"` column, or the row names), or a vector with one value per
  cell. Barcodes must be unique.

- use_assay:

  for an `.h5ad` file only: the layer to read (default `X`).

- min_marker_reads_per_sample:

  minimum marker-region fragments for a sample to be called (default
  50). See
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Value

a tibble with one row per sample and columns `sample`, `male_signal` and
`female_signal` (fragment counts), `marker_reads` (their sum),
`n_female_regions_detected`, `n_male_regions_detected`,
`n_total_regions_detected`, `autosomal_reference_counts`, `evidence_ok`
(`marker_reads` at least `min_marker_reads_per_sample`) and, if given,
`reported_sex`. `autosomal_reference_counts` is the fragment count on
human chr21 or mouse chr19, a measure of depth (built-in markers only;
`NA` if the chromosome is missing). The counts behind the signal, one
row per sample and marker, are attached as the attribute `marker_counts`
(see
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

## Details

**Fragment files** need `bedtools`, and `tabix` if indexed (see
[`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md)).
A tabix index (`.tbi` or `.csi`) makes reading faster. A fragment counts
once per region it overlaps. Chromosome names match with or without the
`chr` prefix. For a pooled, multi-donor file, give `cell_metadata` (or
`barcode_labels` and `sample_labels`) to get one row per sample.

**BAM and CRAM files** must be indexed and need only `samtools`. A
properly paired read pair counts as one fragment. Reads with mapping
quality below 10, and unmapped, secondary, supplementary and duplicate
reads, are left out. The file is one sample. To split a pooled file, use
its fragment file with `cell_metadata`.

**Count matrices** (a Cell Ranger matrix folder or `.h5`, `.mtx`,
`.h5ad`, or a table with one region per row) are passed to
[`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md).

## Examples

``` r
# A pooled fragment file split into one pseudobulk per donor (needs
# bedtools and tabix)
if (nzchar(Sys.which("bedtools")) && nzchar(Sys.which("tabix"))) {
  atac_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
  cell_metadata <- read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  markers <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")
  extractATAC(file.path(atac_dir, "ATAC.fragments.tsv.bgz"), markers,
              cell_metadata = cell_metadata)
}
#> # A tibble: 8 × 10
#>   sample male_signal female_signal marker_reads n_female_regions_detected
#>   <chr>        <dbl>         <dbl>        <dbl>                     <int>
#> 1 S8               0         12053        12053                        13
#> 2 S3               0         13551        13551                        13
#> 3 S2             927           143         1070                        12
#> 4 S1            1181           165         1346                        12
#> 5 S4             954           257         1211                        13
#> 6 S5               0          4466         4466                        13
#> 7 S6               0           455          455                        13
#> 8 S7             147            56          203                         8
#> # ℹ 5 more variables: n_male_regions_detected <int>,
#> #   n_total_regions_detected <int>, autosomal_reference_counts <dbl>,
#> #   evidence_ok <lgl>, reported_sex <chr>
```

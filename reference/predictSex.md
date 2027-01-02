# Predict sex from sequencing data

Measures male and female marker signal in each sample and calls it
`"M"`, `"F"`, `"ambiguous"` or `"insufficient_evidence"`. A vector of
file paths is run as a batch, and all files are classified together.

## Usage

``` r
predictSex(
  input,
  modality = c("ATAC", "WGS", "RNA"),
  species = c("human", "mouse", "chimp", "macaque", "marmoset", "rat"),
  genome_build = NULL,
  female_markers = NULL,
  male_markers = NULL,
  male_threshold = NULL,
  female_threshold = NULL,
  pseudocount = NULL,
  reported_sex = NULL,
  sample_labels = NULL,
  donor_labels = NULL,
  barcode_labels = NULL,
  cell_metadata = NULL,
  min_marker_reads_per_sample = NULL,
  use_assay = NULL,
  use_layer = NULL,
  counts_type = c("raw", "normalized"),
  n_cores = 1,
  verbose = TRUE
)
```

## Arguments

- input:

  the data to classify. File inputs can be a vector of paths (batch
  mode).

  - `"ATAC"`: a fragment file or indexed BAM/CRAM (see
    [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md));
    a Signac object, ArchR or MarchR project, or BPCells fragments (see
    [`extractATACObject()`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md));
    or a peak or tile count matrix, as a file or an object (see
    [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)).

  - `"RNA"`: a Seurat, SingleCellExperiment, SummarizedExperiment or
    MarchR object, a matrix, Cell Ranger output or count files (see
    [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md));
    or indexed BAM/CRAM files, one sample per file (see
    [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)).

  - `"WGS"`: an indexed BAM/CRAM file (see
    [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md)).

  - Any modality: a signal table with columns `sample`, `male_signal`
    and `female_signal` (see "Signal-table input").

- modality:

  one of `"ATAC"`, `"WGS"`, `"RNA"`.

- species:

  one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any *Macaca*),
  `"marmoset"`, `"rat"`. Only human and mouse have markers for every
  modality. The others have RNA markers only. For other modalities,
  species or builds, give both `female_markers` and `male_markers` (for
  an unlisted species, pick the closest one). Gene symbols match exactly
  (`"Xist"` is not `"XIST"`). A marker found only in another letter case
  usually means the wrong species, and the message says so.

- genome_build:

  needed for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`, `"mm39"`) and for
  RNA BAM files (builds listed in
  [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md)),
  unless both `female_markers` and `male_markers` are given (as data
  frames for RNA BAM files). Not used for other RNA input or `"WGS"`.

- female_markers, male_markers:

  optional replacements for the shipped markers (see
  [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md)):

  - `"RNA"`: gene symbols. For BAM files, the symbols must be among the
    shipped genes for `genome_build`. Give other genes as a data frame
    with `chrom`, `start` and `end` (BED coordinates) and optionally
    `gene`.

  - `"WGS"`: chromosome names, such as `"chrX"`.

  - `"ATAC"`: a data frame with `chrom`, `start`, `end` and optionally
    `name` (a label for
    [`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md)).

  With both given, any species and build works (except RNA BAM with
  genes by name). With one given, the other class uses the shipped
  markers. A marker cannot be in both. Your own markers have no default
  thresholds, and for ATAC they turn off the chrX-only call and
  `mixed_signal`.

- male_threshold, female_threshold:

  ratio cutoffs. A sample is `"M"` if `ratio > male_threshold`, `"F"` if
  `ratio <= female_threshold`, and `"ambiguous"` in between. Give both
  as numbers, or leave both `NULL` (default) or `"auto"` to choose them
  automatically (see "Thresholds"). Setting only one is an error.

- pseudocount:

  added to both signals before taking the ratio. Default `NULL` uses 1,
  or 0 for `"WGS"` (a WGS sample with no chrX signal is
  `"insufficient_evidence"`). With a marker class absent, 0 becomes 1,
  with a warning. A pseudocount large compared with the signal pulls
  ratios toward 1, and samples with both signals below it are not called
  (see "Thresholds"). Below 1, a warning is given for calls with both
  signals below 1.

- reported_sex:

  optional known sex, used only to check the calls (see "Reported sex").
  Adds `reported_sex` and `sex_mismatch` columns. Default `NULL` skips
  the check. Accepted forms:

  - A vector named by sample (any input).

  - One value per file, by position (vector of single-sample files), or
    one value for a single ATAC or WGS file.

  - A cell metadata column name: RNA Seurat, SingleCellExperiment or
    MarchR, ATAC `cell_metadata`, Signac, ArchR or MarchR.

  - One value per cell, reduced to one per sample with `sample_labels`:
    RNA objects, ATAC with `cell_metadata` or `barcode_labels`, Signac,
    ArchR or BPCells fragments.

  For an RNA object, an unnamed vector is read as one value per cell;
  give one value per sample as a vector named by sample.

- sample_labels:

  how samples are named or grouped:

  - RNA object: a metadata column name, or one sample per column (cell).
    Default for a bulk `SummarizedExperiment`: its column names. MarchR
    takes a column name only (default: one sample per dataset).

  - Files: one name per file, in order, replacing names taken from the
    file names. These must be unique. A count file with several samples
    keeps their names. For one Cell Ranger folder or file, one value per
    cell barcode splits it into samples.

  - ATAC with `cell_metadata` or `barcode_labels`: a column name in
    `cell_metadata`, or one value per cell.

  - Signac, ArchR, MarchR or BPCells fragment input: a cell metadata
    column name (not BPCells), or one value per cell (not MarchR; for
    BPCells in the order of `BPCells::cellNames()`). Defaults: one
    sample per fragment file (Signac), the `Sample` column (ArchR), one
    per dataset (MarchR), or all cells together (BPCells).

- donor_labels:

  optional donor of each sample (each sample from one donor). Adds a
  `donor` column and a `donors` table, and warns when one donor's
  samples are called both `"M"` and `"F"`. Give a vector named by
  sample, or one value per sample in the order the samples first appear;
  a column name or per-cell vector for a signal table, `cell_metadata`,
  or a Seurat or SingleCellExperiment `input` (with `sample_labels`
  given the same way); or one donor per file in ATAC/WGS batch mode.
  Default `NULL`.

- barcode_labels:

  `"ATAC"` only, to split a pooled multi-donor fragment file into one
  pseudobulk per sample: a column name in `cell_metadata`, or one value
  per cell that matches the file's barcodes exactly. Default `NULL`.

- cell_metadata:

  `"ATAC"` only: a data frame with one row per cell, for a pooled
  multi-donor fragment file. Not needed when `barcode_labels` and
  `sample_labels` are vectors. Default `NULL`.

- min_marker_reads_per_sample:

  minimum reads on all sex markers (`marker_reads` column) for a sample
  to be called. Below it the sample is `"insufficient_evidence"`. `NULL`
  (default) uses 50 for ATAC, 20 for RNA and 500 for WGS. Not applied to
  normalized data, an ATAC peak matrix without chrY, or RNA with one
  marker class absent.

- use_assay:

  the assay to read from an object. Default `NULL` uses the active assay
  (Seurat), `"counts"`, or `"GeneExpressionMatrix"` (MarchR RNA). For
  ATAC, see
  [`extractATACObject()`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md)
  and
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md).

- use_layer:

  `"RNA"` only, for a Seurat `input`: the layer (formerly "slot") to
  read. Default `NULL` uses `"counts"`.

- counts_type:

  for RNA count input (an object, matrix or count files) or a signal
  table: `"raw"` (default) for counts, including non-integer ones such
  as Salmon's, or `"normalized"` for linear-scale values such as CPM.
  Undo log transforms first (for example with
  [`expm1()`](https://rdrr.io/r/base/Log.html)). Normalized data has no
  default thresholds and skips `min_marker_reads_per_sample`. Ignored
  with a warning for ATAC, WGS and BAM input.

- n_cores:

  batch mode only: number of cores for `pbmcapply::pbmclapply()`.
  Default 1.

- verbose:

  print progress messages, including the chosen thresholds. Warnings are
  always shown. Default `TRUE`.

## Value

a list with `results`, `parameters`, `time`, `marker_counts` and, with
`donor_labels`, `donors`:

- results:

  a tibble with one row per sample: the extractor's columns (see
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md),
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
  [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md)),
  plus `ratio`, `predicted_sex` and, with `reported_sex`, `reported_sex`
  and `sex_mismatch`.

  - `predicted_sex`: `"M"`, `"F"`, `"ambiguous"`,
    `"insufficient_evidence"` or `"uncalibrated"`.

  - `sex_mismatch`: `TRUE` when the call (including `"ambiguous"`)
    differs from the reported sex. `NA` without a reported sex or when
    the call is `"insufficient_evidence"` or `"uncalibrated"`.

  - `mixed_signal`: `TRUE` when both male and female signal reach at
    least 10% (RNA) or 25% (ATAC) of their usual level, as from pooled
    donors, contamination, tumors or XXY. Calls are not changed, and a
    warning names the samples. Only for human and mouse RNA and human
    ATAC (needs `autosomal_reference_counts`), with built-in markers on
    raw counts and both marker classes. Skipped when the input's levels
    are over 10x the usual ones, as in an object holding only marker
    genes. `NA` without enough evidence.

  - `error`: batch mode only. A failed file gets a row with `NA` signal
    and call and its error message.

- parameters:

  the values used: `modality`, `species`, `genome_build`, `pseudocount`,
  `counts_type`, `min_marker_reads_per_sample` (`NA` for a signal table,
  0 for normalized data), `male_threshold`, `female_threshold`,
  `threshold_method`, `markers_used` and `threshold_note` (see
  "Thresholds").

- donors:

  with `donor_labels`: one row per donor with `n_samples`, `n_M`, `n_F`,
  `n_ambiguous`, `n_not_called`, `donor_sex` (`"conflicting"` if both
  `"M"` and `"F"`, `NA` if neither) and `calls_agree` (`FALSE` if both,
  `TRUE` if two or more `"M"`/`"F"` calls agree, `NA` otherwise).

- time:

  a one-row data frame of seconds (`difftime`): `total`, `step1_setup`,
  `step2_extraction` (0 for a signal table) and `step3_classification`.

- marker_counts:

  the counts behind the signal: one row per sample and marker, with
  `sample`, `feature` (the gene, region or chromosome), `class` and
  `count` (reads; fragments for ATAC files; summed counts of the
  overlapping peaks or tiles for an ATAC matrix), and what the count is
  compared with: `library_size` (RNA), `autosomal_reference_counts`
  (ATAC with the built-in human or mouse markers; `NA` if the file lacks
  that chromosome) or `length` (WGS, the chromosome length in bases). In
  batch mode, `file` names the input file. Drawn by
  [`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md).
  Not returned for a signal table.

## Thresholds

Each sample gets
`ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`.
`parameters$threshold_method` records how the cutoffs were set:

- `"manual"`: both thresholds given.

- `"auto_detected"`: samples with enough evidence are split into a low
  and a high group on `log10(ratio)`. The groups are used when each has
  at least 2 samples, they straddle the default thresholds, and they are
  at least 70% of the usual male-female distance apart (about 300-fold
  for RNA, 500-fold for ATAC, 5-fold for WGS). With normalized data or
  your own markers, they must be at least 10x apart, well separated
  relative to their spread, and the high group needs 10x the male signal
  of the low group, which needs 10x the female signal of the high group.
  The thresholds use the group medians, and the middle 30% between them
  is `"ambiguous"`.

- `"default"`: for the built-in markers on raw counts when no groups are
  found. RNA: male \> 2, female \<= 0.1. ATAC: male \> 0.5, female \<=
  0.1. WGS: male \> 0.5, female \<= 0.2.

- `"uncalibrated"`: normalized data or your own markers, and no groups
  found. `ratio` is kept, `predicted_sex` is `"uncalibrated"` and a
  warning is given. Set the thresholds by hand to get calls.

For RNA with the built-in markers on raw counts (default or
auto-detected thresholds), a sample whose female markers are measured
but read zero is `"M"` only if `male_signal` is above 10 CPM, and
`"ambiguous"` otherwise.

With both marker classes (default or auto-detected thresholds), a sample
whose male and female signal are both below the pseudocount is
`"ambiguous"`: its ratio is then between 0.5 and 2 whatever the data, so
it says little about sex. With a pseudocount below 1, a warning is given
if samples with both signals below 1 are still called `"M"` or `"F"`.

A warning is given when most samples are `"ambiguous"` with the default
thresholds. `parameters$threshold_note` explains the thresholds used and
counts samples changed by these two rules.

## One marker class

`parameters$markers_used` is `"both"` unless one marker class is
missing:

- RNA, `"male_only"` or `"female_only"`: one class is absent from the
  data (see
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)).
  Default cutoffs: without female markers, `"M"` if `male_signal` \> 10
  CPM and `"F"` if \<= 1 CPM. Without male markers, `"F"` if
  `female_signal` \>= 20 CPM and `"M"` if \< 2 CPM. A call based on
  missing signal (`"F"` without female markers, `"M"` without male
  markers) needs the measured markers to expect at least 10 reads at the
  cutoff, or the sample is `"insufficient_evidence"`. On normalized
  input (`counts_type = "normalized"`) the depth of such a call cannot
  be checked, so it is always `"insufficient_evidence"`. Samples with
  and without a marker class must be run in separate calls.

- ATAC, `"female_only"`: a human or mouse peak matrix without chrY (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)).
  `female_signal` is about 20-30x higher in females. Cutoffs: human
  `"M"` below 1,500 and `"F"` from 5,500, mouse `"M"` below 200 and
  `"F"` from 1,000. Thresholds cannot be set by hand, and matrices with
  and without chrY cannot share a batch. Tissue with cells of both
  sexes, such as placenta, can make a male look female.

These cutoffs are stored as ratio thresholds, so `ratio` and the plots
stay consistent.

## Reported sex

`reported_sex` never sets the thresholds. It is compared with the calls,
with a warning when fewer than 75% of samples with a reported sex fall
in the matching group. Whole values are read, ignoring case: `"M"`,
`"male"`, `"males"`, `"man"`, `"men"`, `"boy"` give male; `"F"`,
`"female"`, `"females"`, `"woman"`, `"women"`, `"girl"` give female.
Other values, such as `"unknown"` or `"missing"`, count as missing.

A mixed value marks a sample known to hold cells of both sexes, such as
a pool of donors. Accepted, ignoring case: `"mixed"`, `"mix"`, `"both"`,
`"ambiguous"`, `"pooled mixed"`, `"mixed sex"`, `"mixed sexes"`, and
pairs joined by `/`, `+`, `&` or `and` (with or without spaces), such as
`"M/F"`, `"F+M"`, `"male & female"` or `"males and females"`. Mixed
samples are left out when setting thresholds. Their expected call is
`"ambiguous"`, so an `"M"` or `"F"` call is a mismatch.

Given per cell, a sample takes the reported sex of its cells. A sample
whose cells have different reported sexes becomes mixed; one whose cells
give a sex for some cells and none for others takes that sex. Both give
a warning.

## Signal-table input

A data frame `input` with columns `sample` (unique), `male_signal` and
`female_signal` skips extraction. Use it to classify row-bound output of
several extractor calls together. Optional columns:

- `evidence_ok`: `FALSE` or `NA` rows become `"insufficient_evidence"`.

- `reported_sex`: used when the argument is `NULL`. The argument can
  also name another column.

- `absent_marker_class` and `error`, as written by the extractors and
  batch mode.

Columns `ratio`, `predicted_sex` and `sex_mismatch` from an earlier call
are replaced. Extraction arguments (`female_markers`, `male_markers`,
`sample_labels`, `barcode_labels`, `cell_metadata`, `use_assay`,
`use_layer`, `min_marker_reads_per_sample`) are ignored with a warning.

## Examples

``` r
# RNA: a Seurat object, pseudobulked by sample
data(sample_data)
res <- predictSex(sample_data, modality = "RNA", species = "human",
                  sample_labels = "sample", reported_sex = "reported_sex",
                  verbose = FALSE)
res$results
#> # A tibble: 12 × 18
#>    sample male_signal female_signal n_cells library_size marker_reads
#>    <chr>        <dbl>         <dbl>   <dbl>        <dbl>        <dbl>
#>  1 S1           0.230       658.         50       543660          717
#>  2 S2         127.            0          50       761214          772
#>  3 S3         126.            0          50       605732          609
#>  4 S4           0           468.         50       936239          877
#>  5 S5           0.272       555.         50       458806          510
#>  6 S6           0.307       670.         50       406902          546
#>  7 S7         136.            2.37       50       844123          923
#>  8 S8           0.473       486.         50       792951          774
#>  9 S9         152.            0.538      50       928560         1132
#> 10 S10          0           592.         50       667431          790
#> 11 S11        158.            1.42       50       703225          892
#> 12 S12        132.            0          50       666842          706
#> # ℹ 12 more variables: n_male_genes_present <dbl>,
#> #   n_female_genes_present <dbl>, n_total_genes_present <dbl>,
#> #   n_male_genes_measured <int>, n_female_genes_measured <int>,
#> #   evidence_ok <lgl>, absent_marker_class <chr>, ratio <dbl>,
#> #   predicted_sex <chr>, reported_sex <chr>, sex_mismatch <lgl>,
#> #   mixed_signal <lgl>
res$parameters$threshold_method
#> [1] "auto_detected"

# WGS: indexed BAM files (needs samtools)
if (nzchar(Sys.which("samtools"))) {
  bams <- list.files(system.file("extdata", "sample_data", "WGS", package = "seq2sex"),
                     pattern = "\\.bam$", full.names = TRUE)
  predictSex(bams, modality = "WGS", species = "human", verbose = FALSE)$results
}
#> # A tibble: 8 × 7
#>   sample male_signal female_signal marker_reads evidence_ok  ratio predicted_sex
#>   <chr>        <dbl>         <dbl>        <dbl> <lgl>        <dbl> <chr>        
#> 1 HG000… 0.00000283     0.00000303          635 TRUE        0.934  M            
#> 2 HG000… 0.000000192    0.00000405          643 TRUE        0.0475 F            
#> 3 HG000… 0.000000349    0.00000345          559 TRUE        0.101  F            
#> 4 HG001… 0.000000437    0.00000404          655 TRUE        0.108  F            
#> 5 HG001… 0.00000196     0.00000286          558 TRUE        0.685  M            
#> 6 HG001… 0.000000332    0.00000358          577 TRUE        0.0928 F            
#> 7 HG001… 0.00000229     0.00000272          555 TRUE        0.842  M            
#> 8 HG001… 0.00000278     0.00000306          637 TRUE        0.907  M            
```

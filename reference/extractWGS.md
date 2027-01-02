# Extract WGS signal

Reads mapped-read counts per chromosome from a BAM/CRAM index with
`samtools idxstats`, so no reads are scanned. The file must be indexed
(`.bai`/`.crai`) and `samtools` must be on `PATH` (see
[`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md)).
Most users call it through
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Usage

``` r
extractWGS(
  bam_file,
  markers,
  reported_sex = NULL,
  min_marker_reads_per_sample = 500
)
```

## Arguments

- bam_file:

  path to an indexed BAM or CRAM file.

- markers:

  a markers tibble from `getSexMarkers(modality = "WGS", ...)`, with
  columns `chrom` and `class` (`"female"` or `"male"`).

- reported_sex:

  optional: the file's reported sex (one value), added as a
  `reported_sex` column.

- min_marker_reads_per_sample:

  minimum mapped reads on the marker chromosomes (chrX and chrY
  together) for the sample to be called. Default 500, which only catches
  nearly empty files.

## Value

a one-row tibble:

- `sample`: from the file name, or the folder name for a standard
  aligner name such as `possorted_bam.bam`;

- `male_signal`, `female_signal`: mapped reads per base, averaged over
  the class's chromosomes (so chromosome length does not bias the
  ratio);

- `marker_reads`: mapped reads on the marker chromosomes;

- `evidence_ok`: `FALSE` if `female_signal` is 0 (chrX should never be
  empty), if chrY is not in the file's header (with a warning), or if
  `marker_reads` is below `min_marker_reads_per_sample`.

The counts behind the signal, one row per sample and marker, are
attached as the attribute `marker_counts` (see
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

## Details

`"chrX"` in the markers matches `"X"` in the file, and the other way
round.

## Examples

``` r
# needs samtools
if (nzchar(Sys.which("samtools"))) {
  bam <- system.file("extdata", "sample_data", "WGS", "HG00096.chrXY.subset.bam",
                     package = "seq2sex")
  extractWGS(bam, getSexMarkers(species = "human", modality = "WGS"))
}
#> # A tibble: 1 × 5
#>   sample               male_signal female_signal marker_reads evidence_ok
#>   <chr>                      <dbl>         <dbl>        <dbl> <lgl>      
#> 1 HG00096.chrXY.subset  0.00000283    0.00000303          635 TRUE       
```

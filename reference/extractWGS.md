# Extract WGS signal

Gets mapped-read counts per chromosome from a BAM/CRAM index with
`samtools idxstats`, so no reads are scanned. The file must be indexed
(`.bai`/`.crai`) and `samtools` must be on `PATH` (see
[`checkDependencies()`](https://corceslab.github.io/seq2sex/reference/checkDependencies.md)).

## Usage

``` r
extractWGS(bam_file, markers, min_marker_reads_per_sample = 500)
```

## Arguments

- bam_file:

  path to an indexed BAM or CRAM file.

- markers:

  a markers tibble from `getSexMarkers(assay = "WGS", ...)`, with
  columns `chrom` and `class` (`"female"` or `"male"`).

- min_marker_reads_per_sample:

  minimum number of mapped reads on the marker chromosomes (chrX and
  chrY together) for the sample to be called. Default 500. Real
  whole-genome data has far more, so this only catches almost empty
  files.

## Value

a one-row tibble: `sample` (the sample name, from the file name, or from
the folder name when the file has a standard aligner name such as
`possorted_bam.bam`), `male_signal` and `female_signal` (mapped reads
per base, averaged over the chromosomes of that class, so chromosome
length does not bias the ratio), `marker_reads` (mapped reads on the
marker chromosomes) and `evidence_ok`. chrX signal should never be zero
in real WGS data, so `evidence_ok` is `FALSE` when `female_signal` is 0
or `marker_reads` is below `min_marker_reads_per_sample`, and
[`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)
labels the sample `"insufficient_evidence"`.

## Details

**Chromosome names.** `"chrX"` in the markers also matches `"X"` in the
file, and the other way round.

## Examples

``` r
# needs samtools
if (nzchar(Sys.which("samtools"))) {
  bam <- system.file("extdata", "sample_data", "WGS", "HG00096.chrXY.subset.bam",
                     package = "seq2sex")
  extractWGS(bam, getSexMarkers(species = "human", assay = "WGS"))
}
#> # A tibble: 1 × 5
#>   sample               male_signal female_signal marker_reads evidence_ok
#>   <chr>                      <dbl>         <dbl>        <dbl> <lgl>      
#> 1 HG00096.chrXY.subset  0.00000283    0.00000303          635 TRUE       
```

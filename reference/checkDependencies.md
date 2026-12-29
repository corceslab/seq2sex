# Check that the external command-line tools are on PATH

ATAC extraction calls `bedtools` and `tabix`; WGS extraction and RNA
extraction from BAM files call `samtools`. Stops with install hints if a
tool is missing.

## Usage

``` r
checkDependencies(modality = c("ATAC", "WGS", "RNA"))
```

## Arguments

- modality:

  one of `"ATAC"`, `"WGS"`, `"RNA"` (BAM input).

## Value

invisibly `TRUE` if all required tools are found; errors otherwise.

## Examples

``` r
# TRUE if samtools is on PATH, otherwise an error with install hints
try(checkDependencies("WGS"))
```

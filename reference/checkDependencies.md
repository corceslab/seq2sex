# Check that the external command-line tools are on PATH

Checks the command-line tools needed for a modality's file input:

- `"ATAC"`: `bedtools` for fragment files, `tabix` for indexed (`.tbi`
  or `.csi`) fragment files, `samtools` for BAM or CRAM files. Matrices
  and ATAC objects need none.

- `"WGS"` and `"RNA"`: `samtools` for BAM or CRAM files. Other RNA input
  needs none.

Each extractor only needs the tools for its own input, so you can ignore
a missing tool you do not use (e.g. `samtools` if you only read fragment
files).

## Usage

``` r
checkDependencies(modality = c("ATAC", "WGS", "RNA"))
```

## Arguments

- modality:

  one of `"ATAC"`, `"WGS"`, `"RNA"`.

## Value

invisibly `TRUE` if all tools are found. Otherwise an error names the
missing tools, the input each is for, and how to install them.

## Examples

``` r
# TRUE if samtools is on PATH, otherwise an error with install hints
try(checkDependencies("WGS"))
```

# Check that the external command-line tools are on PATH

Checks the command-line tools that a modality's file input needs:

- `"ATAC"`: `bedtools` for fragment files, `tabix` for fragment files
  with a tabix index (`.tbi`), and `samtools` for BAM or CRAM files.
  Peak or tile matrices and ATAC objects need none of them.

- `"WGS"`: `samtools` for BAM or CRAM files.

- `"RNA"`: `samtools` for BAM or CRAM files. Other RNA input needs none.

Stops with install hints if a tool is missing. Each extraction function
only needs the tools for its own input, so for ATAC a missing tool that
you do not use (e.g. `samtools` when you only read fragment files) can
be ignored.

## Usage

``` r
checkDependencies(modality = c("ATAC", "WGS", "RNA"))
```

## Arguments

- modality:

  one of `"ATAC"`, `"WGS"`, `"RNA"`.

## Value

invisibly `TRUE` if all the tools are found; errors otherwise, naming
the missing tools and the input each is for.

## Examples

``` r
# TRUE if samtools is on PATH, otherwise an error with install hints
try(checkDependencies("WGS"))
```

# seq2sex

  

seq2sex is an R package for predicting sex from sequencing data
(RNA-seq, ATAC-seq or WGS), intended as a check for sample swaps and
labeling errors. It compares male- and female-associated marker signal
and calls each sample M, F or ambiguous.

  

## Installation

seq2sex runs on macOS and Linux, because the ATAC and WGS extractors
call command-line tools.

Install remotes (for GitHub packages) if needed:

    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

Install BiocManager (for Bioconductor packages) if needed:

    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

Install seq2sex:

    remotes::install_github("corceslab/seq2sex", ref="main", repos = BiocManager::repositories(), upgrade = "never")

External tools (not installed with the package):

- **RNA (BAM files only)**: `samtools`
- **ATAC (fragment or BAM files)**: `bedtools`, `tabix`, `samtools`
- **WGS**: `samtools`

`checkDependencies("ATAC")`, `checkDependencies("WGS")` and
`checkDependencies("RNA")` report any that are missing.

Installation takes under 2 minutes. R package dependencies are listed in
`DESCRIPTION`.

## Usage

    library(seq2sex)
    res <- predictSex(input = seurat_object, modality = "RNA", species = "human",
                      sample_labels = "donor", reported_sex = "sex")
    res$results
    plotSexRatio(res)
    plotMarkers(res)    # the markers behind each call

See the
[tutorial](https://www.corceslab.com/seq2sex/articles/seq2sex.html) for
RNA, ATAC and WGS examples. It runs in under 10 minutes on a laptop.

------------------------------------------------------------------------

[![](reference/figures/CorcesLab_logo.png)](https://www.corceslab.com/)

seq2sex is developed and maintained by the [Corces
Lab](https://www.corceslab.com/) at the Gladstone Institutes.

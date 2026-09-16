<br>

# seq2sex

<!-- badges: start -->
<!-- badges: end -->

**seq2sex** is an R package intended to help users predict sex from sequencing data, regardless of assay (ATAC, RNA-seq,
WGS) or species.

<br>

## Installation

seq2sex runs on Unix-based systems (macOS, Linux), since the ATAC and WGS extractors shell out to command-line tools.

First, install remotes (for installing GitHub packages) if it isn’t already installed:
```
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
```

Then, install BiocManager (for installing bioconductor packages) if it isn’t already installed:
```
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
```

Then, install seq2sex:
```
remotes::install_github("corceslab/seq2sex", ref="main", repos = BiocManager::repositories(), upgrade = "never")
```

External tools, not installed by the R package:

* **ATAC**: `bedtools`, `tabix` on `PATH`
* **WGS**: `samtools` on `PATH`
* **RNA**: none

Notes:

* Installation should complete in under 2 minutes.
* This package is supported for macOS and Linux. 
* Package dependencies can be found in the "DESCRIPTION" file.

## Usage

Please see the tutorial. It takes less than 10 minutes to run on a standard laptop.

<hr>

<p align="left"><a href ="https://www.corceslab.com/"><img src="man/figures/CorcesLab_logo.png" alt="" width="300"></a></p>

seq2sex is developed and maintained by the [Corces Lab](https://www.corceslab.com/) at the Gladstone Institutes.

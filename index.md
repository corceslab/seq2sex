# seq2sex

  

seq2sex is an R package that predicts the sex of each sample (a donor, a
library, or any other group of cells or reads: whatever the data are
grouped by) from sequencing data (RNA-seq, ATAC-seq or WGS), so that it
can be checked against the reported sex to catch sample swaps and
labelling errors. It compares male- and female-associated marker signal
(Y-linked genes or regions against XIST and other inactive-X markers, or
chrY against chrX coverage) and calls each sample M, F or ambiguous.

Shipped markers: RNA for human, mouse, chimp, macaque, marmoset and rat;
ATAC for human (hg38, hg19) and mouse (mm10, mm39); WGS for human and
mouse. Other genes, regions or chromosomes can be given with the
`female_markers` and `male_markers` arguments.

  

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

- **ATAC**: `bedtools`, `tabix` on `PATH`
- **WGS**: `samtools` on `PATH`
- **RNA**: none for objects, count matrices and count files; `samtools`
  on `PATH` for BAM files; the `hdf5r` R package for Cell Ranger `.h5`
  files
- **ATAC from BAM files**: `samtools` on `PATH` instead of `bedtools`
  and `tabix`
- **ATAC from Signac, ArchR or MarchR objects or BPCells fragments**:
  the matching R package (Signac, ArchR, MarchR or BPCells); no
  command-line tools
- **ATAC from peak or tile count matrices**: none; the `hdf5r` R package
  for `.h5` and `.h5ad` files
- **RNA from MarchR projects**: the MarchR and BPCells R packages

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

See the tutorial
([`vignettes/seq2sex.Rmd`](https://corceslab.github.io/seq2sex/vignettes/seq2sex.Rmd))
for RNA, ATAC and WGS examples. It runs in under 10 minutes on a laptop.

------------------------------------------------------------------------

[![](reference/figures/CorcesLab_logo.png)](https://www.corceslab.com/)

seq2sex is developed and maintained by the [Corces
Lab](https://www.corceslab.com/) at the Gladstone Institutes.

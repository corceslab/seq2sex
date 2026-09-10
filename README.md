# seq2sex

Predict sample sex from sequencing data, regardless of assay (ATAC, RNA-seq,
WGS) or species -- one shared classifier, modality-specific signal
extraction.

## Overview

| Modality | Signal | How |
|---|---|---|
| ATAC | fragment counts in chrY/chrX regions | `tabix`/`bedtools coverage` |
| RNA-seq | mean CPM of Y-linked vs. X-linked (XIST) marker genes | pseudobulk + `edgeR::cpm()` |
| WGS | mapped-read rate (reads / contig length) on chrY vs. chrX | `samtools idxstats` |

Species and genome-build differences (gene symbols, chromosome/region
coordinates) live entirely in flat reference files under
`inst/extdata/markers/`, not in code -- adding mouse, a new genome build, or
a new region set never requires touching an extractor or the classifier.

## Quick start

```r
library(seq2sex)

# ATAC (requires bedtools + tabix on PATH -- check_dependencies("atac"))
markers <- get_sex_markers(species = "human", assay = "atac", genome_build = "hg38")
predict_sex("sample1.frag.tsv.gz", modality = "atac",
            species = "human", genome_build = "hg38")

# RNA-seq, bulk/pseudobulk matrix (genes x samples, raw counts)
predict_sex(count_matrix, modality = "rnaseq", species = "human",
            data_format = "bulk_matrix")

# RNA-seq, Seurat object with a donor/region metadata column
predict_sex(seurat_obj, modality = "rnaseq", species = "human",
            data_format = "Seurat", replicate_col = "donor_region")

# WGS (requires samtools on PATH; BAM/CRAM must be indexed)
predict_sex("sample1.bam", modality = "wgs",
            species = "human", genome_build = "hg38")

# Batch, parallelized locally
predict_sex_batch(frag_files, modality = "atac", species = "human",
                   genome_build = "hg38", apply_fun = parallel::mclapply)
```

## External dependencies

- ATAC: `bedtools`, `tabix` on PATH.
- WGS: `samtools` on PATH; BAM/CRAM must be indexed (`.bai`/`.crai`).
- RNA-seq: pure R, no external binaries; `edgeR` (Bioconductor) and
  optionally `Seurat` as R package dependencies.

`checkDependencies("atac")` / `checkDependencies("wgs")` will tell you
what's missing and how to install it.

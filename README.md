# seq2sex

Predict sample sex from sequencing data, regardless of assay (ATAC, RNA-seq,
WGS) or species -- one shared classifier, modality-specific signal
extraction.

## Overview

| Modality | Signal | How |
|---|---|---|
| ATAC | fragment counts in chrY/chrX regions | `tabix`/`bedtools coverage` |
| RNA-seq | mean CPM of male-associated vs. female-associated (XIST) marker genes | pseudobulk (base R arithmetic, no external package) |
| WGS | mapped-read rate (reads / contig length) on chrY vs. chrX | `samtools idxstats` |

Species and genome-build differences (gene symbols, chromosome/region
coordinates) live entirely in flat reference files under
`inst/extdata/markers/`, not in code -- adding mouse, a new genome build, or
a new region set never requires touching an extractor or the classifier.

## Quick start

```r
library(seq2sex)

# ATAC (requires bedtools + tabix on PATH -- checkDependencies("atac"))
markers <- getSexMarkers(species = "human", assay = "atac", genome_build = "hg38")
predictSex("sample1.frag.tsv.gz", modality = "atac",
           species = "human", genome_build = "hg38")

# RNA-seq, bulk/pseudobulk matrix (genes x samples, raw counts) --
# object type is auto-detected, no data_format argument needed
predictSex(count_matrix, modality = "rnaseq", species = "human",
           replicate_col = colnames(count_matrix))

# RNA-seq, Seurat object with a donor/region metadata column
predictSex(seurat_obj, modality = "rnaseq", species = "human",
           replicate_col = "donor_region")

# RNA-seq, SingleCellExperiment object -- same idea
predictSex(sce_obj, modality = "rnaseq", species = "human",
           replicate_col = "donor_region")

# WGS (requires samtools on PATH; BAM/CRAM must be indexed)
predictSex("sample1.bam", modality = "wgs",
           species = "human", genome_build = "hg38")

# Batch, parallelized locally
predictSexBatch(frag_files, modality = "atac", species = "human",
                 genome_build = "hg38", apply_fun = parallel::mclapply)
```

## External dependencies

- ATAC: `bedtools`, `tabix` on PATH.
- WGS: `samtools` on PATH; BAM/CRAM must be indexed (`.bai`/`.crai`).
- RNA-seq: pure R, no external binaries or Bioconductor packages required
  for a plain matrix. `Seurat` needed only if your input is a Seurat
  object; `SingleCellExperiment`/`SummarizedExperiment` only if it's an
  SCE object. A BPCells `IterableMatrix` (bare, or backing a Seurat v5
  layer) works through the same generic matrix path -- no extra package
  needed beyond BPCells itself to have created the object in the first
  place.

`checkDependencies("atac")` / `checkDependencies("wgs")` will tell you
what's missing and how to install it.

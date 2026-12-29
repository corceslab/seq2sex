# seq2sex

seq2sex is an R package that predicts the sex of each sample (a donor, a
library, or any other group of cells or reads: whatever the data are
grouped by) from sequencing data (RNA-seq, ATAC-seq or WGS).

## Installation

------------------------------------------------------------------------

seq2sex runs on macOS and Linux, because the ATAC and WGS extractors
call command-line tools.

Install remotes (for GitHub packages) if needed:

``` r

if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
```

Install BiocManager (for Bioconductor packages) if needed:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
```

Install seq2sex:

``` r

remotes::install_github("corceslab/seq2sex", ref="main", repos = BiocManager::repositories(), upgrade = "never")
```

External tools (not installed with the package):

- **RNA (BAM files only)**: `samtools`
- **ATAC (fragment or BAM files)**: `bedtools`, `tabix`, `samtools`
- **WGS**: `samtools`

`checkDependencies("ATAC")`, `checkDependencies("WGS")` and
`checkDependencies("RNA")` report any that are missing.

Some inputs need an R package that is not installed with seq2sex:
`hdf5r` for `.h5` and `.h5ad` files,
[Signac](https://stuartlab.org/signac/) for Signac objects,
[ArchR](https://www.archrproject.com) for ArchR projects, and
[MarchR](https://greenleaflab.github.io/MarchR/) and
[BPCells](https://bnprks.github.io/BPCells/) for MarchR projects and
BPCells data.

This tutorial uses the following packages:

``` r

library(Seurat)
library(seq2sex)
```

------------------------------------------------------------------------

## Introduction

------------------------------------------------------------------------

This tutorial shows how to use seq2sex to check whether the reported sex
of sequencing data matches the sex predicted from the data. A mismatch
can point to a sample swap or another labeling or data handling error.

Input by modality:

- **RNA**: a Seurat, SingleCellExperiment or SummarizedExperiment object
  (including a DESeq2 `DESeqDataSet`), with counts in memory or on disk
  with BPCells; a MarchR project; a plain feature (gene) x sample/cell
  matrix of raw counts; Cell Ranger output; count files from STAR,
  featureCounts, HTSeq, RSEM, Salmon or kallisto; or indexed BAM or CRAM
  files of aligned reads
- **ATAC**: one or more ATAC fragment files, indexed BAM or CRAM files
  of aligned reads, a Signac object, an ArchR or MarchR project, BPCells
  fragments, or a peak or tile count matrix
- **WGS**: one or more indexed BAM or CRAM files

![The inputs predictSex() accepts for RNA, ATAC and WGS
data](figures/input_overview.svg)

The main function is
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).
It measures male-associated and female-associated signal for each sample
and calls sex from their ratio.

The package includes small example datasets for all three modalities:

- **RNA**: Seurat object downsampled from human dorsal striatum
  snRNA-seq data, 50 nuclei from each of 12 donors ([Phan et al. (2024)
  Nat
  Commun](https://cellxgene.cziscience.com/collections/cec4ef8e-1e70-49a2-ae43-1e6bf1fd5978)).
  It keeps the marker genes and one feature, `other-genes`, holding the
  rest of each cell’s counts, so CPM values are as in the full data.
- **ATAC**: pooled multi-donor snATAC-seq fragment file and cell
  metadata file, downsampled from human renal cortex ([Wilson et
  al. (2022) Nat
  Commun](https://cellxgene.cziscience.com/collections/b3e2c6e3-9b05-4da9-8f42-da38a664b45b)).
- **WGS**: per-donor BAM files downsampled from the 1000 Genomes Project
  ([IGSR](https://www.internationalgenome.org/data-portal/sample)).

In all three datasets the reported and predicted sex agree. For
demonstration, the tutorial flips the reported sex of one sample in
each; the code marks where.

------------------------------------------------------------------------

## RNA-seq

------------------------------------------------------------------------

### Run `predictSex()`

``` r

# Load the RNA dataset from the seq2sex package
data("sample_data")

# For demonstration, one reported sex value is deliberately flipped
sample_data$reported_sex_demo <- sample_data$reported_sex
sample_data$reported_sex_demo[sample_data$sample == "S1"] <- ifelse(sample_data$reported_sex[sample_data$sample == "S1"][1] == "M", "F", "M")

RNA_results <- predictSex(
  input = sample_data, 
  modality = "RNA", 
  species = "human",
  sample_labels = "sample", 
  reported_sex = "reported_sex_demo"
)
#> 2026-12-29 09:49:34 : (Step 1/3) Checked inputs and resolved human RNA sex markers.
#> 2026-12-29 09:49:34 : (Step 2/3) Extracting marker signal from a single RNA input.
#> 2026-12-29 09:49:34 : (Step 3/3) Choosing thresholds and classifying.
#> 2026-12-29 09:49:34 : Thresholds (auto_detected): Thresholds auto-detected from the data: two groups, 6 sample(s) around ratio 0.00204 and 6 around ratio 112 (55,000-fold apart; usually 3,200-fold). The thresholds sit in the middle of the gap, with the middle 30% ambiguous: male if ratio > 2.46, female if ratio <= 0.093.
#> 2026-12-29 09:49:34 : Done in 0.0 s.
RNA_results$results
#> # A tibble: 12 × 18
#>    sample male_signal female_signal n_cells library_size marker_reads
#>    <chr>        <dbl>         <dbl>   <dbl>        <dbl>        <dbl>
#>  1 S1           0.230       658.         50       543660          717
#>  2 S10          0           592.         50       667431          790
#>  3 S11        158.            1.42       50       703225          892
#>  4 S12        132.            0          50       666842          706
#>  5 S2         127.            0          50       761214          772
#>  6 S3         126.            0          50       605732          609
#>  7 S4           0           468.         50       936239          877
#>  8 S5           0.272       555.         50       458806          510
#>  9 S6           0.307       670.         50       406902          546
#> 10 S7         136.            2.37       50       844123          923
#> 11 S8           0.473       486.         50       792951          774
#> 12 S9         152.            0.538      50       928560         1132
#> # ℹ 12 more variables: n_male_genes_present <dbl>,
#> #   n_female_genes_present <dbl>, n_total_genes_present <dbl>,
#> #   n_male_genes_measured <int>, n_female_genes_measured <int>,
#> #   evidence_ok <lgl>, absent_marker_class <chr>, ratio <dbl>,
#> #   predicted_sex <chr>, reported_sex <chr>, sex_mismatch <lgl>,
#> #   mixed_signal <lgl>
```

[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
returns a list: `results` (the tibble above), `parameters` (the
thresholds and other settings used) and `time` (the seconds each step
took).
[`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
and
[`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
take the whole list and read the thresholds from `parameters`.

The object type (plain matrix, Seurat, `SingleCellExperiment`) is
detected automatically. A plain count matrix works the same way:

``` r

counts_matrix <- as.matrix(Seurat::GetAssayData(sample_data, layer = "counts"))
predictSex(input = counts_matrix, 
           modality = "RNA", 
           species = "human",
           sample_labels = sample_data$sample # Passed as a vector
           )
```

### Plot results

[`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
shows the male/female signal ratio of each sample, one row per reported
sex, with the thresholds as dashed lines and the female, ambiguous and
male zones shaded. Points are colored by predicted sex and the mismatch
is labeled. The thresholds used are in `parameters$threshold_note`.
Below it, `plot_type = "histogram"` shows the same ratios as a
histogram, which is easier to read for many samples.

``` r

plotSexRatio(RNA_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-8-1.png)

``` r

plotSexRatio(RNA_results, plot_type = "histogram")
```

![](seq2sex_files/figure-html/unnamed-chunk-9-1.png)

[`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
draws male-associated against female-associated signal, one point per
sample, with the same shaded zones: samples above the upper dashed line
are called male, below the lower one female.

``` r

plotSexSignal(RNA_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-10-1.png)

[`plotMarkerGenes()`](https://www.corceslab.com/seq2sex/reference/plotMarkerGenes.md)
shows the CPM of each marker gene in each sample, to show which genes
drove a call. It reads the RNA object again, so give it the same
`sample_labels` as
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md);
`results` adds the predicted and reported sex. There is one panel per
gene, split by reported sex; points are colored by predicted sex and the
mismatch is labeled in every panel. With the `ggh4x` package installed,
female marker genes have pink headers and male marker genes blue ones.
Markers missing from the data are named below the plot.

``` r

plotMarkerGenes(sample_data, results = RNA_results, sample_labels = "sample")
#> 2026-12-29 09:49:36 : Resolving human RNA sex markers.
#> 2026-12-29 09:49:36 : Computing marker gene CPM.
#> 2026-12-29 09:49:36 : Building plot.
```

![](seq2sex_files/figure-html/unnamed-chunk-11-1.png)

Points that overlap are spread out with the `ggbeeswarm` package and
mismatches are labeled with `ggrepel`, when they are installed. For many
samples, `plot_type = "histogram"` draws a histogram for each gene
instead of points.

------------------------------------------------------------------------

## ATAC-seq

------------------------------------------------------------------------

### Run `predictSex()`

``` r

# Retrieve file paths for fragment file and cell metadata
ATAC_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
ATAC_frag_file <- file.path(ATAC_dir, "ATAC.fragments.tsv.bgz")
ATAC_cell_metadata <- read.delim(file.path(ATAC_dir, "ATAC_cell_metadata.tsv"))

# For demonstration, one reported sex value is deliberately flipped
first_donor <- ATAC_cell_metadata$sample[1]
original_sex <- ATAC_cell_metadata$reported_sex[ATAC_cell_metadata$sample == first_donor][1]
ATAC_cell_metadata_demo <- ATAC_cell_metadata
ATAC_cell_metadata_demo$reported_sex[ATAC_cell_metadata_demo$sample == first_donor] <-
  ifelse(original_sex == "M", "F", "M")

ATAC_results <- predictSex(
  input = ATAC_frag_file, 
  modality = "ATAC", 
  species = "human", 
  genome_build = "hg38",
  cell_metadata = ATAC_cell_metadata_demo,
  reported_sex = "reported_sex", # column names in cell_metadata
  sample_labels = "sample",
  barcode_labels = "barcode",
)
#> 2026-12-29 09:49:37 : (Step 1/3) Checked inputs and resolved human ATAC sex markers.
#> 2026-12-29 09:49:37 : (Step 2/3) Extracting marker signal from a single ATAC input.
#> 2026-12-29 09:49:37 : (Step 3/3) Choosing thresholds and classifying.
#> 2026-12-29 09:49:37 : Thresholds (auto_detected): Thresholds auto-detected from the data: two groups, 4 sample(s) around ratio 0.000136 and 4 around ratio 4.99 (37,000-fold apart; usually 6,300-fold). The thresholds sit in the middle of the gap, with the middle 30% ambiguous: male if ratio > 0.126, female if ratio <= 0.00539.
#> 2026-12-29 09:49:37 : Done in 0.2 s.
ATAC_results$results
#> # A tibble: 8 × 14
#>   sample male_signal female_signal marker_reads n_female_regions_detected
#>   <chr>        <dbl>         <dbl>        <dbl>                     <int>
#> 1 S8               0         12053        12053                        13
#> 2 S3               0         13551        13551                        13
#> 3 S2             959           143         1102                        12
#> 4 S1            1219           165         1384                        12
#> 5 S4             961           257         1218                        13
#> 6 S5               0          4466         4466                        13
#> 7 S6               0           455          455                        13
#> 8 S7             151            56          207                         8
#> # ℹ 9 more variables: n_male_regions_detected <int>,
#> #   n_total_regions_detected <int>, autosomal_reference_counts <dbl>,
#> #   evidence_ok <lgl>, ratio <dbl>, predicted_sex <chr>, reported_sex <chr>,
#> #   sex_mismatch <lgl>, mixed_signal <lgl>
```

This dataset is **one pooled, multi-donor fragment file**, not one file
per sample, so `cell_metadata` is passed to
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
to split the fragments into one pseudobulk per donor. `barcode_labels`,
`sample_labels` and `reported_sex` each name a column in `cell_metadata`
(if left out, columns named `"barcode"`, `"sample"` and `"reported_sex"`
are used), or can be vectors with one value per cell. See
[`?extractATAC`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
for details.

For one fragment file per sample, leave out `cell_metadata` and pass a
vector of files. They are processed as a batch, as for WGS below:

``` r

predictSex(
  input = frag_files,           # a vector of fragment files: batch mode
  modality = "ATAC", 
  species = "human", 
  genome_build = "hg38",
  sample_labels = samples_vec, # one per file, in the same order
  reported_sex = reported_sex_vec, # one per file, in the same order
  n_cores = 4                   # parallelizes via pbmcapply::pbmclapply()
)
```

### Plot results

``` r

plotSexRatio(ATAC_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-14-1.png)

``` r

plotSexRatio(ATAC_results, plot_type = "histogram")
```

![](seq2sex_files/figure-html/unnamed-chunk-15-1.png)

``` r

plotSexSignal(ATAC_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-16-1.png)

------------------------------------------------------------------------

## WGS

------------------------------------------------------------------------

### Run `predictSex()`

``` r

# Retrieve file paths for BAM files and metadata
WGS_dir <- system.file("extdata", "sample_data", "WGS", package = "seq2sex")
WGS_metadata <- read.delim(file.path(WGS_dir, "WGS_sample_metadata.tsv"))
WGS_bam_files <- file.path(WGS_dir, paste0(WGS_metadata$sample, ".chrXY.subset.bam"))

# For demonstration, one reported sex value is deliberately flipped
WGS_reported_sex_demo <- WGS_metadata$reported_sex
WGS_reported_sex_demo[1] <- ifelse(WGS_reported_sex_demo[1] == "M", "F", "M")

WGS_results <- predictSex(
  input = WGS_bam_files,
  modality = "WGS", 
  species = "human", 
  sample_labels = WGS_metadata$sample, 
  reported_sex = WGS_reported_sex_demo
)
#> 2026-12-29 09:49:39 : (Step 1/3) Checked inputs and resolved human WGS sex markers.
#> 2026-12-29 09:49:39 : (Step 2/3) Extracting marker signal from a batch of 8 WGS files.
#> 2026-12-29 09:49:39 : (Step 3/3) Choosing thresholds and classifying.
#> 2026-12-29 09:49:39 : Thresholds (auto_detected): Thresholds auto-detected from the data: two groups, 4 sample(s) around ratio 0.0969 and 4 around ratio 0.874 (9-fold apart; usually 10-fold). The thresholds sit in the middle of the gap, with the middle 30% ambiguous: male if ratio > 0.405, female if ratio <= 0.209.
#> 2026-12-29 09:49:39 : Done in 0.1 s.
WGS_results$results
#> # A tibble: 8 × 9
#>   sample male_signal female_signal marker_reads evidence_ok  ratio predicted_sex
#>   <chr>        <dbl>         <dbl>        <dbl> <lgl>        <dbl> <chr>        
#> 1 HG000… 0.00000283     0.00000303          635 TRUE        0.934  M            
#> 2 HG000… 0.000000192    0.00000405          643 TRUE        0.0475 F            
#> 3 HG000… 0.000000349    0.00000345          559 TRUE        0.101  F            
#> 4 HG001… 0.000000437    0.00000404          655 TRUE        0.108  F            
#> 5 HG001… 0.00000196     0.00000286          558 TRUE        0.685  M            
#> 6 HG001… 0.000000332    0.00000358          577 TRUE        0.0928 F            
#> 7 HG001… 0.00000229     0.00000272          555 TRUE        0.842  M            
#> 8 HG001… 0.00000278     0.00000306          637 TRUE        0.907  M            
#> # ℹ 2 more variables: reported_sex <chr>, sex_mismatch <lgl>
```

**Pseudocount.** The pseudocount added to both signals before taking the
ratio depends on the modality: by default 1 for RNA and ATAC and 0 for
WGS (the value used is in `WGS_results$parameters$pseudocount`). WGS can
use 0 because chrX coverage is never zero in real data. For the same
reason, a WGS sample with zero chrX signal is labeled
`insufficient_evidence` instead of being called: the zero points to a
problem with the file (empty, wrong genome build). Pass `pseudocount` to
override the default.

**Minimum reads.** By default a sample needs at least 500 reads on chrX
and chrY together to be called (`min_marker_reads_per_sample`).

### Plot results

``` r

plotSexRatio(WGS_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-18-1.png)

``` r

plotSexRatio(WGS_results, plot_type = "histogram")
```

![](seq2sex_files/figure-html/unnamed-chunk-19-1.png)

``` r

plotSexSignal(WGS_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-20-1.png)

------------------------------------------------------------------------

## Advanced Options

------------------------------------------------------------------------

### Thresholds and calls

- **Thresholds**: by default
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  chooses the thresholds automatically. When the samples split into a
  clear male and a clear female group, the thresholds are set in the
  middle of the gap between them (`threshold_method = "auto_detected"`),
  so they follow the data’s own scale. Otherwise the defaults for the
  built-in markers are used (`"default"`: RNA M \> 2, F \<= 0.1; ATAC M
  \> 0.5, F \<= 0.1; WGS M \> 0.5, F \<= 0.2). The reported sex only
  checks the calls; it never moves the thresholds.
  `parameters$threshold_note` describes the thresholds used in full, and
  `parameters$markers_used` says what the call rests on. Give
  `male_threshold` and `female_threshold` together to set them by hand.
  See [How the thresholds are set](#how-the-thresholds-are-set).
- **Evidence for a call**: a sample is called only with enough reads in
  the sex markers, male and female together:
  `min_marker_reads_per_sample`, by default 50 fragments for ATAC, 20
  counts for RNA and 500 reads for WGS. With fewer, chance alone makes
  many calls ambiguous, so these samples are labeled
  `insufficient_evidence` instead. Each sample’s count is in the
  `marker_reads` column.
- **Mixed-sex samples**: `reported_sex = "mixed"` (also `"mix"`,
  `"both"`, `"ambiguous"`, `"pooled mixed"`, `"mixed sex"`, `"M/F"`,
  `"M+F"`, `"male and female"`) marks a sample known to pool donors of
  both sexes. It is left out when the thresholds are set from the data,
  and its expected call is `"ambiguous"`.
- **Single marker class (RNA)**: if none of one sex’s marker genes are
  features of the object (e.g. no Y-linked genes in an all-female
  dataset whose zero-count genes were filtered out, or no XIST in a
  species’ gene models), that sex’s signal is set to zero with a warning
  instead of an error. The call then rests on the other sex’s markers
  alone, with its own cutoffs in CPM (`markers_used = "male_only"` or
  `"female_only"`; see
  [`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md)),
  and the `absent_marker_class` column records which class was missing.

### Markers and species

- **Custom markers**:
  `predictSex(..., female_markers = ..., male_markers = ...)` replaces
  the shipped markers. See
  [`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md).
- **Other species or genome builds**: the shipped markers are flat files
  in `system.file("extdata", "markers", package = "seq2sex")`, described
  in the `README.md` there. For a species or genome build that is not
  shipped, give your own markers with `female_markers` and
  `male_markers`. Shipped species per modality:
  - **RNA**: human, mouse, chimp, macaque (any *Macaca*), marmoset, rat
    (all checked on public single-cell data; chimp on 2 + 2 donors only,
    rat on males only). Other species: pick the closest listed species
    and give your own markers with `female_markers` and `male_markers`.
  - **ATAC**: human (hg38, hg19), mouse (mm10, mm39)
  - **WGS**: human, mouse
- **Marker symbol case**: gene symbols are matched exactly (`Xist` for
  mouse and rat, `XIST` for the others). If a marker is missing but
  present with different case, the error or warning says so; that
  usually means the wrong `species`.

### RNA input

- **RNA count files and Cell Ranger output**: `input` can be a path, or
  a vector of paths, to files you already have from a pipeline, so sex
  can be checked before building an analysis object:
  - Cell Ranger: a `filtered_feature_bc_matrix` folder (or the `outs`
    folder holding it) or `.h5` file, read as one sample. For a run with
    several donors, give `sample_labels` with one value per cell
    barcode.
  - One file per sample: STAR `ReadsPerGene.out.tab`, HTSeq, RSEM
    `genes.results`, Salmon `quant.sf` or `quant.genes.sf`, kallisto
    `abundance.tsv` (or the Salmon/kallisto output folder).
  - Several samples in one file: featureCounts output, or a table with
    gene columns and one count column per sample (e.g. nf-core/rnaseq
    `salmon.merged.gene_counts.tsv`).

  Each sample is named after its file or folder, and `sample_labels` can
  rename them. Salmon and kallisto transcript names must carry the gene
  (GENCODE-style names); otherwise use `quant.genes.sf`. Reading `.h5`
  files needs the `hdf5r` package. See
  [`?extractRNA`](https://www.corceslab.com/seq2sex/reference/extractRNA.md).
- **Already-pseudobulked RNA**: if you built the pseudobulk yourself
  (one column per sample, e.g. the marker genes plus one row holding the
  rest of the library), give it with
  `sample_labels = colnames(<matrix>)`. The number of cells behind each
  column is not known, so `n_cells` is `NA`.
- **Bulk RNA objects**: a `SummarizedExperiment` or DESeq2
  `DESeqDataSet` is read from its `counts` assay, one sample per column;
  `reported_sex` can name a `colData` column. Bulk data has no cell
  count, so `n_cells` is `NA`.
- **Normalized RNA input**: set `counts_type = "normalized"` for values
  on a linear normalized scale (CPM, TPM); undo a log first, e.g. with
  [`expm1()`](https://rdrr.io/r/base/Log.html). The default thresholds
  were set on counts, so normalized input needs thresholds from the data
  (a clear male and female group) or given by hand; otherwise calls are
  `"uncalibrated"`. Non-integer counts (e.g. UMI-corrected or Salmon
  counts) are raw counts: leave `counts_type = "raw"`.
- **RNA from BAM files**:
  `predictSex(input = c("s1.bam", "s2.bam"), modality = "RNA", species = "human", genome_build = "hg38")`
  counts the reads on each marker gene with `samtools` and calls each
  file as one sample. The files must be indexed, and `genome_build` must
  match the reference they were aligned to (shipped: human hg38, hg19;
  mouse mm10, mm39; chimp panTro6; macaque rheMac10; marmoset calJac4;
  rat rn7, rn6). Reads with mapping quality below 10 are not counted.
  For other genes or builds, give `female_markers` and `male_markers` as
  data frames with `chrom`, `start` and `end`. A file with cells from
  several donors is counted as one sample, so split it by donor first.
  Each file is named after its file name, or after its folder when the
  file has a standard aligner name
  (e.g. `S1/outs/possorted_genome_bam.bam` is `S1`). CPM is relative to
  the reads that pass the same filters as the counted reads, which takes
  one pass over each file. CRAM files do not need their reference
  genome. See
  [`?extractRNABam`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md).

### ATAC input

- **ATAC from BAM files**:
  `predictSex(input = c("s1.bam", "s2.bam"), modality = "ATAC", genome_build = "hg38")`
  counts each read pair in the marker regions as one fragment, with
  `samtools` instead of `bedtools` and `tabix`. Each file is one sample;
  a file with cells from several donors needs its fragment file and
  `cell_metadata`.
- **ATAC from Signac or ArchR**:
  `predictSex(input = signac_object, modality = "ATAC", genome_build = "hg38", sample_labels = "donor", reported_sex = "sex")`
  reads the object’s fragment files (Signac) or Arrow files (ArchR) for
  the object’s cells, and pseudobulks them by a cell metadata column.
  Without `sample_labels`, each fragment file (Signac) or `Sample`
  (ArchR) is one sample. The files must still be at the paths stored in
  the object. ArchR projects need the ArchR package. See
  [`?extractATACObject`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md).
- **MarchR projects and BPCells**:
  `predictSex(input = marchr_project, modality = "ATAC", genome_build = "hg38", sample_labels = "donor", reported_sex = "sex")`
  reads the fragments of each dataset in the project; with
  `modality = "RNA"` it reads the RNA counts (`use_assay`, default
  `"GeneExpressionMatrix"`). `sample_labels` and `reported_sex` are cell
  metadata column names; without `sample_labels`, each dataset is one
  sample. BPCells fragments (e.g. from `BPCells::open_fragments_dir()`)
  can be given directly with a vector of sample labels, one per cell in
  `BPCells::cellNames()` order. RNA counts stored with BPCells in a
  Seurat, SingleCellExperiment or plain matrix work like any other
  counts, and only the marker genes are read into memory. Needs the
  MarchR and BPCells packages.
- **ATAC peak or tile matrices**: when there are no fragment files,
  `predictSex(input = "sample1/outs/filtered_peak_bc_matrix.h5", modality = "ATAC", genome_build = "hg38")`
  reads a count matrix instead: a Cell Ranger ATAC or ARC matrix folder
  or `.h5` file, an `.mtx` file, an `.h5ad` file (e.g. a SnapATAC cell x
  bin matrix), a table with one region per row (e.g. a UCSC Cell Browser
  `exprMatrix.tsv.gz`), or a matrix, `SummarizedExperiment` (e.g. from
  `ArchR::getMatrixFromProject()`) or Signac object without fragment
  files. The counts of the peaks or tiles that overlap each marker
  region are added up. A file is one sample unless `cell_metadata`
  splits it by donor. Three things to check: the matrix must use the
  genome build given in `genome_build` (shipped: human hg38, hg19; mouse
  mm10, mm39), it must hold raw counts, and tile matrices (and matrices
  for other species or with your own markers) must still have chrY
  features. A human or mouse peak matrix without chrY (some pipelines
  remove it) is called from chrX alone; see
  [`?extractATACMatrix`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md).
  Peaks and tiles also count signal next to the marker regions, and tile
  matrices are often binary, so the signal is on another scale from
  fragment counts: thresholds are best set from the data (a clear male
  and female group), and a warning is given when the default thresholds
  are used. See
  [`?extractATACMatrix`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md).

### Combining signal and plotting

- **Signal-table input**:
  `predictSex(input = <data frame with sample, male_signal, female_signal>)`
  classifies signal from separate extraction calls together, so the
  thresholds are set on all of it. For example, several pooled ATAC
  fragment files, each with its own `cell_metadata`, run through
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  and row-bound. Optional columns: `evidence_ok` and `reported_sex`.
- **Plot styling**:
  [`seq2sexTheme()`](https://www.corceslab.com/seq2sex/reference/seq2sexTheme.md)
  and
  [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md)
  are exported for building your own plots in the same style.

### How the thresholds are set

Each sample’s ratio (male signal / female signal, with the pseudocount
added) is compared with two thresholds: the sample is called M above
`male_threshold`, F at or below `female_threshold`, and ambiguous in
between. Unless you give both thresholds,
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
chooses them by working down the chart below and stopping at the first
“yes”. Samples reported as `"mixed"`, and samples with too little
signal, are left out while the thresholds are chosen.

![How samples are called from the sex ratio thresholds, and how
predictSex() chooses the thresholds](figures/threshold_flowchart.svg)

A few details:

- **Auto-detected**: the samples’ log ratios are split into a lower and
  a higher group. They count as a male and a female group when each has
  at least 2 samples and they are clearly apart: on the log scale, at
  least 70% of the usual male-female distance with the built-in markers.
  For RNA, males and females are usually about 3,000-fold apart, so the
  groups need about 300-fold; for ATAC about 6,000-fold and 500-fold;
  for WGS about 10-fold and 5-fold. There must also be one group on each
  side of the default thresholds. The middle 30% of the distance between
  the two groups’ medians is ambiguous, and the thresholds sit at its
  edges. With normalized data or your own markers, where the usual
  distance is not known, the groups must be at least 10-fold apart, well
  separated compared with their spread, and the higher group must have
  at least 10 times the male signal and the lower group 10 times the
  female signal.
- **Defaults**: the default thresholds sit where males and females
  usually meet with the built-in markers on raw counts. With normalized
  data or your own markers they do not apply, so a run that does not
  split into two groups is `"uncalibrated"`: set the thresholds by hand.
- **No female signal** (RNA, built-in markers on raw counts): a sample
  whose female marker genes are measured but read zero has a ratio of
  `male_signal + 1`, so a small Y signal would be enough for a male
  call. Such a sample is called M only when its male signal is above 10
  CPM, the cutoff used for data without female markers; otherwise it is
  ambiguous. Thresholds you set by hand are used as given.
- **Reported sex** never sets the thresholds. It is only compared with
  the calls (`sex_mismatch`), with a warning when fewer than 75% of the
  samples with a reported sex fall in the matching group.
- **Both sexes’ signal** (`mixed_signal`): a sample that carries both
  male and female marker signal, each at least a share of its usual
  level (RNA 10%, ATAC 25%), is flagged, with a warning. This is checked
  for human and mouse RNA and human ATAC, with the built-in markers on
  raw counts. It happens with samples pooled from more than one donor,
  ambient RNA or DNA from other samples, tumors, or sex-chromosome
  variants such as XXY. The call is not changed.

The thresholds used are in `parameters$male_threshold` and
`parameters$female_threshold`, the path taken is in
`parameters$threshold_method`, and `parameters$threshold_note` describes
them in full. With `verbose = TRUE`,
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
also prints how the thresholds were chosen.

# seq2sex

seq2sex predicts the sex of each sample from RNA-seq, ATAC-seq or WGS
data. A sample is whatever the data are grouped by, such as a donor or a
library.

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

seq2sex checks whether the reported sex of each sample matches the sex
predicted from its data. A mismatch can point to a sample swap or a
labeling error.

Input by modality:

- **RNA**: a Seurat, SingleCellExperiment or SummarizedExperiment object
  (including a DESeq2 `DESeqDataSet`), in memory or on disk with
  BPCells; a MarchR project; a gene x sample/cell matrix of raw counts;
  Cell Ranger output; count files from STAR, featureCounts, HTSeq, RSEM,
  Salmon or kallisto; or indexed BAM or CRAM files
- **ATAC**: fragment files, indexed BAM or CRAM files, a Signac object,
  an ArchR or MarchR project, BPCells fragments, or a peak or tile count
  matrix
- **WGS**: indexed BAM or CRAM files

![The inputs predictSex() accepts for RNA, ATAC and WGS
data](figures/input_overview.svg)

The main function is
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).
It measures male and female marker signal in each sample and calls sex
from their ratio.

The package includes a small example dataset for each modality:

- **RNA**: a Seurat object with 50 nuclei from each of 12 donors,
  downsampled from human dorsal striatum snRNA-seq ([Phan et al. (2024)
  Nat
  Commun](https://cellxgene.cziscience.com/collections/cec4ef8e-1e70-49a2-ae43-1e6bf1fd5978)).
  It keeps the marker genes plus one feature, `other-genes`, that holds
  the rest of each cell’s counts, so CPM values match the full data.
- **ATAC**: a pooled multi-donor snATAC-seq fragment file and cell
  metadata, downsampled from human renal cortex ([Wilson et al. (2022)
  Nat
  Commun](https://cellxgene.cziscience.com/collections/b3e2c6e3-9b05-4da9-8f42-da38a664b45b)).
- **WGS**: per-donor BAM files downsampled from the 1000 Genomes Project
  ([IGSR](https://www.internationalgenome.org/data-portal/sample)).

Reported and predicted sex agree in all three. The tutorial flips the
reported sex of one sample in each to show a mismatch.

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
#> 2027-01-02 12:36:05 : (Step 1/3) Checked inputs and resolved human RNA sex markers.
#> 2027-01-02 12:36:05 : (Step 2/3) Extracting marker signal from a single RNA input.
#> 2027-01-02 12:36:05 : (Step 3/3) Choosing thresholds and classifying.
#> 2027-01-02 12:36:05 : Thresholds (auto_detected): Thresholds auto-detected from the data: two groups, 6 sample(s) around ratio 0.00204 and 6 around ratio 112 (55,000-fold apart; usually 3,200-fold). The thresholds sit in the middle of the gap, with the middle 30% ambiguous: male if ratio > 2.46, female if ratio <= 0.093.
#> 2027-01-02 12:36:05 : Done in 0.0 s.
RNA_results$results
#> # A tibble: 12 × 18
#>    sample male_signal female_signal n_cells library_size marker_reads
#>    <chr>        <dbl>         <dbl>   <dbl>        <dbl>        <dbl>
#>  1 S1           0.230       658.         50       543660          717
#>  2 S2         127.            0          50       761214          772
#>  3 S3         126.            0          50       605732          609
#>  4 S4           0           468.         50       936239          877
#>  5 S5           0.272       555.         50       458806          510
#>  6 S6           0.307       670.         50       406902          546
#>  7 S7         136.            2.37       50       844123          923
#>  8 S8           0.473       486.         50       792951          774
#>  9 S9         152.            0.538      50       928560         1132
#> 10 S10          0           592.         50       667431          790
#> 11 S11        158.            1.42       50       703225          892
#> 12 S12        132.            0          50       666842          706
#> # ℹ 12 more variables: n_male_genes_present <dbl>,
#> #   n_female_genes_present <dbl>, n_total_genes_present <dbl>,
#> #   n_male_genes_measured <int>, n_female_genes_measured <int>,
#> #   evidence_ok <lgl>, absent_marker_class <chr>, ratio <dbl>,
#> #   predicted_sex <chr>, reported_sex <chr>, sex_mismatch <lgl>,
#> #   mixed_signal <lgl>
```

[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
returns a list with `results` (the table above), `parameters`
(thresholds and other settings), `time` (seconds per step) and
`marker_counts` (the count of each marker in each sample, with the
library size it is compared with; see
[`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).
With `donor_labels` it also holds `donors`. The plotting functions take
the whole list.

The input type is detected automatically. A plain count matrix works the
same way:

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
shows each sample’s male/female signal ratio, one row per reported sex,
with the thresholds as dashed lines. Points are colored by predicted sex
and mismatches are labeled. `plot_type = "histogram"` suits many
samples.

``` r

plotSexRatio(RNA_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-8-1.png)

``` r

plotSexRatio(RNA_results, plot_type = "histogram")
```

![](seq2sex_files/figure-html/unnamed-chunk-9-1.png)

[`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
plots male against female signal for each sample, with the thresholds as
dashed lines and the female, ambiguous and male zones shaded.

``` r

plotSexSignal(RNA_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-10-1.png)

[`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md)
shows the CPM of each marker gene per sample, so you can see which genes
drove a call. It works from the results alone, for RNA, ATAC and WGS.
Markers missing from the data are listed below the plot.

``` r

plotMarkers(RNA_results)
```

![](seq2sex_files/figure-html/unnamed-chunk-11-1.png)

To look at other genes than those used for the calls, give the RNA
object and your own markers:
`plotMarkers(RNA_results, object = sample_data, sample_labels = "sample", markers = my_markers)`,
with the same `sample_labels` as in
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).
`plot_type = "histogram"` draws a histogram per marker. `ggbeeswarm` and
`ggrepel`, if installed, improve point and label placement.

Which plot to use:
[`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
for the call of each sample against the thresholds,
[`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
for male against female signal, and
[`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md)
for the markers behind each call.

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
#> 2027-01-02 12:36:09 : (Step 1/3) Checked inputs and resolved human ATAC sex markers.
#> 2027-01-02 12:36:09 : (Step 2/3) Extracting marker signal from a single ATAC input.
#> 2027-01-02 12:36:09 : (Step 3/3) Choosing thresholds and classifying.
#> 2027-01-02 12:36:09 : Thresholds (auto_detected): Thresholds auto-detected from the data: two groups, 4 sample(s) around ratio 0.000136 and 4 around ratio 4.88 (36,000-fold apart; usually 6,300-fold). The thresholds sit in the middle of the gap, with the middle 30% ambiguous: male if ratio > 0.124, female if ratio <= 0.00535.
#> 2027-01-02 12:36:09 : Done in 0.2 s.
ATAC_results$results
#> # A tibble: 8 × 14
#>   sample male_signal female_signal marker_reads n_female_regions_detected
#>   <chr>        <dbl>         <dbl>        <dbl>                     <int>
#> 1 S8               0         12053        12053                        13
#> 2 S3               0         13551        13551                        13
#> 3 S2             927           143         1070                        12
#> 4 S1            1181           165         1346                        12
#> 5 S4             954           257         1211                        13
#> 6 S5               0          4466         4466                        13
#> 7 S6               0           455          455                        13
#> 8 S7             147            56          203                         8
#> # ℹ 9 more variables: n_male_regions_detected <int>,
#> #   n_total_regions_detected <int>, autosomal_reference_counts <dbl>,
#> #   evidence_ok <lgl>, ratio <dbl>, predicted_sex <chr>, reported_sex <chr>,
#> #   sex_mismatch <lgl>, mixed_signal <lgl>
```

This fragment file pools many donors, so `cell_metadata` splits it into
one pseudobulk per donor. `barcode_labels`, `sample_labels` and
`reported_sex` name `cell_metadata` columns or give one value per cell.
See
[`?extractATAC`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).

For one fragment file per sample, leave out `cell_metadata` and pass a
vector of files:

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
#> 2027-01-02 12:36:10 : (Step 1/3) Checked inputs and resolved human WGS sex markers.
#> 2027-01-02 12:36:10 : (Step 2/3) Extracting marker signal from a batch of 8 WGS files.
#> 2027-01-02 12:36:11 : (Step 3/3) Choosing thresholds and classifying.
#> 2027-01-02 12:36:11 : Thresholds (auto_detected): Thresholds auto-detected from the data: two groups, 4 sample(s) around ratio 0.0969 and 4 around ratio 0.874 (9-fold apart; usually 10-fold). The thresholds sit in the middle of the gap, with the middle 30% ambiguous: male if ratio > 0.405, female if ratio <= 0.209.
#> 2027-01-02 12:36:11 : Done in 0.2 s.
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

For WGS the pseudocount added before taking the ratio is 0 (1 for RNA
and ATAC), because real WGS data always has chrX reads. A WGS sample
with no chrX signal is labeled `insufficient_evidence`, since this
points to a bad file or the wrong genome build.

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

- **Thresholds**: set from the data when possible, otherwise from
  defaults. Give `male_threshold` and `female_threshold` together to set
  them by hand. `parameters$threshold_note` describes the thresholds
  used. See [How the thresholds are set](#how-the-thresholds-are-set).
- **Evidence for a call**: a sample needs enough reads in the male and
  female markers combined (`min_marker_reads_per_sample`, default 20
  counts for RNA, 50 fragments for ATAC, 500 reads for WGS). Samples
  with fewer are labeled `insufficient_evidence`. Each sample’s count is
  in the `marker_reads` column.
- **Mixed-sex samples**: `reported_sex = "mixed"` marks a sample pooled
  from donors of both sexes. Its expected call is `"ambiguous"`, and it
  is not used to set thresholds. See
  [`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  for other accepted spellings.
- **One marker class missing (RNA)**: if none of one sex’s marker genes
  are in the data, such as Y genes filtered out of an all-female
  dataset, that signal is set to zero with a warning. The call then uses
  the other sex’s markers with their own CPM cutoffs.
  `parameters$markers_used` and the `absent_marker_class` column record
  this. See
  [`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

### Markers and species

- **Custom markers**: `female_markers` and `male_markers` replace the
  shipped markers. See
  [`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md).
- **Shipped species**: the marker files and their formats are described
  in the `README.md` in
  `system.file("extdata", "markers", package = "seq2sex")`. For other
  species or builds, give your own markers.
  - **RNA**: human, mouse, chimp, macaque (any *Macaca*), marmoset, rat.
    All were checked on public single-cell data, chimp on only 2 + 2
    donors and rat on males only.
  - **ATAC**: human (hg38, hg19), mouse (mm10, mm39)
  - **WGS**: human, mouse
- **Marker symbol case**: gene symbols must match exactly (`Xist` for
  mouse and rat, `XIST` for the others). A case mismatch usually means
  the wrong `species`, and the message says so.

### RNA input

- **Count files and Cell Ranger output**: `input` can be one or more
  paths to pipeline output.
  - Cell Ranger: a `filtered_feature_bc_matrix` folder, its `outs`
    folder, or an `.h5` file. This is read as one sample unless
    `sample_labels` gives one value per barcode.
  - One file per sample: STAR `ReadsPerGene.out.tab`, HTSeq, RSEM
    `genes.results`, Salmon `quant.sf` or `quant.genes.sf`, kallisto
    `abundance.tsv`, or the Salmon/kallisto folder.
  - Several samples per file: featureCounts output, or a table with gene
    columns and one count column per sample (for example nf-core/rnaseq
    `salmon.merged.gene_counts.tsv`).

  Samples are named after their file or folder, and `sample_labels` can
  rename them. Salmon and kallisto transcript names must include the
  gene (GENCODE style), or use `quant.genes.sf`. See
  [`?extractRNA`](https://www.corceslab.com/seq2sex/reference/extractRNA.md).
- **Bulk or pre-made pseudobulk**: a `SummarizedExperiment` or
  `DESeqDataSet` is read from its `counts` assay, one sample per column,
  and `reported_sex` can name a `colData` column. For your own
  pseudobulk matrix, use `sample_labels = colnames(<matrix>)`. `n_cells`
  is `NA` for both.
- **Normalized input**: set `counts_type = "normalized"` for
  linear-scale values such as CPM or TPM. Undo any log first, for
  example with [`expm1()`](https://rdrr.io/r/base/Log.html). The default
  thresholds do not apply, so calls are `"uncalibrated"` unless
  thresholds come from the data or by hand. Non-integer counts, such as
  Salmon counts, are still raw.
- **BAM files**:
  `predictSex(input = c("s1.bam", "s2.bam"), modality = "RNA", species = "human", genome_build = "hg38")`
  counts reads on each marker gene with `samtools`, one sample per file.
  Files must be indexed and aligned to `genome_build` (shipped builds
  are listed in the markers `README.md`). For other builds, give markers
  as data frames with `chrom`, `start` and `end`. Split multi-donor
  files by donor first. See
  [`?extractRNABam`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md).

### ATAC input

- **BAM files**:
  `predictSex(input = c("s1.bam", "s2.bam"), modality = "ATAC", genome_build = "hg38")`
  counts read pairs in the marker regions with `samtools`. Each file is
  one sample. For a multi-donor file, use its fragment file with
  `cell_metadata`.
- **Signac or ArchR**:
  `predictSex(input = signac_object, modality = "ATAC", genome_build = "hg38", sample_labels = "donor", reported_sex = "sex")`
  reads the object’s fragment or Arrow files and pseudobulks by a cell
  metadata column. Without `sample_labels`, each fragment file (Signac)
  or `Sample` (ArchR) is one sample. The files must still be at the
  paths stored in the object. See
  [`?extractATACObject`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md).
- **MarchR and BPCells**:
  `predictSex(input = marchr_project, modality = "ATAC", genome_build = "hg38", sample_labels = "donor", reported_sex = "sex")`
  reads each dataset’s fragments, or its RNA counts with
  `modality = "RNA"` (`use_assay`). Without `sample_labels`, each
  dataset is one sample. BPCells fragments take one sample label per
  cell, in `BPCells::cellNames()` order.
- **Peak or tile matrices**:
  `predictSex(input = "sample1/outs/filtered_peak_bc_matrix.h5", modality = "ATAC", genome_build = "hg38")`
  sums the peaks or tiles that overlap each marker region. The matrix
  must hold raw counts on `genome_build`. Its signal is on a different
  scale from fragment counts, so thresholds are best set from the data,
  and a warning is given when defaults are used. See
  [`?extractATACMatrix`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md).

### Combining signal and plotting

- **Signal-table input**: `input` can be a data frame with `sample`,
  `male_signal` and `female_signal` (optional `evidence_ok` and
  `reported_sex`). Use it to classify several
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  runs together under one set of thresholds. The result then has no
  `marker_counts`, so
  [`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md)
  cannot draw it; giving
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  the files as a vector keeps them.
- **Plot styling**:
  [`seq2sexTheme()`](https://www.corceslab.com/seq2sex/reference/seq2sexTheme.md)
  and
  [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md)
  style your own plots to match.

### How the thresholds are set

Each sample’s ratio is male signal / female signal, with the pseudocount
added. It is called M above `male_threshold`, F at or below
`female_threshold`, and ambiguous in between.
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
picks the thresholds as below. Samples reported as `"mixed"` or with too
little signal are not used.

![How samples are called from the sex ratio thresholds, and how
predictSex() chooses the thresholds](figures/threshold_flowchart.svg)

- **Auto-detection**: the samples must split into two groups of at least
  2, one on each side of the defaults. With the built-in markers the
  groups must be about 300-fold apart for RNA, 500-fold for ATAC and
  5-fold for WGS. With normalized data or custom markers they must be at
  least 10-fold apart and well separated.
- **No female signal** (RNA, built-in markers, raw counts): a sample
  whose female markers read zero is called M only above 10 CPM male
  signal. Otherwise it is ambiguous. Thresholds set by hand are used as
  given.
- **Almost no signal**: a sample whose male and female signal are both
  below the pseudocount (1 by default for RNA and ATAC) is ambiguous,
  since its ratio is then set mainly by the pseudocount. Thresholds set
  by hand are used as given.
- **Reported sex** never moves the thresholds. A warning is given when
  fewer than 75% of samples with a reported sex fall in the matching
  group.
- **Both sexes’ signal**: a sample with clear male and female signal
  gets `mixed_signal = TRUE` and a warning, but its call is not changed.
  Causes include pooled donors, ambient RNA or DNA, and XXY. See
  [`?predictSex`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

`parameters` holds `male_threshold`, `female_threshold` and
`threshold_method`. `verbose = TRUE` prints how the thresholds were
chosen.

# Extract RNA signal

Pseudobulks RNA-seq counts by sample and returns the male- and
female-associated marker signal (CPM) of each sample. Most users call it
through
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Usage

``` r
extractRNA(
  object,
  markers,
  sample_labels = NULL,
  reported_sex = NULL,
  use_assay = NULL,
  use_layer = NULL,
  min_marker_reads_per_sample = 20
)
```

## Arguments

- object:

  raw counts, as one of:

  - a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment` object
    (including a `DESeqDataSet`), in memory or on disk (BPCells);

  - a MarchR project (genes matched by symbol);

  - a gene x cell/sample matrix (`matrix`, `dgCMatrix` or BPCells
    `IterableMatrix`);

  - a path to Cell Ranger output (matrix folder, `outs` folder or
    `.h5`), a count file from STAR, featureCounts, HTSeq, RSEM, Salmon
    or kallisto, or a gene x sample count table (e.g. nf-core/rnaseq
    `salmon.merged.gene_counts.tsv`).

- markers:

  a markers tibble from `getSexMarkers(modality = "RNA", ...)`.

- sample_labels:

  which sample each column belongs to: a metadata column name, or a
  vector of length `ncol(object)`. Columns labeled `NA` are dropped,
  with a message. Required for cell-level data. Defaults:
  `colnames(object)` for a bulk `SummarizedExperiment`, one sample per
  dataset for a MarchR project, and the file or folder name (or the
  column names of a multi-sample table) for a path. For a path, one
  value renames the sample, and for Cell Ranger output one value per
  barcode splits it into samples.

- reported_sex:

  optional reported sex: a metadata column name or one value per cell
  (combined per sample as in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)),
  or one value per sample (named by sample, or in the order the samples
  first appear). Added as a `reported_sex` column.

- use_assay:

  the assay to read. Default `NULL`: the active assay (Seurat),
  `"GeneExpressionMatrix"` (MarchR) or `"counts"`. If there is no
  `"counts"` assay it stops and lists the assays, so normalized values
  are never read by mistake.

- use_layer:

  `Seurat` only: the layer to read. Default `NULL`: `"counts"`. Split
  layers (`counts.1`, `counts.2`, ...) are read together.

- min_marker_reads_per_sample:

  minimum counts on the marker genes (both classes together) for
  `evidence_ok = TRUE`. Default 20. Not applied when a whole marker
  class is absent.

## Value

a tibble with one row per sample: `sample`, `male_signal` and
`female_signal` (mean CPM over the class's marker genes in the data, 0
for an absent class), `n_cells` (`NA` for bulk), `library_size` (total
counts), `marker_reads` (counts on all marker genes),
`n_male_genes_present`, `n_female_genes_present`,
`n_total_genes_present` (marker genes with nonzero counts),
`n_male_genes_measured`, `n_female_genes_measured` (marker genes in the
data), `evidence_ok` and `absent_marker_class` (`NA`, `"male"` or
`"female"`). The counts behind the signal, one row per sample and
marker, are attached as the attribute `marker_counts` (see
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

## Details

**Bulk and single-cell input.** For a bulk matrix, use
`sample_labels = colnames(object)`. For cells, give one label per cell
(e.g. donor ID). If every sample is one column, columns are treated as
samples and `n_cells` is `NA`. A pseudobulk matrix can hold just the
marker genes plus one row with the rest of each column's counts (e.g.
`"other-genes"`), which keeps the CPM exact.

**Absent marker class.** If no marker of one class is in the data (e.g.
no Y genes in an all-female dataset), that signal is set to 0 with a
warning and
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
calls sex from the other class. This is valid if the genes are
unexpressed or missing from the species' gene models, but the calls will
be wrong if a symbol or species mismatch or feature filtering removed
them. One gene is enough for a class to count as present. If both
classes are absent, it stops.

**Zero counts.** It stops if every marker gene has zero counts in every
sample. It warns if one class is all zero across two or more samples,
which is expected in a single-sex cohort but can also mean the genes
were removed.

**Files.** Cell Ranger output is one sample (gene expression features
only) and `.h5` needs the `hdf5r` package. A count file gives one sample
per count column. For STAR, the strand column with the most reads is
used. Salmon and kallisto transcript names must carry the gene symbol
(GENCODE-style, e.g. `ENST...|ENSG...|...|XIST|...`), or use Salmon's
`quant.genes.sf`. For BAM or CRAM files, use
[`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md).

## Examples

``` r
data(sample_data)
markers <- getSexMarkers(species = "human", modality = "RNA")
extractRNA(sample_data, markers, sample_labels = "sample")
#> Loading required namespace: SeuratObject
#> # A tibble: 12 × 13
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
#> # ℹ 7 more variables: n_male_genes_present <dbl>, n_female_genes_present <dbl>,
#> #   n_total_genes_present <dbl>, n_male_genes_measured <int>,
#> #   n_female_genes_measured <int>, evidence_ok <lgl>, absent_marker_class <chr>
```

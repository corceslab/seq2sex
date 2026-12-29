# Extract RNA signal

Pseudobulks an RNA-seq or single-cell/single-nucleus RNA-seq object by
sample and returns the male- and female-associated marker signal (in
CPM) of each sample.

## Usage

``` r
extractRNA(
  object,
  markers,
  sample_labels = NULL,
  use_assay = NULL,
  use_layer = NULL,
  min_marker_reads_per_sample = 20
)
```

## Arguments

- object:

  the raw counts, as one of:

  - a `Seurat`, `SingleCellExperiment` or `SummarizedExperiment` object
    (including a DESeq2 `DESeqDataSet`), with counts in memory or on
    disk with BPCells;

  - a MarchR project: the RNA counts of each dataset (`use_assay`,
    default `"GeneExpressionMatrix"`), with genes matched by symbol
    through the project's gene annotation;

  - a plain feature (gene) x cell/sample matrix (base `matrix`,
    `dgCMatrix` or BPCells `IterableMatrix`);

  - the path to a file or folder: a Cell Ranger matrix folder
    (`filtered_feature_bc_matrix`, or the `outs` folder holding it) or
    `.h5` file, read as one sample; or a count file from STAR
    (`ReadsPerGene.out.tab`), featureCounts, HTSeq, RSEM
    (`genes.results`), Salmon (`quant.sf`, `quant.genes.sf`) or kallisto
    (`abundance.tsv`), or a table with gene columns and one count column
    per sample (e.g. nf-core/rnaseq `salmon.merged.gene_counts.tsv`).
    See Details.

- markers:

  a markers tibble from `getSexMarkers(assay = "RNA", ...)`.

- sample_labels:

  which sample each column belongs to. For
  `Seurat`/`SingleCellExperiment`/`SummarizedExperiment`: a metadata
  column name, or a vector of length `ncol(object)`. For a plain matrix:
  a vector of length `ncol(object)` (for a matrix that already has one
  column per sample, `colnames(object)`). Required for cell-level data.
  For a `SummarizedExperiment` that is not a `SingleCellExperiment`
  (bulk data), it defaults to `colnames(object)`. For a MarchR project:
  a cell metadata column name; default: one sample per dataset. For a
  path: optional; by default the sample name comes from the file or
  folder name (the column names for a table with several samples). One
  value renames a single sample; for a Cell Ranger folder or file, a
  vector with one value per cell barcode splits it into samples. Columns
  (cells) whose label is `NA` are left out, with a message giving their
  number.

- use_assay:

  for `Seurat`/`SingleCellExperiment`/`SummarizedExperiment`: the assay
  to read counts from. Default `NULL` uses the active assay (Seurat) or
  the `"counts"` assay (it stops if there is none, listing the assays,
  so that normalized values are never read by mistake).

- use_layer:

  for `Seurat` only: the layer (formerly "slot") to read counts from.
  Default `NULL` uses `"counts"`. Counts split over several layers
  (`counts.1`, `counts.2`, ..., e.g. after
  [`split()`](https://rdrr.io/r/base/split.html)) are read together.

- min_marker_reads_per_sample:

  minimum number of counts on the marker genes (male and female
  together) for a sample to be called; below it the sample has
  `evidence_ok = FALSE`. Default 20. Not applied when a whole marker
  class is absent (see Details).

## Value

a tibble with one row per sample: `sample`, `male_signal` and
`female_signal` (mean CPM over the marker genes of that class present as
features; 0 for an absent class), `n_cells` (`NA` for bulk input),
`library_size` (total counts), `marker_reads` (counts on the marker
genes, male and female together), `n_male_genes_present`,
`n_female_genes_present`, `n_total_genes_present` (marker genes with
nonzero counts), `n_male_genes_measured`, `n_female_genes_measured`
(marker genes present as features), `evidence_ok` (`marker_reads` at
least `min_marker_reads_per_sample`) and `absent_marker_class` (`NA`, or
`"male"`/`"female"` if no marker of that class is a feature of `object`;
see Details).

## Details

**Bulk and single-cell input.** There is one code path for both. For a
bulk matrix, pass `sample_labels = colnames(object)` so each sample is
one column. For a cell matrix, pass one label per cell (e.g. donor ID)
to pseudobulk.

**Cells.** `n_cells` is the number of columns pooled into each sample:
cells for single-cell input, `NA` for bulk input. It is reported but
does not decide whether a sample is called: the marker counts do. When
every sample is a single column, the columns are taken to be samples
already rather than cells, and `n_cells` is `NA` (with a message). This
is the case for a matrix whose columns are pseudobulks built outside
seq2sex (e.g. streamed from a file too large to load), given with
`sample_labels = colnames(object)`; it may hold only the marker genes
plus one row with the rest of each column's counts (e.g. `"__other__"`),
which keeps the CPM exact.

**Single marker class.** If *no* marker of one class is a feature of
`object` (e.g. no Y-linked genes in an all-female dataset), that class's
signal is set to 0 with a warning, instead of an error.
[`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)
then calls sex from the other class alone (see its `male_threshold`).
This is valid when the genes are truly unexpressed (a single-sex dataset
whose zero-count genes were dropped) or missing from the species' gene
models. If they are missing because of a gene symbol or species
mismatch, or feature filtering, the calls will be wrong. If *both*
classes are absent, it stops. One marker gene is enough for a class to
count as present; when only one of several male genes is present, a
warning says that the male signal rests on that one gene. With one class
absent, `min_marker_reads_per_sample` is not applied (a sample of the
absent sex has almost no marker counts);
[`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)
checks depth instead.

**Files.** A Cell Ranger folder or `.h5` file is read as one sample
(gene expression features only; rows named by gene symbol). A count file
is read as bulk data, one sample per count column. STAR files give three
count columns (unstranded and each strand); the one with the most reads
is used. Salmon and kallisto count transcripts: their names must carry
the gene (GENCODE-style names, e.g. `ENST...|ENSG...|...|XIST|...`), or
use Salmon's `quant.genes.sf`. Reading an `.h5` file needs the `hdf5r`
package. For an aligned BAM or CRAM file, use
[`extractRNABam()`](https://corceslab.github.io/seq2sex/reference/extractRNABam.md).

**Zero counts.** If every marker gene present has zero counts in every
sample, it stops. If all markers of one class are zero in every sample
(with at least two samples), it warns: expected in a single-sex cohort,
but also a sign that the genes were removed from the data.

## Examples

``` r
data(sample_data)
markers <- getSexMarkers(species = "human", assay = "RNA")
extractRNA(sample_data, markers, sample_labels = "sample")
#> Loading required namespace: SeuratObject
#> # A tibble: 12 × 13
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
#> # ℹ 7 more variables: n_male_genes_present <dbl>, n_female_genes_present <dbl>,
#> #   n_total_genes_present <dbl>, n_male_genes_measured <int>,
#> #   n_female_genes_measured <int>, evidence_ok <lgl>, absent_marker_class <chr>
```

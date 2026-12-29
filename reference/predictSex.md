# Predict sex from sequencing data

Loads the marker reference for a species and modality, extracts male-
and female-associated signal, and classifies each sample as `"M"`,
`"F"`, `"ambiguous"` or `"insufficient_evidence"`. `input` can be a
vector of file paths, which are processed as a batch and classified
together.

## Usage

``` r
predictSex(
  input,
  modality = c("ATAC", "WGS", "RNA"),
  species = c("human", "mouse", "chimp", "macaque", "marmoset", "rat"),
  genome_build = NULL,
  female_markers = NULL,
  male_markers = NULL,
  male_threshold = NULL,
  female_threshold = NULL,
  pseudocount = NULL,
  reported_sex = NULL,
  sample_labels = NULL,
  donor_labels = NULL,
  barcode_labels = NULL,
  cell_metadata = NULL,
  min_marker_reads_per_sample = NULL,
  use_assay = NULL,
  use_layer = NULL,
  counts_type = c("raw", "normalized"),
  n_cores = 1,
  verbose = TRUE
)
```

## Arguments

- input:

  the data to classify. For `modality = "ATAC"`: path to a fragment
  file, or a vector of paths (batch mode). For `"WGS"`: path to an
  indexed BAM/CRAM, or a vector of paths. For `"RNA"`: one Seurat,
  SingleCellExperiment, SummarizedExperiment (e.g. a DESeq2
  `DESeqDataSet`), MarchR project or plain matrix object (counts held in
  memory or on disk with BPCells; one object can hold many samples; see
  `sample_labels`); a path, or vector of paths, to Cell Ranger output or
  count files from STAR, featureCounts, HTSeq, RSEM, Salmon or kallisto
  (see
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md));
  or a path, or vector of paths, to indexed RNA-seq BAM/CRAM files, one
  sample per file (needs `genome_build`; see
  [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)).
  An ATAC `input` can also be an indexed BAM/CRAM file (see
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)),
  a Signac object, an ArchR or MarchR project, or BPCells fragments (see
  [`extractATACObject()`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md)),
  or a peak or tile count matrix: a file (Cell Ranger ATAC folder or
  `.h5`, `.mtx`, `.h5ad`, a table with one region per row) or a matrix,
  `SummarizedExperiment` or Seurat object without fragment files (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)).
  For any modality, `input` can instead be a **signal table**: a data
  frame with columns `sample`, `male_signal` and `female_signal`, such
  as the row-bound output of several
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md),
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
  [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)
  or
  [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md)
  calls. See "Signal-table input" below.

- modality:

  one of `"ATAC"`, `"WGS"`, `"RNA"`.

- species:

  one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any *Macaca*; the
  gene symbols are shared), `"marmoset"`, `"rat"`. Only human and mouse
  ship markers for every modality (RNA; ATAC for hg38, hg19, mm10 and
  mm39; WGS). The other species ship RNA markers only: human or mouse
  marker genes, checked on public data from each species. The shipped
  files are in `system.file("extdata", "markers", package = "seq2sex")`.
  ATAC or WGS for one of the other species needs both `female_markers`
  and `male_markers`; without them it stops with an error that names the
  missing file. To use other genes, regions, species or genome builds,
  give both `female_markers` and `male_markers` (for a species not
  listed, pick the closest listed one; it only names the shipped
  markers). Gene symbols are matched exactly, so `"Xist"` (mouse, rat)
  does not match `"XIST"`. When a marker is missing but present with
  different letter case, the error or warning says so, because that
  usually means the wrong species was chosen.

- genome_build:

  required for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`, `"mm39"`) and for
  RNA BAM files (e.g. `"hg38"`, `"hg19"`, `"mm10"`, `"mm39"`,
  `"panTro6"`, `"rheMac10"`, `"calJac4"`, `"rn7"`, `"rn6"`; see
  [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md)),
  unless both `female_markers` and `male_markers` are given (for RNA BAM
  files: as data frames); not used for other RNA input or `"WGS"`.

- female_markers, male_markers:

  optional replacements for the shipped markers from
  [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md).
  The form depends on `modality`:

  - `"RNA"`: a character vector of gene symbols. For BAM files, the
    symbols must be among the shipped genes for `genome_build`; other
    genes are given as a data frame with `chrom`, `start` and `end`
    columns (BED coordinates) and optionally `gene`.

  - `"WGS"`: a character vector of chromosome names (e.g. `"chrX"`).

  - `"ATAC"`: a data frame with `chrom`, `start` and `end` columns.

  With both given, no shipped markers are needed, so they work for any
  species and genome build (except RNA BAM files with genes given by
  name, which take their coordinates from the shipped genes). If only
  one of the two is given, the shipped markers are kept for the other
  class, so that species and build must have shipped markers. A marker
  may not appear in both. With your own markers the default thresholds
  do not apply (see `male_threshold`), and for ATAC no
  `autosomal_reference_counts` is measured, so there is no call from
  chrX alone (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)).

- male_threshold, female_threshold:

  the classification thresholds. Each sample gets
  `ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`
  and is called `"M"` if `ratio > male_threshold`, `"F"` if
  `ratio <= female_threshold`, and `"ambiguous"` in between. Give both
  as numbers to set them by hand (`threshold_method` `"manual"`), or
  leave both `NULL` (default) or `"auto"` to choose them automatically.
  Setting only one of the two is an error, because they are chosen as a
  pair. Automatic thresholds use only samples with enough evidence
  (samples reported `"mixed"` are left out, then classified), and are
  chosen in this order:

  - **From the data** (`"auto_detected"`). The samples, with or without
    a reported sex, are split into a low and a high group on
    `log10(ratio)`. They count as a male and a female group when each
    has at least 2 samples and they are clearly apart, with one group on
    each side of the default thresholds. How far apart is measured on
    the log scale: at least 70% of the usual male-female distance with
    the built-in markers. For RNA, males and females are usually about
    3,000-fold apart, so the groups need about 300-fold; ATAC about
    6,000-fold, so about 500-fold; WGS about 10-fold, so about 5-fold.
    With normalized data or your own markers, where the usual distance
    is unknown, the groups must be at least 10x apart, well separated
    relative to their spread, and the high group must have at least 10x
    more male signal and the low group at least 10x more female signal.
    The thresholds then sit in the middle of the gap between the two
    groups' centers (medians), and the middle 30% of the gap is
    `"ambiguous"`.

  - **Defaults** (`"default"`), for the built-in markers on raw counts:
    RNA male \> 2, female \<= 0.1; ATAC male \> 0.5, female \<= 0.1; WGS
    male \> 0.5, female \<= 0.2. They sit where males and females
    usually meet with these markers. For RNA, samples with little signal
    of either sex can reach a ratio just above 1 whatever their sex, so
    a ratio between 0.1 and 2 is `"ambiguous"`. For RNA with the
    built-in markers on raw counts (default or auto-detected
    thresholds), a sample whose female marker genes are measured but
    read zero is called `"M"` only when its `male_signal` is above 10
    CPM, the cutoff used when the female markers are absent; otherwise
    it is `"ambiguous"`. With no female signal the ratio is
    `male_signal + 1`, so the ratio alone would call it male from about
    1 CPM of male signal, a level female samples can reach.
    `parameters$threshold_note` says how many samples this changed.

  - **None** (`"uncalibrated"`). With normalized data (see
    `counts_type`) or your own markers, the defaults do not apply; if
    the samples do not split into two groups either, `ratio` is kept but
    `predicted_sex` is `"uncalibrated"`, with a warning. Set the
    thresholds by hand to call them.

  The reported sex never sets the thresholds: it only checks the calls
  (`sex_mismatch`), with a warning when fewer than 75% of the samples
  with a reported sex fall in the matching group.

  What the call rests on is recorded in `parameters$markers_used`:

  - `"both"`: the ratio of the male to the female markers.

  - `"male_only"` or `"female_only"`, RNA: a single marker class. One
    marker class is absent from the data, so the call rests on the class
    that is present. Default cutoffs: with the female markers absent,
    `"M"` if `male_signal` \> 10 CPM and `"F"` if \<= 1 CPM; with the
    male markers absent, `"F"` if `female_signal` \>= 20 CPM and `"M"`
    if \< 2 CPM. A call that rests on the absence of signal (`"F"`
    without female markers, `"M"` without male markers) also needs
    enough depth: at the calling level the measured marker genes must
    expect at least 10 reads, otherwise the sample is
    `"insufficient_evidence"`. This depth check replaces
    `min_marker_reads_per_sample`, which a sample of the absent sex
    cannot pass (it has almost no marker reads). Samples with and
    without a marker class (e.g. files aligned to different gene models)
    cannot share thresholds: run them in separate calls.

  - `"female_only"`, ATAC peak matrix without chrY (human and mouse; see
    [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)):
    sex is called from `female_signal`, the female-region count per
    million counts on the reference chromosome (human chr21, mouse
    chr19). Females score about 20-30x higher than males. Default
    cutoffs: human `"M"` below 1,500 and `"F"` from 5,500, mouse `"M"`
    below 200 and `"F"` from 1,000. Thresholds cannot be set by hand
    here, and matrices with and without chrY cannot be run in one batch.
    Calls from chrX alone are less certain than calls with chrY: tissues
    that hold cells of both sexes (e.g. placenta, which holds maternal
    cells) can make a male look female.

  Single-marker-class cutoffs are written as ratio thresholds, so
  `ratio` and the plots stay consistent. The values used are in
  `parameters$male_threshold` and `parameters$female_threshold`, and
  `parameters$threshold_note` describes them in full: what the call
  rests on, how the thresholds were chosen (and, for the defaults, why
  they were not set from the data) and the cutoffs on the scale of the
  call. When most samples are ambiguous with the default thresholds, a
  warning says so.

- pseudocount:

  added to both signals before taking the ratio, so that the ratio stays
  defined and stable when one signal is low or zero. Default `NULL`
  means 1 for `"RNA"` and `"ATAC"` and 0 for `"WGS"`; the value used is
  recorded in `parameters$pseudocount`. WGS uses 0 because chrX coverage
  should never be zero; a WGS sample with zero chrX signal is labeled
  `"insufficient_evidence"` instead. If a marker class is absent and
  `pseudocount` is 0, 1 is used for classification, with a warning. A
  pseudocount that is large compared with the signal pulls every ratio
  toward 1, so check it against your signal values.
  ([`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  called directly defaults to 1.)

- reported_sex:

  optional known sex, used to check the predicted sex (it never sets the
  thresholds). Adds `reported_sex` and `sex_mismatch` columns to the
  results. Values are read by their first letter, ignoring case, so
  `"M"`/`"F"` and `"male"`/`"female"` both work. A **mixed** value marks
  a sample known to hold cells of both sexes, such as a pool of male and
  female donors: `"mixed"`, `"mix"`, `"both"`, `"ambiguous"`,
  `"pooled mixed"`, `"mixed sex"`, `"mixed sexes"`, `"M/F"`, `"F/M"`,
  `"M+F"`, `"F+M"`, `"M&F"`, `"male and female"`, `"female and male"`,
  `"males and females"`, `"male/female"`, `"male + female"` and
  `"male & female"` (ignoring case, with or without spaces around `/`,
  `+` and `&`). Note that `"ambiguous"` counts as mixed, not as missing.
  A mixed sample is left out when the thresholds are set from the data,
  its expected call is `"ambiguous"`, and an `"M"` or `"F"` call on it
  is a mismatch. Any other value (e.g. `"unknown"`) is treated as
  missing. Default `NULL` skips the check. Accepted forms:

  - A **named vector**, matched to the `sample` column by name. Works
    for every input, including a vector of files.

  - `"RNA"` only: a **metadata column name** on a Seurat,
    SingleCellExperiment or MarchR `input`. Values are read per cell and
    reduced to one per sample with `sample_labels`.

  - `"RNA"` only: an **unnamed vector with one value per cell** of
    `input`.

  - A vector of files: an **unnamed vector the same length as `input`**,
    one value per file (matched by position). It is used for files that
    give one sample; for a file that gives several (e.g. a count table
    with several samples) give a named vector instead.

  - `"ATAC"`/`"WGS"`: a single value for a single file.

  - `"ATAC"` **with `cell_metadata` or `barcode_labels`**: a column name
    in `cell_metadata`, or a vector with one value per cell (the same
    length as `barcode_labels` or `cell_metadata`).

  - `"ATAC"` **Signac object, ArchR or MarchR project, or BPCells
    fragments**: a cell metadata column name (not for BPCells
    fragments), a vector with one value per cell (not for MarchR), or a
    vector named by sample.

- sample_labels:

  how samples are named or grouped:

  - `"RNA"` object: passed to
    [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md);
    a metadata column name, or a vector assigning each column (cell) to
    a sample. For a bulk `SummarizedExperiment`, it defaults to the
    column names. For a MarchR project: a cell metadata column name;
    default: one sample per dataset.

  - `"RNA"` files: optional; replaces the sample name taken from each
    file or folder name, as for ATAC/WGS files below. For a single Cell
    Ranger folder or file, a vector with one value per cell barcode
    splits it into samples.

  - `"ATAC"`/`"WGS"` **without** `cell_metadata`/`barcode_labels`:
    replaces the sample name taken from each file name. A single value
    for a single file, or a vector the same length as `input` (same
    order) in batch mode. The names of files that give one sample each
    must be unique; this is checked before any file is read. A count
    matrix file that gives several samples keeps their names.

  - `"ATAC"` **with `cell_metadata` or `barcode_labels`**: a column name
    in `cell_metadata`, or a vector with one value per cell (the same
    length as `barcode_labels` when `cell_metadata` is not given).

  - `"ATAC"` **Signac object, ArchR or MarchR project, or BPCells
    fragments**: a cell metadata column name (Signac, ArchR, MarchR), or
    a vector with one value per cell (Signac, ArchR, BPCells fragments,
    in the order of `BPCells::cellNames()`). Default: one sample per
    fragment file (Signac), the `Sample` column (ArchR), one per dataset
    (MarchR), or all cells together (BPCells fragments).

- donor_labels:

  optional donor of each sample, to check whether the calls of one
  donor's samples agree. Only useful when some donors have more than one
  sample (for example several libraries, runs or tissues per donor);
  each sample is still called on its own. Adds a `donor` column to the
  results and a `donors` table to the output (see Value), and warns when
  a donor has samples called both `"M"` and `"F"`, which can mean
  mislabeled samples or samples that mix cells of several donors. Each
  sample must come from a single donor. Accepted forms:

  - A **named vector**, names = sample names, values = donors. Works for
    every input.

  - A **column name** of a signal-table input, of `cell_metadata`, or of
    the cell metadata of a Seurat or SingleCellExperiment `input` (with
    `sample_labels` also a column or one value per cell).

  - A **vector with one value per cell**, in the same cases.

  - `"ATAC"`/`"WGS"` batch mode: an **unnamed vector the same length as
    `input`**, one donor per file (matched by position).

  Default `NULL` skips the check.

- barcode_labels:

  `"ATAC"` only, for a **pooled, multi-donor** fragment file whose
  fragments are split into one pseudobulk per sample. Either a column
  name in `cell_metadata`, or a vector with one value per cell that
  matches the fragment file's barcode column exactly. Leave `NULL`
  (default) for a single-donor file, a batch of files or any other
  modality.

- cell_metadata:

  `"ATAC"` only. Optional data frame with one row per cell, for a
  **pooled, multi-donor** fragment file; its fragments are split into
  one pseudobulk per sample. Not needed if `barcode_labels` and
  `sample_labels` are given as vectors. Default `NULL`.

- min_marker_reads_per_sample:

  minimum number of reads in the sex markers, male and female together,
  for a sample to be called; below it the sample is
  `"insufficient_evidence"`. For ATAC these are fragments in the marker
  regions, for RNA counts on the marker genes, for WGS mapped reads on
  chrX and chrY. `NULL` (default) uses 50 for ATAC, 20 for RNA and 500
  for WGS: with fewer, chance alone makes many calls ambiguous. Each
  sample's count is in the `marker_reads` column. Not applied to
  normalized data, to an ATAC peak matrix without chrY (which needs
  50,000 counts on the reference chromosome instead, see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)),
  or to RNA with a single marker class (see `male_threshold`).

- use_assay:

  for a Seurat, SingleCellExperiment or SummarizedExperiment `input`:
  the assay to read counts from. Default `NULL` uses the active assay
  (Seurat) or `"counts"`. For a MarchR project (`"RNA"`): the RNA count
  matrix, default `"GeneExpressionMatrix"`. For `"ATAC"`: the Signac
  `ChromatinAssay`, or the MarchR fragments, to read; for a peak or tile
  matrix, the assay of a Seurat object or `SummarizedExperiment`, or the
  layer of an `.h5ad` file (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)).
  Not used for fragment, BAM or CRAM files.

- use_layer:

  `"RNA"` only, for a Seurat `input`: the layer (formerly "slot") to
  read counts from. Default `NULL` uses `"counts"`.

- counts_type:

  what the values of an RNA `input` (or a signal table) are: `"raw"`
  (default), read counts, including non-integer counts such as Salmon or
  UMI-corrected counts; or `"normalized"`, values on a linear normalized
  scale such as CPM, TPM or size-factor normalized counts. Log values
  must first be transformed back to a linear scale (e.g. with
  [`expm1()`](https://rdrr.io/r/base/Log.html)); seq2sex does not undo
  the log. The CPM ratio is largely independent of scale, but the
  default thresholds were set on counts. For `"normalized"` the
  thresholds must therefore come from the data (two clearly separate
  groups) or be given by hand. Otherwise `ratio` is kept but
  `predicted_sex` becomes `"uncalibrated"` (with a warning) and
  `parameters$threshold_method` is `"uncalibrated"`. Normalized values
  are not read counts, so `min_marker_reads_per_sample` is not applied
  to them. Only RNA count input (an object, a matrix or count files) can
  be normalized: for ATAC, WGS and BAM input, `"normalized"` gives a
  warning and is ignored. Recorded in `parameters$counts_type`.

- n_cores:

  batch mode only (a vector of files): number of cores for
  `pbmcapply::pbmclapply()`. Default 1 (serial).

- verbose:

  logical; print progress and information messages, including how
  automatic thresholds were chosen and their values. Warnings are always
  given. Default `TRUE`.

## Value

a list with `results`, `parameters`, `time` and, with `donor_labels`,
`donors`:

- results:

  a tibble with one row per sample: the extractor's columns (see
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md),
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
  [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md)),
  plus `ratio`, `predicted_sex` and, if `reported_sex` was given,
  `reported_sex` and `sex_mismatch`. `predicted_sex` is `"M"`, `"F"`,
  `"ambiguous"`, `"insufficient_evidence"` or, without thresholds (see
  `male_threshold`), `"uncalibrated"`. `sex_mismatch` is `TRUE` when
  `predicted_sex` (including `"ambiguous"`) differs from the reported
  sex, and `NA` when there is no reported sex or the call is
  `"insufficient_evidence"` or `"uncalibrated"`. `mixed_signal` is
  `TRUE` when a sample carries both male and female marker signal, each
  at least a share of its usual level in males and in females (RNA 10%,
  ATAC 25%), so it holds signal of both sexes: e.g. a sample pooled from
  more than one donor, ambient RNA or DNA from other samples, a tumor,
  or a sex-chromosome variant such as XXY. The call is not changed, and
  a warning names the flagged samples. It is given for human and mouse
  RNA and human ATAC (ATAC needs `autosomal_reference_counts`, see
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md))
  with the built-in markers on raw counts and both marker classes
  present, and not when the input's own male or female levels sit more
  than 10x above the usual ones (e.g. an object that holds only the
  marker genes). It is `NA` for samples without enough evidence. In
  batch mode, a file that fails to extract gets a row with `NA` signal
  and call and the error message in an `error` column.

- parameters:

  a list of the values used: `modality`, `species`, `genome_build`,
  `pseudocount`, `counts_type`, `min_marker_reads_per_sample` (`NA` for
  a signal table, 0 for normalized data), `male_threshold`,
  `female_threshold`, `threshold_method` (`"manual"`, `"auto_detected"`,
  `"default"` or `"uncalibrated"`), `markers_used` (`"both"`,
  `"male_only"` or `"female_only"`) and `threshold_note` (see
  `male_threshold` and `counts_type`).

- donors:

  only with `donor_labels`: one row per donor, with `n_samples`, the
  number of samples called `"M"` (`n_M`), `"F"` (`n_F`) and
  `"ambiguous"` (`n_ambiguous`), and not called (`n_not_called`:
  `"insufficient_evidence"`, `"uncalibrated"` or failed); `donor_sex`,
  the sex of the donor's `"M"`/`"F"` calls (`"conflicting"` when there
  are both, `NA` when there are none); and `calls_agree`, `FALSE` when
  the donor has samples called both `"M"` and `"F"`, `TRUE` when two or
  more are called and all agree, and `NA` with fewer than two
  `"M"`/`"F"` calls.

- time:

  a one-row data frame with the time each step took, in seconds
  (`difftime`): `total`, `step1_setup` (checking the inputs and
  resolving the markers), `step2_extraction` (reading the data and
  measuring the marker signal of each sample, including pseudobulking; 0
  for a signal table) and `step3_classification` (choosing the
  thresholds and calling sex). For a batch of files, `step2_extraction`
  covers all of them.

## Signal-table input

A data frame `input` with columns `sample`, `male_signal` and
`female_signal` skips extraction and goes straight to classification and
the choice of thresholds. Use it to classify signal from separate
extraction calls together, so that the thresholds are set on all of it:
for example, several pooled ATAC fragment files, each with its own
`cell_metadata`, run through
[`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
one at a time and then row-bound. Optional columns:

- `evidence_ok`: rows with `FALSE` or `NA` are labeled
  `"insufficient_evidence"` (missing column = all `TRUE`).

- `reported_sex`: used when the `reported_sex` argument is `NULL`. The
  argument can also name another column, or be a named vector matched by
  `sample`.

- `absent_marker_class` and `error`, as written by the extractors and by
  batch mode.

Columns `ratio`, `predicted_sex` and `sex_mismatch` from an earlier call
are replaced. `sample` values must be unique. No marker file is read, so
`female_markers`, `male_markers`, `sample_labels`, `barcode_labels`,
`cell_metadata`, `use_assay`, `use_layer` and
`min_marker_reads_per_sample` are ignored with a warning; apply them
when extracting.

## Examples

``` r
# RNA: a Seurat object, pseudobulked by sample
data(sample_data)
res <- predictSex(sample_data, modality = "RNA", species = "human",
                  sample_labels = "sample", reported_sex = "reported_sex",
                  verbose = FALSE)
res$results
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
res$parameters$threshold_method
#> [1] "auto_detected"

# WGS: indexed BAM files (needs samtools)
if (nzchar(Sys.which("samtools"))) {
  bams <- list.files(system.file("extdata", "sample_data", "WGS", package = "seq2sex"),
                     pattern = "\\.bam$", full.names = TRUE)
  predictSex(bams, modality = "WGS", species = "human", verbose = FALSE)$results
}
#> # A tibble: 8 × 7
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
```

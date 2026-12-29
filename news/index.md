# Changelog

## seq2sex 0.4.3

### Fixes

- Your own markers now work for any species and genome build: when both
  `female_markers` and `male_markers` are given, no shipped marker file
  or `genome_build` is needed (RNA BAM input with genes given by name
  still uses the shipped gene coordinates). When only one set is given
  for a species or build without shipped markers, the error says that
  both are needed.
- Own markers never add the chr21/chr19 reference, so a peak or tile
  matrix without chrY is not called from chrX alone when you give your
  own markers, also when only `male_markers` is given.
- ATAC fragment files without a `.tbi` index are now checked like
  indexed ones: the run stops when none of the marker chromosomes is in
  the file, warns when chrY is missing, and gives
  `autosomal_reference_counts = NA` when the file has no chr21/chr19.
  `tabix` is only needed for indexed files.
- With your own thresholds, `pseudocount = 0` and one marker class
  missing, `pseudocount = 1` is used with a warning (it already was with
  automatic thresholds), instead of an infinite or undefined ratio.
- Plots: a sample reported as mixed with an `"uncalibrated"` call is no
  longer colored as a mismatch, matching `sex_mismatch`. When the
  thresholds are not given and cannot be read from the results, the
  defaults of the results’ modality are drawn (RNA 2 / 0.1, ATAC 0.5 /
  0.1, WGS 0.5 / 0.2).
- `checkDependencies("ATAC")` also reports `samtools`, which ATAC BAM
  and CRAM files need.
- `use_assay` can choose the layer of an ATAC `.h5ad` file, through
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  and
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
- ArchR projects whose chromosomes are named without `chr` are now
  matched to the markers.

### Documentation

- New figure of the inputs
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  accepts, in the tutorial. The tools list in the tutorial matches the
  README.
- The marker file `README.md` (in
  `system.file("extdata", "markers", package = "seq2sex")`) is now a
  short reference: file formats, the markers shipped for each species,
  how they were chosen, and known limits.
- `reported_sex`: the values read as a mixed-sex sample are listed
  (including `"ambiguous"`).
- The example datasets give the reported sex as `"M"` / `"F"`.
- [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  has an example; several help pages were corrected (default plot
  thresholds,
  [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)
  output columns, `use_assay` defaults).

## seq2sex 0.4.2

### RNA: no male call from a small Y signal when the female markers read zero

- With both marker classes in the data, a sample whose female marker
  genes are measured but read zero has `ratio = male_signal + 1`, so the
  default male threshold (ratio above 2) called it male from just over 1
  CPM of male signal. Female samples can read a few CPM on the Y genes
  from their X-chromosome copies, so such a sample is now called male
  only when its male signal is above 10 CPM, the same cutoff as for data
  without female markers; below that it is `"ambiguous"` (or
  `"insufficient_evidence"` when it has too few marker reads). This
  applies to RNA with the built-in markers on raw counts, with default
  or auto-detected thresholds; thresholds you set yourself are
  unchanged. `parameters$threshold_note` says how many samples it
  changed.

### Larger WGS example files

- The WGS example BAM files (`inst/extdata/sample_data/WGS`) now hold a
  little over 500 reads on chrX and chrY each, so the WGS examples and
  the tutorial run with the default settings.

### RNA without female markers: male cutoff raised from 5 to 10 CPM

- When the data have no female marker genes
  (`markers_used = "male_only"`) and the default cutoffs apply, a sample
  is now called male when its male signal is above 10 CPM (was 5).
  Female samples can read a few CPM on the Y genes from their
  X-chromosome copies. On public datasets, male calls between 5 and 10
  CPM disagreed with the reported sex in 14 of 24 samples, while calls
  between 10 and 15 CPM all agreed. These samples are now `"ambiguous"`.
  The female cutoff (1 CPM or below) is unchanged. A female call without
  female markers still needs enough depth to have shown male signal, now
  measured at 10 CPM.

### Mouse marker Gm26992 dropped

- `Gm26992` is no longer a mouse female RNA marker. In mouse data
  without an `Xist` row (common in some public count matrices) it was
  the only female marker and is often near zero in females, so female
  samples could be called male from low Y signal. On 113 public mouse
  datasets, removing it cut wrong calls from 58 to 34 and lost no right
  ones. Mouse data without `Xist` or `Tsix` is now called from the Y
  genes alone. Details in the markers README
  (`system.file("extdata/markers/README.md", package = "seq2sex")`).

## seq2sex 0.4.1

### “Replicate” is now “sample”

- The unit that gets a sex call (a donor, a library, or any other group
  of cells or reads) is now called a sample everywhere: in arguments,
  results, messages, plots and documentation. Code written for 0.4.0
  needs these changes:
  - `replicate_labels` is now `sample_labels`
    ([`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
    and every `extract*()` function).
  - `min_marker_reads_per_replicate` is now
    `min_marker_reads_per_sample`.
  - The `replicate` column of the results is now `sample`.
- The example data use the same name: `sample_data$sample`, and a
  `sample` column in the ATAC and WGS example metadata files.

### RNA default male threshold raised from 1 to 2

- With the default thresholds for the built-in RNA markers, a sample is
  now called male when its ratio is above 2 (was 1). Samples with little
  signal of either sex, such as female samples with low XIST, can reach
  a ratio just above 1. On public datasets, most male calls with a ratio
  between 1 and 2 disagreed with the reported sex, while calls above 2
  rarely did. These samples are now `"ambiguous"`. Female calls (ratio
  0.1 or below), thresholds detected from the data and thresholds you
  set yourself are unchanged.
- [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  uses the same defaults (2 and 0.1).

## seq2sex 0.4.0

In 0.4.1, “replicate” was renamed “sample” in arguments, results and
documentation (for example, `min_marker_reads_per_replicate` is now
`min_marker_reads_per_sample`); the entries below use the 0.4.0 names.

A clean-up release: a simpler way of choosing the thresholds, a flag for
replicates with both sexes’ signal, many fixes, clearer messages and
faster ATAC summaries. Some results can change; these are listed first.

### One minimum for the evidence behind a call

- A replicate is now called only with enough reads in the sex markers,
  male and female together: `min_marker_reads_per_replicate` in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  and every `extract*()` function. Defaults: ATAC 50 fragments (as
  before), RNA 20 counts, WGS 500 reads on chrX and chrY. Each
  replicate’s count is in a new `marker_reads` column (for ATAC this
  replaces `total_signal`). The defaults were measured on public
  datasets: below them, chance alone makes many calls ambiguous.
- It replaces `min_total_signal`, `min_markers_in_replicate`,
  `min_cells`, `min_female_markers_in_dataset`,
  `min_male_markers_in_dataset` and `min_mapq`:
  - RNA no longer needs 10 cells per replicate. Marker reads measure the
    evidence more directly than cells: the new rule leaves out shallow
    pseudobulks of many cells and calls deep ones of few cells, with
    slightly more right and fewer wrong calls on public datasets.
    `n_cells` is still reported.
  - Reads with mapping quality below 10 are still not counted; this is
    no longer a setting.
  - An RNA marker class now counts as present with one of its genes.
    Before, a dataset with fewer than 2 male marker genes stopped
    (unless the female markers were absent). Now it is called, with a
    warning when the male signal rests on a single gene.
  - WGS replicates with fewer than 500 reads on chrX and chrY are now
    `insufficient_evidence` (before: only those with no chrX reads).
- `min_marker_reads_per_replicate` is not applied to normalized data, to
  ATAC peak matrices without chrY (which still need 50,000 counts on the
  reference chromosome) or to RNA with a single marker class (which
  still needs 10 expected reads).

### Simpler arguments

- Everything about a call is now named per replicate (the unit a call is
  made for: a sample, library or donor), in messages and documentation
  as well as in `min_marker_reads_per_replicate`.
- `counts_type` now takes `"raw"` or `"normalized"`. `"raw_fractional"`
  is now `"raw"` (non-integer counts were already treated as raw
  counts), and `"linear_normalized"` and `"log_normalized"` are now
  `"normalized"` (they were already treated alike; log values must still
  be transformed back first).
- `n_cells_per_replicate` is removed. A matrix that already has one
  column per replicate is given with
  `replicate_labels = colnames(<matrix>)`. When every replicate is a
  single column, `n_cells` is `NA`, with a message.

### Thresholds

- One rule replaces the earlier steps. `parameters$threshold_method` is
  now one of:
  - `"manual"`: set by the user.
  - `"auto_detected"`: the replicates split into a clear male and a
    clear female group (at least 2 replicates in each, at least 70% as
    far apart as males and females usually are, one group on each side
    of the defaults). The thresholds sit in the middle of the gap
    between the two groups, and the middle 30% of the gap is ambiguous.
  - `"default"`: the built-in thresholds, for the built-in markers on
    raw counts (unchanged values).
  - `"uncalibrated"`: neither applies (normalized data or user-supplied
    markers that do not split). No M/F calls.
- The reported sex no longer sets thresholds; it only checks the calls.
  The fit to the reported sex and the naming of a single group by the
  reported sex are removed.
- With user-supplied markers, a run that does not split into two groups
  is now `"uncalibrated"` instead of using the default thresholds (which
  were set for the built-in markers).
- The old names map as follows: `two_groups` and `chrX_only_two_groups`
  are now `"auto_detected"`; `single_class_default` and
  `chrX_only_default` are now `"default"`; `reported_sex_calibration`
  and `one_group_reported` are gone.
- New `parameters$markers_used`: what the call rests on, `"both"`,
  `"male_only"` or `"female_only"` (one RNA marker class absent, or an
  ATAC peak matrix without chrY).
- `parameters$threshold_note` now always describes the thresholds in
  full: what the call rests on, how they were chosen (for the defaults,
  why the data did not set them) and the cutoffs on the scale of the
  call.
- Thresholds set from the data now sit in the middle of the gap between
  the groups, not at each group’s edge. In tests on datasets with a
  reported sex, thresholds at the group edges made more wrong calls.
  Groups need 2 replicates each instead of 6 replicates in all.
- A warning when most replicates are ambiguous with the default
  thresholds.

### Replicates with both sexes’ signal

- New results column `mixed_signal`: `TRUE` when a replicate carries
  both male and female marker signal, each at least a share of its usual
  level in males and in females (RNA 10%, ATAC 25%). This happens with
  replicates pooled from more than one donor, ambient RNA or DNA from
  other replicates, tumors, and sex-chromosome variants such as XXY. A
  warning names the flagged replicates; the call is not changed. Given
  for human and mouse RNA and human ATAC (with
  `autosomal_reference_counts`) with the built-in markers on raw counts.

### Changes that can alter results

- BAM input for ATAC: fragments are now counted once per properly paired
  read pair (by insert), so counts from BAM files are higher than
  before. Calls are unaffected for replicates with enough evidence.
- RNA from BAM files
  ([`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)):
  the total used for CPM now counts reads with the same filters as the
  marker genes, so CPM values change slightly.
- ATAC region overlaps are now strict (a fragment or tile that only
  touches a marker region’s end no longer counts). Tile matrices: ArchR
  tiles end at start + tile size. Only the mouse mm39 Firre regions
  change for 500 bp tiles (6 tiles become 4).
- ATAC matrix files read with `cell_metadata` now take the barcode,
  replicate and reported sex columns from that table, and cells that are
  not in it are left out.
- An ATAC SummarizedExperiment with a `Sample` column (e.g. from
  `ArchR::getMatrixFromProject()`) is now pseudobulked to one replicate
  per `Sample` by default.
- Replicate names from file paths: generic file names (for example
  `possorted_genome_bam.bam`, `Aligned.sortedByCoord.out.bam`) now take
  the folder name, and common endings (`.sorted`, `.dedup`, `.h5ad`,
  `.sam`, `.bed`, …) are removed. Names are worked out before any file
  is read, and duplicate names stop the run.
- Replicates whose cells carry more than one reported sex now get
  reported sex `"mixed"` (with a warning) instead of the first value.
  Replicates reported `"mixed"` are not used to set thresholds.
- RNA count files and bulk SummarizedExperiments now give `n_cells` as
  `NA` (they have no cells to count).
- Replicates with a ratio of 0 (no male signal with pseudocount 0, as in
  some WGS females) were left out when setting thresholds from the data;
  they are now kept, placed below the smallest ratio in the data.

### New output

- [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  returns a `time` table with the seconds each step took: `total`,
  `step1_setup`, `step2_extraction` (reading the data, pseudobulking or
  counting) and `step3_classification`. With `verbose = TRUE` the
  progress messages are numbered by step and end with the total time.
- ATAC results (fragment files, BAM files, peak or tile matrices, and
  Signac, ArchR, MarchR and BPCells objects) have a new column
  `autosomal_reference_counts`: the fragments (or counts) on a whole
  small autosome (human chr21, mouse chr19) from the same cells. It
  measures sequencing depth, so that marker counts can be compared
  between replicates. It is given for the built-in human and mouse
  markers, and is `NA` when the file has no such chromosome. Calls are
  unchanged.

### New checks and messages

- Files whose chromosomes are named differently (`chrX` / `X`, `chrY` /
  `Y`) now work for ATAC fragment files and WGS BAMs; the run stops if
  none of the marker chromosomes are found.
- ATAC fragment files: the run stops if no cell barcode matches the
  file, and warns if fewer than 10% of fragments belong to the given
  barcodes.
- A batch that mixes files with and without one sex’s markers (for
  example ATAC peak matrices with and without chrY) now stops and asks
  for separate runs, instead of mixing two kinds of evidence.
- A SingleCellExperiment or SummarizedExperiment without a `counts`
  assay now stops with a clear message.
- Manual `male_threshold` / `female_threshold` are checked before any
  data is read.
- The pseudocount and `min_marker_reads_per_replicate` actually used are
  recorded in `parameters`.
- A warning when `use_layer` is given for input that is not a Seurat
  object.
- Cells (columns) with a missing (`NA`) replicate label are left out,
  with a message.

### Plots

- [`plotMarkerGenes()`](https://www.corceslab.com/seq2sex/reference/plotMarkerGenes.md)
  takes the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  result (`results =`), so the predicted and reported sex no longer have
  to be passed by hand. The default is now a dot plot: one panel per
  gene (female markers first, up to 5 per row), each with its own CPM
  axis, points split by reported sex and colored by predicted sex, and
  mismatches labeled. With the `ggh4x` package, each gene’s header is
  colored by its class (pink female, blue male). It works without
  `ggbeeswarm`, `ggrepel` and `ggh4x` (points jittered, no labels, plain
  headers). Markers missing from the data are named in the caption. The
  CPM axis is log10(CPM + 1). `log_transform` is renamed `log_scale`. An
  unnamed `predicted_sex` or `reported_sex` must have one value per
  replicate.
- [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
  is now by default a dot plot: one point per replicate along
  log10(ratio), one row per reported sex, colored by predicted sex, with
  mismatches labeled. `plot_type = "histogram"` keeps the histogram for
  many replicates. Both shade the female, ambiguous and male zones; the
  subtitle lists mismatches only (the thresholds are in
  `parameters$threshold_note`). Without a reported sex, the replicates
  sit in one row labeled “Unknown”.
- [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
  plots log10(signal + pseudocount) on both axes in a square window,
  centered so that the thresholds sit symmetrically about the diagonal;
  shades the male, ambiguous and female zones between the threshold
  lines; and labels mismatches on the plot. Like
  [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md),
  its subtitle lists mismatches only.
- Replicates that cannot be shown on a log scale are left out of the
  plot data (and listed in the subtitle).
- The plot legend has no border, and facet strips have a light gray
  background.

### Fixes

- Manual `male_threshold` / `female_threshold` with a single marker
  class now keep the depth check for calls that rest on the absence of
  one class’s signal (before, shallow replicates could be called).
  Replicates with and without a marker class now stop with manual
  thresholds too, as they already did with automatic ones.
- A missing (`NA`) `evidence_ok` value now gives `insufficient_evidence`
  instead of an error
  ([`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md))
  or a call
  ([`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)).
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  refuses negative signal values.
- `counts_type = "normalized"` is now kept for RNA count files (it was
  set to `"raw"`), and is ignored with a warning for all ATAC, WGS and
  BAM input (ATAC matrices must hold raw counts).
- `verbose = FALSE` now also hides information messages (warnings are
  still given). `n_cores` is checked.
- ATAC fragment files with an index but no chrY now give a warning
  instead of calling from chrX silently.
- [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
  and
  [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
  draw no threshold lines for `"uncalibrated"` results, and say so in
  the subtitle, instead of giving a ggplot2 warning.
- Errors in one file of a parallel batch now give an error row for that
  file instead of stopping the batch. Error rows keep their reported
  sex.
- `reported_sex` given as a named vector in batch mode is matched by
  replicate name.
- `replicate_labels` only renames the replicate when the input gives a
  single replicate.
- Batches of ATAC peak matrices without chrY are no longer stopped by
  files that failed to read.
- Normalized counts are no longer used for fragment-based ATAC objects
  (raw counts are always used).
- User-supplied ATAC marker regions may now share a chromosome with the
  other sex’s markers; only overlapping regions are refused.
- Split Seurat v5 layers (`counts.1`, `counts.2`, …) are joined for RNA
  and ATAC.
- Signac objects without a cell list now use the object’s cell names.
- Multiome files: the ATAC reader checks that peaks are present before
  reading.
- CRAM files are decoded correctly when counting reads.
- Count tables: the gene ID column is found even when it is not the
  first column.
- [`plotMarkerGenes()`](https://www.corceslab.com/seq2sex/reference/plotMarkerGenes.md)
  and
  [`getMarkerCPM()`](https://www.corceslab.com/seq2sex/reference/getMarkerCPM.md)
  pseudobulk exactly as
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
  does.
- Plots on the linear scale draw the threshold lines at the right place.

### Speed

- ATAC summaries per replicate are much faster for many replicates (for
  example 5,000 replicates: 8 s to under 0.1 s), and ATAC metadata
  tables read only the columns that are needed.
- Fragment files are read in one pipeline per file.

### Documentation

- New example RNA data (`sample_data`): 12 donors (6 female, 6 male), 50
  nuclei each, from human dorsal striatum (Phan et al. 2024, Nat
  Commun). It keeps the 10 marker genes and one `other-genes` feature
  holding the rest of each cell’s counts, so CPM values match the full
  data (the previous example kept only the marker genes, which inflated
  CPM). The script that made it is in `data-raw/`.

- Examples for the main functions, a dependencies section in the
  vignette, and links to the issue tracker.

## seq2sex 0.3.4

- New
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  argument `donor_labels`: the donor of each replicate. When some donors
  have more than one replicate (several samples, libraries or tissues),
  the output gets a `donors` table showing whether each donor’s calls
  agree, and a warning names any donor with replicates called both `"M"`
  and `"F"` (often a mislabeled sample, or a sample that mixes cells of
  several donors). Each replicate is still called on its own; the
  results get a `donor` column.

## seq2sex 0.3.3

- Dense matrix tables (`.tsv`, `.csv`, gzipped or not; one feature per
  row, one column per cell) are read much faster and with far less
  memory. Only the feature name of each row is decoded; the counts are
  read only for the rows that are used. Large single-cell tables that
  previously ran out of memory can now be read, and results are
  unchanged.

## seq2sex 0.3.2

- Mouse ATAC markers: two regions of the Firre lncRNA locus (open on the
  inactive X, like human FIRRE) join the Xist promoter on the female
  side (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`). The female signal
  is about 15x stronger, so female calls are further from the thresholds
  and fewer low-depth females are `insufficient_evidence`. Checked on
  mouse kidney ATAC (fragment files, 71 donors; a peak matrix, 5
  samples): all calls unchanged and right. Samples that mix cells of
  both sexes now lean female about as much as in human (a sample is
  called `"F"` with up to about 13% male cells, `"M"` from about 43%);
  with Xist alone almost any male cells made a sample `"M"`.
- Mouse ATAC peak matrices without chrY features are now also called
  from chrX alone, against chr19 (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)),
  with wider default cutoffs than for human because there is less mouse
  data to set them on.

## seq2sex 0.3.1

- Human ATAC peak matrices without chrY features (removed by some
  pipelines) are now called from chrX alone instead of being refused:
  the counts in the XIST promoter and FIRRE regions, per million counts
  on chr21. Thresholds are set from the data when the replicates form a
  clear male and a clear female group, and otherwise use fixed cutoffs
  with a wide ambiguous zone; replicates with fewer than 50,000 chr21
  counts are `insufficient_evidence`. Checked against reported sex for
  524 donors from peak matrices (hg38 and hg19): no wrong calls, 6
  ambiguous. Tile matrices without chrY are still refused. See
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)
  and `male_threshold` in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## seq2sex 0.3.0

- More input types, so sex can be checked at more stages of an analysis:
  - RNA count files: STAR `ReadsPerGene.out.tab` (the strand column with
    the most reads), featureCounts (one sample per column), HTSeq, RSEM
    `genes.results`, Salmon `quant.sf` / `quant.genes.sf` and kallisto
    `abundance.tsv` (GENCODE-style transcript names are summed to
    genes), and count tables with one column per sample (e.g.
    nf-core/rnaseq merged gene counts). Give a path, or a vector of
    paths, to
    [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
    or
    [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md);
    samples are named after the file or folder.
  - Cell Ranger output: a `filtered_feature_bc_matrix` folder (or the
    `outs` folder) or `.h5` file (needs `hdf5r`), one sample per path,
    or split by a per-barcode `replicate_labels`.
  - `SummarizedExperiment` objects, including DESeq2 `DESeqDataSet`s:
    one sample per column by default, and `reported_sex` can name a
    `colData` column.
  - Signac objects and ArchR projects (new
    [`extractATACObject()`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md)):
    fragments of the object’s cells are read from its fragment files
    (Signac, with Rsamtools; no `bedtools`/`tabix` needed) or Arrow
    files (ArchR, needs the ArchR package) and pseudobulked by a cell
    metadata column (default: one replicate per fragment file, or the
    ArchR `Sample` column).
  - MarchR projects (RNA and ATAC) and BPCells fragments (ATAC):
    fragments or RNA counts are read dataset by dataset with BPCells and
    pseudobulked by a cell metadata column (default: one replicate per
    dataset). Needs the MarchR and BPCells packages.
  - ATAC peak or tile count matrices (new
    [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)),
    for data without fragment files: Cell Ranger ATAC / ARC matrix
    folders and `.h5` files, `.mtx` files, AnnData `.h5ad` files
    (e.g. SnapATAC cell x bin matrices), tables with one region per row
    (e.g. UCSC Cell Browser `exprMatrix.tsv.gz`), and matrices,
    `SummarizedExperiment`s (e.g. from `ArchR::getMatrixFromProject()`)
    and Signac objects without fragment files. The counts of the peaks
    or tiles that overlap each marker region are added up; only those
    rows are read, so large files are read in one pass. It stops when
    the matrix has no chrY features (often removed during processing),
    when the features are not regions (gene activity) and when the
    values are not whole numbers, and warns when the calls use the
    default thresholds, which were set on fragment counts.
  - Human hg19 ATAC markers (`human_ATAC_hg19.bed`): the hg38 regions
    converted to GRCh37.
  - RNA counts stored on disk with BPCells (in a Seurat,
    SingleCellExperiment or plain matrix) are read marker genes only,
    without loading the whole matrix.
  - ATAC BAM/CRAM files:
    [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
    and `predictSex(modality = "ATAC")` count read pairs in the marker
    regions with `samtools` (mapping quality 10 or more), one sample per
    file.
- RNA calls from BAM/CRAM files:
  `predictSex(input = <BAM paths>, modality = "RNA", genome_build = ...)`
  and the new
  [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)
  count the reads on each marker gene with `samtools` (mapping quality
  10 or more; no secondary, supplementary or duplicate reads) and give
  CPM signal in the same form as
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
  one sample per file. Gene coordinates ship for human hg38, hg19; mouse
  mm10, mm39; chimp panTro6; macaque rheMac10; marmoset calJac4; rat
  rn7, rn6 (`getSexMarkers(assay = "RNA", genome_build = ...)`).
  `chrX`/`X` chromosome names both work, and a file without chrY is
  called from the female markers alone. `checkDependencies("RNA")`
  checks for `samtools`.
- `reported_sex = "mixed"` (also “both”, “M/F”, “male and female”,
  “pooled mixed”, …) marks a replicate known to hold cells of both
  sexes, such as a pool of male and female donors. It is never used to
  calibrate thresholds, the expected call is “ambiguous”, and a
  confident “M”/“F” call on it is a `sex_mismatch`. Plots show it as its
  own group (“mixed” color in
  [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md)).
  Bug fix: before, reported sex was read by its first letter only, so
  “mixed” counted as “M”.
- Automatic thresholds rebuilt. The default thresholds assume the
  shipped markers and a typical ratio scale; with other markers or
  unusual data, calls could shift (a 10x shift in RNA ratios dropped
  correct calls from 98.5% to 91% in public data with the labels
  hidden). Now, with 6 or more replicates:
  - **Two groups** (`"two_groups"`, replaces `"valley"`): all
    replicates, labeled or not, are split into a low and a high group on
    log10(ratio). When the centers are at least 10x apart and well
    separated, the thresholds sit at each group’s inner edge, so they
    follow the data’s scale. Before naming the high group male, RNA
    checks that the low group has at least 10x more female signal and
    the high group at least 10x more male signal (so two groups of
    males, one with little Y signal, are not called M and F); ATAC and
    WGS check the group centers are within 10x of the defaults. Reported
    sex naming both groups can confirm groups that fail this check, and
    never overrides them: disagreeing replicates are mismatches, with a
    warning above 25%. On public RNA and ATAC data with labels hidden,
    calls match the defaults at the usual scale (RNA 98.3% vs 98.5%) and
    stay at 98% with the ratios shifted 10-30x, where the defaults drop
    to 91% and 71%. Unlike the old valley search, one sex is not split
    into two groups.
  - Otherwise the thresholds are fitted to the reported sex (at least 2
    M and 2 F), as before.
  - **One group**: named by the defaults when its center is clearly on
    one side of them; by the reported sex when the center lies between
    them (`"one_group_reported"`), or when 2 or more replicates, all
    reported as one sex, contradict the defaults (with a warning). A
    group between the defaults with no reported sex warns that most
    calls will be ambiguous.
  - With fewer than 6 replicates: the fit to reported sex or the
    defaults, as before.
- Using the default thresholds with your own `female_markers` /
  `male_markers` gives a warning.
- Normalized RNA input now gets calls whenever the replicates form two
  groups, not only with reported sex.
- New `parameters$threshold_note`: why the thresholds were chosen
  (e.g. one group, too few replicates) or a note on unusual thresholds;
  `NA` when nothing needs saying.
- With `verbose = TRUE`,
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  prints how automatic thresholds were chosen and their values.
- Thresholds set from the data or the reported sex are checked (raw
  counts only). A threshold more than 10x from its default (100x for two
  groups), or a male threshold more than 100x the female threshold (not
  for two groups), gives a warning and a note; the thresholds are kept.
  A pair that cannot work (male threshold not above the female
  threshold) is replaced by the defaults, with a warning.

## seq2sex 0.2.5

- ATAC: `min_total_signal` now defaults to 50 marker fragments
  ([`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md),
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md);
  was 0, off). Replicates under 50 fragments are
  `insufficient_evidence`, so “ambiguous” now means conflicting signal
  at adequate depth rather than too few fragments. With pseudocount 1,
  one male fragment and no female ones gave ratio 2 and was called “M”,
  while an “F” needs at least 9 female fragments. Based on the
  male-region share of 358 labeled donors in 94 public ATAC datasets,
  sampling alone leaves ~1.3% of females ambiguous at 10 fragments, 0.2%
  at 20 and 0.1% at
  50. At 50, the cutoff turns 4 correct calls (15-47 fragments, 33-184
      cells) into `insufficient_evidence`. RNA is unchanged (0).

## seq2sex 0.2.4

- [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  on a fragment file without a tabix index: the file is now streamed
  through `bedtools intersect -u` (only fragments touching a marker
  region are kept) before counting. Before, the whole file went into
  `bedtools coverage`, which holds it in memory, so large fragment files
  (over ~1 GB) could run out of memory. The pooled (per-barcode) path no
  longer copies the whole file to a temporary file either. Plain-text
  and gzip files both work.

## seq2sex 0.2.3

- ATAC markers checked on 17 public ATAC datasets (14 human, 3 mouse).
  See `inst/extdata/markers/README.md`.
- human (`human_ATAC_hg38.bed`): the male side is now the promoters (TSS
  +/- 1 kb) of the 8 human RNA Y markers (ZFY, RPS4Y1, USP9Y, DDX3Y,
  UTY, NLGN4Y, KDM5D, EIF1AY). Five chrY regions away from any promoter
  were dropped (0-19 fragments per million reference fragments in males;
  one had no fragments at all); DDX3Y was already in. Two weak FIRRE
  regions (FIRRE_12, FIRRE_13) were dropped; the XIST promoter and 12
  FIRRE regions stay. Lowest male ratio on the checked data 0.93 -\> 4.1
  (median 3.4 -\> 19), highest female ratio 0.017; no wrong or ambiguous
  calls.
- mouse (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`): Zfy1 and Zfy2
  promoters dropped (0.4 and 3.4 fragments per million in males;
  testis-specific genes). Male side: Kdm5d, Eif2s3y, Uty, Ddx3y
  promoters.

## seq2sex 0.2.2

- rat: Ddx3y and Uty dropped from `rat_RNA.tsv` (male markers now Kdm5d
  and Eif2s3y). Rat data has no Xist, so calls rest on the Y genes
  alone, and in mouse data Ddx3y and Uty are the Y genes that read a few
  CPM in females (from their X partners). Details in
  `inst/extdata/markers/README.md`.
- macaque: ZFY dropped from `macaque_RNA.tsv` (1.78 CPM in female-only
  donors, from ZFX; macaque data has no XIST).
- Bonobo and orangutan removed: no public data with donors of both sexes
  was found to check their markers on. Bonobo data can use
  `species = "chimp"`.
- Every RNA marker file has an `aliases` column with the markers’
  Ensembl gene IDs (macaque: both *M. mulatta* and *M. fascicularis*).
  Macaque XIST is matched as ENSMMUG00000049951 (the unnamed Ensembl
  lncRNA inside NCBI’s XIST locus), so macaque data annotated with
  Ensembl IDs can have a female marker.
- An Ensembl ID alias also matches a versioned feature name
  (`ENSG00000229807` matches `ENSG00000229807.13`).

## seq2sex 0.2.1

- One marker class absent from an RNA input (e.g. no XIST in macaque or
  chimp gene models, or a dataset without its `Xist` row): the call now
  rests on the other class alone
  (`threshold_method = "single_class_default"`). With the female markers
  absent: M if `male_signal` \> 5 CPM, F if \<= 1 CPM, ambiguous
  between. With the male markers absent: F if `female_signal` \>= 20
  CPM, M if \< 2 CPM. Before, the usual ratio thresholds could never
  call the absent sex, so every female in a dataset without XIST was
  called “M”. A call that rests on absence needs enough depth (the
  measured marker genes must expect \>= 10 reads at the calling level),
  otherwise `"insufficient_evidence"`. An all-male dataset with XIST
  filtered out is still called M from its Y signal.
- With the female markers absent, one present male marker is now enough
  (with a warning); the RNA check otherwise still needs at least 2 male
  markers. This covers data whose annotation has only one male marker
  gene.
- RNA input whose marker genes have zero counts in every replicate now
  stops (“no signal to classify on”). When a whole marker class is zero
  in every replicate (two or more replicates), a warning says so:
  expected in a cohort of one sex, but it also happens when the genes
  were removed from the data (in one public dataset with XIST, TSIX and
  RPS4Y1 at zero, most women were called M). The calls are not changed.
- [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
  output has `n_male_genes_measured` / `n_female_genes_measured` (marker
  genes present as features).
- RNA marker files may have an `aliases` column (other feature names of
  the same gene, `;`-separated). A marker whose name is not a feature is
  matched through its first alias that is, and reported under the marker
  name. Used for marmoset, whose NCBI gene models name XIST, DDX3Y, UTY
  and NLGN4Y only as `LOC` IDs.
- Marker lists checked for male/female differences in public datasets of
  known sex (see `inst/extdata/markers/README.md`):
  - mouse: Zfy1 and Zfy2 dropped (testis-restricted); Gm26992 added as
    female (Xist locus).
  - macaque: RPS4Y2 and CYorf15A added.
  - marmoset: aliases for XIST (LOC100894676), DDX3Y, UTY and NLGN4Y.
  - human: EIF1AY added (male-only in 3 human datasets, 30-46 CPM in
    males, 0 in females).
- Marker lists checked against the published literature:
  - TSIX dropped from the non-human primate lists (no TSIX gene model or
    transcript in any of them).
  - marmoset: USP9Y dropped (frameshifted); RPS4Y1 alias LOC118150934.
  - rat: Nlgn4y and Rps4y1 dropped (not rat genes); Eif2s3y added.
- Marker lists from a second, larger check on public datasets, and a
  search of public rat data for sex genes under any name or ID:
  - macaque: NLGN4Y, USP9Y and UTY dropped (1-8 CPM in females, enough
    to make female donors “ambiguous” under the single-class rule, since
    macaque data has no XIST).
  - marmoset: NLGN4Y and UTY dropped (same reason, 1-2.8 CPM in
    females).
  - rat: Usp9y, Zfy and Tsix dropped; Ensembl ID aliases for Ddx3y,
    Kdm5d, Uty and Eif2s3y; Xist alias LOC100911498. No rat female has
    been confirmed in public data, so rat female calls are unchecked.
- Mouse lemur, pig and cattle removed: mouse lemur reference assemblies
  have no Y chromosome and no XIST gene model, and for pig and cattle no
  public single-cell data from donors of both sexes was found to check
  their markers on. Data from an unlisted species can still be run with
  the closest listed `species` and your own `female_markers` /
  `male_markers`.

## seq2sex 0.2.0

- Fixed:
  `predictSex(modality = "ATAC", input = <one file>, barcode_labels = <vector>, replicate_labels = <vector>)`
  stopped with “replicate_labels must be a single value for a single
  input”; the pooled-ATAC case is now recognized first. In ATAC batch
  mode, pooled `cell_metadata` / per-cell vectors are passed whole to
  every file.
- New `n_cells_per_replicate` argument
  ([`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)):
  the cells behind each column of an already-pseudobulked RNA input, so
  the `min_cells` check applies to pseudobulks built outside seq2sex
  (`NA` = bulk, not checked; summed when `replicate_labels` pools
  columns).
- New signal-table input:
  `predictSex(input = <data frame with replicate, male_signal, female_signal>)`
  skips extraction and classifies/calibrates the rows jointly
  (e.g. several pooled ATAC fragment files extracted one at a time).
  Optional `evidence_ok`, `n_cells` (gated by `min_cells`),
  `reported_sex` columns.
- New `counts_type` argument (`"raw"`, `"raw_fractional"`,
  `"linear_normalized"`, `"log_normalized"`): normalized input gets no
  calls from the count-based default thresholds; if calibration falls
  back to them, `predicted_sex` is `"uncalibrated"` and
  `threshold_method` is `"uncalibrated"`. Recorded in
  `parameters$counts_type`.
- Mouse ATAC markers: `mouse_ATAC_mm39.bed` and `mouse_ATAC_mm10.bed`
  (promoters of the mouse RNA marker genes; source in
  `inst/extdata/markers/README.md`).
- Marker symbols are still matched exactly, but errors and warnings
  about missing markers now say when a marker is present with different
  letter case (usually a wrong `species`).
- [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md)
  has a color for `"uncalibrated"` (the same gray as
  `"insufficient_evidence"`).
- `sex_mismatch` is now `NA` (not `TRUE`) for `"insufficient_evidence"`
  and `"uncalibrated"`: there is no call to compare with the reported
  sex. `"ambiguous"` against a reported sex is still `TRUE`.

## seq2sex 0.1.0

- First version.
- Functions:
  [`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md),
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md),
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md),
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
  [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md),
  [`getMarkerCPM()`](https://www.corceslab.com/seq2sex/reference/getMarkerCPM.md),
  [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md),
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  [`plotMarkerGenes()`](https://www.corceslab.com/seq2sex/reference/plotMarkerGenes.md),
  [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md),
  [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md),
  [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md),
  [`seq2sexTheme()`](https://www.corceslab.com/seq2sex/reference/seq2sexTheme.md).
- Example data: RNA dataset `sample_data`, and ATAC and WGS files under
  `inst/extdata/sample_data`; tutorial.
- Package website.

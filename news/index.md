# Changelog

## seq2sex 1.1.0

### New

- [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  returns `marker_counts`: the count of every marker gene (RNA), region
  (ATAC) or chromosome (WGS) in every sample, with the library size,
  reference-chromosome count or chromosome length it is compared with
  (and, in batch mode, the file). The extractor functions attach the
  counts (without the library size or reference count) as the attribute
  `marker_counts`.
- [`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md)
  plots the markers behind each call, one panel per marker, for RNA,
  ATAC and WGS, from the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  result. Given an RNA object, it computes marker CPM from it. It
  replaces `plotMarkerGenes()`.
- The ATAC marker files have a fifth column, `name` (such as `"DDX3Y"`
  or `"FIRRE_3"`), returned by
  [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md).
  Your own ATAC regions can carry a `name` column too; regions without
  one are labeled by their coordinates.
- Fragment files given as paths and indexed with `.csi` are read through
  their index, like `.tbi`.

### Changes that can alter results

- Reported sex is read as whole values: `"M"`, `"male"`, `"man"`,
  `"boy"` and their plurals give male; `"F"`, `"female"`, `"woman"`,
  `"girl"` and their plurals give female. Values that only start with M
  or F, such as `"missing"` or `"multiple"`, now count as missing
  instead of male.
- Reported sex given per cell: each sample takes the reported sex of its
  cells that have one (before, the first cell’s value, even when it was
  missing). A warning names samples whose cells do not all agree.
- RNA samples come out in the order they first appear in the data
  (before, sorted by name), as ATAC and WGS samples do. Unnamed
  `donor_labels` and unnamed `reported_sex` / `predicted_sex` in the
  plots follow that order.
- On normalized input, a call that rests on an absent marker class
  (`"F"` without female markers, `"M"` without male markers) is
  `"insufficient_evidence"`: its depth cannot be checked, because a
  normalized library size is not a read count.
- A WGS file without chrY in its header is not called
  (`"insufficient_evidence"`), with a warning. ATAC BAM files and
  Signac, ArchR and BPCells fragments without chrY now warn, as fragment
  files did.

### Changed arguments

- [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md)
  takes `modality` instead of `assay`, as the rest of the package does.
- [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md):
  the first argument is now `input` (it was `frag_file`; it also takes
  BAM files and matrices), and the arguments are in the same order as in
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md):
  `input`, `markers`, `sample_labels`, `reported_sex`, `cell_metadata`,
  `barcode_labels`, `use_assay`, `min_marker_reads_per_sample`. For a
  file that is one sample, `reported_sex` is one value.
- [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
  [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)
  and
  [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md)
  take `reported_sex`, after `sample_labels` (or `markers`), as the ATAC
  extractors do.

### Other changes

- Batch mode warns when files fail (it returned their error rows without
  a warning).
- A named `reported_sex` warns when its names match none, or only some,
  of the samples.
- [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
  and
  [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
  given the results table alone draw the thresholds and pseudocount the
  samples were called with (stored with the table), not the defaults.
- Plot subtitles list ambiguous calls of samples with a reported sex
  apart from mismatches, matching their color.
- [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  checks that its thresholds and pseudocount are single numbers.
- A count matrix given as a data frame of numbers is read as a matrix;
  other data frames stop with a clear message.
- Fragment files: the reference chromosome is read without sorting,
  which is faster on large files.

## seq2sex 1.0.0

First stable release. It includes the changes below, made after 0.4.2.

### Fixes

- A sample whose male and female signal are both below the pseudocount
  is `"ambiguous"`. Its ratio is then between 0.5 and 2 whatever the
  data, and auto-detected thresholds could call it `"M"` or `"F"`. With
  a pseudocount below 1, a warning is given for calls with both signals
  below 1. Thresholds set by hand are used as given.
- Your own markers work for any species and genome build when both
  `female_markers` and `male_markers` are given (RNA BAM input with
  genes given by name still needs shipped coordinates).
- Own markers never add the chr21/chr19 reference, so a peak or tile
  matrix without chrY is not called from chrX alone, also when only
  `male_markers` is given.
- ATAC fragment files without a `.tbi` index get the same chromosome
  checks as indexed ones. `tabix` is only needed for indexed files.
- With your own thresholds, `pseudocount = 0` and one marker class
  missing, `pseudocount = 1` is used with a warning instead of giving an
  infinite or undefined ratio.
- Plots: a mixed sample with an `"uncalibrated"` call is no longer
  colored as a mismatch. Without thresholds given or in the results, the
  modality’s defaults are drawn.
- `checkDependencies("ATAC")` also reports `samtools` (needed for ATAC
  BAM and CRAM files).
- `use_assay` chooses the layer of an ATAC `.h5ad` file, in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  and
  [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md).
- ArchR projects with chromosomes named without `chr` now match the
  markers.
- Human ATAC markers: the DDX3Y promoter region is TSS +/- 1 kb of the
  Ensembl canonical transcript, like the other seven male promoters
  (hg38 chrY:12,903,868-12,905,868; hg19 chrY:15,015,779-15,017,779). It
  was 1,768 bp and about 400 bp off centre.

### Documentation

- Tutorial: new figure of the inputs
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  accepts. The tools list matches the README.
- The marker `README.md`
  (`system.file("extdata", "markers", package = "seq2sex")`) is now a
  short reference.
- `reported_sex` lists the values read as a mixed-sex sample (including
  `"ambiguous"`).
- Example datasets give reported sex as `"M"` / `"F"`.
- [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  has an example. Several help pages were corrected.
- Help pages, the tutorial and the marker `README.md` are shorter and
  plainer.

## seq2sex 0.4.2

- RNA: a sample whose female markers are measured but read zero is
  called male only above 10 CPM male signal, otherwise `"ambiguous"`.
  Applies to built-in markers on raw counts with default or
  auto-detected thresholds. `parameters$threshold_note` says how many
  samples changed.
- RNA without female markers (`markers_used = "male_only"`): the default
  male cutoff is now 10 CPM (was 5). Samples between 5 and 10 CPM are
  now `"ambiguous"`.
- `Gm26992` is no longer a mouse female RNA marker. Mouse data without
  `Xist` or `Tsix` is called from the Y genes alone.
- The WGS example BAM files now run with the default settings.

## seq2sex 0.4.1

- “Replicate” is now “sample” everywhere (arguments, results, messages,
  plots, documentation). Code written for 0.4.0 needs these changes:
  - `replicate_labels` is now `sample_labels`
    ([`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
    and every `extract*()` function).
  - `min_marker_reads_per_replicate` is now
    `min_marker_reads_per_sample`.
  - The `replicate` results column is now `sample`.
  - Example data: `sample_data$sample`, and a `sample` column in the
    ATAC and WGS example metadata.
- RNA default male threshold raised from 1 to 2 (built-in markers,
  default thresholds). Samples with a ratio between 1 and 2 are now
  `"ambiguous"`. The female threshold (0.1), auto-detected and manual
  thresholds are unchanged.
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  uses the same defaults.

## seq2sex 0.4.0

The entries below use the 0.4.0 names (“replicate”). See 0.4.1 for the
renames.

### Minimum evidence for a call

- New `min_marker_reads_per_replicate` in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  and every `extract*()` function: the male plus female marker reads a
  replicate needs to be called. Defaults: ATAC 50 fragments (as before),
  RNA 20 counts, WGS 500 reads on chrX and chrY. Each replicate’s count
  is in a new `marker_reads` column (for ATAC it replaces
  `total_signal`).
- It replaces `min_total_signal`, `min_markers_in_replicate`,
  `min_cells`, `min_female_markers_in_dataset`,
  `min_male_markers_in_dataset` and `min_mapq`:
  - RNA no longer needs 10 cells per replicate. `n_cells` is still
    reported.
  - Reads with mapping quality below 10 are still not counted. This is
    no longer a setting.
  - An RNA marker class counts as present with one gene. A dataset with
    fewer than 2 male marker genes is now called (with a warning when
    the male signal rests on one gene) instead of stopping.
  - WGS replicates with fewer than 500 reads on chrX and chrY are now
    `insufficient_evidence` (before, only those with no chrX reads).
- Not applied to normalized data, to ATAC peak matrices without chrY
  (which need 50,000 counts on the reference chromosome) or to RNA with
  one marker class (which needs 10 expected reads).

### Simpler arguments

- `counts_type` takes `"raw"` or `"normalized"`. `"raw_fractional"` is
  now `"raw"`. `"linear_normalized"` and `"log_normalized"` are now
  `"normalized"` (log values must still be transformed back first).
- `n_cells_per_replicate` is removed. For a matrix with one column per
  replicate, use `replicate_labels = colnames(<matrix>)`. `n_cells` is
  then `NA`, with a message.

### Thresholds

- `parameters$threshold_method` is now one of:
  - `"manual"`: set by the user.
  - `"auto_detected"`: the replicates split into clear male and female
    groups (at least 2 each). Thresholds come from the group medians,
    and the middle 30% between them is ambiguous.
  - `"default"`: the built-in thresholds, for the built-in markers on
    raw counts.
  - `"uncalibrated"`: neither applies (normalized data, or own markers
    that do not split). No M/F calls.
- Old names: `two_groups` and `chrX_only_two_groups` are now
  `"auto_detected"`. `single_class_default` and `chrX_only_default` are
  now `"default"`. `reported_sex_calibration` and `one_group_reported`
  are removed.
- Reported sex no longer sets thresholds. It only checks the calls.
- With your own markers, a run that does not split into two groups is
  now `"uncalibrated"` instead of using the default thresholds.
- New `parameters$markers_used`: `"both"`, `"male_only"` or
  `"female_only"` (one RNA marker class absent, or an ATAC peak matrix
  without chrY).
- `parameters$threshold_note` always describes the thresholds.
- A warning when most replicates are ambiguous with the default
  thresholds.

### Replicates with both sexes’ signal

- New results column `mixed_signal`: `TRUE` when a replicate has
  substantial male and female marker signal (for example pooled donors
  or XXY). A warning names them. The call is not changed. Given for
  human and mouse RNA and human ATAC, built-in markers on raw counts.

### Changes that can alter results

- ATAC BAM input: fragments are counted once per properly paired read
  pair, so counts are higher than before.
- [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md):
  the CPM total uses the same read filters as the marker genes, so CPM
  values change slightly.
- ATAC region overlaps are strict (touching a region’s end no longer
  counts).
- ATAC matrix files with `cell_metadata` take the barcode, replicate and
  reported sex columns from that table. Cells not in it are left out.
- An ATAC SummarizedExperiment with a `Sample` column (for example from
  `ArchR::getMatrixFromProject()`) is pseudobulked by `Sample` by
  default.
- Replicate names from file paths: generic file names (for example
  `possorted_genome_bam.bam`) take the folder name, and common endings
  (`.sorted`, `.dedup`, `.h5ad`, …) are removed. Duplicate names stop
  the run before any file is read.
- Replicates whose cells have more than one reported sex get reported
  sex `"mixed"` (with a warning) instead of the first value. They are
  not used to set thresholds.
- RNA count files and bulk SummarizedExperiments give `n_cells` as `NA`.
- Replicates with a ratio of 0 are now kept when setting thresholds from
  the data (placed below the smallest ratio).

### New output

- [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  returns a `time` table with seconds per step.
- ATAC results have a new column `autosomal_reference_counts`: fragments
  (or counts) on a whole small autosome (human chr21, mouse chr19) from
  the same cells, a measure of depth. Given for the built-in human and
  mouse markers, `NA` when the chromosome is absent. Calls are
  unchanged.

### New checks and messages

- ATAC fragment files and WGS BAMs work with either chromosome naming
  (`chrX` / `X`). The run stops if no marker chromosome is found.
- ATAC fragment files: the run stops if no cell barcode matches, and
  warns if fewer than 10% of fragments belong to the given barcodes.
- A batch mixing files with and without one sex’s markers (for example
  peak matrices with and without chrY) stops and asks for separate runs.
- A SingleCellExperiment or SummarizedExperiment without a `counts`
  assay stops with a clear message.
- Manual `male_threshold` / `female_threshold` are checked before any
  data is read.
- `parameters` records the pseudocount and
  `min_marker_reads_per_replicate` used.
- A warning when `use_layer` is given for input that is not a Seurat
  object.
- Cells with an `NA` replicate label are left out, with a message.

### Plots

- `plotMarkerGenes()` takes the
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  result (`results =`) and is a dot plot by default, one panel per gene
  on log10(CPM + 1). `ggbeeswarm`, `ggrepel` and `ggh4x` are optional.
  `log_transform` is renamed `log_scale`.
- [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
  is a dot plot by default, one row per reported sex.
  `plot_type = "histogram"` gives a histogram.
- [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
  uses log10 axes in a square window. Both plots shade the call zones
  and label mismatches.

### Fixes

- Manual thresholds with one marker class keep the depth check for calls
  that rest on one class’s absence. Replicates with and without a marker
  class stop with manual thresholds too.
- An `NA` `evidence_ok` gives `insufficient_evidence` instead of an
  error
  ([`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md))
  or a call
  ([`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)).
  [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  refuses negative signal values.
- `counts_type = "normalized"` is kept for RNA count files (it was set
  to `"raw"`) and is ignored with a warning for ATAC, WGS and BAM input.
- `verbose = FALSE` also hides information messages (warnings remain).
  `n_cores` is checked.
- Indexed ATAC fragment files without chrY give a warning instead of
  calling from chrX silently.
- [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
  and
  [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
  draw no threshold lines for `"uncalibrated"` results and say so in the
  subtitle.
- An error in one file of a parallel batch gives an error row (keeping
  its reported sex) instead of stopping the batch.
- `reported_sex` as a named vector in batch mode is matched by replicate
  name.
- `replicate_labels` only renames the replicate when the input has a
  single replicate.
- Batches of ATAC peak matrices without chrY are no longer stopped by
  files that failed to read.
- Fragment-based ATAC objects always use raw counts.
- Your own ATAC marker regions may share a chromosome with the other
  sex’s markers. Only overlapping regions are refused.
- Split Seurat v5 layers are joined. CRAM files are decoded correctly.
  Count tables find a gene ID column that is not first.
- `plotMarkerGenes()` and
  [`getMarkerCPM()`](https://www.corceslab.com/seq2sex/reference/getMarkerCPM.md)
  pseudobulk exactly as
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
  does.
- Smaller fixes for Signac objects, Multiome files and linear-scale
  plots.

### Speed

- ATAC summaries are much faster for many replicates.

### Documentation

- New example RNA data (`sample_data`): 12 donors, 50 nuclei each, from
  human dorsal striatum (Phan et al. 2024, Nat Commun), with an
  `other-genes` feature so CPM values match the full data.
- Examples for the main functions, a dependencies section in the
  vignette, and links to the issue tracker.

## seq2sex 0.3.4

- New
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  argument `donor_labels`: the donor of each replicate. Results get a
  `donor` column and a `donors` table showing whether each donor’s calls
  agree. A warning names donors with replicates called both `"M"` and
  `"F"`. Each replicate is still called on its own.

## seq2sex 0.3.3

- Dense matrix tables (`.tsv`, `.csv`, gzipped or not) are read much
  faster and with far less memory. Results are unchanged.

## seq2sex 0.3.2

- Mouse ATAC markers: two Firre regions join the Xist promoter on the
  female side (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`). Female
  signal is about 15x stronger, so fewer low-depth females are
  `insufficient_evidence`.
- Mouse ATAC peak matrices without chrY are called from chrX alone
  against chr19 (see
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)),
  with wider default cutoffs than for human.

## seq2sex 0.3.1

- Human ATAC peak matrices without chrY are called from chrX alone
  instead of being refused: XIST promoter and FIRRE counts per million
  chr21 counts. Replicates with fewer than 50,000 chr21 counts are
  `insufficient_evidence`. Tile matrices without chrY are still refused.
  See
  [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)
  and `male_threshold` in
  [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## seq2sex 0.3.0

- New input types:
  - RNA count files: STAR `ReadsPerGene.out.tab`, featureCounts, HTSeq,
    RSEM `genes.results`, Salmon `quant.sf` / `quant.genes.sf`, kallisto
    `abundance.tsv`, and count tables with one column per sample. Give a
    path or vector of paths to
    [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
    or
    [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md).
    Samples are named after the file or folder.
  - Cell Ranger output: a `filtered_feature_bc_matrix` or `outs` folder,
    or `.h5` file (needs `hdf5r`).
  - `SummarizedExperiment` objects, including DESeq2 `DESeqDataSet`s.
    `reported_sex` can name a `colData` column.
  - Signac objects and ArchR projects (new
    [`extractATACObject()`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md)),
    pseudobulked by a cell metadata column.
  - MarchR projects (RNA and ATAC) and BPCells fragments (ATAC). Need
    the MarchR and BPCells packages.
  - ATAC peak or tile count matrices (new
    [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)),
    for data without fragment files.
  - Human hg19 ATAC markers (`human_ATAC_hg19.bed`).
  - RNA counts stored on disk with BPCells are read for marker genes
    only.
  - ATAC BAM/CRAM files:
    [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
    and `predictSex(modality = "ATAC")` count read pairs in the marker
    regions with `samtools`.
- RNA from BAM/CRAM files:
  `predictSex(input = <BAM paths>, modality = "RNA", genome_build = ...)`
  and the new
  [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)
  count reads per marker gene with `samtools`. Gene coordinates ship for
  hg38, hg19, mm10, mm39, panTro6, rheMac10, calJac4, rn7 and rn6.
- `reported_sex = "mixed"` (also “both”, “M/F”, …) marks a replicate
  with cells of both sexes. Its expected call is “ambiguous”, and a
  confident “M”/“F” call is a `sex_mismatch`. Plots show it as its own
  group. Fixed: reported sex was read by its first letter, so “mixed”
  counted as “M”.
- Automatic thresholds rebuilt. With 6 or more replicates,
  `"two_groups"` (replaces `"valley"`) sets thresholds from two groups
  in the data, and `"one_group_reported"` names a single group by the
  reported sex.
- A warning when the default thresholds are used with your own
  `female_markers` / `male_markers`.
- Normalized RNA input gets calls whenever the replicates form two
  groups.
- New `parameters$threshold_note`: why the thresholds were chosen, or
  `NA`.
- `verbose = TRUE` prints how automatic thresholds were chosen and their
  values.
- Automatic thresholds far from the defaults give a warning. An unusable
  pair is replaced by the defaults.

## seq2sex 0.2.5

- ATAC: `min_total_signal` defaults to 50 marker fragments (was 0).
  Replicates under 50 fragments are `insufficient_evidence`, so
  “ambiguous” means conflicting signal at adequate depth. RNA is
  unchanged (0).

## seq2sex 0.2.4

- [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  on a fragment file without a tabix index streams it through
  `bedtools intersect -u` first, so large files no longer run out of
  memory. Plain-text and gzip files both work.

## seq2sex 0.2.3

- Human ATAC markers (`human_ATAC_hg38.bed`): the male side is now the
  promoters of the 8 human RNA Y markers. Two weak FIRRE regions were
  dropped.
- Mouse ATAC markers (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`):
  Zfy1 and Zfy2 promoters dropped. Male side: Kdm5d, Eif2s3y, Uty, Ddx3y
  promoters.
- See `inst/extdata/markers/README.md`.

## seq2sex 0.2.2

- Rat: Ddx3y and Uty dropped from `rat_RNA.tsv` (male markers now Kdm5d
  and Eif2s3y).
- Macaque: ZFY dropped from `macaque_RNA.tsv`.
- Bonobo and orangutan removed. Bonobo data can use `species = "chimp"`.
- Every RNA marker file has an `aliases` column with Ensembl gene IDs,
  which also match versioned feature names.

## seq2sex 0.2.1

- RNA input with one marker class absent (for example no XIST) is called
  from the other class alone
  (`threshold_method = "single_class_default"`). Female markers absent:
  M if `male_signal` \> 5 CPM, F if \<= 1 CPM. Male markers absent: F if
  `female_signal` \>= 20 CPM, M if \< 2 CPM. Ambiguous between. A call
  that rests on absence needs the measured markers to expect \>= 10
  reads, otherwise `"insufficient_evidence"`. Before, every female in a
  dataset without XIST was called “M”.
- With the female markers absent, one male marker is enough (with a
  warning). Otherwise at least 2 male markers are needed.
- RNA input whose marker genes are zero in every replicate stops. A
  warning is given when a whole marker class is zero in every replicate
  (two or more replicates).
- [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
  output has `n_male_genes_measured` / `n_female_genes_measured`.
- RNA marker files may have an `aliases` column (`;`-separated). A
  marker not found by name is matched through its first alias that is a
  feature, and reported under the marker name.
- Marker list changes (see `inst/extdata/markers/README.md`):
  - human: EIF1AY added.
  - mouse: Zfy1 and Zfy2 dropped; Gm26992 added as female.
  - macaque: RPS4Y2 and CYorf15A added; NLGN4Y, USP9Y, UTY and TSIX
    dropped.
  - marmoset: USP9Y, NLGN4Y, UTY and TSIX dropped; aliases for XIST
    (LOC100894676), DDX3Y and RPS4Y1 (LOC118150934).
  - chimp: TSIX dropped.
  - rat: Nlgn4y, Rps4y1, Usp9y, Zfy and Tsix dropped; Eif2s3y added;
    Ensembl ID aliases for Ddx3y, Kdm5d, Uty and Eif2s3y; Xist alias
    LOC100911498. Rat female calls are unchecked.
- Mouse lemur, pig and cattle removed. For an unlisted species, use the
  closest listed `species` with your own `female_markers` /
  `male_markers`.

## seq2sex 0.2.0

- Fixed: pooled ATAC input (one file with per-cell `barcode_labels` and
  `replicate_labels`) no longer stops with an error.
- New `n_cells_per_replicate` argument
  ([`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md),
  [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)):
  cells behind each column of a pseudobulked RNA input, for the
  `min_cells` check (`NA` = bulk, not checked).
- New signal-table input:
  `predictSex(input = <data frame with replicate, male_signal, female_signal>)`
  skips extraction and classifies the rows together. Optional
  `evidence_ok`, `n_cells` and `reported_sex` columns.
- New `counts_type` argument (`"raw"`, `"raw_fractional"`,
  `"linear_normalized"`, `"log_normalized"`). Normalized input gets no
  calls from the default thresholds: `predicted_sex` and
  `threshold_method` are `"uncalibrated"`. Recorded in
  `parameters$counts_type`.
- Mouse ATAC markers: `mouse_ATAC_mm39.bed` and `mouse_ATAC_mm10.bed`.
- Errors and warnings about missing markers say when a marker is present
  in a different letter case (usually a wrong `species`). Matching is
  still exact.
- [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md)
  has a color for `"uncalibrated"`.
- `sex_mismatch` is `NA` (not `TRUE`) for `"insufficient_evidence"` and
  `"uncalibrated"`. `"ambiguous"` against a reported sex is still
  `TRUE`.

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
  `plotMarkerGenes()`,
  [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md),
  [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md),
  [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md),
  [`seq2sexTheme()`](https://www.corceslab.com/seq2sex/reference/seq2sexTheme.md).
- Example data: RNA dataset `sample_data`, and ATAC and WGS files under
  `inst/extdata/sample_data`. Tutorial.
- Package website.

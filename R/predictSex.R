#' Predict sex from sequencing data
#'
#' Loads the marker reference for a species and modality, extracts male- and
#' female-associated signal, and classifies each replicate as `"M"`, `"F"`,
#' `"ambiguous"` or `"insufficient_evidence"`. `input` can be a vector of
#' file paths, which are processed as a batch and classified together.
#'
#' @param input the data to classify. For `modality = "ATAC"`: path to a
#'   fragment file, or a vector of paths (batch mode). For `"WGS"`: path to
#'   an indexed BAM/CRAM, or a vector of paths. For `"RNA"`: one Seurat,
#'   SingleCellExperiment, SummarizedExperiment (e.g. a DESeq2
#'   `DESeqDataSet`), MarchR project or plain matrix object (counts held in
#'   memory or on disk with BPCells; one object can hold many replicates;
#'   see `replicate_labels`); a path, or vector of paths, to Cell
#'   Ranger output or count files from STAR, featureCounts, HTSeq, RSEM,
#'   Salmon or kallisto (see `extractRNA()`); or a path, or vector of paths,
#'   to indexed RNA-seq BAM/CRAM files, one replicate per file (needs
#'   `genome_build`; see `extractRNABam()`). An ATAC `input` can also be an
#'   indexed BAM/CRAM file (see `extractATAC()`), a Signac object, an
#'   ArchR or MarchR project, or BPCells fragments (see
#'   `extractATACObject()`), or a peak or tile count matrix: a file (Cell
#'   Ranger ATAC folder or `.h5`, `.mtx`, `.h5ad`, a table with one region
#'   per row) or a matrix, `SummarizedExperiment` or Seurat object without
#'   fragment files (see `extractATACMatrix()`). For any modality, `input` can instead be a
#'   **signal table**: a data frame with columns `replicate`, `male_signal`
#'   and `female_signal`, such as the row-bound output of several
#'   `extractATAC()`, `extractRNA()`, `extractRNABam()` or `extractWGS()` calls. See
#'   "Signal-table input" below.
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#' @param species one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any
#'   *Macaca*; the gene symbols are shared), `"marmoset"`, `"rat"`. Only
#'   human and mouse ship markers for every modality (RNA; ATAC for hg38,
#'   hg19, mm10 and mm39; WGS). The other species ship RNA markers only: human or
#'   mouse marker genes, checked on public data from each species (see
#'   `inst/extdata/markers/README.md` for the limits). Asking for ATAC or WGS
#'   with one of them stops in `getSexMarkers()` with an error that names the
#'   missing file. For another species, pick the closest listed species and
#'   give your own marker genes with `female_markers` and `male_markers`. Gene
#'   symbols are matched exactly, so `"Xist"` (mouse, rat) does not match
#'   `"XIST"`. When a marker is missing but present with different letter
#'   case, the error or warning says so, because that usually means the wrong
#'   species was chosen.
#' @param counts_type what the values of an RNA `input` (or a signal table)
#'   are: `"raw"` (default); `"raw_fractional"` (non-integer values on the
#'   count scale, such as UMI-corrected or Salmon counts; treated exactly like
#'   `"raw"`); `"linear_normalized"` (CPM, TPM, size-factor normalized); or
#'   `"log_normalized"` (log values already transformed back to a linear
#'   scale, e.g. with `expm1()`; seq2sex does not undo the log). The CPM ratio
#'   is largely independent of scale, but the default thresholds were set on
#'   counts. For the two normalized types the thresholds must therefore come
#'   from the data (two groups, or the reported sex) or be given by hand. If
#'   automatic calibration falls back to the defaults, `ratio` is kept but
#'   `predicted_sex` becomes `"uncalibrated"` (with a warning) and
#'   `parameters$threshold_method` is `"uncalibrated"`. With normalized input,
#'   `min_total_signal` is compared with a sum of normalized values rather
#'   than a depth, and a value above 0 gives a warning. ATAC and WGS files are
#'   always counts: any value other than `"raw"` gives a warning and is
#'   ignored. Recorded in `parameters$counts_type`.
#' @param genome_build required for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`,
#'   `"mm39"`) and for RNA BAM files (e.g. `"hg38"`, `"hg19"`, `"mm10"`,
#'   `"mm39"`, `"panTro6"`, `"rheMac10"`, `"calJac4"`, `"rn7"`, `"rn6"`; see
#'   `getSexMarkers()`); not used for other RNA input or `"WGS"`.
#' @param female_markers,male_markers optional replacements for the shipped
#'   markers from `getSexMarkers()`. The form depends on `modality`:
#'   \itemize{
#'     \item `"RNA"`: a character vector of gene symbols. For BAM files,
#'     the symbols must be among the shipped genes for `genome_build`;
#'     other genes are given as a data frame with `chrom`, `start` and `end`
#'     columns (BED coordinates) and optionally `gene`.
#'     \item `"WGS"`: a character vector of chromosome names (e.g. `"chrX"`).
#'     \item `"ATAC"`: a data frame with `chrom`, `start` and `end` columns.
#'   }
#'   If only one of the two is given, the shipped markers are kept for the
#'   other class. A marker may not appear in both.
#' @param male_threshold,female_threshold the classification thresholds. Each
#'   replicate gets
#'   `ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`
#'   and is called `"M"` if `ratio > male_threshold`, `"F"` if
#'   `ratio <= female_threshold`, and `"ambiguous"` in between. Give both as
#'   numbers to set them by hand, or leave both `NULL` (default) or `"auto"`
#'   to choose them automatically. Setting only one of the two is an error,
#'   because they are chosen as a pair. Automatic thresholds are chosen in
#'   this order, using only replicates with enough evidence (replicates
#'   reported `"mixed"` are left out, then classified):
#'   \itemize{
#'     \item **Two groups** (`"two_groups"`, 6 or more replicates). The
#'     replicates, labelled or not, are split into a low and a high group on
#'     `log10(ratio)`. They count as two groups when their centres are at
#'     least 10x apart and well separated relative to their spread. The high
#'     group is male. Before naming them, RNA checks that the low group has
#'     at least 10x more female signal and the high group at least 10x more
#'     male signal; ATAC and WGS check that the group centres are within 10x
#'     of the default thresholds. When the check fails, the groups are still
#'     used if more than half of the replicates with a reported sex agree,
#'     including at least one reported `"M"` in the high group and one
#'     reported `"F"` in the low group.
#'     Each threshold sits at its group's inner edge (10x or 3 spreads from
#'     the centre, whichever is further), so replicates between the groups
#'     are `"ambiguous"`. Because the groups come from the data, the
#'     thresholds follow its scale, for example with your own markers.
#'     Reported sex never overrides the groups: replicates that disagree are
#'     flagged in `sex_mismatch`, with a warning when more than 25% disagree.
#'     \item **Reported sex** (`"reported_sex_calibration"`). With no two
#'     groups (or fewer than 6 replicates) but at least 2 replicates reported
#'     `"M"` and 2 reported `"F"`, a grid search picks the thresholds that
#'     best agree with them.
#'     \item **One group** (6 or more replicates, no two groups). The
#'     defaults (`"default"`) name the group when its centre is clearly on
#'     one side of them. When the centre lies between the default thresholds,
#'     or when 2 or more replicates, all reported as one sex, contradict the
#'     defaults (with a warning), the group is named by the reported sex
#'     (`"one_group_reported"`): its threshold sits at the group's inner edge
#'     and the other threshold 10x further. A group between the defaults with
#'     no reported sex keeps the defaults, with a warning.
#'     \item **Defaults** (`"default"`): RNA male > 1, female <= 0.1; ATAC
#'     male > 0.5, female <= 0.1; WGS male > 0.5, female <= 0.2. Also used
#'     with fewer than 6 replicates and too few reported. With your own
#'     markers, using the defaults gives a warning, because they were set for
#'     the shipped markers.
#'     \item **One marker class absent** (RNA; see
#'     `min_female_markers_in_dataset`): calibration is skipped and the call
#'     rests on the class that is present (`"single_class_default"`). With
#'     the female markers absent, `"M"` if `male_signal` > 5 CPM and `"F"` if
#'     <= 1 CPM. With the male markers absent, `"F"` if `female_signal` >= 20
#'     CPM and `"M"` if < 2 CPM. These cutoffs are written as ratio
#'     thresholds, so `ratio` and the plots stay consistent. A call that
#'     rests on the absence of signal (`"F"` without female markers, `"M"`
#'     without male markers) also needs enough depth: at the calling level the
#'     measured marker genes must expect at least 10 reads, otherwise the
#'     replicate is `"insufficient_evidence"`. This depth check replaces
#'     `min_markers_in_replicate`, which a replicate of the absent sex cannot
#'     pass.
#'     \item **ATAC peak matrix without chrY** (human and mouse; see
#'     `extractATACMatrix()`): sex is called from `female_signal`, the
#'     female-region count per million counts on the reference chromosome
#'     (human chr21, mouse chr19). Females score about 20x higher than males.
#'     With 6 or more replicates that form a clear male and a clear female
#'     group, the cutoffs are set at each group's inner edge
#'     (`"chrX_only_two_groups"`); otherwise fixed cutoffs are used
#'     (`"chrX_only_default"`): human `"M"` below 1,500 and `"F"` from 5,500,
#'     mouse `"M"` below 200 and `"F"` from 1,000, with the replicates between
#'     them `"ambiguous"`. Cutoffs set from the data never fall outside the
#'     fixed ones (human: no `"F"` below 1,500 or `"M"` from 5,500). The
#'     mouse cutoffs rest on less data than the human ones. The cutoffs are written as ratio thresholds, so
#'     `ratio` and the plots stay consistent, and are given in
#'     `parameters$threshold_note`. Thresholds cannot be set by hand here, and
#'     matrices with and without chrY cannot be run in one batch. Calls from
#'     chrX alone are less certain than calls with chrY: tissues that hold
#'     cells of both sexes (e.g. placenta, which holds maternal cells) can make
#'     a male look female.
#'   }
#'   Thresholds set from the data or the reported sex (not checked for
#'   normalized input) give a warning if either is more than 10x from its
#'   default (100x for two groups) or, except for two groups, the ambiguous
#'   zone (male / female threshold) is wider than 100x. An invalid pair (male <= female, or not finite and
#'   positive) is replaced by the defaults, with a warning. The method used is
#'   recorded in `parameters$threshold_method` (`"manual"`,
#'   `"two_groups"`, `"reported_sex_calibration"`, `"one_group_reported"`,
#'   `"default"`, `"single_class_default"`, `"chrX_only_two_groups"`,
#'   `"chrX_only_default"` or `"uncalibrated"`), the values in
#'   `parameters$male_threshold` and `parameters$female_threshold`, and the
#'   reason for the choice, or a warning about unusual thresholds, in
#'   `parameters$threshold_note` (`NA` when nothing needs saying).
#' @param pseudocount added to both signals before taking the ratio, so that
#'   the ratio stays defined and stable when one signal is low or zero.
#'   Default `NULL` means 1 for `"RNA"` and `"ATAC"` and 0 for `"WGS"`; the
#'   value used is recorded in `parameters$pseudocount`. WGS uses 0 because
#'   chrX coverage should never be zero; a WGS sample with zero chrX signal
#'   is labeled `"insufficient_evidence"` instead. If a marker class is absent
#'   and `pseudocount` is 0, 1 is used for classification, with a warning. A
#'   pseudocount that is large compared with the signal pulls every ratio
#'   toward 1, so check it against your signal values. (`classifySex()`
#'   called directly defaults to 1.)
#' @param reported_sex optional known sex, used to check the predicted sex
#'   and, when there are enough labels, to calibrate the thresholds. Adds
#'   `reported_sex` and `sex_mismatch` columns to the results. Values are
#'   read by their first letter, ignoring case, so `"M"`/`"F"` and
#'   `"male"`/`"female"` both work. `"mixed"` (also `"both"`, `"M/F"`,
#'   `"male and female"` and similar) marks a replicate known to hold cells
#'   of both sexes, such as a pool of male and female donors: it is never
#'   used for calibration, its expected call is `"ambiguous"`, and an
#'   `"M"` or `"F"` call on it is a mismatch. Any other value (e.g.
#'   `"unknown"`) is treated as missing. Default `NULL` skips the check.
#'   Accepted forms:
#'   \itemize{
#'     \item A **named vector**, matched to the `replicate` column by name.
#'     Works for every modality except ATAC/WGS batch mode, which matches by
#'     position (see below).
#'     \item `"RNA"` only: a **metadata column name** on a Seurat,
#'     SingleCellExperiment or MarchR `input`. Values are read per cell and reduced to
#'     one per replicate with `replicate_labels`.
#'     \item `"RNA"` only: an **unnamed vector with one value per cell** of
#'     `input`.
#'     \item `"ATAC"`/`"WGS"`: an **unnamed vector the same length as
#'     `input`** in batch mode (matched by position), or a single value for
#'     a single file.
#'     \item `"ATAC"` **with `cell_metadata` or `barcode_labels`**: a column
#'     name in `cell_metadata`, or a vector with one value per cell (the same
#'     length as `barcode_labels` or `cell_metadata`).
#'     \item `"ATAC"` **Signac object, ArchR or MarchR project, or BPCells
#'     fragments**: a cell metadata column name (not for BPCells fragments),
#'     a vector with one value per cell (not for MarchR), or a vector named
#'     by replicate.
#'   }
#' @param replicate_labels how replicates are named or grouped:
#'   \itemize{
#'     \item `"RNA"` object: passed to `extractRNA()`; a metadata column
#'     name, or a vector assigning each column (cell) to a replicate. For a
#'     bulk `SummarizedExperiment`, it defaults to the column names. For a
#'     MarchR project: a cell metadata column name; default: one replicate
#'     per dataset.
#'     \item `"RNA"` files: optional; replaces the sample name taken from each
#'     file or folder name, as for ATAC/WGS files below. For a single Cell
#'     Ranger folder or file, a vector with one value per cell barcode splits
#'     it into replicates.
#'     \item `"ATAC"`/`"WGS"` **without** `cell_metadata`/`barcode_labels`:
#'     replaces the replicate name taken from each file name. A single value
#'     for a single file, or a vector the same length as `input` (same order)
#'     in batch mode.
#'     \item `"ATAC"` **with `cell_metadata` or `barcode_labels`**: a column
#'     name in `cell_metadata`, or a vector with one value per cell (the same
#'     length as `barcode_labels` when `cell_metadata` is not given).
#'     \item `"ATAC"` **Signac object, ArchR or MarchR project, or BPCells
#'     fragments**: a cell metadata column name (Signac, ArchR, MarchR), or a
#'     vector with one value per cell (Signac, ArchR, BPCells fragments, in
#'     the order of `BPCells::cellNames()`). Default: one replicate per
#'     fragment file (Signac), the `Sample` column (ArchR), one per dataset
#'     (MarchR), or all cells together (BPCells fragments).
#'   }
#' @param donor_labels optional donor of each replicate, to check whether the
#'   calls of one donor's replicates agree. Only useful when some donors have
#'   more than one replicate (for example several samples, libraries or
#'   tissues per donor); each replicate is still called on its own. Adds a
#'   `donor` column to the results and a `donors` table to the output (see
#'   Value), and warns when a donor has replicates called both `"M"` and
#'   `"F"`, which can mean mislabeled samples or samples that mix cells of
#'   several donors. Each replicate must come from a single donor. Accepted
#'   forms:
#'   \itemize{
#'     \item A **named vector**, names = replicate names, values = donors.
#'     Works for every input.
#'     \item A **column name** of a signal-table input, of `cell_metadata`,
#'     or of the cell metadata of a Seurat or SingleCellExperiment `input`
#'     (with `replicate_labels` also a column or one value per cell).
#'     \item A **vector with one value per cell**, in the same cases.
#'     \item `"ATAC"`/`"WGS"` batch mode: an **unnamed vector the same length
#'     as `input`**, one donor per file (matched by position).
#'   }
#'   Default `NULL` skips the check.
#' @param barcode_labels `"ATAC"` only, for a **pooled, multi-donor**
#'   fragment file whose fragments are split into one pseudobulk per
#'   replicate. Either a column name in `cell_metadata`, or a vector with one
#'   value per cell that matches the fragment file's barcode column exactly.
#'   Leave `NULL` (default) for a single-donor file, a batch of files or any
#'   other modality.
#' @param cell_metadata `"ATAC"` only. Optional data frame with one row per
#'   cell, for a **pooled, multi-donor** fragment file; its fragments are
#'   split into one pseudobulk per replicate. Not needed if `barcode_labels`
#'   and `replicate_labels` are given as vectors. Default `NULL`.
#' @param min_total_signal `"ATAC"`/`"RNA"` only. Minimum total signal for a
#'   replicate to be called; below it the replicate is
#'   `"insufficient_evidence"`. For `"ATAC"`, fragments in all marker regions
#'   combined (default 50). For `"RNA"`, counts summed over every gene, not
#'   only markers, or mapped reads for a BAM file (default 0, off).
#' @param min_female_markers_in_dataset,min_male_markers_in_dataset `"RNA"`
#'   only. Minimum number of female and male marker genes that must be
#'   present as features (rows) in `input`, whatever their expression.
#'   Defaults: 1 female, 2 male. Exception: if *no* marker of one class is
#'   present (a single-sex dataset, or a species whose gene models lack e.g.
#'   XIST), that class is treated as zero signal with a warning, the other
#'   class alone decides the call (see `male_threshold`), and the absent
#'   class is recorded in the `absent_marker_class` column. With the female
#'   markers absent, one male marker is enough (with a warning), whatever
#'   `min_male_markers_in_dataset` is.
#' @param min_markers_in_replicate `"ATAC"`/`"RNA"` only. Minimum number of
#'   markers with signal in a replicate (male and female combined): regions
#'   with at least one fragment for `"ATAC"`, genes with nonzero counts for
#'   `"RNA"`. A replicate below it is `"insufficient_evidence"`. Default 1
#'   for both.
#' @param use_assay for a Seurat, SingleCellExperiment or
#'   SummarizedExperiment `input`: the assay to read counts from. Default
#'   `NULL` uses the active assay (Seurat) or `"counts"`. For a MarchR
#'   project (`"RNA"`): the RNA count matrix, default
#'   `"GeneExpressionMatrix"`. For `"ATAC"`: the Signac `ChromatinAssay`, or
#'   the MarchR fragments, to read.
#' @param use_layer `"RNA"` only, for a Seurat `input`: the layer (formerly
#'   "slot") to read counts from. Default `NULL` uses `"counts"`.
#' @param min_cells minimum number of cells in a replicate for it to be
#'   called. For `"RNA"`, default 10; not applied to bulk data (every
#'   replicate is exactly one column) unless `n_cells_per_replicate` is
#'   given. For a signal table with an `n_cells` column (any modality), it is
#'   applied to that column (default 10 for `"RNA"`, off otherwise); `NA`
#'   cell counts pass. Not used for ATAC or WGS files.
#' @param n_cells_per_replicate `"RNA"` only, for an `input` whose columns
#'   are already pseudobulks: the number of cells behind each column (named
#'   by column, or in column order; for Seurat or SingleCellExperiment also a
#'   metadata column name; `NA` marks a bulk column, which is not checked).
#'   Lets the `min_cells` check work for pseudobulks built outside seq2sex.
#'   See `extractRNA()`. Default `NULL`.
#' @param n_cores batch mode only (a vector of files): number of cores for
#'   `pbmcapply::pbmclapply()`. Default 1 (serial).
#' @param verbose logical; print progress messages, including how automatic
#'   thresholds were chosen and their values. Default `TRUE`.
#'
#' @section Signal-table input:
#' A data frame `input` with columns `replicate`, `male_signal` and
#' `female_signal` skips extraction and goes straight to classification and
#' threshold calibration. Use it to classify signal from separate extraction
#' calls together, so that the thresholds are calibrated on all of it: for
#' example, several pooled ATAC fragment files, each with its own
#' `cell_metadata`, run through `extractATAC()` one at a time and then
#' row-bound. Optional columns:
#' \itemize{
#'   \item `evidence_ok`: rows with `FALSE` or `NA` are labeled
#'   `"insufficient_evidence"` (missing column = all `TRUE`).
#'   \item `n_cells`: checked against `min_cells`.
#'   \item `reported_sex`: used when the `reported_sex` argument is `NULL`.
#'   The argument can also name another column, or be a named vector matched
#'   by `replicate`.
#'   \item `absent_marker_class` and `error`, as written by the extractors and
#'   by batch mode.
#' }
#' Columns `ratio`, `predicted_sex` and `sex_mismatch` from an earlier call
#' are replaced. `replicate` values must be unique. No marker file is read,
#' so `female_markers`, `male_markers`, `replicate_labels`, `barcode_labels`,
#' `cell_metadata`, `n_cells_per_replicate`, `use_assay`, `use_layer` and the
#' extraction checks (`min_total_signal`, `min_markers_in_replicate`,
#' `min_*_markers_in_dataset`) are ignored with a warning; apply them when
#' extracting.
#'
#' @return a list with two elements (three with `donor_labels`):
#'   \describe{
#'     \item{results}{a tibble with one row per replicate: the extractor's
#'     columns (see `extractATAC()`, `extractRNA()`, `extractWGS()`), plus
#'     `ratio`, `predicted_sex` and, if `reported_sex` was given,
#'     `reported_sex` and `sex_mismatch`. `predicted_sex` is `"M"`, `"F"`,
#'     `"ambiguous"`, `"insufficient_evidence"` or, for normalized input
#'     without calibrated thresholds (see `counts_type`), `"uncalibrated"`.
#'     `sex_mismatch` is `TRUE` when `predicted_sex` (including
#'     `"ambiguous"`) differs from the reported sex, and `NA` when there is
#'     no reported sex or the call is `"insufficient_evidence"` or
#'     `"uncalibrated"`. In batch mode, a file that fails to extract gets a
#'     row with `NA` signal and call and the error message in an `error`
#'     column.}
#'     \item{parameters}{a list of the values used: `modality`, `species`,
#'     `genome_build`, `pseudocount`, `counts_type`, `male_threshold`,
#'     `female_threshold`, `threshold_method` and `threshold_note` (see
#'     `male_threshold` and `counts_type`).}
#'     \item{donors}{only with `donor_labels`: one row per donor, with
#'     `n_replicates`, the number of replicates called `"M"` (`n_M`), `"F"`
#'     (`n_F`) and `"ambiguous"` (`n_ambiguous`), and not called
#'     (`n_not_called`: `"insufficient_evidence"`, `"uncalibrated"` or
#'     failed); `donor_sex`, the sex of the donor's `"M"`/`"F"` calls
#'     (`"conflicting"` when there are both, `NA` when there are none); and
#'     `calls_agree`, `FALSE` when the donor has replicates called both
#'     `"M"` and `"F"`, `TRUE` when two or more are called and all agree, and
#'     `NA` with fewer than two `"M"`/`"F"` calls.}
#'   }
#'
#' @export
predictSex <- function(input,
                       modality = c("ATAC", "WGS", "RNA"),
                       species = c("human", "mouse", "chimp", "macaque",
                                   "marmoset", "rat"),
                       genome_build = NULL,
                       female_markers = NULL,
                       male_markers = NULL,
                       male_threshold = NULL,
                       female_threshold = NULL,
                       pseudocount = NULL,
                       reported_sex = NULL,
                       replicate_labels = NULL,
                       donor_labels = NULL,
                       barcode_labels = NULL,
                       cell_metadata = NULL,
                       min_total_signal = NULL,
                       min_female_markers_in_dataset = NULL,
                       min_male_markers_in_dataset = NULL,
                       min_markers_in_replicate = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       min_cells = NULL,
                       n_cells_per_replicate = NULL,
                       counts_type = c("raw", "raw_fractional", "linear_normalized", "log_normalized"),
                       n_cores = 1,
                       verbose = TRUE) {
  modality <- match.arg(modality)
  species <- match.arg(species)
  counts_type <- match.arg(counts_type)
  
  # Default pseudocount: 0 for WGS (chrX signal is never really zero; a zero
  # is flagged insufficient_evidence instead), 1 otherwise
  if (is.null(pseudocount)) {
    pseudocount <- if (modality == "WGS") 0 else 1
  } else if (!(is.numeric(pseudocount) && length(pseudocount) == 1 &&
               !is.na(pseudocount) && pseudocount >= 0)) {
    stop("pseudocount must be NULL or a single non-negative number.", call. = FALSE)
  }
  
  stopifnot("verbose must be a single logical value" = is.logical(verbose) && length(verbose) == 1)
  
  is_auto <- function(x) is.null(x) || identical(x, "auto")
  if (!is_auto(male_threshold) && !(is.numeric(male_threshold) && length(male_threshold) == 1)) {
    stop("male_threshold must be NULL, \"auto\", or a single numeric value.", call. = FALSE)
  }
  if (!is_auto(female_threshold) && !(is.numeric(female_threshold) && length(female_threshold) == 1)) {
    stop("female_threshold must be NULL, \"auto\", or a single numeric value.", call. = FALSE)
  }
  if (xor(is_auto(male_threshold), is_auto(female_threshold))) {
    stop("male_threshold and female_threshold must both be left NULL/\"auto\" ",
         "(set automatically, as a pair) or both be numbers. Setting only one ",
         "of them is not supported.", call. = FALSE)
  }
  auto_threshold <- is_auto(male_threshold)
  
  is_signal_table <- .isSignalTable(input)
  # RNA from files: aligned reads (BAM/CRAM, one replicate per file), Cell
  # Ranger output or count files (see extractRNA())
  rna_files <- !is_signal_table && modality == "RNA" && is.character(input)
  rna_bam <- rna_files && all(.isBamPath(input))
  if (rna_files && !rna_bam && any(.isBamPath(input))) {
    stop("For RNA, give either BAM/CRAM files or count files, not both in one call.", call. = FALSE)
  }
  # ATAC from a Signac object, ArchR/MarchR project or BPCells fragments (see extractATACObject())
  atac_object <- modality == "ATAC" && .isATACObject(input)
  file_input <- !is_signal_table && !atac_object && (modality %in% c("ATAC", "WGS") || rna_files)
  # ATAC from peak or tile count matrices (objects or files; see extractATACMatrix())
  atac_matrix <- modality == "ATAC" && !is_signal_table &&
    (.isMatrixLike(input) || (methods::is(input, "Seurat") && !.seuratHasFragments(input, use_assay)) ||
       (is.character(input) && any(vapply(input, .isATACMatrixPath, logical(1)))))
  # A bulk SummarizedExperiment (e.g. a DESeqDataSet): one replicate per column
  if (modality == "RNA" && is.null(replicate_labels) && methods::is(input, "SummarizedExperiment") &&
      !methods::is(input, "SingleCellExperiment")) {
    replicate_labels <- colnames(input)
  }
  is_batch <- file_input && length(input) > 1
  
  if (is_signal_table) {
    why <- "with a signal-table input (apply it when extracting)"
    .warnIfUnused(female_markers, "female_markers", why)
    .warnIfUnused(male_markers, "male_markers", why)
    .warnIfUnused(replicate_labels, "replicate_labels", why)
    .warnIfUnused(barcode_labels, "barcode_labels", why)
    .warnIfUnused(cell_metadata, "cell_metadata", why)
    .warnIfUnused(n_cells_per_replicate, "n_cells_per_replicate", paste0(why, "; use an n_cells column instead"))
    .warnIfUnused(min_total_signal, "min_total_signal", why)
    .warnIfUnused(min_markers_in_replicate, "min_markers_in_replicate", why)
    .warnIfUnused(min_female_markers_in_dataset, "min_female_markers_in_dataset", why)
    .warnIfUnused(min_male_markers_in_dataset, "min_male_markers_in_dataset", why)
    .warnIfUnused(use_assay, "use_assay", why)
    .warnIfUnused(use_layer, "use_layer", why)
    female_markers <- male_markers <- replicate_labels <- barcode_labels <- cell_metadata <- NULL
    n_cells_per_replicate <- min_total_signal <- min_markers_in_replicate <- NULL
    min_female_markers_in_dataset <- min_male_markers_in_dataset <- use_assay <- use_layer <- NULL
    if (!is.null(min_cells) && !"n_cells" %in% names(input)) {
      .warnIfUnused(min_cells, "min_cells", "with a signal-table input that has no n_cells column")
      min_cells <- NULL
    }
  }
  
  if (modality == "WGS" || (modality == "RNA" && !rna_bam)) {
    .warnIfUnused(genome_build, "genome_build", paste0("for modality = '", modality, "'",
                                                       if (modality == "RNA") " unless input is a BAM file"))
  }
  if (rna_bam) {
    why <- "for RNA BAM files"
    .warnIfUnused(use_assay, "use_assay", why)
    .warnIfUnused(use_layer, "use_layer", why)
    .warnIfUnused(n_cells_per_replicate, "n_cells_per_replicate", why)
    .warnIfUnused(min_cells, "min_cells", why)
    .warnIfUnused(min_female_markers_in_dataset, "min_female_markers_in_dataset", why)
    .warnIfUnused(min_male_markers_in_dataset, "min_male_markers_in_dataset", why)
    use_assay <- use_layer <- n_cells_per_replicate <- min_cells <- NULL
    min_female_markers_in_dataset <- min_male_markers_in_dataset <- NULL
  }
  if (rna_files && !rna_bam) {
    why <- "for RNA count files"
    .warnIfUnused(use_assay, "use_assay", why)
    .warnIfUnused(use_layer, "use_layer", why)
    .warnIfUnused(n_cells_per_replicate, "n_cells_per_replicate", why)
    use_assay <- use_layer <- n_cells_per_replicate <- NULL
  }
  if (modality == "WGS") {
    .warnIfUnused(min_total_signal, "min_total_signal", "for modality = 'WGS'")
    .warnIfUnused(min_markers_in_replicate, "min_markers_in_replicate", "for modality = 'WGS'")
  }
  if (modality != "RNA") {
    .warnIfUnused(min_female_markers_in_dataset, "min_female_markers_in_dataset", "outside modality = 'RNA'")
    .warnIfUnused(min_male_markers_in_dataset, "min_male_markers_in_dataset", "outside modality = 'RNA'")
  }
  if (modality != "ATAC" || atac_object) {
    where <- if (atac_object) "with an ATAC object (the object's cell metadata is used)" else "outside modality = 'ATAC'"
    .warnIfUnused(barcode_labels, "barcode_labels", where)
    .warnIfUnused(cell_metadata, "cell_metadata", where)
    barcode_labels <- cell_metadata <- NULL
  }
  if (modality != "RNA" && !atac_object) {
    .warnIfUnused(use_assay, "use_assay", "outside modality = 'RNA' (or a Signac object or MarchR project for 'ATAC')")
  }
  if (modality != "RNA") {
    .warnIfUnused(use_layer, "use_layer", "outside modality = 'RNA'")
    .warnIfUnused(n_cells_per_replicate, "n_cells_per_replicate", "outside modality = 'RNA'")
    if (!is_signal_table) .warnIfUnused(min_cells, "min_cells", "outside modality = 'RNA'")
  }
  if (!is_batch && n_cores > 1) {
    .warnIfUnused(n_cores, "n_cores",
                  "unless input is a vector of files; this call runs on one core")
  }
  
  if (file_input && !counts_type %in% c("raw", "raw_fractional")) {
    warning("counts_type = '", counts_type, "' is not used for ", modality, " files ",
            "(counts read from files are always raw); treated as 'raw'.", call. = FALSE)
    counts_type <- "raw"
  }
  normalized <- counts_type %in% c("linear_normalized", "log_normalized")
  if (normalized && !is.null(min_total_signal) && min_total_signal > 0) {
    warning("min_total_signal = ", min_total_signal, " is compared with a sum of ",
            "normalized values (counts_type = '", counts_type, "'), not a sequencing ",
            "depth. Check that the cutoff means what you intend.", call. = FALSE)
  }
  
  # Modality-specific defaults
  if (is_signal_table) {
    if (is.null(min_cells) && modality == "RNA" && "n_cells" %in% names(input)) min_cells <- 10
  } else if (modality %in% c("ATAC", "RNA")) {
    # ATAC: 50 marker fragments (since 0.2.5). With pseudocount 1, one male fragment and no female ones gives
    # ratio 2 ("M"), while an "F" needs >= 9 female fragments. Below 50, replicates are insufficient_evidence, so
    # "ambiguous" means conflicting signal at adequate depth rather than too few fragments
    if (is.null(min_total_signal)) min_total_signal <- if (modality == "ATAC") 50 else 0
  }
  if (modality == "ATAC" && !is_signal_table) {
    if (is.null(min_markers_in_replicate)) min_markers_in_replicate <- 1
  }
  if (rna_bam && is.null(min_markers_in_replicate)) min_markers_in_replicate <- 1
  if (modality == "RNA" && !is_signal_table && !rna_bam) {
    if (is.null(min_cells))                       min_cells <- 10
    if (is.null(min_male_markers_in_dataset))     min_male_markers_in_dataset   <- 2
    if (is.null(min_female_markers_in_dataset))   min_female_markers_in_dataset <- 1
    if (is.null(min_markers_in_replicate))        min_markers_in_replicate      <- 1
  }
  
  # Markers
  defaults <- list(
    RNA  = list(male = 1,   female = 0.1),
    ATAC = list(male = 0.5, female = 0.1),
    WGS  = list(male = 0.5, female = 0.2)
  )
  # In auto mode the defaults are placeholders for the first classification;
  # .applyAutoThresholds() recalibrates and reclassifies afterwards.
  resolved_male_threshold   <- if (auto_threshold) defaults[[modality]]$male   else male_threshold
  resolved_female_threshold <- if (auto_threshold) defaults[[modality]]$female else female_threshold
  
  # A signal table is already extracted: no marker file is read
  markers <- NULL
  if (!is_signal_table) {
    own_regions <- rna_bam && is.data.frame(female_markers) && is.data.frame(male_markers)
    if (rna_bam && is.null(genome_build) && !own_regions) {
      stop("genome_build is required for RNA BAM files (e.g. 'hg38', 'mm10'), so that the marker ",
           "genes can be found in the file. See getSexMarkers() for the shipped builds.", call. = FALSE)
    }
    markers <- if (own_regions) NULL else getSexMarkers(
      species = species, assay = modality,
      genome_build = if (modality == "RNA" && !rna_bam) NULL else genome_build)
    if (!is.null(female_markers) || !is.null(male_markers)) {
      markers <- .overrideMarkers(markers, modality, female_markers, male_markers, rna_bam = rna_bam,
                                  genome_build = genome_build)
    }
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Resolved ", species,
                          " ", modality, " sex markers..")
  }
  
  # Thresholds, threshold_method and threshold_note are added after calibration
  parameters <- list(
    modality = modality,
    species = species,
    genome_build = genome_build,
    pseudocount = pseudocount,
    counts_type = counts_type
  )
  
  if (!is_batch) {
    # A pooled ATAC file (cell_metadata or barcode_labels given) takes
    # replicate_labels as a column name or one value per cell, so the
    # one-value-per-file rule below only applies to the non-pooled case
    atac_pooled <- modality == "ATAC" && (!is.null(cell_metadata) || !is.null(barcode_labels))
    if (!atac_pooled && !is.null(replicate_labels) && length(replicate_labels) > 1 && (modality != "RNA" || rna_bam) && !atac_object) {
      stop("replicate_labels must be a single value for a single input (length ",
           length(replicate_labels), " given). To run several files, pass a vector ",
           "of files as input.", call. = FALSE)
    }
    if (is_signal_table) {
      if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Classifying a ", modality,
                            " signal table of ", nrow(input), " replicate(s)..")
      results <- .predictSexFromSignal(
        signal = input, male_threshold = resolved_male_threshold,
        female_threshold = resolved_female_threshold, pseudocount = pseudocount,
        reported_sex = reported_sex, min_cells = min_cells
      )
    } else {
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Predicting sex for a single ",
                          modality, " input..")
    results <- .predictSexOne(
      input = input, modality = modality, markers = markers,
      male_threshold = resolved_male_threshold, female_threshold = resolved_female_threshold,
      pseudocount = pseudocount, reported_sex = reported_sex,
      replicate_labels = replicate_labels, barcode_labels = barcode_labels,
      cell_metadata = cell_metadata, min_total_signal = min_total_signal,
      min_female_markers_in_dataset = min_female_markers_in_dataset,
      min_male_markers_in_dataset = min_male_markers_in_dataset,
      min_markers_in_replicate = min_markers_in_replicate,
      use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
      n_cells = n_cells_per_replicate
    )
    }
    calibration <- .applyAutoThresholds(results, auto_threshold, pseudocount,
                                        defaults[[modality]]$male, defaults[[modality]]$female,
                                        check_thresholds = !normalized,
                                        check_direction = modality == "RNA", species = species)
    .warnDefaultsWithOwnMarkers(calibration, female_markers, male_markers)
    if (atac_matrix) .warnDefaultsWithMatrix(calibration)
    if (normalized) calibration <- .refuseDefaultThresholds(calibration, counts_type)
    .reportThresholds(calibration, verbose)
    parameters$male_threshold <- if (auto_threshold) calibration$male_threshold else male_threshold
    parameters$female_threshold <- if (auto_threshold) calibration$female_threshold else female_threshold
    parameters$threshold_method <- calibration$method
    parameters$threshold_note <- calibration$note
    if ("reported_sex" %in% names(calibration$results)) {
      .reportUnrecognizedReportedSex(calibration$results$reported_sex, verbose)
    }
    out <- list(results = calibration$results, parameters = parameters)
    if (!is.null(donor_labels)) {
      donor_map <- .resolveDonorLabels(donor_labels, out$results, input, replicate_labels, cell_metadata)
      d <- .addDonors(out$results, donor_map, verbose)
      out$results <- d$results
      out$donors <- d$donors
    }
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Done.")
    return(out)
  }
  
  # --- Batch mode: modality is "ATAC" or "WGS", input is a vector of files ---
  n <- length(input)
  # Pooled ATAC in batch mode: the same cell_metadata / per-cell vectors
  # apply to every file, so they are passed whole rather than one per file
  batch_pooled <- modality == "ATAC" && (!is.null(cell_metadata) || !is.null(barcode_labels))

  if (!batch_pooled && !is.null(reported_sex) && length(reported_sex) != n) {
    stop("reported_sex must be the same length as input (", n, " files), got ",
         length(reported_sex), ". Batch mode matches reported_sex to input ",
         "positionally, not by name.", call. = FALSE)
  }
  if (!batch_pooled && !is.null(donor_labels) && is.null(names(donor_labels)) && length(donor_labels) != n) {
    stop("donor_labels must be the same length as input (", n, " files), got ", length(donor_labels),
         ", or a named vector (names = replicate names).", call. = FALSE)
  }
  if (!batch_pooled && !is.null(replicate_labels) && length(replicate_labels) != n) {
    stop("replicate_labels must be the same length as input (", n, " files), got ",
         length(replicate_labels), ".", call. = FALSE)
  }

  run_one <- function(i) {
    this_reported_sex <- if (is.null(reported_sex)) NULL
      else if (batch_pooled) reported_sex else reported_sex[[i]]
    this_replicate_label <- if (is.null(replicate_labels)) NULL
      else if (batch_pooled) replicate_labels else replicate_labels[[i]]
    tryCatch(
      .predictSexOne(
        input = input[[i]], modality = modality, markers = markers,
        male_threshold = resolved_male_threshold, female_threshold = resolved_female_threshold,
        pseudocount = pseudocount, reported_sex = this_reported_sex,
        replicate_labels = this_replicate_label, barcode_labels = barcode_labels,
        cell_metadata = cell_metadata, min_total_signal = min_total_signal,
        min_female_markers_in_dataset = min_female_markers_in_dataset,
        min_male_markers_in_dataset = min_male_markers_in_dataset,
        min_markers_in_replicate = min_markers_in_replicate,
        use_assay = use_assay, use_layer = use_layer, min_cells = min_cells
      ),
      error = function(e) tibble::tibble(
        replicate = if (!is.null(this_replicate_label) && !batch_pooled) this_replicate_label
        else tools::file_path_sans_ext(basename(input[[i]])),
        male_signal = NA_real_, female_signal = NA_real_,
        ratio = NA_real_, predicted_sex = NA_character_,
        error = conditionMessage(e)
      )
    )
  }
  
  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Predicting sex for a batch of ",
                        n, " ", modality, " file", ifelse(n == 1, "", "s"), "..")
  
  if (n_cores > 1) {
    if (!requireNamespace("pbmcapply", quietly = TRUE)) {
      stop("Package 'pbmcapply' is required for n_cores > 1 (install.packages('pbmcapply'))", call. = FALSE)
    }
    results_list <- pbmcapply::pbmclapply(seq_len(n), run_one, mc.cores = n_cores)
  } else if (verbose && requireNamespace("pbmcapply", quietly = TRUE)) {
    results_list <- pbmcapply::pbmclapply(seq_len(n), run_one, mc.cores = 1)
  } else {
    results_list <- lapply(seq_len(n), run_one)
  }
  
  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Done.")
  
  combined <- dplyr::bind_rows(results_list)
  calibration <- .applyAutoThresholds(combined, auto_threshold, pseudocount,
                                      defaults[[modality]]$male, defaults[[modality]]$female,
                                      check_thresholds = !normalized,
                                      check_direction = modality == "RNA", species = species)
  .warnDefaultsWithOwnMarkers(calibration, female_markers, male_markers)
  if (atac_matrix) .warnDefaultsWithMatrix(calibration)
  .reportThresholds(calibration, verbose)
  parameters$male_threshold <- if (auto_threshold) calibration$male_threshold else male_threshold
  parameters$female_threshold <- if (auto_threshold) calibration$female_threshold else female_threshold
  parameters$threshold_method <- calibration$method
  parameters$threshold_note <- calibration$note
  if ("reported_sex" %in% names(calibration$results)) {
    .reportUnrecognizedReportedSex(calibration$results$reported_sex, verbose)
  }
  
  out <- list(results = calibration$results, parameters = parameters)
  if (!is.null(donor_labels)) {
    donor_map <- .resolveDonorLabels(donor_labels, out$results, input, replicate_labels, cell_metadata,
                                     n_files = if (batch_pooled) NULL else n)
    d <- .addDonors(out$results, donor_map, verbose)
    out$results <- d$results
    out$donors <- d$donors
  }
  out
}

# One input (one file, or one RNA object): extraction, classification and the
# optional reported_sex mismatch check, with markers and thresholds resolved.
.predictSexOne <- function(input, modality, markers,
                           male_threshold, female_threshold, pseudocount,
                           reported_sex, replicate_labels, barcode_labels,
                           cell_metadata, min_total_signal, min_female_markers_in_dataset,
                           min_male_markers_in_dataset, min_markers_in_replicate,
                           use_assay, use_layer, min_cells, n_cells = NULL) {
  # Pooled ATAC (cell_metadata or barcode_labels given): replicate_labels and
  # reported_sex are per-cell column names or vectors, passed to extractATAC()
  atac_pooled <- modality == "ATAC" && (!is.null(cell_metadata) || !is.null(barcode_labels))
  atac_object <- modality == "ATAC" && .isATACObject(input)
  # A named reported_sex is one value per replicate, checked after extraction;
  # a column name or per-cell vector is resolved by extractATACObject()
  object_reported <- if (atac_object && is.null(names(reported_sex))) reported_sex else NULL
  
  signal <- if (atac_object) {
    extractATACObject(input, markers, replicate_labels = replicate_labels, reported_sex = object_reported,
                      use_assay = use_assay, min_total_signal = min_total_signal,
                      min_markers_in_replicate = min_markers_in_replicate)
  } else if (atac_pooled) {
    extractATAC(input, markers, cell_metadata = cell_metadata,
                replicate_labels = replicate_labels, reported_sex = reported_sex,
                barcode_labels = barcode_labels, min_total_signal = min_total_signal,
                min_markers_in_replicate = min_markers_in_replicate)
  } else {
    switch(modality,
           ATAC = extractATAC(input, markers,
                              min_total_signal = min_total_signal,
                              min_markers_in_replicate = min_markers_in_replicate),
           WGS  = extractWGS(input, markers),
           RNA  = if (is.character(input) && .isBamPath(input)) {
             extractRNABam(input, markers, min_total_signal = min_total_signal,
                           min_markers_in_replicate = min_markers_in_replicate)
           } else extractRNA(object = input, markers = markers, replicate_labels = replicate_labels,
                             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
                             min_total_signal = min_total_signal,
                             min_male_markers_in_dataset = min_male_markers_in_dataset,
                             min_female_markers_in_dataset = min_female_markers_in_dataset,
                             min_markers_in_replicate = min_markers_in_replicate,
                             n_cells_per_replicate = n_cells)
    )
  }
  
  # extractATAC()/extractWGS() name the replicate after the file;
  # replicate_labels, if given, replaces that name
  if (!atac_pooled && !atac_object && (modality %in% c("ATAC", "WGS") || (is.character(input) && .isBamPath(input))) &&
      !is.null(replicate_labels)) {
    signal$replicate <- replicate_labels
  }
  
  # Pooled ATAC: reported_sex was already resolved by extractATAC()
  if (atac_pooled || !is.null(object_reported)) reported_sex <- NULL
  if (is.null(reported_sex) && "reported_sex" %in% names(signal)) {
    reported_sex <- stats::setNames(signal$reported_sex, signal$replicate)
    signal$reported_sex <- NULL
  }
  
  evidence_ok <- if (!is.null(signal[["evidence_ok"]])) signal[["evidence_ok"]] else TRUE
  
  cls <- classifySex(
    male_signal = signal$male_signal,
    female_signal = signal$female_signal,
    pseudocount = pseudocount,
    male_threshold = male_threshold,
    female_threshold = female_threshold,
    evidence_ok = evidence_ok
  )
  
  output <- dplyr::bind_cols(signal, cls[, c("ratio", "predicted_sex")])
  
  if (!is.null(reported_sex) && modality == "RNA" && inherits(input, "MarchRProject") && is.null(names(reported_sex))) {
    reported_sex <- .marchrReportedSex(input, reported_sex, replicate_labels, use_assay)
  }
  if (!is.null(reported_sex)) {
    output <- .addSexMismatch(output, input, modality, reported_sex, replicate_labels)
  }
  
  output
}

# Normalized input: no calls from the count-based default thresholds ---------------------------
#
# When automatic calibration fell back to the modality defaults (which were
# set on counts), M/F/ambiguous calls become "uncalibrated" (the ratio is
# kept) and sex_mismatch becomes NA. Manual and calibrated thresholds pass
# through unchanged.
.refuseDefaultThresholds <- function(calibration, counts_type) {
  if (!calibration$method %in% c("default", "single_class_default")) return(calibration)
  res <- calibration$results
  callable <- !is.na(res$predicted_sex) & res$predicted_sex %in% c("M", "F", "ambiguous")
  res$predicted_sex[callable] <- "uncalibrated"
  if ("sex_mismatch" %in% names(res)) res$sex_mismatch[callable] <- NA
  if (any(callable)) {
    warning("Input is ", counts_type, " (counts_type), and the thresholds could not ",
            "be set automatically (too few replicates with a reported sex, or the replicates ",
            "do not split into two clear groups). The default thresholds are for raw ",
            "counts, so ", sum(callable), " replicate(s) are labeled 'uncalibrated' ",
            "instead of M/F (ratio kept). Give reported_sex for more replicates, or ",
            "set male_threshold/female_threshold by hand.", call. = FALSE)
  }
  calibration$results <- res
  calibration$male_threshold <- NA_real_
  calibration$female_threshold <- NA_real_
  calibration$method <- "uncalibrated"
  calibration
}

# Is input a signal table (already-extracted signal, one row per replicate)?
.isSignalTable <- function(x) {
  is.data.frame(x) && all(c("replicate", "male_signal", "female_signal") %in% names(x))
}

# Classifies a signal table (see predictSex()'s "Signal-table input"
# section): validates it, applies the n_cells/min_cells check, resolves
# reported_sex (argument or column) and classifies with the first-pass
# thresholds. Calibration follows in predictSex(), as for any other input.
.predictSexFromSignal <- function(signal, male_threshold, female_threshold,
                                  pseudocount, reported_sex, min_cells) {
  signal <- tibble::as_tibble(signal)
  if (nrow(signal) == 0) stop("The signal table has no rows.", call. = FALSE)
  signal$replicate <- as.character(signal$replicate)
  if (anyNA(signal$replicate) || anyDuplicated(signal$replicate)) {
    stop("The signal table's replicate values must be unique and not NA (duplicated: ",
         paste(utils::head(unique(signal$replicate[duplicated(signal$replicate)]), 5),
               collapse = ", "), ").", call. = FALSE)
  }
  for (col in c("male_signal", "female_signal")) {
    v <- signal[[col]]
    if (!is.numeric(v) && !all(is.na(v))) stop("The signal table's ", col, " column must be numeric.", call. = FALSE)
    if (any(v < 0, na.rm = TRUE)) stop("The signal table's ", col, " column has negative values.", call. = FALSE)
    signal[[col]] <- as.numeric(v)
  }
  
  # reported_sex: a column name, a vector (named by replicate, or one per
  # row), or a reported_sex column already in the table
  if (is.character(reported_sex) && length(reported_sex) == 1 && reported_sex %in% names(signal)) {
    reported_sex <- stats::setNames(as.character(signal[[reported_sex]]), signal$replicate)
  } else if (is.null(reported_sex) && "reported_sex" %in% names(signal)) {
    reported_sex <- stats::setNames(as.character(signal$reported_sex), signal$replicate)
  }
  
  evidence_ok <- if ("evidence_ok" %in% names(signal)) {
    !is.na(signal$evidence_ok) & as.logical(signal$evidence_ok)
  } else {
    rep(TRUE, nrow(signal))
  }
  if (!is.null(min_cells) && "n_cells" %in% names(signal)) {
    evidence_ok <- evidence_ok & (is.na(signal$n_cells) | signal$n_cells >= min_cells)
  }
  
  signal <- signal[, setdiff(names(signal), c("ratio", "predicted_sex", "sex_mismatch",
                                              "reported_sex", "evidence_ok")), drop = FALSE]
  signal$evidence_ok <- evidence_ok
  
  cls <- classifySex(
    male_signal = signal$male_signal, female_signal = signal$female_signal,
    pseudocount = pseudocount, male_threshold = male_threshold,
    female_threshold = female_threshold, evidence_ok = evidence_ok
  )
  output <- dplyr::bind_cols(signal, cls[, c("ratio", "predicted_sex")])
  # Rows that failed extraction (batch mode's error column) keep NA calls
  if ("error" %in% names(output)) {
    failed <- !is.na(output$error)
    output$ratio[failed] <- NA_real_
    output$predicted_sex[failed] <- NA_character_
  }
  
  if (!is.null(reported_sex)) {
    output <- .addSexMismatch(output, NULL, "signal_table", reported_sex)
  }
  output
}

# Resolves reported_sex (metadata column name, named vector, or unnamed
# vector) and adds the reported_sex and sex_mismatch columns.
.addSexMismatch <- function(output, input, modality, reported_sex, replicate_labels = NULL) {
  is_metadata_col_name <- is.character(reported_sex) && length(reported_sex) == 1 &&
    modality == "RNA" && .hasMetadataColumn(input, reported_sex)
  is_named <- !is.null(names(reported_sex))
  
  resolved <- if (is_metadata_col_name) {
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a metadata column name, but replicate_labels ",
           "was not. replicate_labels is needed to turn per-cell values into one ",
           "value per replicate.", call. = FALSE)
    }
    .collapsePerCellToReplicate(
      .resolveMetadataColumn(input, reported_sex),
      .resolveMetadataColumn(input, replicate_labels),
      output$replicate
    )
  } else if (is_named) {
    unname(reported_sex[output$replicate])
  } else if (modality == "RNA" && !is.character(input)) {
    # Unnamed RNA vector: one value per cell, reduced to one per replicate
    # with the replicate_labels used for pseudobulking
    n_cells <- ncol(input)
    if (length(reported_sex) != n_cells) {
      stop("For RNA, an unnamed reported_sex vector must have one value per ",
           "cell (", n_cells, " cells in `input`); got length ", length(reported_sex),
           ". If you have one value per replicate, give a named vector (names = ",
           "replicate labels) or a metadata column name instead.", call. = FALSE)
    }
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a per-cell vector, but replicate_labels ",
           "was not. replicate_labels is needed to turn per-cell values into one ",
           "value per replicate.", call. = FALSE)
    }
    .collapsePerCellToReplicate(
      reported_sex,
      .resolveMetadataColumn(input, replicate_labels),
      output$replicate
    )
  } else {
    if (length(reported_sex) != nrow(output)) {
      stop("reported_sex must be a metadata column name, a named vector matched ",
           "by replicate, or an unnamed vector the same length as the output (",
           nrow(output), " row(s)).", call. = FALSE)
    }
    as.character(reported_sex)
  }
  
  output$reported_sex <- resolved
  reported_std <- .standardizeReportedSex(resolved)
  output$sex_mismatch <- .isSexMismatch(output$predicted_sex, resolved)
  output
}

# Reports how many replicates have a reported_sex that is not M, F or mixed
# ("unknown", blank, NA), which is treated as missing. Called once on the
# final results, so batch mode gives one message rather than one per file.
.reportUnrecognizedReportedSex <- function(reported_sex, verbose) {
  if (!verbose || is.null(reported_sex)) return(invisible(NULL))
  n_unrecognized <- sum(is.na(.standardizeReportedSex(reported_sex)))
  if (n_unrecognized > 0) {
    message(format(Sys.time(), "%Y-%m-%d %X"), " : Reported sex was not recognized as male or ",
            "female for ", n_unrecognized, " of ", length(reported_sex),
            " replicate(s), treated as missing.")
  }
  invisible(NULL)
}

# Replaces the female and/or male rows of a getSexMarkers() tibble with
# user-supplied markers; a class not supplied keeps its shipped rows.
.overrideMarkers <- function(markers, modality, female_markers, male_markers,
                             rna_bam = FALSE, genome_build = NULL) {
  build_rows <- function(x, cls) {
    if (is.null(x)) return(NULL)
    if (rna_bam) {
      if (is.data.frame(x)) {
        if (!all(c("chrom", "start", "end") %in% names(x))) {
          stop("For RNA BAM files, female_markers/male_markers given as data frames need chrom, ",
               "start and end columns.", call. = FALSE)
        }
        gene <- if ("gene" %in% names(x)) as.character(x$gene) else paste0(x$chrom, ":", x$start, "-", x$end)
        return(tibble::tibble(chrom = as.character(x$chrom), start = as.numeric(x$start),
                              end = as.numeric(x$end), class = cls, gene = gene))
      }
      x <- as.character(x)
      unknown <- setdiff(x, markers$gene)
      if (length(unknown) > 0) {
        stop("No coordinates for ", paste(unknown, collapse = ", "), " in the shipped ",
             genome_build, " genes (", paste(unique(markers$gene), collapse = ", "), "). Give other ",
             "genes as a data frame with chrom, start and end columns.", call. = FALSE)
      }
      out <- markers[markers$gene %in% x, , drop = FALSE]
      out$class <- cls
      return(out)
    }
    if (modality == "RNA" && is.data.frame(x)) {
      stop("Marker genes given as coordinates (a data frame) are only used for RNA BAM files; ",
           "for this input give gene symbols.", call. = FALSE)
    }
    if (modality == "ATAC") {
      if (!is.data.frame(x) || !all(c("chrom", "start", "end") %in% names(x))) {
        stop("For modality = 'ATAC', female_markers/male_markers must be data ",
             "frames with chrom/start/end columns.", call. = FALSE)
      }
      x <- x[, c("chrom", "start", "end")]
      x$class <- cls
      x
    } else if (modality == "WGS") {
      tibble::tibble(chrom = as.character(x), class = cls)
    } else {
      out <- tibble::tibble(gene = as.character(x), class = cls)
      # a shipped marker named again keeps its aliases (e.g. marmoset UTY)
      if ("aliases" %in% names(markers)) out$aliases <- markers$aliases[match(out$gene, markers$gene)]
      out
    }
  }
  
  female_rows <- build_rows(female_markers, "female")
  male_rows   <- build_rows(male_markers, "male")

  if (is.null(female_rows)) female_rows <- markers[markers$class == "female", , drop = FALSE]
  if (is.null(male_rows))   male_rows   <- markers[markers$class == "male", , drop = FALSE]

  id_col <- if (modality == "RNA") "gene" else "chrom"
  overlap <- intersect(female_rows[[id_col]], male_rows[[id_col]])
  if (length(overlap) > 0) {
    stop("The following marker(s) appear in both female_markers and ",
         "male_markers, which isn't a sensible marker set: ",
         paste(overlap, collapse = ", "), call. = FALSE)
  }
  
  tibble::as_tibble(dplyr::bind_rows(female_rows, male_rows))
}

# The default thresholds were set for the built-in markers; with your own
# markers the ratio can sit on another scale.
.warnDefaultsWithOwnMarkers <- function(calibration, female_markers, male_markers) {
  if ((!is.null(female_markers) || !is.null(male_markers)) && identical(calibration$method, "default")) {
    warning("Your own markers were given, but the calls use the default thresholds, which were set for the ",
            "built-in markers (", calibration$note, "). Give the reported sex for some replicates, or set ",
            "male_threshold/female_threshold by hand.", call. = FALSE)
  }
  invisible(NULL)
}

# Peak or tile count matrices measure the marker regions on another scale
# than the fragment counts the default ATAC thresholds were set on
.warnDefaultsWithMatrix <- function(calibration) {
  if (identical(calibration$method, "default")) {
    warning("The input is a peak or tile count matrix, but the calls use the default thresholds, which were ",
            "set on fragment counts in the marker regions (", calibration$note, "). Peaks and tiles also count ",
            "signal next to the regions, and tile matrices are often binary, so check the calls: give the ",
            "reported sex for some replicates, or set male_threshold/female_threshold by hand.", call. = FALSE)
  }
  invisible(NULL)
}

# Reports how automatic thresholds were chosen and their values (verbose only).
# Nothing is reported for thresholds given by hand, or for normalized input
# without thresholds, which already has its own warning.
.reportThresholds <- function(calibration, verbose) {
  if (!verbose || calibration$method %in% c("manual", "uncalibrated")) return(invisible(NULL))
  if (startsWith(calibration$method, "chrX_only")) {
    # Ratio thresholds written back as cutoffs on female_signal (pseudocount 1)
    message(format(Sys.time(), "%Y-%m-%d %X"), " : The matrix has no chrY features, so sex is called from the ",
            "female regions alone: female_signal is their count per million counts on ",
            .CHRX_ONLY[[if (!is.null(calibration$species) && calibration$species %in% names(.CHRX_ONLY))
              calibration$species else "human"]]$reference, ". Thresholds: ",
            if (calibration$method == "chrX_only_two_groups") "set from the male and female groups in the data"
            else "default cutoffs",
            " (male below ", signif(calibration$cutoffs[["male_below"]], 3),
            ", female from ", signif(calibration$cutoffs[["female_from"]], 3), ").")
    return(invisible(NULL))
  }
  how <- if (!is.na(calibration$note)) {
    calibration$note
  } else {
    switch(calibration$method,
           two_groups = "set from the male and female groups of replicates in the data",
           reported_sex_calibration = "fitted to the reported sex",
           one_group_reported = "one group of replicates, named by the reported sex",
           single_class_default = paste0("one marker class is absent, so fixed cutoffs on ",
                                         "the other class's signal are used"),
           "default thresholds used")
  }
  message(format(Sys.time(), "%Y-%m-%d %X"), " : Thresholds: ", how,
          " (male > ", signif(calibration$male_threshold, 3),
          ", female <= ", signif(calibration$female_threshold, 3), ").")
  invisible(NULL)
}

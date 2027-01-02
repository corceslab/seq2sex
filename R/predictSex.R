#' Predict sex from sequencing data
#'
#' Measures male and female marker signal in each sample and calls it `"M"`,
#' `"F"`, `"ambiguous"` or `"insufficient_evidence"`. A vector of file paths
#' is run as a batch, and all files are classified together.
#'
#' @param input the data to classify. File inputs can be a vector of paths
#'   (batch mode).
#'   \itemize{
#'     \item `"ATAC"`: a fragment file or indexed BAM/CRAM (see
#'     `extractATAC()`); a Signac object, ArchR or MarchR project, or BPCells
#'     fragments (see `extractATACObject()`); or a peak or tile count matrix,
#'     as a file or an object (see `extractATACMatrix()`).
#'     \item `"RNA"`: a Seurat, SingleCellExperiment, SummarizedExperiment or
#'     MarchR object, a matrix, Cell Ranger output or count files (see
#'     `extractRNA()`); or indexed BAM/CRAM files, one sample per file (see
#'     `extractRNABam()`).
#'     \item `"WGS"`: an indexed BAM/CRAM file (see `extractWGS()`).
#'     \item Any modality: a signal table with columns `sample`, `male_signal`
#'     and `female_signal` (see "Signal-table input").
#'   }
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#' @param species one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any
#'   *Macaca*), `"marmoset"`, `"rat"`. Only human and mouse have markers for
#'   every modality. The others have RNA markers only. For other modalities,
#'   species or builds, give both `female_markers` and `male_markers` (for an
#'   unlisted species, pick the closest one). Gene symbols match exactly
#'   (`"Xist"` is not `"XIST"`). A marker found only in another letter case
#'   usually means the wrong species, and the message says so.
#' @param counts_type for RNA count input (an object, matrix or count files)
#'   or a signal table: `"raw"` (default) for counts, including non-integer
#'   ones such as Salmon's, or `"normalized"` for linear-scale values such as
#'   CPM. Undo log transforms first (for example with `expm1()`). Normalized
#'   data has no default thresholds and skips `min_marker_reads_per_sample`.
#'   Ignored with a warning for ATAC, WGS and BAM input.
#' @param genome_build needed for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`,
#'   `"mm39"`) and for RNA BAM files (builds listed in `getSexMarkers()`),
#'   unless both `female_markers` and `male_markers` are given (as data
#'   frames for RNA BAM files). Not used for other RNA input or `"WGS"`.
#' @param female_markers,male_markers optional replacements for the shipped
#'   markers (see `getSexMarkers()`):
#'   \itemize{
#'     \item `"RNA"`: gene symbols. For BAM files, the symbols must be among
#'     the shipped genes for `genome_build`. Give other genes as a data frame
#'     with `chrom`, `start` and `end` (BED coordinates) and optionally
#'     `gene`.
#'     \item `"WGS"`: chromosome names, such as `"chrX"`.
#'     \item `"ATAC"`: a data frame with `chrom`, `start`, `end` and
#'     optionally `name` (a label for [plotMarkers()]).
#'   }
#'   With both given, any species and build works (except RNA BAM with genes
#'   by name). With one given, the other class uses the shipped markers. A
#'   marker cannot be in both. Your own markers have no default thresholds,
#'   and for ATAC they turn off the chrX-only call and `mixed_signal`.
#' @param male_threshold,female_threshold ratio cutoffs. A sample is `"M"` if
#'   `ratio > male_threshold`, `"F"` if `ratio <= female_threshold`, and
#'   `"ambiguous"` in between. Give both as numbers, or leave both `NULL`
#'   (default) or `"auto"` to choose them automatically (see "Thresholds").
#'   Setting only one is an error.
#' @param pseudocount added to both signals before taking the ratio. Default
#'   `NULL` uses 1, or 0 for `"WGS"` (a WGS sample with no chrX signal is
#'   `"insufficient_evidence"`). With a marker class absent, 0 becomes 1, with
#'   a warning. A pseudocount large compared with the signal pulls ratios
#'   toward 1, and samples with both signals below it are not called (see
#'   "Thresholds"). Below 1, a warning is given for calls with both signals
#'   below 1.
#' @param reported_sex optional known sex, used only to check the calls (see
#'   "Reported sex"). Adds `reported_sex` and `sex_mismatch` columns. Default
#'   `NULL` skips the check. Accepted forms:
#'   \itemize{
#'     \item A vector named by sample (any input).
#'     \item One value per file, by position (vector of single-sample files),
#'     or one value for a single ATAC or WGS file.
#'     \item A cell metadata column name: RNA Seurat, SingleCellExperiment or
#'     MarchR, ATAC `cell_metadata`, Signac, ArchR or MarchR.
#'     \item One value per cell, reduced to one per sample with
#'     `sample_labels`: RNA objects, ATAC with `cell_metadata` or
#'     `barcode_labels`, Signac, ArchR or BPCells fragments.
#'   }
#'   For an RNA object, an unnamed vector is read as one value per cell; give
#'   one value per sample as a vector named by sample.
#' @param sample_labels how samples are named or grouped:
#'   \itemize{
#'     \item RNA object: a metadata column name, or one sample per column
#'     (cell). Default for a bulk `SummarizedExperiment`: its column names.
#'     MarchR takes a column name only (default: one sample per dataset).
#'     \item Files: one name per file, in order, replacing names taken from
#'     the file names. These must be unique. A count file with several
#'     samples keeps their names. For one Cell Ranger folder or file, one
#'     value per cell barcode splits it into samples.
#'     \item ATAC with `cell_metadata` or `barcode_labels`: a column name in
#'     `cell_metadata`, or one value per cell.
#'     \item Signac, ArchR, MarchR or BPCells fragment input: a cell metadata
#'     column name (not BPCells), or one value per cell (not MarchR; for
#'     BPCells in the order of `BPCells::cellNames()`). Defaults: one sample
#'     per fragment file (Signac), the `Sample` column (ArchR), one per
#'     dataset (MarchR), or all cells together (BPCells).
#'   }
#' @param donor_labels optional donor of each sample (each sample from one
#'   donor). Adds a `donor` column and a `donors` table, and warns when one
#'   donor's samples are called both `"M"` and `"F"`. Give a vector named by
#'   sample, or one value per sample in the order the samples first appear; a
#'   column name or per-cell vector for a signal table,
#'   `cell_metadata`, or a Seurat or SingleCellExperiment `input` (with
#'   `sample_labels` given the same way); or one donor per file in ATAC/WGS
#'   batch mode. Default `NULL`.
#' @param barcode_labels `"ATAC"` only, to split a pooled multi-donor fragment
#'   file into one pseudobulk per sample: a column name in `cell_metadata`,
#'   or one value per cell that matches the file's barcodes exactly. Default
#'   `NULL`.
#' @param cell_metadata `"ATAC"` only: a data frame with one row per cell,
#'   for a pooled multi-donor fragment file. Not needed when `barcode_labels`
#'   and `sample_labels` are vectors. Default `NULL`.
#' @param min_marker_reads_per_sample minimum reads on all sex markers
#'   (`marker_reads` column) for a sample to be called. Below it the sample
#'   is `"insufficient_evidence"`. `NULL` (default) uses 50 for ATAC, 20 for
#'   RNA and 500 for WGS. Not applied to normalized data, an ATAC peak matrix
#'   without chrY, or RNA with one marker class absent.
#' @param use_assay the assay to read from an object. Default `NULL` uses
#'   the active assay (Seurat), `"counts"`, or `"GeneExpressionMatrix"`
#'   (MarchR RNA). For ATAC, see `extractATACObject()` and
#'   `extractATACMatrix()`.
#' @param use_layer `"RNA"` only, for a Seurat `input`: the layer (formerly
#'   "slot") to read. Default `NULL` uses `"counts"`.
#' @param n_cores batch mode only: number of cores for
#'   `pbmcapply::pbmclapply()`. Default 1.
#' @param verbose print progress messages, including the chosen thresholds.
#'   Warnings are always shown. Default `TRUE`.
#'
#' @section Thresholds:
#' Each sample gets
#' `ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`.
#' `parameters$threshold_method` records how the cutoffs were set:
#' \itemize{
#'   \item `"manual"`: both thresholds given.
#'   \item `"auto_detected"`: samples with enough evidence are split into a
#'   low and a high group on `log10(ratio)`. The groups are used when each
#'   has at least 2 samples, they straddle the default thresholds, and they
#'   are at least 70% of the usual male-female distance apart (about
#'   300-fold for RNA, 500-fold for ATAC, 5-fold for WGS). With normalized
#'   data or your own markers, they must be at least 10x apart, well
#'   separated relative to their spread, and the high group needs 10x the
#'   male signal of the low group, which needs 10x the female signal of the
#'   high group. The thresholds use the group medians, and the
#'   middle 30% between them is `"ambiguous"`.
#'   \item `"default"`: for the built-in markers on raw counts when no groups
#'   are found. RNA: male > 2, female <= 0.1. ATAC: male > 0.5,
#'   female <= 0.1. WGS: male > 0.5, female <= 0.2.
#'   \item `"uncalibrated"`: normalized data or your own markers, and no
#'   groups found. `ratio` is kept, `predicted_sex` is `"uncalibrated"` and
#'   a warning is given. Set the thresholds by hand to get calls.
#' }
#' For RNA with the built-in markers on raw counts (default or auto-detected
#' thresholds), a sample whose female markers are measured but read zero is
#' `"M"` only if
#' `male_signal` is above 10 CPM, and `"ambiguous"` otherwise.
#'
#' With both marker classes (default or auto-detected thresholds), a sample
#' whose male and female signal are both below the pseudocount is
#' `"ambiguous"`: its ratio is then between 0.5 and 2 whatever the data, so it
#' says little about sex. With a pseudocount below 1, a warning is given if
#' samples with both signals below 1 are still called `"M"` or `"F"`.
#'
#' A warning is given when most samples are `"ambiguous"` with the default
#' thresholds. `parameters$threshold_note` explains the thresholds used and
#' counts samples changed by these two rules.
#'
#' @section One marker class:
#' `parameters$markers_used` is `"both"` unless one marker class is missing:
#' \itemize{
#'   \item RNA, `"male_only"` or `"female_only"`: one class is absent from the
#'   data (see `extractRNA()`). Default cutoffs: without female markers,
#'   `"M"` if `male_signal` > 10 CPM and `"F"` if <= 1 CPM. Without male
#'   markers, `"F"` if `female_signal` >= 20 CPM and `"M"` if < 2 CPM. A call
#'   based on missing signal (`"F"` without female markers, `"M"` without
#'   male markers) needs the measured markers to expect at least 10 reads at
#'   the cutoff, or the sample is `"insufficient_evidence"`. On normalized
#'   input (`counts_type = "normalized"`) the depth of such a call cannot be
#'   checked, so it is always `"insufficient_evidence"`. Samples with and
#'   without a marker class must be run in separate calls.
#'   \item ATAC, `"female_only"`: a human or mouse peak matrix without chrY
#'   (see `extractATACMatrix()`). `female_signal` is about 20-30x higher in
#'   females. Cutoffs: human `"M"` below 1,500 and `"F"` from 5,500, mouse
#'   `"M"` below 200 and `"F"` from 1,000. Thresholds cannot be set by hand,
#'   and matrices with and without chrY cannot share a batch. Tissue with
#'   cells of both sexes, such as placenta, can make a male look female.
#' }
#' These cutoffs are stored as ratio thresholds, so `ratio` and the plots
#' stay consistent.
#'
#' @section Reported sex:
#' `reported_sex` never sets the thresholds. It is compared with the calls,
#' with a warning when fewer than 75% of samples with a reported sex fall in
#' the matching group. Whole values are read, ignoring case: `"M"`, `"male"`,
#' `"males"`, `"man"`, `"men"`, `"boy"` give male; `"F"`, `"female"`,
#' `"females"`, `"woman"`, `"women"`, `"girl"` give female. Other values, such
#' as `"unknown"` or `"missing"`, count as missing.
#'
#' A mixed value marks a sample known to hold cells of both sexes, such as a
#' pool of donors. Accepted, ignoring case: `"mixed"`, `"mix"`, `"both"`,
#' `"ambiguous"`, `"pooled mixed"`, `"mixed sex"`, `"mixed sexes"`, and pairs
#' joined by `/`, `+`, `&` or `and` (with or without spaces), such as
#' `"M/F"`, `"F+M"`, `"male & female"` or `"males and females"`. Mixed
#' samples are left out when setting thresholds. Their expected call is
#' `"ambiguous"`, so an `"M"` or `"F"` call is a mismatch.
#'
#' Given per cell, a sample takes the reported sex of its cells. A sample
#' whose cells have different reported sexes becomes mixed; one whose cells
#' give a sex for some cells and none for others takes that sex. Both give a
#' warning.
#'
#' @section Signal-table input:
#' A data frame `input` with columns `sample` (unique), `male_signal` and
#' `female_signal` skips extraction. Use it to classify row-bound output of
#' several extractor calls together. Optional columns:
#' \itemize{
#'   \item `evidence_ok`: `FALSE` or `NA` rows become
#'   `"insufficient_evidence"`.
#'   \item `reported_sex`: used when the argument is `NULL`. The argument can
#'   also name another column.
#'   \item `absent_marker_class` and `error`, as written by the extractors
#'   and batch mode.
#' }
#' Columns `ratio`, `predicted_sex` and `sex_mismatch` from an earlier call
#' are replaced. Extraction arguments (`female_markers`, `male_markers`,
#' `sample_labels`, `barcode_labels`, `cell_metadata`, `use_assay`,
#' `use_layer`, `min_marker_reads_per_sample`) are ignored with a warning.
#'
#' @return a list with `results`, `parameters`, `time`, `marker_counts`
#'   and, with `donor_labels`, `donors`:
#'   \describe{
#'     \item{results}{a tibble with one row per sample: the extractor's
#'     columns (see `extractATAC()`, `extractRNA()`, `extractWGS()`), plus
#'     `ratio`, `predicted_sex` and, with `reported_sex`, `reported_sex` and
#'     `sex_mismatch`.
#'     \itemize{
#'       \item `predicted_sex`: `"M"`, `"F"`, `"ambiguous"`,
#'       `"insufficient_evidence"` or `"uncalibrated"`.
#'       \item `sex_mismatch`: `TRUE` when the call (including
#'       `"ambiguous"`) differs from the reported sex. `NA` without a
#'       reported sex or when the call is `"insufficient_evidence"` or
#'       `"uncalibrated"`.
#'       \item `mixed_signal`: `TRUE` when both male and female signal reach
#'       at least 10% (RNA) or 25% (ATAC) of their usual level, as from
#'       pooled donors, contamination, tumors or XXY. Calls are not changed,
#'       and a warning names the samples. Only for human and mouse RNA and
#'       human ATAC (needs `autosomal_reference_counts`), with built-in
#'       markers on raw counts and both marker classes. Skipped when the
#'       input's levels are over 10x the usual ones, as in an object holding
#'       only marker genes. `NA` without enough evidence.
#'       \item `error`: batch mode only. A failed file gets a row with `NA`
#'       signal and call and its error message.
#'     }}
#'     \item{parameters}{the values used: `modality`, `species`,
#'     `genome_build`, `pseudocount`, `counts_type`,
#'     `min_marker_reads_per_sample` (`NA` for a signal table, 0 for
#'     normalized data), `male_threshold`, `female_threshold`,
#'     `threshold_method`, `markers_used` and `threshold_note` (see
#'     "Thresholds").}
#'     \item{donors}{with `donor_labels`: one row per donor with
#'     `n_samples`, `n_M`, `n_F`, `n_ambiguous`, `n_not_called`, `donor_sex`
#'     (`"conflicting"` if both `"M"` and `"F"`, `NA` if neither) and
#'     `calls_agree` (`FALSE` if both, `TRUE` if two or more `"M"`/`"F"`
#'     calls agree, `NA` otherwise).}
#'     \item{time}{a one-row data frame of seconds (`difftime`): `total`,
#'     `step1_setup`, `step2_extraction` (0 for a signal table) and
#'     `step3_classification`.}
#'     \item{marker_counts}{the counts behind the signal: one row per sample
#'     and marker, with `sample`, `feature` (the gene, region or
#'     chromosome), `class` and `count` (reads; fragments for ATAC files;
#'     summed counts of the overlapping peaks or tiles for an ATAC matrix),
#'     and what the count is compared with: `library_size` (RNA),
#'     `autosomal_reference_counts` (ATAC with the built-in human or mouse
#'     markers; `NA` if the file lacks that chromosome) or `length` (WGS, the
#'     chromosome length in bases). In batch mode, `file` names the input
#'     file. Drawn by [plotMarkers()]. Not returned for a signal table.}
#'   }
#'
#' @examples
#' # RNA: a Seurat object, pseudobulked by sample
#' data(sample_data)
#' res <- predictSex(sample_data, modality = "RNA", species = "human",
#'                   sample_labels = "sample", reported_sex = "reported_sex",
#'                   verbose = FALSE)
#' res$results
#' res$parameters$threshold_method
#'
#' # WGS: indexed BAM files (needs samtools)
#' if (nzchar(Sys.which("samtools"))) {
#'   bams <- list.files(system.file("extdata", "sample_data", "WGS", package = "seq2sex"),
#'                      pattern = "\\.bam$", full.names = TRUE)
#'   predictSex(bams, modality = "WGS", species = "human", verbose = FALSE)$results
#' }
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
                       sample_labels = NULL,
                       donor_labels = NULL,
                       barcode_labels = NULL,
                       cell_metadata = NULL,
                       min_marker_reads_per_sample = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       counts_type = c("raw", "normalized"),
                       n_cores = 1,
                       verbose = TRUE) {
  time_start <- Sys.time()
  modality <- match.arg(modality)
  species <- match.arg(species)
  counts_type <- match.arg(counts_type)
  if (!is.null(min_marker_reads_per_sample)) .checkMinMarkerReads(min_marker_reads_per_sample)
  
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
  if (!auto_threshold &&
      !(is.finite(male_threshold) && is.finite(female_threshold) && male_threshold > 0 && female_threshold > 0 &&
        male_threshold > female_threshold)) {
    stop("male_threshold and female_threshold must be positive numbers with male_threshold greater than ",
         "female_threshold (got male ", format(male_threshold), ", female ", format(female_threshold), ").",
         call. = FALSE)
  }
  
  is_signal_table <- .isSignalTable(input)
  # A count matrix given as a data frame (numbers only) is read as a matrix
  if (is.data.frame(input) && !is_signal_table) {
    if (!all(vapply(input, is.numeric, logical(1)))) {
      stop("input is a data frame, but not a signal table (sample, male_signal, female_signal) and not all of its ",
           "columns are numbers. For a count matrix, give a matrix with features as rows and cells or samples as ",
           "columns (row names: gene symbols or region coordinates).", call. = FALSE)
    }
    input <- as.matrix(input)
  }
  # RNA from files: aligned reads (BAM/CRAM, one sample per file), Cell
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
  # A bulk SummarizedExperiment (e.g. a DESeqDataSet): one sample per column
  if (modality == "RNA" && is.null(sample_labels) && methods::is(input, "SummarizedExperiment") &&
      !methods::is(input, "SingleCellExperiment")) {
    sample_labels <- colnames(input)
  }
  is_batch <- file_input && length(input) > 1
  
  if (is_signal_table) {
    why <- "with a signal-table input (apply it when extracting)"
    .warnIfUnused(female_markers, "female_markers", why)
    .warnIfUnused(male_markers, "male_markers", why)
    .warnIfUnused(sample_labels, "sample_labels", why)
    .warnIfUnused(barcode_labels, "barcode_labels", why)
    .warnIfUnused(cell_metadata, "cell_metadata", why)
    .warnIfUnused(min_marker_reads_per_sample, "min_marker_reads_per_sample", paste0(why, "; use an evidence_ok column instead"))
    .warnIfUnused(use_assay, "use_assay", why)
    .warnIfUnused(use_layer, "use_layer", why)
    female_markers <- male_markers <- sample_labels <- barcode_labels <- cell_metadata <- NULL
    min_marker_reads_per_sample <- use_assay <- use_layer <- NULL
  }
  
  if (modality == "WGS" || (modality == "RNA" && !rna_bam)) {
    .warnIfUnused(genome_build, "genome_build", paste0("for modality = '", modality, "'",
                                                       if (modality == "RNA") " unless input is a BAM file"))
  }
  if (rna_bam) {
    why <- "for RNA BAM files"
    .warnIfUnused(use_assay, "use_assay", why)
    .warnIfUnused(use_layer, "use_layer", why)
    use_assay <- use_layer <- NULL
  }
  if (rna_files && !rna_bam) {
    why <- "for RNA count files"
    .warnIfUnused(use_assay, "use_assay", why)
    .warnIfUnused(use_layer, "use_layer", why)
    use_assay <- use_layer <- NULL
  }
  if (modality != "ATAC" || atac_object) {
    where <- if (atac_object) "with an ATAC object (the object's cell metadata is used)" else "outside modality = 'ATAC'"
    .warnIfUnused(barcode_labels, "barcode_labels", where)
    .warnIfUnused(cell_metadata, "cell_metadata", where)
    barcode_labels <- cell_metadata <- NULL
  }
  if (modality != "RNA" && !atac_object && !atac_matrix) {
    .warnIfUnused(use_assay, "use_assay", paste0(
      "outside modality = 'RNA' (for 'ATAC': a Signac object, a MarchR project or a peak or tile ",
      "matrix; not fragment, BAM or CRAM files)"))
    use_assay <- NULL
  }
  if (modality == "RNA" && !is_signal_table && !rna_files) {
    if (!methods::is(input, "Seurat")) {
      .warnIfUnused(use_layer, "use_layer", "unless input is a Seurat object")
      use_layer <- NULL
    }
  }
  if (modality != "RNA") {
    .warnIfUnused(use_layer, "use_layer", "outside modality = 'RNA'")
  }
  if (!(is.numeric(n_cores) && length(n_cores) == 1 && !is.na(n_cores) && n_cores >= 1)) {
    stop("n_cores must be a single whole number, 1 or more.", call. = FALSE)
  }
  if (!is_batch && n_cores > 1) {
    .warnIfUnused(n_cores, "n_cores",
                  "unless input is a vector of files; this call runs on one core")
  }
  
  if (!is_signal_table && counts_type == "normalized" && (modality != "RNA" || rna_bam)) {
    warning("counts_type = 'normalized' applies only to RNA count input (an object, a matrix or count ",
            "files); ", if (rna_bam) "BAM files" else paste(modality, "input"), " must be raw counts. ",
            "Treated as 'raw'.", call. = FALSE)
    counts_type <- "raw"
  }
  # A pooled ATAC file (cell_metadata or barcode_labels given) is split into
  # samples by cell; sample_labels and reported_sex are then per-cell
  # column names or vectors
  atac_pooled <- modality == "ATAC" && (!is.null(cell_metadata) || !is.null(barcode_labels))
  normalized <- counts_type == "normalized"
  # Minimum marker reads for a call: the default for the modality. Not applied
  # to normalized values, which are not read counts.
  if (!is_signal_table) {
    if (normalized) {
      if (!is.null(min_marker_reads_per_sample) && min_marker_reads_per_sample > 0) {
        warning("min_marker_reads_per_sample is not applied to normalized data (counts_type = 'normalized'), ",
                "which has no read counts.", call. = FALSE)
      }
      min_marker_reads_per_sample <- 0
    } else if (is.null(min_marker_reads_per_sample)) {
      min_marker_reads_per_sample <- .DEFAULT_MIN_MARKER_READS_PER_SAMPLE[[modality]]
    }
  }
  
  # Default thresholds of the modality. In auto mode they are placeholders for
  # the first classification; .applyAutoThresholds() recalibrates and
  # reclassifies afterwards.
  default_thresholds <- .DEFAULT_THRESHOLDS[[modality]]
  resolved_male_threshold   <- if (auto_threshold) default_thresholds[["male"]]   else male_threshold
  resolved_female_threshold <- if (auto_threshold) default_thresholds[["female"]] else female_threshold
  
  # Markers. A signal table is already extracted: no marker file is read.
  markers <- NULL
  if (!is_signal_table) {
    markers <- .resolveMarkers(modality, species, genome_build, female_markers, male_markers, rna_bam)
  }
  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : (Step 1/3) Checked inputs",
                        if (!is_signal_table) paste0(" and resolved ", species, " ", modality, " sex markers"), ".")
  
  # Thresholds, threshold_method and threshold_note are added after calibration
  parameters <- list(
    modality = modality,
    species = species,
    genome_build = genome_build,
    pseudocount = pseudocount,
    counts_type = counts_type,
    min_marker_reads_per_sample = if (is.null(min_marker_reads_per_sample)) NA_real_
      else min_marker_reads_per_sample
  )
  
  # Time of each step, in seconds: setup (until extraction starts), extraction
  # and classification; time_extract is set where extraction starts
  time_extract <- NULL
  finish <- function(results, n_files = NULL, marker_counts = NULL) {
    time_classify <- Sys.time()
    if (verbose) message(format(time_classify, "%Y-%m-%d %X"), " : (Step 3/3) Choosing thresholds and classifying.")
    out <- .finishPrediction(results, parameters = parameters, auto_threshold = auto_threshold,
                      male_threshold = male_threshold, female_threshold = female_threshold,
                      default_male = default_thresholds[["male"]], default_female = default_thresholds[["female"]],
                      counts_type = counts_type, species = species, atac_matrix = atac_matrix,
                      own_markers = !is.null(female_markers) || !is.null(male_markers),
                      donor_labels = donor_labels, input = input, sample_labels = sample_labels,
                      cell_metadata = cell_metadata, n_files = n_files, verbose = verbose)
    time_end <- Sys.time()
    secs <- function(from, to) as.difftime(as.numeric(difftime(to, from, units = "secs")), units = "secs")
    out$time <- data.frame(total = secs(time_start, time_end),
                           step1_setup = secs(time_start, time_extract),
                           step2_extraction = secs(time_extract, time_classify),
                           step3_classification = secs(time_classify, time_end))
    if (verbose) message(format(time_end, "%Y-%m-%d %X"), " : Done in ",
                         format(round(as.numeric(out$time$total), 1), nsmall = 1), " s.")
    attr(out$results, "marker_counts") <- NULL
    if (!is_signal_table && !is.null(marker_counts) && nrow(marker_counts) > 0) out$marker_counts <- marker_counts
    out
  }

  if (!is_batch) {
    if (!atac_pooled && !is.null(sample_labels) && length(sample_labels) > 1 && (modality != "RNA" || rna_bam) && !atac_object) {
      stop("sample_labels must be a single value for a single input (length ",
           length(sample_labels), " given). To run several files, pass a vector ",
           "of files as input.", call. = FALSE)
    }
    time_extract <- Sys.time()
    if (is_signal_table) {
      if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : (Step 2/3) Reading a ", modality,
                            " signal table of ", nrow(input), " sample(s).")
      results <- .predictSexFromSignal(
        signal = input, male_threshold = resolved_male_threshold,
        female_threshold = resolved_female_threshold, pseudocount = pseudocount,
        reported_sex = reported_sex
      )
    } else {
      if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : (Step 2/3) Extracting marker signal from a single ",
                            modality, " input.")
      results <- .quietUnless(verbose, .predictSexOne(
        input = input, modality = modality, markers = markers,
        male_threshold = resolved_male_threshold, female_threshold = resolved_female_threshold,
        pseudocount = pseudocount, reported_sex = reported_sex,
        sample_labels = sample_labels, barcode_labels = barcode_labels,
        cell_metadata = cell_metadata, min_marker_reads_per_sample = min_marker_reads_per_sample,
        use_assay = use_assay, use_layer = use_layer, atac_pooled = atac_pooled
      ))
    }
    return(finish(results, marker_counts = attr(results, "marker_counts")))
  }
  
  # --- Batch mode: input is a vector of files ---
  n <- length(input)
  # Pooled ATAC in batch mode: the same cell_metadata / per-cell vectors
  # apply to every file, so they are passed whole rather than one per file
  if (!atac_pooled && !is.null(reported_sex) && is.null(names(reported_sex)) && length(reported_sex) != n) {
    stop("reported_sex must be a named vector (names = sample names) or have one value per file (",
         n, " files), got length ", length(reported_sex), ".", call. = FALSE)
  }
  if (!atac_pooled && !is.null(donor_labels) && is.null(names(donor_labels)) && length(donor_labels) != n) {
    stop("donor_labels must be the same length as input (", n, " files), got ", length(donor_labels),
         ", or a named vector (names = sample names).", call. = FALSE)
  }
  if (!atac_pooled && !is.null(sample_labels) && length(sample_labels) != n) {
    stop("sample_labels must be the same length as input (", n, " files), got ",
         length(sample_labels), ".", call. = FALSE)
  }

  # The sample name of each file: sample_labels, or one taken from the
  # file path. Files that always give one sample (fragment, BAM/CRAM
  # files) get this name, so duplicates are found before anything is read.
  file_names <- if (!atac_pooled && !is.null(sample_labels)) as.character(sample_labels)
    else vapply(input, .sampleNameFromPath, character(1), USE.NAMES = FALSE)
  one_sample <- !atac_pooled & (modality == "WGS" | rna_bam |
    (modality == "ATAC" & !vapply(input, .isATACMatrixPath, logical(1), USE.NAMES = FALSE)))
  dup <- unique(file_names[one_sample][duplicated(file_names[one_sample])])
  if (length(dup) > 0) {
    stop("Several files would get the same sample name (", paste0("'", utils::head(dup, 5), "'", collapse = ", "),
         if (length(dup) > 5) ", ...", "), taken from ",
         if (is.null(sample_labels)) "the file paths" else "sample_labels",
         ". Give sample_labels with one unique name per file, in the order of input.", call. = FALSE)
  }

  # A named reported_sex is matched by sample name, and an unnamed one by
  # file, once all files are read (see .addBatchReportedSex())
  per_file_reported <- !atac_pooled && !is.null(reported_sex)

  error_row <- function(i, msg) tibble::tibble(
    sample = file_names[[i]],
    male_signal = NA_real_, female_signal = NA_real_,
    ratio = NA_real_, predicted_sex = NA_character_,
    error = msg
  )
  run_one <- function(i) {
    this_reported_sex <- if (per_file_reported) NULL else reported_sex
    this_sample_label <- if (atac_pooled) sample_labels
      else if (one_sample[[i]]) file_names[[i]]
      else if (!is.null(sample_labels)) sample_labels[[i]]
    tryCatch(
      .quietUnless(verbose, .predictSexOne(
        input = input[[i]], modality = modality, markers = markers,
        male_threshold = resolved_male_threshold, female_threshold = resolved_female_threshold,
        pseudocount = pseudocount, reported_sex = this_reported_sex,
        sample_labels = this_sample_label, barcode_labels = barcode_labels,
        cell_metadata = cell_metadata, min_marker_reads_per_sample = min_marker_reads_per_sample,
        use_assay = use_assay, use_layer = use_layer,
        atac_pooled = atac_pooled
      )),
      error = function(e) error_row(i, conditionMessage(e))
    )
  }
  
  time_extract <- Sys.time()
  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : (Step 2/3) Extracting marker signal from a batch of ",
                        n, " ", modality, " file", ifelse(n == 1, "", "s"), ".")
  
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
  # A parallel worker that stopped (e.g. out of memory) returns NULL or an
  # error object instead of a table: keep a row for its file
  for (i in seq_len(n)) {
    r <- results_list[[i]]
    if (!is.data.frame(r)) {
      results_list[[i]] <- error_row(i, if (inherits(r, "try-error")) {
        trimws(as.character(r))
      } else {
        "This file's parallel job stopped without a result (for example, it ran out of memory)."
      })
    }
  }
  
  # each file's counts, with the file they came from (sample names can repeat across files)
  marker_counts <- dplyr::bind_rows(lapply(seq_len(n), function(i) {
    mc <- attr(results_list[[i]], "marker_counts")
    if (!is.null(mc) && nrow(mc) > 0) mc$file <- as.character(input[[i]])
    mc
  }))
  combined <- dplyr::bind_rows(results_list)
  if (per_file_reported) {
    combined <- .addBatchReportedSex(combined, reported_sex, vapply(results_list, nrow, integer(1)))
  }
  if ("error" %in% names(combined)) {
    combined <- dplyr::relocate(combined, "error", .after = dplyr::last_col())
    failed <- !is.na(combined$error)
    if (all(failed)) {
      warning("All ", n, " files failed, so no sample has a call. The first error (", combined$sample[1], "): ",
              combined$error[1], call. = FALSE)
    } else if (any(failed)) {
      warning(sum(failed), " of ", n, " files failed and have no call (e.g. ", combined$sample[which(failed)[1]], ": ",
              combined$error[which(failed)[1]], "). See the error column of the results.", call. = FALSE)
    }
  }
  dup <- unique(combined$sample[duplicated(combined$sample)])
  if (length(dup) > 0) {
    warning("Sample names are not unique across files (", paste0("'", utils::head(dup, 5), "'", collapse = ", "),
            if (length(dup) > 5) ", ...", "), so reported_sex and donor_labels given by name cannot tell them ",
            "apart. Give each file's samples unique names with sample_labels.", call. = FALSE)
  }
  finish(combined, n_files = if (atac_pooled) NULL else n, marker_counts = marker_counts)
}

# Batch mode: adds reported_sex and sex_mismatch once all files are read. A
# named vector is matched by sample name; an unnamed one has one value per
# file and is used for files that gave one sample.
.addBatchReportedSex <- function(combined, reported_sex, rows_per_file) {
  if (!is.null(names(reported_sex))) {
    return(.addSexMismatch(combined, NULL, "batch", reported_sex))
  }
  file_of_row <- rep(seq_along(rows_per_file), rows_per_file)
  several <- which(rows_per_file > 1)
  if (length(several) > 0) {
    warning("reported_sex has one value per file, but ", length(several), " file(s) gave more than one sample ",
            "(e.g. file ", several[1], "), so their reported sex is NA. Give reported_sex as a named vector ",
            "(names = sample names) instead.", call. = FALSE)
  }
  per_row <- as.character(reported_sex)[file_of_row]
  per_row[file_of_row %in% several] <- NA_character_
  .addSexMismatch(combined, NULL, "batch", per_row)
}

# The end of predictSex(), shared by every input: chooses the thresholds and
# reclassifies, warns about thresholds that do not suit the input, records
# the parameters, and adds the donor table.
.finishPrediction <- function(results, parameters, auto_threshold, male_threshold, female_threshold,
                              default_male, default_female, counts_type, species, atac_matrix, own_markers,
                              donor_labels, input, sample_labels, cell_metadata, n_files, verbose) {
  normalized <- counts_type == "normalized"
  # The default thresholds were set for the built-in markers on raw counts
  no_defaults_why <- if (normalized) {
    "the input is normalized (counts_type)"
  } else if (own_markers) {
    "user-supplied markers were given"
  } else NULL
  calibration <- .applyAutoThresholds(results, auto_threshold, parameters$pseudocount, default_male,
                                      default_female, modality = parameters$modality, species = species,
                                      defaults_apply = is.null(no_defaults_why), no_defaults_why = no_defaults_why,
                                      male_threshold = male_threshold, female_threshold = female_threshold,
                                      normalized = normalized)
  if (atac_matrix) .warnDefaultsWithMatrix(calibration)
  .reportThresholds(calibration, verbose)
  parameters$pseudocount <- calibration$pseudocount
  parameters$male_threshold <- if (auto_threshold) calibration$male_threshold else male_threshold
  parameters$female_threshold <- if (auto_threshold) calibration$female_threshold else female_threshold
  parameters$threshold_method <- calibration$method
  parameters$markers_used <- calibration$markers_used
  parameters$threshold_note <- calibration$note
  if ("reported_sex" %in% names(calibration$results)) {
    .reportUnrecognizedReportedSex(calibration$results$reported_sex, verbose)
  }
  results <- calibration$results
  if (is.null(no_defaults_why)) {
    results <- .addMixedSignal(results, parameters$modality, species, calibration$markers_used)
  }
  out <- list(results = results, parameters = parameters)
  if (!is.null(donor_labels)) {
    donor_map <- .resolveDonorLabels(donor_labels, out$results, input, sample_labels, cell_metadata,
                                     n_files = n_files)
    d <- .addDonors(out$results, donor_map, verbose)
    out$results <- d$results
    out$donors <- d$donors
  }
  # So that the plotting functions draw the thresholds and pseudocount used
  # when given the results table alone
  attr(out$results, "modality") <- parameters$modality
  attr(out$results, "pseudocount") <- parameters$pseudocount
  attr(out$results, "male_threshold") <- parameters$male_threshold
  attr(out$results, "female_threshold") <- parameters$female_threshold
  out
}

# One input (one file, or one RNA object): extraction, classification and the
# optional reported_sex mismatch check, with markers and thresholds resolved.
.predictSexOne <- function(input, modality, markers,
                           male_threshold, female_threshold, pseudocount,
                           reported_sex, sample_labels, barcode_labels,
                           cell_metadata, min_marker_reads_per_sample, use_assay, use_layer,
                           atac_pooled = FALSE) {
  # Pooled ATAC (cell_metadata or barcode_labels given): sample_labels and
  # reported_sex are per-cell column names or vectors, passed to extractATAC()
  atac_object <- modality == "ATAC" && .isATACObject(input)
  # A named reported_sex is one value per sample, checked after extraction;
  # a column name or per-cell vector is resolved by extractATACObject()
  object_reported <- if (atac_object && is.null(names(reported_sex))) reported_sex else NULL
  
  signal <- if (atac_object) {
    extractATACObject(input, markers, sample_labels = sample_labels, reported_sex = object_reported,
                      use_assay = use_assay, min_marker_reads_per_sample = min_marker_reads_per_sample)
  } else if (atac_pooled) {
    extractATAC(input, markers, cell_metadata = cell_metadata,
                sample_labels = sample_labels, reported_sex = reported_sex,
                barcode_labels = barcode_labels, min_marker_reads_per_sample = min_marker_reads_per_sample,
                use_assay = if (.isATACMatrixPath(input)) use_assay)
  } else {
    switch(modality,
           ATAC = extractATAC(input, markers,
                              min_marker_reads_per_sample = min_marker_reads_per_sample,
                              use_assay = if (.isATACMatrixPath(input)) use_assay),
           WGS  = extractWGS(input, markers, min_marker_reads_per_sample = min_marker_reads_per_sample),
           RNA  = if (is.character(input) && .isBamPath(input)) {
             extractRNABam(input, markers,
                           min_marker_reads_per_sample = min_marker_reads_per_sample)
           } else extractRNA(object = input, markers = markers, sample_labels = sample_labels,
                             use_assay = use_assay, use_layer = use_layer,
                             min_marker_reads_per_sample = min_marker_reads_per_sample)
    )
  }
  
  # extractATAC()/extractWGS() name the sample after the file;
  # sample_labels, if given, replaces that name. A file that gave several
  # samples (a count matrix) keeps their names.
  marker_counts <- attr(signal, "marker_counts")
  if (!atac_pooled && !atac_object && (modality %in% c("ATAC", "WGS") || (is.character(input) && .isBamPath(input))) &&
      !is.null(sample_labels)) {
    if (nrow(signal) == 1) {
      signal$sample <- sample_labels
      if (!is.null(marker_counts)) marker_counts$sample <- rep(as.character(sample_labels), nrow(marker_counts))
    } else {
      .warnIfUnused(sample_labels, "sample_labels",
                    paste0("for ", basename(input), ", which gave ", nrow(signal), " samples (they keep their own names)"))
    }
  }
  
  # Pooled ATAC: reported_sex was already resolved by extractATAC()
  if (atac_pooled || !is.null(object_reported)) reported_sex <- NULL
  if (is.null(reported_sex) && "reported_sex" %in% names(signal)) {
    reported_sex <- stats::setNames(signal$reported_sex, signal$sample)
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
    reported_sex <- .marchrReportedSex(input, reported_sex, sample_labels, use_assay)
  }
  if (!is.null(reported_sex)) {
    output <- .addSexMismatch(output, input, modality, reported_sex, sample_labels)
  }
  
  .setMarkerCounts(output, .markerCountsWithDepth(marker_counts, signal))
}

# Is input a signal table (already-extracted signal, one row per sample)?
.isSignalTable <- function(x) {
  is.data.frame(x) && all(c("sample", "male_signal", "female_signal") %in% names(x))
}

# Classifies a signal table (see predictSex()'s "Signal-table input"
# section): validates it, resolves
# reported_sex (argument or column) and classifies with the first-pass
# thresholds. Calibration follows in predictSex(), as for any other input.
.predictSexFromSignal <- function(signal, male_threshold, female_threshold,
                                  pseudocount, reported_sex) {
  signal <- tibble::as_tibble(signal)
  if (nrow(signal) == 0) stop("The signal table has no rows.", call. = FALSE)
  signal$sample <- as.character(signal$sample)
  if (anyNA(signal$sample) || anyDuplicated(signal$sample)) {
    stop("The signal table's sample values must be unique and not NA (duplicated: ",
         paste(utils::head(unique(signal$sample[duplicated(signal$sample)]), 5),
               collapse = ", "), ").", call. = FALSE)
  }
  for (col in c("male_signal", "female_signal")) {
    v <- signal[[col]]
    if (!is.numeric(v) && !all(is.na(v))) stop("The signal table's ", col, " column must be numeric.", call. = FALSE)
    if (any(v < 0, na.rm = TRUE)) stop("The signal table's ", col, " column has negative values.", call. = FALSE)
    signal[[col]] <- as.numeric(v)
  }
  
  # reported_sex: a column name, a vector (named by sample, or one per
  # row), or a reported_sex column already in the table
  if (is.character(reported_sex) && length(reported_sex) == 1 && reported_sex %in% names(signal)) {
    reported_sex <- stats::setNames(as.character(signal[[reported_sex]]), signal$sample)
  } else if (is.null(reported_sex) && "reported_sex" %in% names(signal)) {
    reported_sex <- stats::setNames(as.character(signal$reported_sex), signal$sample)
  }
  
  evidence_ok <- if ("evidence_ok" %in% names(signal)) {
    !is.na(signal$evidence_ok) & as.logical(signal$evidence_ok)
  } else {
    rep(TRUE, nrow(signal))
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
.addSexMismatch <- function(output, input, modality, reported_sex, sample_labels = NULL) {
  is_metadata_col_name <- is.character(reported_sex) && length(reported_sex) == 1 &&
    modality == "RNA" && .hasMetadataColumn(input, reported_sex)
  is_named <- !is.null(names(reported_sex))
  
  resolved <- if (is_metadata_col_name) {
    if (is.null(sample_labels)) {
      stop("reported_sex was given as a metadata column name, but sample_labels ",
           "was not. sample_labels is needed to turn per-cell values into one ",
           "value per sample.", call. = FALSE)
    }
    .collapsePerCellToSample(
      .resolveMetadataColumn(input, reported_sex),
      .resolveMetadataColumn(input, sample_labels),
      output$sample
    )
  } else if (is_named) {
    found <- output$sample %in% names(reported_sex)
    if (!any(found)) {
      warning("None of the ", nrow(output), " sample names (e.g. '", output$sample[1], "') are among the names of ",
              "reported_sex (e.g. '", names(reported_sex)[1], "'), so no sample has a reported sex. Name ",
              "reported_sex by the sample names in the results.", call. = FALSE)
    } else if (!all(found)) {
      warning(sum(!found), " of ", nrow(output), " samples have no entry in reported_sex (e.g. '",
              output$sample[which(!found)[1]], "'); their reported sex is NA.", call. = FALSE)
    }
    unname(reported_sex[output$sample])
  } else if (modality == "RNA" && !is.character(input)) {
    # Unnamed RNA vector: one value per cell, reduced to one per sample
    # with the sample_labels used for pseudobulking
    n_cells <- ncol(input)
    if (length(reported_sex) != n_cells) {
      stop("For RNA, an unnamed reported_sex vector must have one value per ",
           "cell (", n_cells, " cells in `input`); got length ", length(reported_sex),
           ". If you have one value per sample, give a named vector (names = ",
           "sample labels) or a metadata column name instead.", call. = FALSE)
    }
    if (is.null(sample_labels)) {
      stop("reported_sex was given as a per-cell vector, but sample_labels ",
           "was not. sample_labels is needed to turn per-cell values into one ",
           "value per sample.", call. = FALSE)
    }
    .collapsePerCellToSample(
      reported_sex,
      .resolveMetadataColumn(input, sample_labels),
      output$sample
    )
  } else {
    if (length(reported_sex) != nrow(output)) {
      stop("reported_sex must be a metadata column name, a named vector matched ",
           "by sample, or an unnamed vector the same length as the output (",
           nrow(output), " row(s)).", call. = FALSE)
    }
    as.character(reported_sex)
  }
  
  output$reported_sex <- resolved
  output$sex_mismatch <- .isSexMismatch(output$predicted_sex, resolved)
  output
}

# Reports how many samples have a reported_sex that is not M, F or mixed
# ("unknown", blank, NA), which is treated as missing. Called once on the
# final results, so batch mode gives one message rather than one per file.
.reportUnrecognizedReportedSex <- function(reported_sex, verbose) {
  if (!verbose || is.null(reported_sex)) return(invisible(NULL))
  n_unrecognized <- sum(is.na(.standardizeReportedSex(reported_sex)))
  if (n_unrecognized > 0) {
    message(format(Sys.time(), "%Y-%m-%d %X"), " : Reported sex is missing or not recognized as male or ",
            "female for ", n_unrecognized, " of ", length(reported_sex),
            " sample(s), treated as missing.")
  }
  invisible(NULL)
}

# The markers for predictSex(): the shipped markers from getSexMarkers(),
# with female_markers and/or male_markers in place of the shipped ones. With
# both given, no shipped file is needed (so any species or genome build
# works, and ATAC needs no genome_build), except for RNA BAM files with
# marker genes given by name, whose coordinates come from the shipped file.
.resolveMarkers <- function(modality, species, genome_build, female_markers, male_markers, rna_bam) {
  n_given <- (!is.null(female_markers)) + (!is.null(male_markers))
  by_name <- function(x) !is.null(x) && !is.data.frame(x)
  by_name_on_bam <- rna_bam && (by_name(female_markers) || by_name(male_markers))
  need_shipped <- n_given < 2 || by_name_on_bam
  if (!need_shipped) {
    return(.overrideMarkers(NULL, modality, female_markers, male_markers, rna_bam = rna_bam,
                            genome_build = genome_build))
  }
  build <- if (modality == "RNA" && !rna_bam) NULL else genome_build
  if (is.null(build) && (rna_bam || modality == "ATAC")) {
    stop("genome_build is required for ", if (rna_bam) "RNA BAM files" else "modality = 'ATAC'",
         " (e.g. 'hg38', 'mm10'), so that the shipped markers for that build can be used. See ",
         "getSexMarkers() for the shipped builds. To use your own ",
         if (rna_bam) "marker genes" else "marker regions", " instead, give both female_markers and ",
         "male_markers", if (rna_bam) " as data frames with chrom, start and end columns", ".", call. = FALSE)
  }
  markers <- tryCatch(
    getSexMarkers(species = species, modality = modality, genome_build = build),
    error = function(e) {
      if (n_given == 0) stop(e)
      given <- if (!is.null(female_markers)) "female_markers" else "male_markers"
      if (n_given == 2) {
        stop("The marker genes were given by name, so their coordinates are taken from the shipped ",
             species, " ", build, " genes, but there are none. Give female_markers and male_markers as ",
             "data frames with chrom, start and end columns instead.", call. = FALSE)
      }
      stop("Only ", given, " was given, so the shipped markers are needed for the other class, but seq2sex ",
           "ships no ", species, " ", modality, " markers", if (!is.null(build)) paste0(" for ", build),
           ". Give both female_markers and male_markers.", call. = FALSE)
    })
  if (n_given > 0) {
    markers <- .overrideMarkers(markers, modality, female_markers, male_markers, rna_bam = rna_bam,
                                genome_build = genome_build)
  }
  markers
}

# Replaces the female and/or male rows of a getSexMarkers() tibble with
# user-supplied markers; a class not supplied keeps its shipped rows. The
# result has no "species" attribute, so the reference chromosome used with the
# shipped human and mouse ATAC markers (autosomal_reference_counts, calls from
# chrX alone) is not added to user-supplied markers.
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
      x <- x[, intersect(c("chrom", "start", "end", "name"), names(x))]
      if ("name" %in% names(x)) x$name <- as.character(x$name)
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

  # Genes (RNA), chromosomes (WGS) or regions (ATAC)
  marker_id <- function(rows) {
    if (modality == "RNA") rows$gene
    else if (modality == "ATAC") paste0(rows$chrom, ":", format(rows$start, scientific = FALSE, trim = TRUE),
                                        "-", format(rows$end, scientific = FALSE, trim = TRUE))
    else rows$chrom
  }
  overlap <- intersect(marker_id(female_rows), marker_id(male_rows))
  if (length(overlap) > 0) {
    stop("The following marker(s) appear in both female_markers and ",
         "male_markers, which isn't a sensible marker set: ",
         paste(overlap, collapse = ", "), call. = FALSE)
  }
  
  out <- tibble::as_tibble(dplyr::bind_rows(female_rows, male_rows))
  attr(out, "species") <- NULL
  out
}

# Peak or tile count matrices measure the marker regions on another scale
# than the fragment counts the default ATAC thresholds were set on
.warnDefaultsWithMatrix <- function(calibration) {
  if (identical(calibration$method, "default") && identical(calibration$markers_used, "both")) {
    warning("The input is a peak or tile count matrix, and the samples do not split into a clear male and a ",
            "clear female group, so the default thresholds are used. They were set on fragment counts in the ",
            "marker regions; peaks and tiles also count signal next to the regions, and tile matrices are often ",
            "binary, so check the calls, or set male_threshold/female_threshold by hand.", call. = FALSE)
  }
  invisible(NULL)
}

# Reports how automatic thresholds were chosen and their values (verbose only).
# Nothing is reported for thresholds given by hand, or for input without
# thresholds, which already has its own warning.
.reportThresholds <- function(calibration, verbose) {
  if (!verbose || calibration$method %in% c("manual", "uncalibrated")) return(invisible(NULL))
  message(format(Sys.time(), "%Y-%m-%d %X"), " : Thresholds (", calibration$method, "): ", calibration$note)
  invisible(NULL)
}

# Evaluate expr, hiding its messages (not its warnings) unless verbose
.quietUnless <- function(verbose, expr) {
  if (isTRUE(verbose)) expr else suppressMessages(expr)
}

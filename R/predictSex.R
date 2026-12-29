#' Predict sex from sequencing data
#'
#' Loads the marker reference for a species and modality, extracts male- and
#' female-associated signal, and classifies each sample as `"M"`, `"F"`,
#' `"ambiguous"` or `"insufficient_evidence"`. `input` can be a vector of
#' file paths, which are processed as a batch and classified together.
#'
#' @param input the data to classify. For `modality = "ATAC"`: path to a
#'   fragment file, or a vector of paths (batch mode). For `"WGS"`: path to
#'   an indexed BAM/CRAM, or a vector of paths. For `"RNA"`: one Seurat,
#'   SingleCellExperiment, SummarizedExperiment (e.g. a DESeq2
#'   `DESeqDataSet`), MarchR project or plain matrix object (counts held in
#'   memory or on disk with BPCells; one object can hold many samples;
#'   see `sample_labels`); a path, or vector of paths, to Cell
#'   Ranger output or count files from STAR, featureCounts, HTSeq, RSEM,
#'   Salmon or kallisto (see `extractRNA()`); or a path, or vector of paths,
#'   to indexed RNA-seq BAM/CRAM files, one sample per file (needs
#'   `genome_build`; see `extractRNABam()`). An ATAC `input` can also be an
#'   indexed BAM/CRAM file (see `extractATAC()`), a Signac object, an
#'   ArchR or MarchR project, or BPCells fragments (see
#'   `extractATACObject()`), or a peak or tile count matrix: a file (Cell
#'   Ranger ATAC folder or `.h5`, `.mtx`, `.h5ad`, a table with one region
#'   per row) or a matrix, `SummarizedExperiment` or Seurat object without
#'   fragment files (see `extractATACMatrix()`). For any modality, `input` can instead be a
#'   **signal table**: a data frame with columns `sample`, `male_signal`
#'   and `female_signal`, such as the row-bound output of several
#'   `extractATAC()`, `extractRNA()`, `extractRNABam()` or `extractWGS()` calls. See
#'   "Signal-table input" below.
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#' @param species one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any
#'   *Macaca*; the gene symbols are shared), `"marmoset"`, `"rat"`. Only
#'   human and mouse ship markers for every modality (RNA; ATAC for hg38,
#'   hg19, mm10 and mm39; WGS). The other species ship RNA markers only: human or
#'   mouse marker genes, checked on public data from each species. The shipped
#'   files are in `system.file("extdata", "markers", package = "seq2sex")`.
#'   ATAC or WGS for one of the other species needs both `female_markers` and
#'   `male_markers`; without them it stops with an error that names the
#'   missing file. To use other genes, regions, species or genome builds,
#'   give both `female_markers` and `male_markers` (for a species not listed,
#'   pick the closest listed one; it only names the shipped markers). Gene
#'   symbols are matched exactly, so `"Xist"` (mouse, rat) does not match
#'   `"XIST"`. When a marker is missing but present with different letter
#'   case, the error or warning says so, because that usually means the wrong
#'   species was chosen.
#' @param counts_type what the values of an RNA `input` (or a signal table)
#'   are: `"raw"` (default), read counts, including non-integer counts such as
#'   Salmon or UMI-corrected counts; or `"normalized"`, values on a linear
#'   normalized scale such as CPM, TPM or size-factor normalized counts. Log
#'   values must first be transformed back to a linear scale (e.g. with
#'   `expm1()`); seq2sex does not undo the log. The CPM ratio is largely
#'   independent of scale, but the default thresholds were set on counts. For
#'   `"normalized"` the thresholds must therefore come from the data (two
#'   clearly separate groups) or be given by hand. Otherwise `ratio` is kept
#'   but `predicted_sex` becomes `"uncalibrated"` (with a warning) and
#'   `parameters$threshold_method` is `"uncalibrated"`. Normalized values are
#'   not read counts, so `min_marker_reads_per_sample` is not applied to
#'   them. Only RNA count input (an object, a matrix or count files) can be
#'   normalized: for ATAC, WGS and BAM input, `"normalized"` gives a warning
#'   and is ignored. Recorded in `parameters$counts_type`.
#' @param genome_build required for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`,
#'   `"mm39"`) and for RNA BAM files (e.g. `"hg38"`, `"hg19"`, `"mm10"`,
#'   `"mm39"`, `"panTro6"`, `"rheMac10"`, `"calJac4"`, `"rn7"`, `"rn6"`; see
#'   `getSexMarkers()`), unless both `female_markers` and `male_markers` are
#'   given (for RNA BAM files: as data frames); not used for other RNA input
#'   or `"WGS"`.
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
#'   With both given, no shipped markers are needed, so they work for any
#'   species and genome build (except RNA BAM files with genes given by
#'   name, which take their coordinates from the shipped genes). If only one
#'   of the two is given, the shipped markers are kept for the other class,
#'   so that species and build must have shipped markers. A marker may not
#'   appear in both. With your own markers the default thresholds do not
#'   apply (see `male_threshold`), and for ATAC no
#'   `autosomal_reference_counts` is measured, so there is no call from chrX
#'   alone (see `extractATACMatrix()`).
#' @param male_threshold,female_threshold the classification thresholds. Each
#'   sample gets
#'   `ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`
#'   and is called `"M"` if `ratio > male_threshold`, `"F"` if
#'   `ratio <= female_threshold`, and `"ambiguous"` in between. Give both as
#'   numbers to set them by hand (`threshold_method` `"manual"`), or leave
#'   both `NULL` (default) or `"auto"` to choose them automatically. Setting
#'   only one of the two is an error, because they are chosen as a pair.
#'   Automatic thresholds use only samples with enough evidence (samples
#'   reported `"mixed"` are left out, then classified), and are chosen in this
#'   order:
#'   \itemize{
#'     \item **From the data** (`"auto_detected"`). The samples, with or
#'     without a reported sex, are split into a low and a high group on
#'     `log10(ratio)`. They count as a male and a female group when each has
#'     at least 2 samples and they are clearly apart, with one group on
#'     each side of the default thresholds. How far apart is measured on the
#'     log scale: at least 70% of the usual male-female distance with the
#'     built-in markers. For RNA, males and females are usually about
#'     3,000-fold apart, so the groups need about 300-fold; ATAC about
#'     6,000-fold, so about 500-fold; WGS about 10-fold, so about 5-fold.
#'     With normalized data or your own markers, where
#'     the usual distance is unknown, the groups must be at least 10x apart,
#'     well separated relative to their spread, and the high group must have
#'     at least 10x more male signal and the low group at least 10x more
#'     female signal. The thresholds then sit in the middle of the gap between
#'     the two groups' centers (medians), and the middle 30% of the gap is
#'     `"ambiguous"`.
#'     \item **Defaults** (`"default"`), for the built-in markers on raw
#'     counts: RNA male > 2, female <= 0.1; ATAC male > 0.5, female <= 0.1;
#'     WGS male > 0.5, female <= 0.2. They sit where males and females
#'     usually meet with these markers. For RNA, samples with little
#'     signal of either sex can reach a ratio just above 1 whatever their
#'     sex, so a ratio between 0.1 and 2 is `"ambiguous"`.
#'     For RNA with the built-in markers on raw counts (default or
#'     auto-detected thresholds), a sample whose female marker genes are
#'     measured but read zero is called `"M"` only when its `male_signal` is
#'     above 10 CPM, the cutoff used when the female markers are absent;
#'     otherwise it is `"ambiguous"`. With no female signal the ratio is
#'     `male_signal + 1`, so the ratio alone would call it male from about
#'     1 CPM of male signal, a level female samples can reach.
#'     `parameters$threshold_note` says how many samples this changed.
#'     \item **None** (`"uncalibrated"`). With normalized data (see
#'     `counts_type`) or your own markers, the defaults do not apply; if the
#'     samples do not split into two groups either, `ratio` is kept but
#'     `predicted_sex` is `"uncalibrated"`, with a warning. Set the thresholds
#'     by hand to call them.
#'   }
#'   The reported sex never sets the thresholds: it only checks the calls
#'   (`sex_mismatch`), with a warning when fewer than 75% of the samples
#'   with a reported sex fall in the matching group.
#'
#'   What the call rests on is recorded in `parameters$markers_used`:
#'   \itemize{
#'     \item `"both"`: the ratio of the male to the female markers.
#'     \item `"male_only"` or `"female_only"`, RNA: a single marker class.
#'     One marker class is absent from the data, so the call rests on the
#'     class that is present. Default cutoffs: with the
#'     female markers absent, `"M"` if `male_signal` > 10 CPM and `"F"` if <= 1
#'     CPM; with the male markers absent, `"F"` if `female_signal` >= 20 CPM
#'     and `"M"` if < 2 CPM. A call that rests on the absence of signal (`"F"`
#'     without female markers, `"M"` without male markers) also needs enough
#'     depth: at the calling level the measured marker genes must expect at
#'     least 10 reads, otherwise the sample is `"insufficient_evidence"`.
#'     This depth check replaces `min_marker_reads_per_sample`, which a sample of
#'     the absent sex cannot pass (it has almost no marker reads). Samples with and without a
#'     marker class (e.g. files aligned to different gene models) cannot
#'     share thresholds: run them in separate calls.
#'     \item `"female_only"`, ATAC peak matrix without chrY (human and mouse;
#'     see `extractATACMatrix()`): sex is called from `female_signal`, the
#'     female-region count per million counts on the reference chromosome
#'     (human chr21, mouse chr19). Females score about 20-30x higher than males.
#'     Default cutoffs: human `"M"` below 1,500 and `"F"` from 5,500, mouse
#'     `"M"` below 200 and `"F"` from 1,000. Thresholds cannot be set by hand
#'     here, and matrices with and without chrY cannot be run in one batch.
#'     Calls from chrX alone are less certain than calls with chrY: tissues
#'     that hold cells of both sexes (e.g. placenta, which holds maternal
#'     cells) can make a male look female.
#'   }
#'   Single-marker-class cutoffs are written as ratio thresholds, so `ratio` and the
#'   plots stay consistent. The values used are in `parameters$male_threshold`
#'   and `parameters$female_threshold`, and `parameters$threshold_note`
#'   describes them in full: what the call rests on, how the thresholds were
#'   chosen (and, for the defaults, why they were not set from the data) and
#'   the cutoffs on the scale of the call. When most samples are ambiguous
#'   with the default thresholds, a warning says so.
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
#'   (it never sets the thresholds). Adds
#'   `reported_sex` and `sex_mismatch` columns to the results. Values are
#'   read by their first letter, ignoring case, so `"M"`/`"F"` and
#'   `"male"`/`"female"` both work. A **mixed** value marks a sample known
#'   to hold cells of both sexes, such as a pool of male and female donors:
#'   `"mixed"`, `"mix"`, `"both"`, `"ambiguous"`, `"pooled mixed"`,
#'   `"mixed sex"`, `"mixed sexes"`, `"M/F"`, `"F/M"`, `"M+F"`, `"F+M"`,
#'   `"M&F"`, `"male and female"`, `"female and male"`, `"males and
#'   females"`, `"male/female"`, `"male + female"` and `"male & female"`
#'   (ignoring case, with or without spaces around `/`, `+` and `&`). Note
#'   that `"ambiguous"` counts as mixed, not as missing. A mixed sample is
#'   left out when the thresholds are set from the data, its expected call
#'   is `"ambiguous"`, and an `"M"` or `"F"` call on it is a mismatch. Any
#'   other value (e.g. `"unknown"`) is treated as missing. Default `NULL`
#'   skips the check.
#'   Accepted forms:
#'   \itemize{
#'     \item A **named vector**, matched to the `sample` column by name.
#'     Works for every input, including a vector of files.
#'     \item `"RNA"` only: a **metadata column name** on a Seurat,
#'     SingleCellExperiment or MarchR `input`. Values are read per cell and reduced to
#'     one per sample with `sample_labels`.
#'     \item `"RNA"` only: an **unnamed vector with one value per cell** of
#'     `input`.
#'     \item A vector of files: an **unnamed vector the same length as
#'     `input`**, one value per file (matched by position). It is used for
#'     files that give one sample; for a file that gives several (e.g. a
#'     count table with several samples) give a named vector instead.
#'     \item `"ATAC"`/`"WGS"`: a single value for a single file.
#'     \item `"ATAC"` **with `cell_metadata` or `barcode_labels`**: a column
#'     name in `cell_metadata`, or a vector with one value per cell (the same
#'     length as `barcode_labels` or `cell_metadata`).
#'     \item `"ATAC"` **Signac object, ArchR or MarchR project, or BPCells
#'     fragments**: a cell metadata column name (not for BPCells fragments),
#'     a vector with one value per cell (not for MarchR), or a vector named
#'     by sample.
#'   }
#' @param sample_labels how samples are named or grouped:
#'   \itemize{
#'     \item `"RNA"` object: passed to `extractRNA()`; a metadata column
#'     name, or a vector assigning each column (cell) to a sample. For a
#'     bulk `SummarizedExperiment`, it defaults to the column names. For a
#'     MarchR project: a cell metadata column name; default: one sample
#'     per dataset.
#'     \item `"RNA"` files: optional; replaces the sample name taken from each
#'     file or folder name, as for ATAC/WGS files below. For a single Cell
#'     Ranger folder or file, a vector with one value per cell barcode splits
#'     it into samples.
#'     \item `"ATAC"`/`"WGS"` **without** `cell_metadata`/`barcode_labels`:
#'     replaces the sample name taken from each file name. A single value
#'     for a single file, or a vector the same length as `input` (same order)
#'     in batch mode. The names of files that give one sample each must
#'     be unique; this is checked before any file is read. A count matrix
#'     file that gives several samples keeps their names.
#'     \item `"ATAC"` **with `cell_metadata` or `barcode_labels`**: a column
#'     name in `cell_metadata`, or a vector with one value per cell (the same
#'     length as `barcode_labels` when `cell_metadata` is not given).
#'     \item `"ATAC"` **Signac object, ArchR or MarchR project, or BPCells
#'     fragments**: a cell metadata column name (Signac, ArchR, MarchR), or a
#'     vector with one value per cell (Signac, ArchR, BPCells fragments, in
#'     the order of `BPCells::cellNames()`). Default: one sample per
#'     fragment file (Signac), the `Sample` column (ArchR), one per dataset
#'     (MarchR), or all cells together (BPCells fragments).
#'   }
#' @param donor_labels optional donor of each sample, to check whether the
#'   calls of one donor's samples agree. Only useful when some donors have
#'   more than one sample (for example several libraries, runs or
#'   tissues per donor); each sample is still called on its own. Adds a
#'   `donor` column to the results and a `donors` table to the output (see
#'   Value), and warns when a donor has samples called both `"M"` and
#'   `"F"`, which can mean mislabeled samples or samples that mix cells of
#'   several donors. Each sample must come from a single donor. Accepted
#'   forms:
#'   \itemize{
#'     \item A **named vector**, names = sample names, values = donors.
#'     Works for every input.
#'     \item A **column name** of a signal-table input, of `cell_metadata`,
#'     or of the cell metadata of a Seurat or SingleCellExperiment `input`
#'     (with `sample_labels` also a column or one value per cell).
#'     \item A **vector with one value per cell**, in the same cases.
#'     \item `"ATAC"`/`"WGS"` batch mode: an **unnamed vector the same length
#'     as `input`**, one donor per file (matched by position).
#'   }
#'   Default `NULL` skips the check.
#' @param barcode_labels `"ATAC"` only, for a **pooled, multi-donor**
#'   fragment file whose fragments are split into one pseudobulk per
#'   sample. Either a column name in `cell_metadata`, or a vector with one
#'   value per cell that matches the fragment file's barcode column exactly.
#'   Leave `NULL` (default) for a single-donor file, a batch of files or any
#'   other modality.
#' @param cell_metadata `"ATAC"` only. Optional data frame with one row per
#'   cell, for a **pooled, multi-donor** fragment file; its fragments are
#'   split into one pseudobulk per sample. Not needed if `barcode_labels`
#'   and `sample_labels` are given as vectors. Default `NULL`.
#' @param min_marker_reads_per_sample minimum number of reads in the sex markers, male
#'   and female together, for a sample to be called; below it the
#'   sample is `"insufficient_evidence"`. For ATAC these are fragments in
#'   the marker regions, for RNA counts on the marker genes, for WGS mapped
#'   reads on chrX and chrY. `NULL` (default) uses 50 for ATAC, 20 for RNA and
#'   500 for WGS: with fewer, chance alone makes many calls ambiguous. Each
#'   sample's count is in the `marker_reads` column. Not applied to
#'   normalized data, to an ATAC peak matrix without chrY (which
#'   needs 50,000 counts on the reference chromosome instead, see
#'   `extractATACMatrix()`), or to RNA with a single marker class (see
#'   `male_threshold`).
#' @param use_assay for a Seurat, SingleCellExperiment or
#'   SummarizedExperiment `input`: the assay to read counts from. Default
#'   `NULL` uses the active assay (Seurat) or `"counts"`. For a MarchR
#'   project (`"RNA"`): the RNA count matrix, default
#'   `"GeneExpressionMatrix"`. For `"ATAC"`: the Signac `ChromatinAssay`, or
#'   the MarchR fragments, to read; for a peak or tile matrix, the assay of
#'   a Seurat object or `SummarizedExperiment`, or the layer of an `.h5ad`
#'   file (see `extractATACMatrix()`). Not used for fragment, BAM or CRAM
#'   files.
#' @param use_layer `"RNA"` only, for a Seurat `input`: the layer (formerly
#'   "slot") to read counts from. Default `NULL` uses `"counts"`.
#' @param n_cores batch mode only (a vector of files): number of cores for
#'   `pbmcapply::pbmclapply()`. Default 1 (serial).
#' @param verbose logical; print progress and information messages,
#'   including how automatic thresholds were chosen and their values. Warnings
#'   are always given. Default `TRUE`.
#'
#' @section Signal-table input:
#' A data frame `input` with columns `sample`, `male_signal` and
#' `female_signal` skips extraction and goes straight to classification and
#' the choice of thresholds. Use it to classify signal from separate
#' extraction calls together, so that the thresholds are set on all of it: for
#' example, several pooled ATAC fragment files, each with its own
#' `cell_metadata`, run through `extractATAC()` one at a time and then
#' row-bound. Optional columns:
#' \itemize{
#'   \item `evidence_ok`: rows with `FALSE` or `NA` are labeled
#'   `"insufficient_evidence"` (missing column = all `TRUE`).
#'   \item `reported_sex`: used when the `reported_sex` argument is `NULL`.
#'   The argument can also name another column, or be a named vector matched
#'   by `sample`.
#'   \item `absent_marker_class` and `error`, as written by the extractors and
#'   by batch mode.
#' }
#' Columns `ratio`, `predicted_sex` and `sex_mismatch` from an earlier call
#' are replaced. `sample` values must be unique. No marker file is read,
#' so `female_markers`, `male_markers`, `sample_labels`, `barcode_labels`,
#' `cell_metadata`, `use_assay`, `use_layer` and
#' `min_marker_reads_per_sample` are ignored with a warning; apply them when
#' extracting.
#'
#' @return a list with `results`, `parameters`, `time` and, with
#'   `donor_labels`, `donors`:
#'   \describe{
#'     \item{results}{a tibble with one row per sample: the extractor's
#'     columns (see `extractATAC()`, `extractRNA()`, `extractWGS()`), plus
#'     `ratio`, `predicted_sex` and, if `reported_sex` was given,
#'     `reported_sex` and `sex_mismatch`. `predicted_sex` is `"M"`, `"F"`,
#'     `"ambiguous"`, `"insufficient_evidence"` or, without thresholds (see
#'     `male_threshold`), `"uncalibrated"`.
#'     `sex_mismatch` is `TRUE` when `predicted_sex` (including
#'     `"ambiguous"`) differs from the reported sex, and `NA` when there is
#'     no reported sex or the call is `"insufficient_evidence"` or
#'     `"uncalibrated"`. `mixed_signal` is `TRUE` when a sample carries
#'     both male and female marker signal, each at least a share of its usual
#'     level in males and in females (RNA 10%, ATAC 25%), so it holds signal
#'     of both sexes: e.g. a sample pooled from more than one donor,
#'     ambient RNA or DNA from other samples, a tumor, or a sex-chromosome
#'     variant such as XXY. The call is not changed, and a warning names the
#'     flagged samples. It is given for human and mouse RNA and human ATAC
#'     (ATAC needs `autosomal_reference_counts`, see `extractATAC()`) with the built-in
#'     markers on raw counts and both marker classes present, and not when the
#'     input's own male or female levels sit more than 10x above the usual
#'     ones (e.g. an object that holds only the marker genes). It is `NA` for
#'     samples without enough evidence. In batch mode, a file that fails
#'     to extract gets a row with `NA` signal and call and the error message
#'     in an `error` column.}
#'     \item{parameters}{a list of the values used: `modality`, `species`,
#'     `genome_build`, `pseudocount`, `counts_type`,
#'     `min_marker_reads_per_sample` (`NA` for a signal table, 0 for
#'     normalized data), `male_threshold`,
#'     `female_threshold`, `threshold_method` (`"manual"`, `"auto_detected"`,
#'     `"default"` or `"uncalibrated"`), `markers_used` (`"both"`,
#'     `"male_only"` or `"female_only"`) and `threshold_note` (see
#'     `male_threshold` and `counts_type`).}
#'     \item{donors}{only with `donor_labels`: one row per donor, with
#'     `n_samples`, the number of samples called `"M"` (`n_M`), `"F"`
#'     (`n_F`) and `"ambiguous"` (`n_ambiguous`), and not called
#'     (`n_not_called`: `"insufficient_evidence"`, `"uncalibrated"` or
#'     failed); `donor_sex`, the sex of the donor's `"M"`/`"F"` calls
#'     (`"conflicting"` when there are both, `NA` when there are none); and
#'     `calls_agree`, `FALSE` when the donor has samples called both
#'     `"M"` and `"F"`, `TRUE` when two or more are called and all agree, and
#'     `NA` with fewer than two `"M"`/`"F"` calls.}
#'     \item{time}{a one-row data frame with the time each step took, in
#'     seconds (`difftime`): `total`, `step1_setup` (checking the inputs and
#'     resolving the markers), `step2_extraction` (reading the data and
#'     measuring the marker signal of each sample, including
#'     pseudobulking; 0 for a signal table) and `step3_classification`
#'     (choosing the thresholds and calling sex). For a batch of files,
#'     `step2_extraction` covers all of them.}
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
  finish <- function(results, n_files = NULL) {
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
    return(finish(results))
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
  
  combined <- dplyr::bind_rows(results_list)
  if (per_file_reported) {
    combined <- .addBatchReportedSex(combined, reported_sex, vapply(results_list, nrow, integer(1)))
  }
  if ("error" %in% names(combined)) combined <- dplyr::relocate(combined, "error", .after = dplyr::last_col())
  dup <- unique(combined$sample[duplicated(combined$sample)])
  if (length(dup) > 0) {
    warning("Sample names are not unique across files (", paste0("'", utils::head(dup, 5), "'", collapse = ", "),
            if (length(dup) > 5) ", ...", "), so reported_sex and donor_labels given by name cannot tell them ",
            "apart. Give each file's samples unique names with sample_labels.", call. = FALSE)
  }
  finish(combined, n_files = if (atac_pooled) NULL else n)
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
                                      male_threshold = male_threshold, female_threshold = female_threshold)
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
  # So that the plotting functions can draw the right default thresholds
  # when given the results table alone
  attr(out$results, "modality") <- parameters$modality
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
  if (!atac_pooled && !atac_object && (modality %in% c("ATAC", "WGS") || (is.character(input) && .isBamPath(input))) &&
      !is.null(sample_labels)) {
    if (nrow(signal) == 1) {
      signal$sample <- sample_labels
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
  
  output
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
    message(format(Sys.time(), "%Y-%m-%d %X"), " : Reported sex was not recognized as male or ",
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
    getSexMarkers(species = species, assay = modality, genome_build = build),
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

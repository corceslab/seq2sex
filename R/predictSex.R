#' Predict sex from sequencing data, any supported modality
#'
#' Looks up the right sex-associated marker reference, extracts data, and 
#' classifies the predicted sex. Accepts either a single input, or -- for 
#' `"ATAC"`/`"WGS"` only -- a vector of file paths to process as a batch.
#'
#' @param input for `modality = "ATAC"`: path to a fragment file, or a
#'   character vector of paths to process as a batch. For `"WGS"`: path
#'   to an indexed BAM/CRAM, or a vector of paths. For `"RNA"`: a single
#'   Seurat, SingleCellExperiment, or plain matrix object -- RNA doesn't
#'   support a vector `input`, since one call already handles many
#'   samples via `replicate_labels`.
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#' @param species one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"`,
#'   `"marmoset"`, `"mouse_lemur"`, `"pig"`, `"rat"`. Only `"human"`/
#'   `"mouse"` currently ship markers for every modality (`"RNA"`,
#'   `"ATAC"`, `"WGS"`) -- the others currently ship `"RNA"` markers only
#'   (built from the same human/mouse marker genes, not yet independently
#'   validated against real data from each species); requesting `"ATAC"`/
#'   `"WGS"` for one of them fails at `getSexMarkers()` with a clear
#'   message naming the missing file, rather than here.
#' @param genome_build required for `"ATAC"` (e.g. `"hg38"`); not used for
#'   `"RNA"`/`"WGS"`
#' @param female_markers,male_markers optional overrides for the shipped
#'   marker reference from `getSexMarkers()` -- see Details. Shape depends
#'   on `modality`:
#'   \itemize{
#'     \item `"RNA"`: character vector(s) of gene symbols.
#'     \item `"WGS"`: character vector(s) of chromosome names (e.g. `"chrX"`).
#'     \item `"ATAC"`: data frame(s) with `chrom`/`start`/`end` columns.
#'   }
#'   Supplying only one of the two keeps the shipped default for the
#'   other class.
#' @param male_threshold,female_threshold used to compute 
#' `ratio = (male_signal + pseudocount) / (female_signal + pseudocount)`,
#' then classify `ratio > male_threshold` as `"M"`, `ratio <= female_threshold`
#' as `"F"`, and anything in between as `"ambiguous"`. Each defaults to `NULL`,
#' which -- along with the explicit string `"auto"` -- triggers automatic
#' calibration instead of a fixed value, tried in this order:
#' \itemize{
#'   \item If there's a real mix of known-M and known-F `reported_sex` values
#'   (at least a couple of each), thresholds are chosen to minimize
#'   disagreement with them.
#'   \item Otherwise, if the `ratio` distribution across replicates shows a
#'   genuine two-peaked (bimodal) shape, thresholds are set around the valley
#'   between the two peaks.
#'   \item Otherwise -- too few replicates, or a real single-sex dataset with
#'   no `reported_sex` and no second mode to find -- falls back to the fixed
#'   modality defaults (`RNA`:  male > 1, female <= 0.1; `ATAC`: male > 0.5, 
#'   female <= 0.1; `WGS`:  male > 0.5, female <= 0.2).
#' }
#' `male_threshold`/`female_threshold` must either both be left `NULL`/`"auto"`
#' (calibrated together, since they're chosen as a pair) or both be given
#' explicit numeric values overriding calibration entirely -- mixing one
#' automatic and one manual isn't supported. The method actually used
#' (`"reported_sex_calibration"`, `"valley"`, `"default"`, or `"manual"`) is
#' recorded in the returned `parameters$threshold_method`, alongside the
#' resolved numeric values themselves in `parameters$male_threshold`/
#' `parameters$female_threshold` -- worth checking rather than assuming, given
#' calibration can fall back silently.
#' @param pseudocount added to both the numerator and denominator before
#' dividing, to avoid an unstable or undefined ratio when signal is low or
#' exactly zero on one side. Default `NULL` resolves to a modality-specific 
#' value: **1 for `"RNA"` and `"ATAC"`, 0 for `"WGS"`** (the resolved value is 
#' recorded in `parameters$pseudocount`). WGS uses 0 because chrX coverage 
#' should essentially never be zero, so no stabilization is needed -- and a 
#' zero female-associated signal is instead labeled `"insufficient_evidence"` 
#' (see Value). Supply a number to override. Too large a `pseudocount` relative 
#' to typical signal magnitudes pulls every ratio toward 1 regardless of true
#' sex, so check it against real signal values for your data. (`classifySex()`
#' itself, when called directly, defaults to 1.)
#' @param reported_sex optional -- a known/reported sex to check the call
#'   against, adding `reported_sex` and `sex_mismatch` columns to the
#'   output. Values are matched loosely (first letter, case-insensitive), so 
#'   `"M"`/`"F"` and `"male"`/`"female"` both work. Default `NULL` skips the 
#'   check entirely. Accepted forms:
#'   \itemize{
#'     \item A **named vector**, matched to the output's `replicate` column
#'     by name -- works for any modality.
#'     \item For `"RNA"` only, a **metadata column name** (a single string)
#'     already present on `input` (Seurat/`SingleCellExperiment`) -- resolved
#'     per cell, then collapsed to one value per replicate via
#'     `replicate_labels`.
#'     \item For `"RNA"` only, an **unnamed vector with one value per cell**
#'     in `input`.
#'     \item For `"ATAC"`/`"WGS"` only, an 
#'     **unnamed vector the same length as `input`** in batch mode (matched
#'      positionally, in the same order), or a single value for a single `input`.
#'     \item For `"ATAC"` 
#'     **with `cell_metadata`, or with `barcode_labels` supplied** this 
#'     parameter becomes a column name in `cell_metadata` or a 
#'     vector the same length as `barcode_labels`/`cell_metadata` (one value per 
#'     cell).
#'   }
#' @param replicate_labels 
#' \itemize{
#'     \item For `"RNA"`, passed straight to `extractRNA()`
#'   as usual (a metadata column name, or a vector of replicate labels).
#'   \item For `"ATAC"`/`"WGS"` **without** `cell_metadata`/`barcode_labels`,
#'   overrides the replicate identifier that would otherwise be derived
#'   from each file's name: a single value for a single `input`, or a
#'   vector the same length as `input` (in the same order) for batch
#'   mode. 
#'   \item For `"ATAC"` 
#'   **with `cell_metadata`, or with `barcode_labels` supplied**, this should be 
#'   a column name in `cell_metadata`, or a vector (the same length as 
#'   `barcode_labels`, if `cell_metadata` itself isn't supplied)
#'   }
#' @param barcode_labels **`"ATAC"` only**, and only meaningful alongside
#'   `cell_metadata` or as a directly-supplied vector, for a 
#'   **pooled, multi-donor** fragment file (splitting one file's fragments into 
#'   one pseudobulked row per donor/replicate). Same
#'   column-name-or-vector form as `replicate_labels`/`reported_sex` above:
#'   \itemize{
#'     \item A column name in `cell_metadata`
#'     \item A vector the same length as `cell_metadata` (one value per cell), 
#'     matching the fragment file's own barcode column exactly. 
#'   }
#'   `NULL` (the default) is correct for every
#'   other scenario -- a single fragment file, a batch of files, or any
#'   non-ATAC modality.
#' @param cell_metadata **`"ATAC"` only**. Optional data frame for a
#'   **pooled, multi-donor** fragment file -- splits that one file's fragments 
#'   into one pseudobulked row per donor/replicate. Can be left `NULL` if 
#'   `barcode_labels`/`replicate_labels` are supplied directly as vectors 
#'   instead. Default = `NULL`.
#' @param min_total_signal **`"ATAC"`/`"RNA"` only**. Minimum total signal
#'   to trust a score -- for `"ATAC"`, total fragments across
#'   all female+male regions combined; for `"RNA"`, total counts across
#'   every gene. Default 0 (off) -- the right value depends on your typical 
#'   per-replicate depth (and, for ATAC, region sizes).
#' @param min_female_markers_in_dataset,min_male_markers_in_dataset
#'   **`"RNA"` only**. Minimum number of marker genes that must be 
#'   *present as measured features* in `input` at all, regardless of expression 
#'   level. Defaults: 2 and 1. (Exception: if *no* markers of one class are 
#'   present -- a single-sex dataset -- that class is treated as zero signal 
#'   with a warning, thresholds are not auto-calibrated, and `absent_marker_class` 
#'   is recorded in the results.)
#' @param min_markers_in_replicate **`"ATAC"`/`"RNA"` only**. Minimum
#'   number of markers detected/expressed in a given replicate to trust its 
#'   score -- for `"ATAC"`, regions with nonzero coverage; for `"RNA"`, genes 
#'   with nonzero expression. A replicate that fails this is labeled 
#'   `"insufficient_evidence"`. Defaults: ATAC 1; RNA 1.
#' @param use_assay **`"RNA"` only**, for `Seurat`/`SingleCellExperiment`
#'   `input`. Which assay to pull counts from. Default `NULL` uses the
#'   active assay (Seurat) or the `"counts"` assay (SingleCellExperiment).
#' @param use_layer **`"RNA"` only**, for `Seurat` `input` specifically.
#'   Which layer (formerly "slot") to pull counts from. Default `NULL`
#'   uses `"counts"`.
#' @param min_cells **`"RNA"` only**. Minimum cells per replicate to trust
#'   a score. Default 10. Automatically not enforced for bulk data (every
#'   replicate mapped to exactly one column).
#' @param n_cores batch mode only (`"ATAC"`/`"WGS"` with a vector
#'   `input`): number of cores to parallelize across via
#'   `pbmcapply::pbmclapply()`. Default `1` (serial).
#' @param verbose A Boolean value indicating whether to use verbose output
#'   during the execution of this function. Defaults to \code{TRUE}.
#'   Can be set to \code{FALSE} for a cleaner output.
#'
#' @return a list:
#'   \describe{
#'     \item{results}{a tibble including output columns `ratio`, `predicted_sex`, 
#'     `reported_sex` (if supplied) and `sex_mismatch`. `sex_mismatch` is
#'     `TRUE` whenever `predicted_sex` doesn't match `reported_sex`.
#'     For `"WGS"`, a sample with zero female-associated (chrX) signal is 
#'     labeled `"insufficient_evidence"`.}
#'     \item{parameters}{a list recording the values used --
#'     `modality`, `species`, `genome_build`, `male_threshold`,
#'     `female_threshold`, `pseudocount`, and `threshold_method` (one of
#'     `"manual"`, `"reported_sex_calibration"`, `"valley"`, `"default"` --
#'     see `male_threshold`/`female_threshold` above).}
#'   }
#'
#' @export
predictSex <- function(input,
                       modality = c("ATAC", "WGS", "RNA"),
                       species = c("human", "mouse", "chimp", "macaque", "marmoset",
                                   "mouse_lemur", "pig", "rat"),
                       genome_build = NULL,
                       female_markers = NULL,
                       male_markers = NULL,
                       male_threshold = NULL,
                       female_threshold = NULL,
                       pseudocount = NULL,
                       reported_sex = NULL,
                       replicate_labels = NULL,
                       barcode_labels = NULL,
                       cell_metadata = NULL,
                       min_total_signal = NULL,
                       min_female_markers_in_dataset = NULL,
                       min_male_markers_in_dataset = NULL,
                       min_markers_in_replicate = NULL,
                       use_assay = NULL,
                       use_layer = NULL,
                       min_cells = NULL,
                       n_cores = 1,
                       verbose = TRUE) {
  modality <- match.arg(modality)
  species <- match.arg(species)
  
  # Modality-specific default pseudocount (WGS: chrX signal is never
  # legitimately zero, and a zero is flagged as insufficient_evidence instead)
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
    stop("male_threshold and female_threshold must either both be left NULL/\"auto\" ",
         "(calibrated together automatically) or both be given explicit numeric ",
         "values -- mixing one automatic and one manual isn't supported, since ",
         "they're calibrated as a pair.", call. = FALSE)
  }
  auto_threshold <- is_auto(male_threshold)
  
  is_batch <- modality %in% c("ATAC", "WGS") && length(input) > 1
  
  if (modality %in% c("RNA", "WGS")) {
    .warnIfUnused(genome_build, "genome_build", paste0("for modality = '", modality, "'"))
  }
  if (modality == "WGS") {
    .warnIfUnused(min_total_signal, "min_total_signal", "for modality = 'WGS'")
    .warnIfUnused(min_markers_in_replicate, "min_markers_in_replicate", "for modality = 'WGS'")
  }
  if (modality != "RNA") {
    .warnIfUnused(min_female_markers_in_dataset, "min_female_markers_in_dataset", "outside modality = 'RNA'")
    .warnIfUnused(min_male_markers_in_dataset, "min_male_markers_in_dataset", "outside modality = 'RNA'")
  }
  if (modality != "ATAC") {
    .warnIfUnused(barcode_labels, "barcode_labels", "outside modality = 'ATAC'")
    .warnIfUnused(cell_metadata, "cell_metadata", "outside modality = 'ATAC'")
  }
  if (modality != "RNA") {
    .warnIfUnused(use_assay, "use_assay", "outside modality = 'RNA'")
    .warnIfUnused(use_layer, "use_layer", "outside modality = 'RNA'")
    .warnIfUnused(min_cells, "min_cells", "outside modality = 'RNA'")
  }
  if (!is_batch && n_cores > 1) {
    .warnIfUnused(n_cores, "n_cores",
                  "outside ATAC/WGS batch mode (a vector `input`) -- this call runs serially regardless")
  }
  
  # Modality-specific defaults
  if (modality %in% c("ATAC", "RNA")) {
    if (is.null(min_total_signal)) min_total_signal <- 0
  }
  if (modality == "ATAC") {
    if (is.null(min_markers_in_replicate)) min_markers_in_replicate <- 1
  }
  if (modality == "RNA") {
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
  # For the first pass (extraction + classification below), auto mode
  # uses the modality default purely as a placeholder -- it gets
  # recalibrated and re-classified afterward, once real signal exists to
  # calibrate from. Manual mode's explicit values just pass through as-is.
  resolved_male_threshold   <- if (auto_threshold) defaults[[modality]]$male   else male_threshold
  resolved_female_threshold <- if (auto_threshold) defaults[[modality]]$female else female_threshold
  
  markers <- getSexMarkers(species = species, assay = modality, genome_build = genome_build)
  if (!is.null(female_markers) || !is.null(male_markers)) {
    markers <- .overrideMarkers(markers, modality, female_markers, male_markers)
  }
  
  if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Resolved ", species,
                        " ", modality, " sex markers..")
  
  # Record parameters (male_threshold/female_threshold/threshold_method
  # added after calibration below, once real values exist)
  parameters <- list(
    modality = modality,
    species = species,
    genome_build = genome_build,
    pseudocount = pseudocount
  )
  
  if (!is_batch) {
    if (!is.null(replicate_labels) && length(replicate_labels) > 1 && modality != "RNA") {
      stop("replicate_labels must be a single value for a single input (length ",
           length(replicate_labels), " given) -- did you mean to pass a vector ",
           "of files as input too?", call. = FALSE)
    }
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
      use_assay = use_assay, use_layer = use_layer, min_cells = min_cells
    )
    calibration <- .applyAutoThresholds(results, auto_threshold, pseudocount,
                                        defaults[[modality]]$male, defaults[[modality]]$female)
    parameters$male_threshold <- if (auto_threshold) calibration$male_threshold else male_threshold
    parameters$female_threshold <- if (auto_threshold) calibration$female_threshold else female_threshold
    parameters$threshold_method <- calibration$method
    if ("reported_sex" %in% names(calibration$results)) {
      .reportUnrecognizedReportedSex(calibration$results$reported_sex, verbose)
    }
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Done.")
    return(list(results = calibration$results, parameters = parameters))
  }
  
  # --- Batch mode: modality is "ATAC" or "WGS", input is a vector of files ---
  n <- length(input)
  
  if (!is.null(reported_sex) && length(reported_sex) != n) {
    stop("reported_sex must be the same length as input (", n, " files), got ",
         length(reported_sex), ". Batch mode matches reported_sex to input ",
         "positionally, not by name.", call. = FALSE)
  }
  if (!is.null(replicate_labels) && length(replicate_labels) != n) {
    stop("replicate_labels must be the same length as input (", n, " files), got ",
         length(replicate_labels), ".", call. = FALSE)
  }
  
  run_one <- function(i) {
    this_reported_sex <- if (is.null(reported_sex)) NULL else reported_sex[[i]]
    this_replicate_label <- if (is.null(replicate_labels)) NULL else replicate_labels[[i]]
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
        replicate = if (!is.null(this_replicate_label)) this_replicate_label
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
                                      defaults[[modality]]$male, defaults[[modality]]$female)
  parameters$male_threshold <- if (auto_threshold) calibration$male_threshold else male_threshold
  parameters$female_threshold <- if (auto_threshold) calibration$female_threshold else female_threshold
  parameters$threshold_method <- calibration$method
  if ("reported_sex" %in% names(calibration$results)) {
    .reportUnrecognizedReportedSex(calibration$results$reported_sex, verbose)
  }
  
  list(results = calibration$results, parameters = parameters)
}

# Runs predictSex() for a single input (one file, or one RNA object) --
# extraction, classification, and the optional reported_sex mismatch
# check, given already-resolved markers/thresholds/extractor options.
.predictSexOne <- function(input, modality, markers,
                           male_threshold, female_threshold, pseudocount,
                           reported_sex, replicate_labels, barcode_labels,
                           cell_metadata, min_total_signal, min_female_markers_in_dataset,
                           min_male_markers_in_dataset, min_markers_in_replicate,
                           use_assay, use_layer, min_cells) {
  # For ATAC with cell_metadata -- or with barcode_labels supplied
  # directly, which extractATAC() then builds cell_metadata from
  # internally -- replicate_labels/reported_sex switch roles:
  # they become cell_metadata's own column-name-or-vector arguments (see
  # extractATAC()) rather than their usual single-file naming / post-hoc
  # mismatch-check meaning.
  atac_pooled <- modality == "ATAC" && (!is.null(cell_metadata) || !is.null(barcode_labels))
  
  signal <- if (atac_pooled) {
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
           RNA  = extractRNA(object = input, markers = markers, replicate_labels = replicate_labels,
                             use_assay = use_assay, use_layer = use_layer, min_cells = min_cells,
                             min_total_signal = min_total_signal,
                             min_male_markers_in_dataset = min_male_markers_in_dataset,
                             min_female_markers_in_dataset = min_female_markers_in_dataset,
                             min_markers_in_replicate = min_markers_in_replicate)
    )
  }
  
  # extractATAC()/extractWGS() derive `replicate` from the file's own basename. 
  # For a non-pooled ATAC/WGS call, replicate_labels (if supplied) overrides
  # that here
  if (!atac_pooled && modality %in% c("ATAC", "WGS") && !is.null(replicate_labels)) {
    signal$replicate <- replicate_labels
  }
  
  # For ATAC's cell_metadata path, already resolved by extractATAC()
  if (atac_pooled) reported_sex <- NULL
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
  
  if (!is.null(reported_sex)) {
    output <- .addSexMismatch(output, input, modality, reported_sex, replicate_labels)
  }
  
  output
}

# Resolves user-supplied reported_sex and adds reported_sex/sex_mismatch
# columns. Labels can be given as either a metadata column name (resolved
# from the object) or a plain vector, not just one or the other -- see
# .resolveMetadataColumn() in ValidationUtils.R.
.addSexMismatch <- function(output, input, modality, reported_sex, replicate_labels = NULL) {
  is_metadata_col_name <- is.character(reported_sex) && length(reported_sex) == 1 &&
    modality == "RNA" && .hasMetadataColumn(input, reported_sex)
  is_named <- !is.null(names(reported_sex))
  
  resolved <- if (is_metadata_col_name) {
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a metadata column name, but replicate_labels ",
           "wasn't supplied -- reported_sex needs it to know how to collapse ",
           "per-cell values down to one value per replicate.", call. = FALSE)
    }
    .collapsePerCellToReplicate(
      .resolveMetadataColumn(input, reported_sex),
      .resolveMetadataColumn(input, replicate_labels),
      output$replicate
    )
  } else if (is_named) {
    unname(reported_sex[output$replicate])
  } else if (modality == "RNA") {
    # Unnamed plain vector for RNA: required to be one value per CELL, not
    # one per replicate -- collapsing happens here internally, using the
    # same replicate_labels used for pseudobulking
    n_cells <- ncol(input)
    if (length(reported_sex) != n_cells) {
      stop("For RNA, an unnamed reported_sex vector must have one value per ",
           "cell (", n_cells, " cells in `input`), not one per replicate -- ",
           "got length ", length(reported_sex), ". This avoids relying on the ",
           "post-pseudobulk replicate order, which isn't guaranteed to match ",
           "what you'd expect. Use a named vector (matched by replicate) or a ",
           "metadata column name instead if you already have one value per ",
           "replicate.", call. = FALSE)
    }
    if (is.null(replicate_labels)) {
      stop("reported_sex was given as a per-cell vector, but replicate_labels ",
           "wasn't supplied -- reported_sex needs it to know how to collapse ",
           "per-cell values down to one value per replicate.", call. = FALSE)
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
  output$sex_mismatch <- dplyr::case_when(
    is.na(reported_std) ~ NA,
    TRUE ~ output$predicted_sex != reported_std
  )
  output
}

# Reports how many replicates had a reported_sex value that didn't
# standardize to "M"/"F" -- an explicit "unknown"/"not reported" category,
# a blank string, or a genuine NA all count the same way here, since all
# of them get treated identically as missing from this point on (see
# .standardizeReportedSex() in ValidationUtils.R). Called once on the
# final assembled results (both single-input and batch mode go through
# this same point), not per-file inside a batch, which would otherwise
# fragment this into a repeated, noisy message across many files.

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

# Splices user-supplied female_markers/male_markers into a getSexMarkers()
# reference tibble, replacing the "female"/"male" classification rows.
# If only one of female_markers/male_markers is supplied, the other
# class's shipped rows are kept rather than dropped.
.overrideMarkers <- function(markers, modality, female_markers, male_markers) {
  build_rows <- function(x, cls) {
    if (is.null(x)) return(NULL)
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
      tibble::tibble(gene = as.character(x), class = cls)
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

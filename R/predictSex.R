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
#'   samples via `replicate_labels`. For any modality, `input` can also be
#'   a **signal table** (see "Signal-table input" below): a data frame
#'   with columns `replicate`, `male_signal`, `female_signal`, e.g. the
#'   row-bound output of several `extractATAC()`/`extractRNA()`/
#'   `extractWGS()` calls, so they are classified and calibrated jointly.
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#' @param species one of `"human"`, `"mouse"`,
#'   `"chimp"`, `"macaque"` (any *Macaca*: the symbols are shared),
#'   `"marmoset"`, `"rat"`. (Not supported: mouse lemur -- no
#'   reference assembly has a Y chromosome or an XIST gene model; pig, cattle,
#'   bonobo and orangutan -- no public data with donors of both sexes to check markers on.) Only
#'   `"human"`/`"mouse"` ship markers for every modality (`"RNA"`, `"ATAC"`
#'   -- human hg38, mouse mm10/mm39 -- and `"WGS"`); the others ship `"RNA"`
#'   markers only (human/mouse marker genes, checked on public data from each
#'   species: see `inst/extdata/markers/README.md` for the limits);
#'   requesting `"ATAC"`/`"WGS"` for one of them fails at `getSexMarkers()`
#'   with a clear message naming the missing file, rather than here. Gene
#'   symbols are matched exactly (case-sensitive): `"Xist"` (mouse, rat) is
#'   not `"XIST"`. When a marker is missing but present with different
#'   case, the error or warning says so, since that usually means the wrong
#'   species was chosen.
#' @param counts_type what the values of an RNA `input` (or a signal table)
#'   are: `"raw"` (default), `"raw_fractional"` (non-integer but count-scale,
#'   e.g. UMI-corrected or Salmon counts; treated exactly like `"raw"`),
#'   `"linear_normalized"` (CPM, TPM, size-factor normalized), or
#'   `"log_normalized"` (log values already transformed back to a linear
#'   scale, e.g. with `expm1()`; seq2sex does not undo the log itself). The
#'   CPM ratio is largely scale-free, but the fixed default thresholds were
#'   set on counts, so for the two normalized types the thresholds must come
#'   from calibration (reported sex or valley) or be given by hand: when
#'   automatic calibration falls back to the defaults, the `ratio` is kept
#'   but `predicted_sex` becomes `"uncalibrated"` (with a warning), and
#'   `parameters$threshold_method` is `"uncalibrated"`. `min_total_signal`
#'   is then a sum of normalized values, not a depth, and warns. ATAC/WGS
#'   files are always counts: anything but `"raw"` warns and is ignored
#'   there. Recorded in `parameters$counts_type`.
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
#'   \item If one marker class is entirely absent from an RNA input (see
#'   `min_female_markers_in_dataset`), calibration is skipped and the call
#'   rests on the other class alone (`"single_class_default"`): with the
#'   female markers absent, M if `male_signal` > 5 CPM and F if <= 1 CPM;
#'   with the male markers absent, F if `female_signal` >= 20 CPM and M if
#'   < 2 CPM (written as ratio thresholds, so `ratio` and the plots stay
#'   consistent). A call that rests on absence (F without female markers,
#'   M without male markers) also needs the replicate to be deep enough that
#'   the present class would have shown: at the calling level, the measured
#'   marker genes must expect >= 10 reads, otherwise the replicate is
#'   `"insufficient_evidence"` (this replaces `min_markers_in_replicate`,
#'   which a replicate of the absent sex cannot meet).
#' }
#' `male_threshold`/`female_threshold` must either both be left `NULL`/`"auto"`
#' (calibrated together, since they're chosen as a pair) or both be given
#' explicit numeric values overriding calibration entirely -- mixing one
#' automatic and one manual isn't supported. The method actually used
#' (`"reported_sex_calibration"`, `"valley"`, `"default"`, `"single_class_default"`,
#' or `"manual"`) is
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
#'   every gene. Defaults: ATAC 50 (fewer fragments are reported as
#'   insufficient evidence rather than called); RNA 0 (off).
#' @param min_female_markers_in_dataset,min_male_markers_in_dataset
#'   **`"RNA"` only**. Minimum number of marker genes that must be 
#'   *present as measured features* in `input` at all, regardless of expression 
#'   level. Defaults: 2 and 1. (Exception: if *no* markers of one class are 
#'   present -- a single-sex dataset, or a species whose gene models lack
#'   e.g. XIST -- that class is treated as zero signal with a warning, the
#'   other class alone decides the call (see `male_threshold`),
#'   and `absent_marker_class` is recorded in the results. With the female
#'   markers absent, a single present male marker is accepted, with a
#'   warning, whatever `min_male_markers_in_dataset` is.)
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
#' @param min_cells Minimum cells per replicate to trust a score. For
#'   `"RNA"`: default 10, automatically not enforced for bulk data (every
#'   replicate mapped to exactly one column) unless `n_cells_per_replicate` is given. For
#'   a signal-table `input` with an `n_cells` column (any modality): applied
#'   to that column (default 10 for `"RNA"`, off otherwise); `NA` cell counts
#'   are not gated. Not used for ATAC/WGS files.
#' @param n_cells_per_replicate **`"RNA"` only**, for an `input` whose columns are already
#'   pseudobulks: the number of cells behind each column (named by column or
#'   in column order; for Seurat/SingleCellExperiment also a metadata column
#'   name; `NA` = bulk, not gated). Keeps the `min_cells` gate working for
#'   pseudobulks built outside seq2sex; see `extractRNA()`. Default `NULL`.
#' @param n_cores batch mode only (`"ATAC"`/`"WGS"` with a vector
#'   `input`): number of cores to parallelize across via
#'   `pbmcapply::pbmclapply()`. Default `1` (serial).
#' @param verbose A Boolean value indicating whether to use verbose output
#'   during the execution of this function. Defaults to \code{TRUE}.
#'   Can be set to \code{FALSE} for a cleaner output.
#'
#' @section Signal-table input:
#' A data frame `input` with columns `replicate`, `male_signal` and
#' `female_signal` skips extraction and goes straight to classification and
#' threshold calibration. Use it to classify signal extracted in separate
#' calls together -- e.g. several pooled ATAC fragment files, each with its
#' own `cell_metadata`, run through `extractATAC()` one at a time and then
#' row-bound -- so the thresholds are calibrated jointly. Optional columns:
#' `evidence_ok` (rows with `FALSE`/`NA` are labeled
#' `"insufficient_evidence"`; missing = all `TRUE`), `n_cells` (gated by
#' `min_cells`), `reported_sex` (used when the `reported_sex` argument is
#' `NULL`; `reported_sex` can also name another column, or be a named vector
#' matched by `replicate`), `absent_marker_class` and `error` (as written by
#' the extractors and batch mode). Columns `ratio`/`predicted_sex`/
#' `sex_mismatch` from an earlier call are replaced. `replicate` values must
#' be unique. Marker files are not read, so `female_markers`/`male_markers`,
#' `replicate_labels`, `barcode_labels`, `cell_metadata`, `n_cells_per_replicate` and the
#' extraction gates (`min_total_signal`, `min_markers_in_replicate`,
#' `min_*_markers_in_dataset`) are not used: apply those when extracting.
#'
#' @return a list:
#'   \describe{
#'     \item{results}{a tibble including output columns `ratio`, `predicted_sex`, 
#'     `reported_sex` (if supplied) and `sex_mismatch`. `sex_mismatch` is
#'     `TRUE` whenever `predicted_sex` (`"M"`, `"F"` or `"ambiguous"`) doesn't
#'     match `reported_sex`, and `NA` when there is no reported sex or the
#'     call is `"insufficient_evidence"` or `"uncalibrated"`.
#'     For `"WGS"`, a sample with zero female-associated (chrX) signal is 
#'     labeled `"insufficient_evidence"`. For normalized input whose
#'     thresholds could not be calibrated (see `counts_type`), calls are
#'     `"uncalibrated"` and `sex_mismatch` is `NA`.}
#'     \item{parameters}{a list recording the values used --
#'     `modality`, `species`, `genome_build`, `male_threshold`,
#'     `female_threshold`, `pseudocount`, `counts_type`, and
#'     `threshold_method` (one of `"manual"`, `"reported_sex_calibration"`,
#'     `"valley"`, `"default"`, `"single_class_default"`, or `"uncalibrated"` -- see
#'     `male_threshold`/`female_threshold` and `counts_type` above).}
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
  .stopUnsupportedSpecies(species)
  species <- match.arg(species)
  counts_type <- match.arg(counts_type)
  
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
  
  is_signal_table <- .isSignalTable(input)
  is_batch <- !is_signal_table && modality %in% c("ATAC", "WGS") && length(input) > 1
  
  if (is_signal_table) {
    why <- "with a signal-table input (apply it when extracting)"
    .warnIfUnused(female_markers, "female_markers", why)
    .warnIfUnused(male_markers, "male_markers", why)
    .warnIfUnused(replicate_labels, "replicate_labels", why)
    .warnIfUnused(barcode_labels, "barcode_labels", why)
    .warnIfUnused(cell_metadata, "cell_metadata", why)
    .warnIfUnused(n_cells_per_replicate, "n_cells_per_replicate", paste0(why, " -- use an n_cells column"))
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
    .warnIfUnused(n_cells_per_replicate, "n_cells_per_replicate", "outside modality = 'RNA'")
    if (!is_signal_table) .warnIfUnused(min_cells, "min_cells", "outside modality = 'RNA'")
  }
  if (!is_batch && n_cores > 1) {
    .warnIfUnused(n_cores, "n_cores",
                  "outside ATAC/WGS batch mode (a vector `input`) -- this call runs serially regardless")
  }
  
  if (modality %in% c("ATAC", "WGS") && !is_signal_table && counts_type != "raw") {
    warning("counts_type = '", counts_type, "' is not used for ", modality, " files ",
            "(fragment/read counts are always raw); treated as 'raw'.", call. = FALSE)
    counts_type <- "raw"
  }
  normalized <- counts_type %in% c("linear_normalized", "log_normalized")
  if (normalized && !is.null(min_total_signal) && min_total_signal > 0) {
    warning("min_total_signal = ", min_total_signal, " is compared with a sum of ",
            "normalized values (counts_type = '", counts_type, "'), not a sequencing ",
            "depth -- check that the cutoff means what you intend.", call. = FALSE)
  }
  
  # Modality-specific defaults
  if (is_signal_table) {
    if (is.null(min_cells) && modality == "RNA" && "n_cells" %in% names(input)) min_cells <- 10
  } else if (modality %in% c("ATAC", "RNA")) {
    # ATAC: 50 marker fragments (0.2.5, user's choice). With pseudocount 1 one male fragment and no female ones is
    # ratio 2 ("M"), while an "F" needs >= 9 female fragments; low counts leave calls ambiguous by sampling alone, so
    # such replicates are insufficient_evidence and "ambiguous" means conflicting signal at adequate depth
    if (is.null(min_total_signal)) min_total_signal <- if (modality == "ATAC") 50 else 0
  }
  if (modality == "ATAC" && !is_signal_table) {
    if (is.null(min_markers_in_replicate)) min_markers_in_replicate <- 1
  }
  if (modality == "RNA" && !is_signal_table) {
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
  
  # A signal table is already extracted: no marker file is read
  markers <- NULL
  if (!is_signal_table) {
    markers <- getSexMarkers(species = species, assay = modality, genome_build = genome_build)
    if (!is.null(female_markers) || !is.null(male_markers)) {
      markers <- .overrideMarkers(markers, modality, female_markers, male_markers)
    }
    if (verbose) message(format(Sys.time(), "%Y-%m-%d %X"), " : Resolved ", species,
                          " ", modality, " sex markers..")
  }
  
  # Record parameters (male_threshold/female_threshold/threshold_method
  # added after calibration below, once real values exist)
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
    if (!atac_pooled && !is.null(replicate_labels) && length(replicate_labels) > 1 && modality != "RNA") {
      stop("replicate_labels must be a single value for a single input (length ",
           length(replicate_labels), " given) -- did you mean to pass a vector ",
           "of files as input too?", call. = FALSE)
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
                                        defaults[[modality]]$male, defaults[[modality]]$female)
    if (normalized) calibration <- .refuseDefaultThresholds(calibration, counts_type)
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
  # Pooled ATAC in batch mode: the same cell_metadata / per-cell vectors
  # apply to every file, so they are passed whole rather than one per file
  batch_pooled <- modality == "ATAC" && (!is.null(cell_metadata) || !is.null(barcode_labels))

  if (!batch_pooled && !is.null(reported_sex) && length(reported_sex) != n) {
    stop("reported_sex must be the same length as input (", n, " files), got ",
         length(reported_sex), ". Batch mode matches reported_sex to input ",
         "positionally, not by name.", call. = FALSE)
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
                           use_assay, use_layer, min_cells, n_cells = NULL) {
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
                             min_markers_in_replicate = min_markers_in_replicate,
                             n_cells_per_replicate = n_cells)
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
            "be calibrated (too few replicates with a reported sex, no valley between ",
            "two groups, or a single-sex dataset). The default thresholds were set on ",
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
# section): validates it, applies the n_cells/min_cells gate, resolves
# reported_sex (argument, or column), and classifies with the first-pass
# thresholds -- calibration happens afterwards in predictSex(), as for any
# other input.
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
  output$sex_mismatch <- .isSexMismatch(output$predicted_sex, resolved)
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

# seq2sex 0.2.0

* Fixed: `predictSex(modality = "ATAC", input = <one file>, barcode_labels = <vector>, replicate_labels = <vector>)`
  stopped with "replicate_labels must be a single value for a single input"; the pooled-ATAC case is now recognised
  first. In ATAC batch mode, pooled `cell_metadata` / per-cell vectors are passed whole to every file.
* New `n_cells_per_replicate` argument (`predictSex()`, `extractRNA()`): cells behind each column of an already-pseudobulked RNA
  input, so the `min_cells` gate applies to pseudobulks built outside seq2sex (`NA` = bulk, not gated; summed when
  `replicate_labels` pools columns).
* New signal-table input: `predictSex(input = <data frame with replicate, male_signal, female_signal>)` skips
  extraction and classifies/calibrates the rows jointly (e.g. several pooled ATAC fragment files extracted one at a
  time). Optional `evidence_ok`, `n_cells` (gated by `min_cells`), `reported_sex` columns.
* New `counts_type` argument (`"raw"`, `"raw_fractional"`, `"linear_normalized"`, `"log_normalized"`): normalized
  input gets no calls from the count-based default thresholds; if calibration falls back to them, `predicted_sex` is
  `"uncalibrated"` and `threshold_method` is `"uncalibrated"`. Recorded in `parameters$counts_type`.
* Mouse ATAC markers: `mouse_ATAC_mm39.bed` and `mouse_ATAC_mm10.bed` (promoters of the mouse RNA marker genes;
  source in `inst/extdata/markers/README.md`).
* New RNA species: `"bonobo"`, `"cattle"`, `"orangutan"`.
* Marker symbols are still matched exactly, but errors and warnings about missing markers now say when a marker is
  present with different letter case (usually a wrong `species`).
* `seq2sexPalette()` has a colour for `"uncalibrated"` (the same grey as `"insufficient_evidence"`).
* `sex_mismatch` is now `NA` (not `TRUE`) for `"insufficient_evidence"` and `"uncalibrated"`: there is no call to
  compare with the reported sex. `"ambiguous"` against a reported sex is still `TRUE`.

# seq2sex 0.1.0

* Created package
* Added functions: `checkDependencies()`, `classifySex()`, `extractRNA()`, `extractRNA()`, `extractWGS()`, 
`getMarkerCPM()`, `getSexMarkers()`, `predictSex()`, `plotMarkerGenes()`, `plotSexRatio()`, `plotSexSignal()`, 
`seq2sexPalette()`, `seq2sexTheme()`
* Added RNA sample dataset `sample_data`, ATAC/WGS sample data files under `inst/extdata/sample_data` and tutorial
* Added pkgdown files

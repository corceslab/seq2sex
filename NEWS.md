# seq2sex 0.2.5

* ATAC: `min_total_signal` now defaults to 50 marker fragments (`extractATAC()`, `predictSex()`; was 0, off).
  Replicates under 50 fragments are `insufficient_evidence`, so "ambiguous" now means conflicting signal at adequate
  depth rather than too few fragments. With pseudocount 1, one male fragment and no female ones gave ratio 2 and was
  called "M" (a CellxGene tumour donor with 231 cells and 1 fragment), while an "F" needs at least 9 female
  fragments. Using the male-region share of 358 labelled donors in 94 public ATAC runs, sampling alone leaves ~1.3%
  of females ambiguous at 10 fragments, 0.2% at 20 and 0.1% at 50; at 50 the gate turns 4 correct calls
  (15-47 fragments, 33-184 cells) into `insufficient_evidence`. RNA is
  unchanged (0).

# seq2sex 0.2.4

* `extractATAC()` on a fragment file without a tabix index: the file is now streamed through `bedtools intersect -u`
  (only fragments touching a marker region are kept) before counting. Before, the whole file went into
  `bedtools coverage`, which holds it in memory: HuBMAP fragment files over ~1 GB failed at 32 GB RAM. The pooled
  (per-barcode) path no longer copies the whole file to a temporary file either. Plain-text and gzip files both work.

# seq2sex 0.2.3

* ATAC markers checked on 17 public CellxGene ATAC runs (14 human, 3 mouse; CS021 ATAC marker check). Details in
  `inst/extdata/markers/README.md`.
* human (`human_ATAC_hg38.bed`): the male side is now the promoters (TSS +/- 1 kb) of the 8 human RNA Y markers (ZFY,
  RPS4Y1, USP9Y, DDX3Y, UTY, NLGN4Y, KDM5D, EIF1AY). Five chrY regions away from any promoter were dropped (0-19
  fragments per million reference fragments in males; one had no fragments at all); DDX3Y was already in. Two weak
  FIRRE regions (FIRRE_12, FIRRE_13) were dropped; the XIST promoter and 12 FIRRE regions stay. Lowest male ratio on
  the check data 0.93 -> 4.1 (median 3.4 -> 19), highest female ratio 0.017; no wrong or ambiguous calls.
* mouse (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`): Zfy1 and Zfy2 promoters dropped (0.4 and 3.4 fragments per
  million in males; testis-specific genes). Male side: Kdm5d, Eif2s3y, Uty, Ddx3y promoters.

# seq2sex 0.2.2

* rat: Ddx3y and Uty dropped from `rat_RNA.tsv` (male markers now Kdm5d and Eif2s3y). Rat data has no Xist, so calls
  rest on the Y genes alone, and in mouse data Ddx3y and Uty are the Y genes that read a few CPM in females (from
  their X partners). Details in `inst/extdata/markers/README.md`.
* macaque: ZFY dropped from `macaque_RNA.tsv` (1.78 CPM in female-only donors, from ZFX; macaque data has no XIST).
* Bonobo and orangutan removed (`species = "bonobo"` / `"orangutan"` stop with the reason), as pig and cattle in
  0.2.1: no public data with donors of both sexes to check their markers on. Bonobo data can use `species = "chimp"`.
* Every RNA marker file has an `aliases` column with the markers' Ensembl gene IDs (macaque: both *M. mulatta* and
  *M. fascicularis*). Macaque XIST is matched as ENSMMUG00000049951 (the unnamed Ensembl lncRNA inside NCBI's XIST
  locus), so macaque data annotated with Ensembl IDs can have a female marker.
* An Ensembl ID alias also matches a versioned feature name (`ENSG00000229807` matches `ENSG00000229807.13`).

# seq2sex 0.2.1

* One marker class absent from an RNA input (e.g. no XIST in macaque or chimp gene models, or a dataset without its
  `Xist` row): the call now rests on the other class alone (`threshold_method = "single_class_default"`). With the
  female markers absent: M if `male_signal` > 5 CPM, F if <= 1 CPM, ambiguous between. With the male markers absent: F
  if `female_signal` >= 20 CPM, M if < 2 CPM. Before, the usual ratio thresholds could never call the absent sex, so
  every female in a dataset without XIST was called "M". A call that rests on absence needs enough depth (the
  measured marker genes must expect >= 10 reads at the calling level), otherwise `"insufficient_evidence"`. An
  all-male dataset with XIST filtered out is still called M from its Y signal.
* With the female markers absent, one present male marker is now enough (with a warning); the RNA check otherwise
  still needs at least 2 male markers. For datasets whose annotation has a single marker gene (marmoset CellxGene data
  with KDM5D only).
* RNA input whose marker genes have zero counts in every replicate now stops ("no signal to classify on"). When a
  whole marker class is zero in every replicate (two or more replicates), a warning says so: expected in a cohort of
  one sex, but it also happens when the genes were removed from the data (a CellxGene skin dataset whose raw counts
  have XIST, TSIX and RPS4Y1 at 0 in all 51 women had 36 of them called M). The calls are not changed.
* `extractRNA()` output has `n_male_genes_measured` / `n_female_genes_measured` (marker genes present as features).
* RNA marker files may have an `aliases` column (other feature names of the same gene, `;`-separated). A marker whose
  name is not a feature is matched through its first alias that is, and reported under the marker name. Used for
  marmoset, whose NCBI gene models name XIST, DDX3Y, UTY and NLGN4Y only as `LOC` IDs.
* Marker lists from a DE check on public datasets (`inst/extdata/markers/README.md`):
  - mouse: Zfy1 and Zfy2 dropped (testis-restricted); Gm26992 added as female (Xist locus).
  - macaque: RPS4Y2 and CYorf15A added.
  - marmoset: aliases for XIST (LOC100894676), DDX3Y, UTY and NLGN4Y.
  - human: EIF1AY added (male-only in 3 human datasets, 30-46 CPM in males, 0 in females).
* Marker lists from a literature check (`inst/extdata/markers/README.md`):
  - TSIX dropped from macaque, marmoset, chimp, bonobo and orangutan (no TSIX gene model or transcript in any of them).
  - marmoset: USP9Y dropped (frameshifted); RPS4Y1 alias LOC118150934.
  - rat: Nlgn4y and Rps4y1 dropped (not rat genes); Eif2s3y added.
* Marker lists from a second DE check and a scan of all rat runs (`inst/extdata/markers/README.md`):
  - macaque: NLGN4Y, USP9Y and UTY dropped (1-8 CPM in females, enough to make female donors "ambiguous" under the
    single-class rule, since macaque data has no XIST).
  - marmoset: NLGN4Y and UTY dropped (same reason, 1-2.8 CPM in females).
  - rat: Usp9y, Zfy and Tsix dropped; Ensembl ID aliases for Ddx3y, Kdm5d, Uty and Eif2s3y; Xist alias
    LOC100911498. No rat female has been confirmed in public data, so rat female calls are unchecked.
* Mouse lemur removed (`species = "mouse_lemur"` now stops with the reason): no mouse lemur reference assembly has a Y
  chromosome (Mmur_3.0, used by Ensembl; M.murinus_Inina_mat1.0/pat1.0 from a female, the NCBI reference) and none
  has an XIST gene model, so mapped RNA data has no sex marker genes.
* Pig and cattle removed (`species = "pig"` / `"cattle"` stop with the reason): no public single-cell data with donors
  of both sexes was found to check their markers on. Such data can still be run with another `species` and your own
  `female_markers` / `male_markers`.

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

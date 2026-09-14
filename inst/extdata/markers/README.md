# Marker reference files

Naming convention read by `getSexMarkers()`:
- RNA:  `<species>_RNA.tsv` (columns: gene, class)
- ATAC: `<species>_ATAC_<genome_build>.bed` (columns: chrom, start, end,
  class -- no header. `class` is read directly from the file, not
  inferred from `chrom` -- regions don't have to be chrX/chrY)
- WGS:  `<species>_WGS_<genome_build>.tsv` (columns: chrom, class)

`class` values are `"female"`/`"male"`, not `"x"`/`"y"` -- a marker doesn't
have to be X- or Y-linked to be informative for sex classification, so the
label describes what it indicates rather than its chromosome. See
`?getSexMarkers` and `?classifySex` for the full reasoning.

There's no `"autosome_control"` (or equivalent) class for any modality.
Earlier versions used one for WGS, but it was never actually used in the
ratio/classification (`ratio = (male_signal + pseudocount) / (female_signal
+ pseudocount)` -- no `control_signal` term anywhere in that), so it was
just a reported column with no functional role. Dropped as dead weight.

## human_ATAC_hg38.bed

In place -- copied from `sexDeterminationPositions_hg38.bed`, with the
single MALAT1 (chr11) row removed. 21 regions: chrX (15) + chrY (6).

The original bed file also had a chr11/MALAT1 row, used by
`ATAC_determineSex_output.sh` as a QC-only column (`Yratio`/`Xratio`/`Diff`)
that never actually fed the Sex call. It's dropped here rather than kept as
an autosomal control, since a single ~835bp locus is noisy on its own --
see `extractATAC()`'s evidence-gating params
(`min_total_signal`, `min_female_regions_detected`, `min_male_regions_detected`)
for the sturdier depth/detection checks used instead, built from the same
female/male regions already being counted.

If you add more regions later, they don't have to be chrX/chrY -- `class`
is just whatever you put in the 4th column, for any chrom.

## Missing: mouse_ATAC_mm10.bed (or any other species/build)

Same idea -- add a 4-column BED (chrom, start, end, class) with the
regions you want to use for that species/build. No code changes required.

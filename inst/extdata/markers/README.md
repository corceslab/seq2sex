# Marker reference files

Naming convention read by `get_sex_markers()`:
- rnaseq: `<species>_rnaseq.tsv` (columns: gene, class)
- atac:   `<species>_atac_<genome_build>.bed` (columns: chrom, start, end -- no
  header, no class column; class is inferred from chrom: chrX -> "x",
  chrY -> "y". Only chrX/chrY regions are expected -- any other chrom
  will error at load time, see below)
- wgs:    `<species>_wgs_<genome_build>.tsv` (columns: chrom, class)

## human_atac_hg38.bed

In place -- copied from `sexDeterminationPositions_hg38.bed`, with the
single MALAT1 (chr11) row removed. 21 regions: chrX (15) + chrY (6).

The original bed file also had a chr11/MALAT1 row, used by
`ATAC_determineSex_output.sh` as a QC-only column (`Yratio`/`Xratio`/`Diff`)
that never actually fed the Sex call. It's dropped here rather than kept as
an autosomal control, since a single ~835bp locus is noisy on its own --
see `extract_signal_atac()`'s evidence-gating params
(`min_total_signal`, `min_x_regions_detected`, `min_y_regions_detected`)
for the sturdier depth/detection checks used instead, built from the same
X/Y regions already being counted.

If you add more regions later, keep them chrX/chrY only -- `get_sex_markers()`
will error if it sees any other chrom, on purpose, since there's no
"control" class for ATAC anymore.

## Missing: mouse_atac_mm10.bed (or any other species/build)

Same idea -- add a 3-column BED (chrom, start, end) with the regions you
want to use for that species/build. No code changes required; the class
inference happens automatically at load time.

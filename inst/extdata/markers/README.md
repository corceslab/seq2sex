# Marker reference files

Naming convention read by `getSexMarkers()`:
- RNA:  `<species>_RNA.tsv` (columns: gene, class)
- ATAC: `<species>_ATAC_<genome_build>.bed` (columns: chrom, start, end,
  class -- no header. `class` is read directly from the file, not
  inferred from `chrom` -- regions don't have to be chrX/chrY)
- WGS:  `<species>_WGS.tsv` (columns: chrom, class) -- no genome build in
  the name, since chromosome-level class labels don't vary across builds
  that use `chr`-prefixed contig names

`class` values are `"female"`/`"male"`, not `"x"`/`"y"` -- a marker doesn't
have to be X- or Y-linked to be informative for sex classification, so the
label describes what it indicates rather than its chromosome. See
`?getSexMarkers` and `?classifySex` for the full reasoning.

Human ATAC markers are shipped as `human_ATAC_hg38.bed`; no mouse ATAC bed
file exists yet.

For other species/builds, add a 4-column BED (chrom, start, end, class) with the
regions you want to use for that species/build. No code changes required.

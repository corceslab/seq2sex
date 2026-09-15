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

Currently only has bed files for human data:`human_ATAC_hg38.bed`

For other species/builds, add a 4-column BED (chrom, start, end, class) with the
regions you want to use for that species/build. No code changes required.

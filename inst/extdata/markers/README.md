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

Human ATAC markers are shipped as `human_ATAC_hg38.bed`; mouse ATAC markers
as `mouse_ATAC_mm39.bed` (GRCm39) and `mouse_ATAC_mm10.bed` (GRCm38).

For other builds of a listed species, add a 4-column BED (chrom, start, end,
class) with the regions you want to use for that build: no code changes
required. A new species also needs its name added to the `species` choices of
`getSexMarkers()`, `predictSex()` and `plotMarkerGenes()`.

## Mouse ATAC markers (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`), added in 0.2.0

Derived from the mouse RNA markers (`mouse_RNA.tsv`): one 2,001 bp window,
TSS +/- 1 kb, around the transcription start site of each gene's Ensembl
canonical transcript (Ensembl release 116, GRCm39; looked up with the Ensembl
REST API `lookup/symbol`). The mm10 file is the same windows mapped
GRCm39 -> GRCm38 with the Ensembl REST `map` endpoint (each window mapped
whole, no gaps; the chrY windows have identical coordinates in both builds,
Xist moves by 956,394 bp). BED is 0-based, half-open; chromosomes are
`chr`-prefixed like the fragment files of 10x / CellxGene.

| class | gene | Ensembl gene | canonical transcript | GRCm39 TSS (strand) |
|---|---|---|---|---|
| female | Xist | ENSMUSG00000086503 | ENSMUST00000127786 | chrX:102,526,860 (-) |
| male | Zfy1 | ENSMUSG00000053211 | ENSMUST00000189888 | chrY:797,409 (-) |
| male | Kdm5d | ENSMUSG00000056673 | ENSMUST00000055032 | chrY:897,788 (+) |
| male | Eif2s3y | ENSMUSG00000069049 | ENSMUST00000091197 | chrY:1,010,543 (+) |
| male | Uty | ENSMUSG00000068457 | ENSMUST00000069309 | chrY:1,245,718 (-) |
| male | Ddx3y | ENSMUSG00000069045 | ENSMUST00000091190 | chrY:1,286,663 (-) |
| male | Zfy2 | ENSMUSG00000000103 | ENSMUST00000115891 | chrY:2,170,409 (-) |

`Tsix` (female in `mouse_RNA.tsv`) is left out: its promoter is silent in
somatic cells, and a female ATAC region should be open on the inactive X only
(as the Xist promoter is). The human file also uses FIRRE regions; no mouse
equivalent is shipped, so the female side rests on one region (a female needs
about 9 Xist-promoter fragments for ratio <= 0.1 with pseudocount 1). Zfy1/Zfy2
are mostly testis-expressed, but any fragment in a unique chrY window still
comes from a male cell. Coordinates checked 2026-12-07: the mm10 windows all
contain the gene's TSS in an independent GRCm38 annotation (Ensembl 80
BioMart; 3 identical, 4 within 4-37 bp). Not yet validated on real mouse ATAC
data.

## RNA markers added in 0.2.0

- `bonobo_RNA.tsv`: a copy of `chimp_RNA.tsv` (same *Pan* symbols).
- `orangutan_RNA.tsv`: the macaque gene set (XIST, TSIX and seven Y genes,
  human symbols).
- `cattle_RNA.tsv`: XIST + DDX3Y, EIF1AY, KDM5D, USP9Y, UTY, ZFY (human-style
  symbols; ARS-UCD1.2 includes a Y chromosome).
- Other *Macaca* species (*M. fascicularis*, *M. nemestrina*) use
  `species = "macaque"`.

Species whose common reference assemblies have no Y chromosome (dog CanFam3/4,
horse EquCab3, rabbit OryCun2, sheep Oar/Rambouillet) are not shipped: data
mapped to them has no Y genes, and the single-sex path would call every
replicate female. Marsupials (female marker RSX, not XIST) and Drosophila
(roX1/roX2 male-only, no gene-level female marker) need a different marker
design.

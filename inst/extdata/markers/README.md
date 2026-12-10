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
- `orangutan_RNA.tsv`: the 0.2.0 macaque gene set (XIST, TSIX and seven Y genes,
  human symbols).
- `cattle_RNA.tsv` (removed in 0.2.1 with `pig_RNA.tsv`: no public data with donors of both sexes to check
  them on): XIST + DDX3Y, EIF1AY, KDM5D, USP9Y, UTY, ZFY (human-style
  symbols; ARS-UCD1.2 includes a Y chromosome).
- Other *Macaca* species (*M. fascicularis*, *M. nemestrina*) use
  `species = "macaque"`.

Species whose common reference assemblies have no Y chromosome (dog CanFam3/4,
horse EquCab3, rabbit OryCun2, sheep Oar/Rambouillet, and since 0.2.1 mouse
lemur: Mmur_3.0 and M.murinus_Inina_mat1.0/pat1.0, with no XIST gene model
either) are not shipped: data
mapped to them has no Y genes, so every call would rest on XIST alone (the
single-class rule). Marsupials (female marker RSX, not XIST) and Drosophila
(roX1/roX2 male-only, no gene-level female marker) need a different marker
design.

## RNA marker changes in 0.2.1 (sex-marker DE check)

Source: differential expression between donors of each sex on pseudobulks of
public single-cell datasets (CS021 marker check, 2026-12-07; edgeR via
permuteDE). Mouse 3 datasets / 784 donors, macaque 2 / 68, marmoset 2 / 227.

- `mouse_RNA.tsv`: Zfy1 and Zfy2 dropped (< 0.5 CPM in males in every
  dataset: testis-restricted). `Gm26992` added as a female marker: it overlaps
  the Xist locus on the opposite strand (Ensembl chrX:102,465,616-102,525,311
  vs Xist chrX:102,503,972-102,537,573, GRCm39) and carries the Xist signal in a
  dataset whose features have no `Xist` row (female 570 CPM, male 0.7). The
  mouse ATAC windows (above) are unchanged. No other mouse Y gene qualifies:
  the remaining ones are testis-restricted (Uba1y, Sry, Zfy1/2), not male-specific
  in the data (Usp9y), or weak lncRNA / pseudogenes (Gm29650, Gm4017; < 6 CPM).
- `macaque_RNA.tsv`: RPS4Y2 and CYorf15A added (male-specific in both
  datasets, >= 20-fold). Neither macaque dataset has any XIST signal: the
  Mmul_10 Ensembl gene models lack XIST, so macaque calls usually rest on the
  Y genes alone.
- `marmoset_RNA.tsv`: new `aliases` column with NCBI gene IDs for markers that
  the NCBI marmoset annotation (mCalJa1.2.pat.X) has only as `LOC` genes:
  - DDX3Y = LOC118150930 (chrY, NCBI alias DDX3Y);
  - UTY = LOC118150929 (chrY, alias UTY);
  - NLGN4Y = LOC100412584 (chrY, "neuroligin 4 X-linked" on chrY);
  - XIST = LOC100894676 ("uncharacterized", chrX:71,280,865-71,312,533 next to
    CHIC1, the gene beside XIST in other primates; ~31 kb; female ~1,000 CPM,
    64-fold over males).

  All four are strongly sex-specific in SCP2706 (157 donors).

## RNA marker changes in 0.2.1 (literature check, 2026-12-08)

From a literature review of each non-human list (CS021 `results/reports/Sex marker genes in nonhuman species.md`),
checked against the DE results above:

- TSIX dropped from `macaque_RNA.tsv`, `marmoset_RNA.tsv`, `chimp_RNA.tsv`, `bonobo_RNA.tsv` and
  `orangutan_RNA.tsv`: no TSIX gene model in NCBI or Ensembl for any of them and no primate TSIX transcript in the
  literature; human TSIX is truncated and expressed only in fetal / embryonic stem cells (Migeon et al. 2001, 2002).
  It never had a row in the macaque or marmoset data, so no call changes. Mouse and rat keep Tsix.
- `marmoset_RNA.tsv`: USP9Y dropped (frameshifted on the marmoset Y; Yang et al. 2021, doi:10.1038/s41586-021-03535-x).
  RPS4Y1 gets the alias LOC118150934 (chrY; RPS4Y1 in Ensembl mCalJac1.pat.X; in SCP2706 8.1 CPM in males vs 0.08).
- `rat_RNA.tsv`: Nlgn4y and Rps4y1 dropped (no such gene in rat in NCBI or Ensembl); Eif2s3y added (on the rat Y;
  with Xist the only gene sex-specific across 26 rat tissues, Huby et al. 2014, doi:10.1371/journal.pone.0115792).
  Rat Xist is in NCBI (Gene 100911498) but not Ensembl 116, so Ensembl-based rat data usually rests on the Y genes.
- `human_RNA.tsv`: EIF1AY added (DE check 2026-12-09, 3 human datasets / 1,109 donors and samples: heart, lung atlas,
  SCP3689). Male-up in all 3 (log2 fold change 5.2-8.6; 30-46 CPM in males, 0 in females), with no spill-over from its
  X partner EIF1AX (40-134 CPM in both sexes). Fixed 2 ambiguous calls, changed no other. TSIX kept: female-up in all 3
  (4.7-78 CPM in females, < 0.4 in males). Not added for macaque (male-only but 4-11 CPM, and NCBI lists "EIF1AY" as an
  alias of macaque EIF1AX).
- Kept despite literature doubts, because the data supports them: macaque RPS4Y2 and CYorf15A (male-only in both
  macaque datasets); mouse Tsix and Gm26992 (female-up in the mouse datasets).

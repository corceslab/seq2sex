# Marker reference files

`getSexMarkers()` reads these files by name:
- RNA: `<species>_RNA.tsv`, tab-separated with a header: `gene`, `class` and an optional `aliases` column (other
  feature names of the gene, `;`-separated: Ensembl gene IDs, NCBI `LOC` IDs).
- RNA gene coordinates, for BAM input: `<species>_RNA_<genome_build>.bed`, no header: chrom, start, end, class,
  gene. One row per gene, or one per locus for a gene annotated at two places.
- ATAC: `<species>_ATAC_<genome_build>.bed`, no header: chrom, start, end, class. `class` is read from the file, not
  from the chromosome, so regions do not have to be on chrX or chrY.
- WGS: `<species>_WGS.tsv`, tab-separated with a header: `chrom`, `class`. There is no genome build in the name,
  because the chromosome labels are the same in every build that uses `chr`-prefixed names.

`class` is `"female"` or `"male"`, not `"x"` or `"y"`: it says which sex a marker indicates, and a marker need not be
X- or Y-linked.

Shipped ATAC files: human `human_ATAC_hg38.bed` and `human_ATAC_hg19.bed` (GRCh37); mouse `mouse_ATAC_mm39.bed`
(GRCm39) and `mouse_ATAC_mm10.bed` (GRCm38). `human_ATAC_hg19.bed` holds the same 21 regions as `human_ATAC_hg38.bed`,
converted with Ensembl's GRCh38-to-GRCh37 assembly mapping (2026-12-18); each region maps in one piece with the same
length.

For another build of a listed species, add a 4-column BED (chrom, start, end, class) with the regions for that build;
no code changes are needed. A new species also needs its name added to the `species` choices of `getSexMarkers()`,
`predictSex()` and `plotMarkerGenes()`.

## Mouse Gm26992 dropped (0.4.1, 2026-12-28)

`Gm26992` (added in 0.2.1 to stand in for Xist where a dataset has no `Xist` row) is no longer a mouse female marker.
Checked on 113 public mouse datasets (pseudobulks per sample, each called as `predictSex()` calls it, with four
versions of the mouse list). In datasets with an `Xist` row, removing Gm26992 changed nothing. In datasets without
one (most Single Cell Expression Atlas mouse matrices), Gm26992 is often near zero in females, so female samples were
called male from low Y signal. Without Gm26992, compared calls went from 58 wrong / 3,121 right to 34 wrong / 3,146
right. A dataset with no `Xist` or `Tsix` row is now called from the Y genes alone (the single marker class rule).
Kdm5d and Uty are kept: removing them lost right calls (in one dataset, Uty is the main male signal) without fixing the
wrong ones.

## RNA gene coordinates for BAM input (0.3.0, 2026-12-18)

`<species>_RNA_<genome_build>.bed` holds the span (first transcript start to last transcript end, introns included)
of each gene in `<species>_RNA.tsv`, from the UCSC Genome Browser NCBI RefSeq track (`ncbiRefSeq`), matched by gene
symbol or by the `LOC` aliases. Transcripts of a gene more than 10 kb apart are kept as separate loci. Builds:
human hg38, hg19; mouse mm10, mm39; chimp panTro6; macaque rheMac10; marmoset calJac4; rat rn7, rn6.

- Chimp and macaque XIST are not in their RefSeq tracks; their coordinates come from the human RefSeq XIST
  aligned to each genome (UCSC `xenoRefGene` track): panTro6 chrX:69,261,575-69,293,657, rheMac10
  chrX:70,937,327-70,969,817.
- Marmoset DDX3Y has two loci on calJac4 chrY (`DDX3Y` and `LOC118150930`); reads on both are counted.
- Left out because the build has no RefSeq model: marmoset ZFY (calJac4).

## ATAC marker check and changes (0.2.3)

Checked on 17 public CellxGene ATAC runs: per donor, fragments in each region
and in 1 kb chrX/chrY tiles, scaled to fragments per million fragments on a small autosome (chr21 / chr19).

Human (`human_ATAC_hg38.bed`; 14 runs, 10 with donors of both sexes):
- The shipped file (before 0.2.3) had the XIST promoter, 14 regions inside the FIRRE lncRNA and six chrY regions. Its
  source was not recorded. Of the chrY regions only one sat at a promoter (DDX3Y, ~1,010 fragments per million in
  males); the other five gave 0-19 per million in males (chrY:21,728,796 none at all). Calls were right, but the
  lowest male ratio was 0.93 and the median 3.4.
- The promoters (canonical TSS +/- 1 kb, Ensembl 116) of all 8 human RNA Y markers are open in males only (median per
  million in males: ZFY 1150, DDX3Y 1010, EIF1AY 777, UTY 728, NLGN4Y 433, KDM5D 357, RPS4Y1 176, USP9Y 34; females
  <= 0.4). No other chrY 1 kb tile came close (best 2-8 per million). These 8 now make the male side (the DDX3Y window
  is the shipped one).
- Female side: the XIST promoter and FIRRE regions are open on the inactive X (females 20-50x males), but males carry
  3-30 per million per region. FIRRE is needed: with the XIST promoter alone some females were ambiguous. FIRRE_12
  (chrX:131,802,821) and FIRRE_13 (chrX:131,816,843) were the weakest (female/male down to ~1.75) and were dropped.
  DXZ4 (chrX:~115.89 Mb) and an intergenic tile at chrX:56.77 Mb are also inactive-X-specific but did not improve
  the calls, so they are not shipped.
- Result on the check data: lowest male ratio 4.1 (median 19), highest female ratio 0.017; 0 wrong, 0 ambiguous
  (2 female-labelled heart donors that read male with every region set left out as likely mislabels; 6
  unknown-sex donors that were ambiguous are now called).

Mouse (3 runs, one with donors of both sexes, 16 M / 16 F kidney):
- All 71 donors called right. Zfy1 and Zfy2 promoters gave 0.4 and 3.4 per million in males (testis-specific genes)
  and were dropped; Eif2s3y 201, Uty 167, Ddx3y 149, Kdm5d 55, ~0 in females.
- The Xist promoter alone separates the sexes (female 138 vs male 22 per million; highest female ratio 0.008). The
  tile scan finds the mouse Firre and Dxz4 inactive-X elements too; Firre was added in 0.3.2 (below).

## Mouse Firre regions, added in 0.3.2

Two 2 kb windows in the Firre lncRNA locus, open on the inactive X (the mouse counterpart of the human FIRRE
regions): mm39 chrX:49,688,000-49,690,000 and chrX:49,700,000-49,702,000; mm10 the same windows mapped with the
Ensembl GRCm39 -> GRCm38 assembly mapping (one block each, +911,123 bp).
- Chosen from 1 kb tiles in the 0.2.3 tile scan (one study with both sexes, 16 F / 16 M kidney donors): female/male
  16-20x in every donor. Checked on a second mouse kidney study (mm10 peak matrix, 2 F / 3 M samples, not used to
  choose them): 24-39x female/male per region.
- Two windows rather than all 14 strong Firre tiles: with all 14 the female signal outweighs the male signal so
  much that a sample with a third of its cells male is still called female. With two, the balance is close to the
  human set (a sample is called female with up to about 13% male cells, male from about 43%; human about 10% and
  36%).
- Calls in the 0.2.3 check runs (71 donors) are unchanged: highest female ratio 0.0017 (was 0.0082), lowest male
  ratio 7.9 (was 8.8).

## Mouse ATAC markers (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`), added in 0.2.0

Derived from the mouse RNA markers (`mouse_RNA.tsv`): one 2,001 bp window,
TSS +/- 1 kb, around the transcription start site of each gene's Ensembl
canonical transcript (Ensembl release 116, GRCm39; looked up with the Ensembl
REST API `lookup/symbol`). The mm10 file is the same windows mapped
GRCm39 -> GRCm38 with the Ensembl REST `map` endpoint (each window mapped
whole, no gaps; the chrY windows have identical coordinates in both builds,
Xist moves by 956,394 bp). BED is 0-based, half-open; chromosomes are
`chr`-prefixed like the fragment files of 10x / CellxGene.

Windows as added in 0.2.0 (Zfy1 and Zfy2 were dropped in 0.2.3):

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
(as the Xist promoter is). Until 0.3.2 the female side rested on the Xist
promoter alone; two Firre regions were then added (see below). Zfy1/Zfy2
are mostly testis-expressed, but any fragment in a unique chrY window still
comes from a male cell. Coordinates checked 2026-12-07: the mm10 windows all
contain the gene's TSS in an independent GRCm38 annotation (Ensembl 80
BioMart; 3 identical, 4 within 4-37 bp). Checked on real mouse ATAC data in
0.2.3 (below): Zfy1 and Zfy2 were then dropped.

## RNA markers added in 0.2.0

- Other *Macaca* species (*M. fascicularis*, *M. nemestrina*) use
  `species = "macaque"`.

Species whose common reference assemblies have no Y chromosome are not shipped: data mapped to them has no Y
genes, so every call would rest on XIST alone (the single-class rule). Species whose sex markers are not XIST and Y
genes need a different marker design.

## RNA marker changes in 0.2.1 (sex-marker DE check)

Source: differential expression between donors of each sex on pseudobulks of
public single-cell datasets (2026-12-07; edgeR). Mouse 3 datasets / 784 donors, macaque 2 / 68, marmoset 2 / 227.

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

From a literature review of each non-human list, checked against the DE results above:

- TSIX dropped from `macaque_RNA.tsv`, `marmoset_RNA.tsv` and `chimp_RNA.tsv` (and two primate lists since removed):
  no TSIX gene model in NCBI or Ensembl for any of them and no primate TSIX transcript in the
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

## RNA marker changes in 0.2.1 (second DE check and rat scan, 2026-12-09)

Source: a second check on a larger set of public datasets (human 9 DE datasets / 3,068 donors and samples; mouse 9 DE + 7 marker-look
datasets; macaque 9 and marmoset 7 dataset slices, including female-only macaque data), plus a scan of all 19 rat
RNA runs for sex genes under any name or Ensembl ID.

- `macaque_RNA.tsv`: NLGN4Y, USP9Y and UTY dropped. In females they read 1-8 CPM (USP9Y 8.3, UTY 6.0, NLGN4Y 4.3 in
  3 female-only middle temporal gyrus donors; 0.3-1.5 in the other datasets), probably reads from their X partners
  (NLGN4X, USP9X, KDM6A), while DDX3Y, KDM5D, RPS4Y2 and CYorf15A stay <= 0.35 CPM in the same females. Macaque data
  has no XIST, so calls use the single-class rule on the Y genes alone (F if male signal <= 1 CPM). These three genes
  pushed female donors over that cut: 3/3 female-only donors and 12 brain samples of 3 female animals were
  "ambiguous" and one was "M". Males keep 20-160 CPM on the remaining genes.
- `marmoset_RNA.tsv`: NLGN4Y and UTY dropped for the same reason (females 1.0-2.8 CPM; one female ambiguous in
  [CellxGene e1fa9900](https://cellxgene.cziscience.com/collections/e1fa9900-3fc9-4b57-9dce-c95724c88716)). Their aliases go with them. XIST, DDX3Y, KDM5D, RPS4Y1 and ZFY are kept.
- `rat_RNA.tsv`:
  - Usp9y and Zfy dropped. Usp9y is 0-6 CPM in males (0 in all 18 SCP2711 males) and Zfy/Zfy1 <= 0.4 CPM. Both are
    testis-specific in rat (Bellott et al. 2025, doi:10.1101/2025.05.28.656580).
  - Tsix dropped (no gene model in NCBI or Ensembl; never present in the data).
  - Uty kept (5-13 CPM in SCP2711 males, 104-203 in two other runs).
  - New `aliases` column with Ensembl IDs, for data whose features are IDs where a gene has no symbol: Ddx3y
    ENSRNOG00000057231, Kdm5d ENSRNOG00000060496, Uty ENSRNOG00000060617, Eif2s3y ENSRNOG00000060048 (all on chrY,
    Ensembl 116). E-MTAB-10030 has only these IDs (Eif2s3y 64-96, Ddx3y 11-20, Kdm5d 7-12, Uty 3-6 CPM). Xist gets
    the NCBI ID LOC100911498.
  - Ddx3y caveat: in Ensembl mRatBN7.2 (releases 105-113) the chrY gene ENSRNOG00000057231 is named "Ddx3", and the
    symbol "Ddx3y" belongs to the chr13 copy ENSRNOG00000002501. In data annotated that way "Ddx3y" is about 0 CPM
    in males (it only dilutes the male signal) and "Ddx3" carries 60-95 CPM. "Ddx3" is not used as an alias, because
    in GRCr8 (release 114 on) that name is the chr13 copy.
  - No rat run has any Xist signal, and no rat female has been confirmed. The one female-labelled run with several
    donors (E-CURD-101, 21 samples) has no Kdm5d, Eif2s3y or Uty row at all, which fits females whose zero-count
    genes were dropped but cannot be told apart from an annotation without them; the other female-labelled samples
    carry Y signal or are single pooled samples. ENSRNOG00000065796, the lncRNA next to Xist in mRatBN7.2, reads 22 CPM in two
    pooled UCSC samples that also carry male Y signal, so it is not added. Rat female calls rest on the absence of
    Y signal (single-class rule) and have not been checked on known females.
- Human: no change. All 10 markers are sex-specific in the 8 human DE datasets that have them (the ninth has no X or
  Y genes at all), EIF1AY and TSIX included. NLGN4Y, USP9Y and UTY read up to 1.5 CPM in females here too, but human
  data has XIST, so the ratio is unaffected.
- Mouse: no change. All 7 markers hold in 9 DE datasets.

## RNA marker changes in 0.2.2 (female-leak check of the lists without XIST in the data, 2026-12-15)

- `rat_RNA.tsv`: Ddx3y and Uty dropped; the list is now Xist (female) and Kdm5d, Eif2s3y (male). Rat data has no Xist
  row (Ensembl has no rat Xist), so rat calls use the single-class rule on the Y genes alone (F if the mean CPM of the
  detected male markers is <= 1), and one gene that reads a few CPM in females can turn a female ambiguous or M. In
  mouse, where Xist protects the ratio, Ddx3y and Uty are the Y genes that read in females while Kdm5d and Eif2s3y do
  not (female means: [CellxGene e3aa612b](https://cellxgene.cziscience.com/collections/e3aa612b-0d7d-4d3f-bbea-b8972a74dd4b) Ddx3y 26 with Kdm5d 0.07 and Eif2s3y 0.007; SCP2971 Ddx3y 4.3 / Uty 3.5; SCP2595
  Ddx3y 5.1 / Uty 1.7, with Eif2s3y <= 0.17): reads from their X partners Ddx3x and Kdm6a, the same leak that led to
  dropping NLGN4Y, USP9Y and UTY from macaque. No rat female has been confirmed in public data, so this cannot be
  checked in rat itself. Ddx3y also has an annotation trap in rat: in Ensembl mRatBN7.2 (releases 105-113) the symbol
  "Ddx3y" is the chr13 copy, about 0 CPM in males. Kdm5d (20-83 CPM) and Eif2s3y (15-135 CPM) are in every rat male
  seen (all 19 public rat RNA runs found). A rat dataset whose only marker row was Ddx3y (E-CURD-101) can no longer be scored.
- `macaque_RNA.tsv`: ZFY dropped (same leak). In the 3 female-only donors of [CellxGene 4dca242c](https://cellxgene.cziscience.com/collections/4dca242c-d302-4dba-a68f-4c61e7bad553) it reads 1.78 CPM
  (mean), while DDX3Y, KDM5D, RPS4Y1, RPS4Y2 and CYorf15A stay <= 0.83 there (a mislabelled male would raise all of
  them): reads from ZFX, in the 1-8 CPM range that got NLGN4Y, USP9Y and UTY dropped in 0.2.1. Males keep DDX3Y,
  KDM5D, RPS4Y1, RPS4Y2 and CYorf15A (16-1,400 CPM). Macaque RPS4Y1 (0.52-0.83 CPM in females) is kept and watched.
- Two RNA species removed (as two others in 0.2.1): no public data with donors of both sexes was found to check them
  on.
- Checked and kept: marmoset KDM5D (1.4 CPM in the 2 females of [CellxGene e1fa9900](https://cellxgene.cziscience.com/collections/e1fa9900-3fc9-4b57-9dce-c95724c88716); the only male gene in [CellxGene 0fd39ad7](https://cellxgene.cziscience.com/collections/0fd39ad7-5d2d-41c2-bda0-c55bde614bdb);
  marmoset blood chimerism is a possible source) and chimp NLGN4Y / UTY (<= 0.46 CPM in females; human <= 0.87).

## Aliases for every RNA marker (0.2.2, 2026-12-15)

Every `<species>_RNA.tsv` now has an `aliases` column with the marker's Ensembl gene ID (Ensembl release 116,
`lookup/symbol`; each checked to be on chrY for male markers and chrX for female ones), so data whose features are
Ensembl IDs, or that names an unnamed gene by its ID (CellxGene `feature_name`), still finds the marker. Macaque
markers carry both the *M. mulatta* (Mmul_10, ENSMMUG) and the *M. fascicularis* (Macaca_fascicularis_6.0, ENSMFAG;
chrY scaffold MU018701.1) IDs. Existing NCBI `LOC` aliases (marmoset, rat) are kept first. An Ensembl alias also
matches a versioned feature name (`ENSG00000229807.13`).

Macaque XIST = **ENSMMUG00000049951** (unnamed lncRNA, X:70,956,731-70,968,017, minus strand, Mmul_10). It lies inside
NCBI XIST (Gene 106995245; Mmul_10 NC_041774.1:70,937,330-70,969,776, minus strand, 13 exons) and 31% of its 25-mers
are shared with human XIST (ENSG00000229807), against about 1% for the other lncRNAs near CHIC1. The Ensembl model
covers the 5' third of XIST only (11.3 of 32.4 kb), so 3'-biased data may give it fewer reads than XIST really has;
not yet checked on macaque data.

No Ensembl alias exists for: XIST in rat (GRCr8 has only ENSRNOG00000037911, a protein-coding model on the opposite
strand), marmoset (the Ensembl CHIC1 model, ENSCJAG00000016436, runs across the XIST locus) and chimp (no model
found; CHIC1 sits at the end of scaffold KV421433.1); XIST in *M. fascicularis* (no lncRNA near CHIC1 shares more than
1% of its 25-mers with human XIST); CYorf15A in *M. fascicularis* (no gene of that name). These keep their NCBI
alias, or none.

# Marker reference files

These files are in `system.file("extdata", "markers", package = "seq2sex")`. `getSexMarkers()` reads them by name.

| file | format |
|---|---|
| `<species>_RNA.tsv` | tab-separated with header: `gene`, `class`, optional `aliases` (`;`-separated other feature names, such as Ensembl or NCBI `LOC` IDs) |
| `<species>_RNA_<genome_build>.bed` | gene coordinates for BAM input, no header: chrom, start, end, class, gene. One row per gene, or per locus for a gene annotated at two places |
| `<species>_ATAC_<genome_build>.bed` | no header: chrom, start, end, class, name (a short label: the promoter's gene, or `FIRRE_1`... in human, `Firre_1`, `Firre_2` in mouse) |
| `<species>_WGS.tsv` | tab-separated with header: `chrom`, `class`. No build in the name, because `chr`-prefixed chromosome names are the same in every build |

`class` is `"female"` or `"male"`, the sex the marker indicates. It is read from the file, so a marker need not be on chrX or chrY. BED files are 0-based, half-open, with `chr`-prefixed chromosome names. For other markers, species or builds, pass `female_markers` and `male_markers` to `predictSex()`.

An alias is used when the marker name is not a feature in the data. The first alias found is used, and results keep the marker name. Ensembl aliases also match versioned IDs (`ENSG00000229807` matches `ENSG00000229807.13`).

## Shipped markers

| species | RNA genes | RNA gene coordinates (BAM) | ATAC regions | WGS |
|---|---|---|---|---|
| human | yes | hg38, hg19 | hg38, hg19 | yes |
| mouse | yes | mm39, mm10 | mm39, mm10 | yes |
| chimp | yes | panTro6 | - | - |
| macaque | yes | rheMac10 | - | - |
| marmoset | yes | calJac4 | - | - |
| rat | yes | rn7, rn6 | - | - |

RNA gene coordinates span each gene, introns included, from the UCSC NCBI RefSeq track (`ncbiRefSeq`). Transcripts more than 10 kb apart are kept as separate loci. Ensembl ID aliases are from Ensembl release 116 and were checked to be on chrY (male) or chrX (female). WGS markers are chrX (female) and chrY (male) for human and mouse.

### Human

- RNA: female XIST, TSIX. Male DDX3Y, KDM5D, NLGN4Y, RPS4Y1, USP9Y, UTY, ZFY, EIF1AY. Aliases are Ensembl IDs.
- ATAC: 21 regions. Female regions are the XIST promoter and 12 regions in the FIRRE locus. Male regions are the promoters (TSS +/- 1 kb of the Ensembl canonical transcript, GRCh38) of the 8 male RNA genes. The hg19 file holds the same regions, mapped from hg38 with Ensembl's assembly mapping, each in one piece.

### Mouse

- RNA: female Xist, Tsix. Male Ddx3y, Kdm5d, Uty, Eif2s3y. Aliases are Ensembl IDs.
- ATAC: 7 regions. Female regions are the Xist promoter and two 2 kb windows in the Firre locus (mm39 chrX:49,688,000-49,690,000 and chrX:49,700,000-49,702,000). Male regions are the promoters of Kdm5d, Eif2s3y, Uty and Ddx3y. Promoters are TSS +/- 1 kb of the Ensembl canonical transcript (GRCm39). The mm10 file holds the same windows, mapped with Ensembl's assembly mapping.
- Tsix is not an ATAC marker, because its promoter is silent in most adult cells.

### Chimp

- RNA: female XIST. Male DDX3Y, KDM5D, NLGN4Y, RPS4Y1, UTY, ZFY. Aliases are Ensembl IDs for the male genes. Ensembl has no chimp XIST model.
- panTro6 coordinates: XIST is not in the RefSeq track, so it comes from human XIST aligned to chimp (UCSC `xenoRefGene`, chrX:69,261,575-69,293,657).
- Use `species = "chimp"` for bonobo.

### Macaque

- RNA: female XIST. Male DDX3Y, KDM5D, RPS4Y1, RPS4Y2, CYorf15A.
- Aliases are Ensembl IDs for *M. mulatta* (`ENSMMUG`) and *M. fascicularis* (`ENSMFAG`). *M. fascicularis* has none for XIST or CYorf15A.
- The XIST alias `ENSMMUG00000049951` is an unnamed lncRNA inside NCBI XIST. It covers only the 5' 11.3 of 32.4 kb, so 3'-biased data may undercount XIST.
- rheMac10 coordinates: XIST comes from human XIST aligned to macaque (UCSC `xenoRefGene`, chrX:70,937,327-70,969,817).
- Use `species = "macaque"` for any *Macaca* species.

### Marmoset

- RNA: female XIST. Male DDX3Y, KDM5D, RPS4Y1, ZFY.
- Aliases: NCBI IDs where the NCBI annotation uses only those names (XIST = LOC100894676, next to CHIC1; DDX3Y = LOC118150930; RPS4Y1 = LOC118150934), then Ensembl IDs. Ensembl has no marmoset XIST.
- calJac4 coordinates: DDX3Y has two loci, and reads on both are counted. ZFY has no RefSeq model and is left out, so BAM input is called from the other markers.

### Rat

- RNA: female Xist. Male Kdm5d, Eif2s3y.
- Aliases: Xist = LOC100911498 (not in Ensembl), Kdm5d = ENSRNOG00000060496, Eif2s3y = ENSRNOG00000060048.

## How the markers were chosen

- **RNA**: XIST (and TSIX in human and mouse) plus Y genes expressed in many tissues, checked on public data of known sex and on the literature. Genes were dropped when they are mainly testis-expressed (mouse Zfy1, Zfy2; rat Usp9y, Zfy), read a few CPM in females (macaque NLGN4Y, USP9Y, UTY, ZFY; marmoset NLGN4Y, UTY; rat Ddx3y, Uty), or have no working gene model (TSIX outside human and mouse; marmoset USP9Y; rat Nlgn4y, Rps4y1). Some kept markers read low levels in females: human NLGN4Y, USP9Y and UTY up to about 1.5 CPM, and macaque RPS4Y1 and marmoset KDM5D about 0.5-1.4 CPM. Mouse Gm26992 is not used as a female marker, because in data without an `Xist` row it is often near zero in females.
- **ATAC**: male regions are promoters of the RNA Y genes, which are open only in males. Female regions are the XIST promoter and FIRRE regions, open on the inactive X. Human females carry 20-50 times more fragments there than males. Mouse uses only two Firre windows to keep the female and male signals balanced as in human. A mixed-sex mouse sample is then called female up to about 13% male cells and male from about 43% (human about 10% and 36%).
- **WGS**: reads on chrX against chrY.

## Known limits

- Chimp, macaque, marmoset and rat data, and some mouse matrices, often have no XIST feature. The call then rests on the male markers alone: F needs low male signal at enough depth, and M needs clear male signal.
- Rat female calls are not confirmed on data of known sex, since the rat data checked had no Xist signal.
- Macaque XIST through `ENSMMUG00000049951` covers only part of the gene.
- Low male signal in some female marmosets may come from blood chimerism.
- Species whose reference assemblies lack a Y chromosome are not shipped.

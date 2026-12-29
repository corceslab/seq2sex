# Marker reference files

The shipped marker files are in `system.file("extdata", "markers", package = "seq2sex")`. `getSexMarkers()` reads
them by name:
- RNA: `<species>_RNA.tsv`, tab-separated with a header: `gene`, `class` and an optional `aliases` column (other
  feature names of the gene, `;`-separated: Ensembl gene IDs, NCBI `LOC` IDs).
- RNA gene coordinates, for BAM input: `<species>_RNA_<genome_build>.bed`, no header: chrom, start, end, class,
  gene. One row per gene, or one per locus for a gene annotated at two places.
- ATAC: `<species>_ATAC_<genome_build>.bed`, no header: chrom, start, end, class. `class` is read from the file, not
  from the chromosome, so regions do not have to be on chrX or chrY.
- WGS: `<species>_WGS.tsv`, tab-separated with a header: `chrom`, `class`. There is no genome build in the name,
  because the chromosome labels are the same in every build that uses `chr`-prefixed names.

`class` is `"female"` or `"male"`, not `"x"` or `"y"`: it says which sex a marker indicates, and a marker need not be
X- or Y-linked. BED files are 0-based, half-open, with `chr`-prefixed chromosome names.

Other genes, regions, species or genome builds can be used by giving them to `predictSex()` with `female_markers` and
`male_markers`.

An `aliases` entry is used when the marker's name is not a feature in the data: the marker is matched through its
first alias that is, and reported under the marker name. An Ensembl alias also matches a versioned feature name
(`ENSG00000229807` matches `ENSG00000229807.13`).

## Shipped markers

| species | RNA genes | RNA gene coordinates (BAM) | ATAC regions | WGS |
|---|---|---|---|---|
| human | yes | hg38, hg19 | hg38, hg19 | yes |
| mouse | yes | mm39, mm10 | mm39, mm10 | yes |
| chimp | yes | panTro6 | - | - |
| macaque | yes | rheMac10 | - | - |
| marmoset | yes | calJac4 | - | - |
| rat | yes | rn7, rn6 | - | - |

RNA gene coordinates are the span of each gene (first transcript start to last transcript end, introns included)
from the UCSC Genome Browser NCBI RefSeq track (`ncbiRefSeq`), matched by gene symbol or by the `LOC` aliases.
Transcripts of a gene more than 10 kb apart are kept as separate loci.

Ensembl gene ID aliases are from Ensembl release 116, each checked to be on chrY for male markers and on chrX for
female ones.

### Human

- RNA (`human_RNA.tsv`): female XIST, TSIX; male DDX3Y, KDM5D, NLGN4Y, RPS4Y1, USP9Y, UTY, ZFY, EIF1AY. Aliases:
  Ensembl gene IDs.
- ATAC (`human_ATAC_hg38.bed`, `human_ATAC_hg19.bed`): 21 regions.
  - Female: the XIST promoter and 12 regions inside the FIRRE lncRNA locus (chrX), open on the inactive X.
  - Male: the promoters (about 2 kb around the transcription start site of the Ensembl canonical transcript,
    Ensembl release 116) of the 8 male RNA genes.
  - `human_ATAC_hg19.bed` (GRCh37) holds the same regions as the hg38 file, converted with Ensembl's GRCh38-to-GRCh37
    assembly mapping; each region maps in one piece with the same length.
- WGS (`human_WGS.tsv`): chrX female, chrY male.

### Mouse

- RNA (`mouse_RNA.tsv`): female Xist, Tsix; male Ddx3y, Kdm5d, Uty, Eif2s3y. Aliases: Ensembl gene IDs.
- ATAC (`mouse_ATAC_mm39.bed`, `mouse_ATAC_mm10.bed`): 7 regions.
  - Female: the Xist promoter and two 2 kb windows in the Firre lncRNA locus (mm39 chrX:49,688,000-49,690,000 and
    chrX:49,700,000-49,702,000), open on the inactive X like the human FIRRE regions.
  - Male: the promoters of Kdm5d, Eif2s3y, Uty and Ddx3y.
  - Promoters are 2,001 bp windows (transcription start site +/- 1 kb) of each gene's Ensembl canonical transcript
    (Ensembl release 116, GRCm39).
  - The mm10 (GRCm38) file holds the same windows, mapped from GRCm39 with Ensembl's assembly mapping; each window maps
    in one piece. The chrY windows have the same coordinates in both builds; the Xist window moves by 956,394 bp and
    the Firre windows by 911,123 bp. Each mm10 promoter window contains the gene's transcription start site in an
    independent GRCm38 annotation.
  - Tsix is not used for ATAC: its promoter is silent in most adult (somatic) cells, while a female ATAC region
    should be open on the inactive X, as the Xist promoter is.
- WGS (`mouse_WGS.tsv`): chrX female, chrY male.

### Chimp

- RNA (`chimp_RNA.tsv`): female XIST; male DDX3Y, KDM5D, NLGN4Y, RPS4Y1, UTY, ZFY. Aliases: Ensembl gene IDs for the
  male genes; no Ensembl gene model was found for chimp XIST.
- RNA gene coordinates (`chimp_RNA_panTro6.bed`): XIST is not in the panTro6 RefSeq track, so its coordinates come
  from the human RefSeq XIST aligned to the chimp genome (UCSC `xenoRefGene` track): chrX:69,261,575-69,293,657.
- Bonobo data can use `species = "chimp"`.

### Macaque

- RNA (`macaque_RNA.tsv`): female XIST; male DDX3Y, KDM5D, RPS4Y1, RPS4Y2, CYorf15A.
- Aliases: Ensembl gene IDs of both *M. mulatta* (Mmul_10, `ENSMMUG`) and *M. fascicularis*
  (Macaca_fascicularis_6.0, `ENSMFAG`). *M. fascicularis* has no alias for XIST (no Ensembl lncRNA near CHIC1
  resembles human XIST) or for CYorf15A (no gene of that name).
- XIST alias `ENSMMUG00000049951`: an unnamed Ensembl lncRNA (Mmul_10 X:70,956,731-70,968,017, minus strand) that lies
  inside the NCBI XIST gene (Gene 106995245) and shares much of its sequence with human XIST. It covers only the 5'
  third of XIST (11.3 of 32.4 kb), so data with reads near the 3' end of genes may give it fewer reads than XIST
  really has.
- RNA gene coordinates (`macaque_RNA_rheMac10.bed`): XIST is not in the rheMac10 RefSeq track, so its coordinates come
  from the human RefSeq XIST aligned to the macaque genome (UCSC `xenoRefGene` track): chrX:70,937,327-70,969,817.
- Other *Macaca* species (for example *M. fascicularis*, *M. nemestrina*) use `species = "macaque"`.

### Marmoset

- RNA (`marmoset_RNA.tsv`): female XIST; male DDX3Y, KDM5D, RPS4Y1, ZFY.
- Aliases: NCBI `LOC` IDs for markers that the NCBI marmoset annotation (mCalJa1.2.pat.X) has only under those names,
  then Ensembl gene IDs:
  - XIST = LOC100894676 (an "uncharacterized" gene at chrX:71,280,865-71,312,533, next to CHIC1, the gene beside XIST
    in other primates; about 31 kb). There is no Ensembl alias for marmoset XIST: the Ensembl CHIC1 model runs across
    the XIST locus.
  - DDX3Y = LOC118150930 (chrY).
  - RPS4Y1 = LOC118150934 (chrY).
- RNA gene coordinates (`marmoset_RNA_calJac4.bed`):
  - DDX3Y has two loci on calJac4 chrY (`DDX3Y` and `LOC118150930`); reads on both are counted.
  - ZFY is not in the file, because calJac4 has no RefSeq model for it. BAM input is called from the other markers.

### Rat

- RNA (`rat_RNA.tsv`): female Xist; male Kdm5d, Eif2s3y.
- Aliases: Xist = LOC100911498 (NCBI Gene 100911498; rat Xist is not in Ensembl); Kdm5d = ENSRNOG00000060496 and
  Eif2s3y = ENSRNOG00000060048 (both on chrY), for data whose features are Ensembl IDs.
- RNA gene coordinates: `rat_RNA_rn7.bed`, `rat_RNA_rn6.bed`.

## How the markers were chosen

### RNA

The starting point was XIST (and TSIX in human and mouse), which is expressed from the inactive X in females only,
and Y-chromosome genes that are expressed in many tissues. Each list was then checked for consistent male/female
differences in public RNA datasets of known sex (single-cell data combined per donor or sample), and against the
published literature and gene annotations. Genes were left out when:
- they are expressed mainly in testis, so they give too little signal in other tissues (mouse Zfy1, Zfy2; rat Usp9y,
  Zfy);
- they read a few counts per million (CPM) in females, probably from reads of their X-chromosome partner genes. This
  matters most where the data have no XIST, so that the call rests on the Y genes alone (macaque NLGN4Y, USP9Y, UTY,
  ZFY; marmoset NLGN4Y, UTY; rat Ddx3y, Uty, which read in mouse females);
- the gene has no model in the species' annotations, or is not a working gene there (TSIX in non-human primates and
  rat; marmoset USP9Y, which is frameshifted on the marmoset Y; rat Nlgn4y and Rps4y1).

Some markers read low levels in females but are kept because the data support them. In human, NLGN4Y, USP9Y and UTY
can read up to about 1.5 CPM in females, but human data has XIST, so the ratio is not affected. Macaque RPS4Y1 and
marmoset KDM5D read about 0.5-1.4 CPM in some females.

In mouse, Gm26992 (which overlaps Xist on the opposite strand) is not used as a female marker: in data without an
`Xist` row it is often near zero in females, so female samples could be called male. Mouse data without `Xist` or
`Tsix` is called from the Y genes alone.

### ATAC

- Male regions: the promoters of the Y genes used as RNA markers, which in public ATAC data of known sex are open in
  males only. chrY regions away from promoters gave little signal and are not used. Mouse Zfy1 and Zfy2 are left out
  (testis-specific, little signal in other tissues).
- Female regions: the XIST promoter and regions of the FIRRE lncRNA locus, which are open on the inactive X. In
  human, females carry 20-50 times more fragments in these regions than males. With the XIST promoter alone some human
  females were ambiguous, so FIRRE regions are included; the two weakest FIRRE regions are left out. Other
  inactive-X elements (such as DXZ4) did not improve the calls.
- Mouse uses two Firre windows rather than all strongly female ones, so that the female and male signals stay in
  about the same balance as in human. A sample that mixes cells of both sexes is then called female with up to about
  13% male cells and male from about 43% (human: about 10% and 36%). With many Firre windows, a sample with a third
  of its cells male would still be called female.

### WGS

WGS calls compare the reads on chrX and chrY.

## Known limits

- Chimp, macaque, marmoset and rat data often has no XIST feature: Ensembl has no XIST model for chimp, marmoset
  or rat, and only a partial, unnamed one for macaque. The aliases find XIST where an NCBI or Ensembl model exists
  (see above). Some mouse count matrices also lack an `Xist` row. Without XIST, the call rests on the male markers
  alone: F needs low male signal at enough depth, M needs clearly present male signal.
- Rat female calls have not been confirmed on rat data of known sex: the public rat data checked had no Xist signal,
  so rat female calls rest on the absence of Y signal.
- Macaque XIST through `ENSMMUG00000049951` covers only part of the gene (see Macaque above).
- Marmoset blood chimerism is a possible source of the low male signal seen in some female marmosets.
- Species whose common reference assemblies have no Y chromosome are not shipped: data mapped to them has no Y genes,
  so every call would rest on XIST alone. Species whose sex markers are not XIST and Y genes need a different marker
  design.

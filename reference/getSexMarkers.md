# Get the shipped sex markers for a species, assay and genome build

Reads the marker file for `species` and `assay` from the folder
`system.file("extdata", "markers", package = "seq2sex")`
(`<species>_RNA.tsv`, `<species>_RNA_<genome_build>.bed`,
`<species>_ATAC_<genome_build>.bed` or `<species>_WGS.tsv`). Stops with
the list of available files if there is no file for the combination. To
use other genes, regions, species or genome builds, give both
`female_markers` and `male_markers` to
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Usage

``` r
getSexMarkers(
  species = c("human", "mouse", "chimp", "macaque", "marmoset", "rat"),
  assay = c("RNA", "ATAC", "WGS"),
  genome_build = NULL
)
```

## Arguments

- species:

  one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any *Macaca*; the
  gene symbols are shared), `"marmoset"`, `"rat"`. Only human and mouse
  ship markers for every modality (RNA; ATAC for hg38, hg19, mm10 and
  mm39; WGS). The other species ship RNA markers only: human or mouse
  marker genes, checked on public data from each species. The shipped
  files are in `system.file("extdata", "markers", package = "seq2sex")`.
  ATAC or WGS for one of the other species needs both `female_markers`
  and `male_markers`; without them it stops with an error that names the
  missing file. To use other genes, regions, species or genome builds,
  give both `female_markers` and `male_markers` (for a species not
  listed, pick the closest listed one; it only names the shipped
  markers). Gene symbols are matched exactly, so `"Xist"` (mouse, rat)
  does not match `"XIST"`. When a marker is missing but present with
  different letter case, the error or warning says so, because that
  usually means the wrong species was chosen.

- assay:

  one of `"RNA"`, `"ATAC"`, `"WGS"`.

- genome_build:

  required for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`, `"mm39"`) and for
  RNA BAM files (e.g. `"hg38"`, `"hg19"`, `"mm10"`, `"mm39"`,
  `"panTro6"`, `"rheMac10"`, `"calJac4"`, `"rn7"`, `"rn6"`; see
  `getSexMarkers()`), unless both `female_markers` and `male_markers`
  are given (for RNA BAM files: as data frames); not used for other RNA
  input or `"WGS"`.

## Value

a tibble of markers. The columns depend on `assay`:

- `RNA` with a `genome_build` (for BAM input): `chrom`, `start`, `end`,
  `class` and `gene`, one row per gene (two rows for a gene annotated at
  two places). Builds: human hg38, hg19; mouse mm10, mm39; chimp
  panTro6; macaque rheMac10; marmoset calJac4; rat rn7, rn6.

- `RNA` without a `genome_build`: `gene`, `class` (`"female"` or
  `"male"`) and `aliases`: other feature names of the same gene,
  separated by `";"` (Ensembl gene IDs, and NCBI `LOC` IDs where a gene
  model has no symbol). A marker whose own name is not a feature in the
  data is matched through its first alias that is (an Ensembl ID also
  matches a versioned feature, e.g. `ENSG00000229807.13`) and is
  reported under the marker name.

- `ATAC`: `chrom`, `start`, `end`, `class` (`"female"` or `"male"`).

- `WGS`: `chrom`, `class` (`"female"` or `"male"`).

## Examples

``` r
getSexMarkers(species = "human", assay = "RNA")
#> # A tibble: 10 × 3
#>    gene   class  aliases        
#>    <chr>  <chr>  <chr>          
#>  1 XIST   female ENSG00000229807
#>  2 TSIX   female ENSG00000270641
#>  3 DDX3Y  male   ENSG00000067048
#>  4 KDM5D  male   ENSG00000012817
#>  5 NLGN4Y male   ENSG00000165246
#>  6 RPS4Y1 male   ENSG00000129824
#>  7 USP9Y  male   ENSG00000114374
#>  8 UTY    male   ENSG00000183878
#>  9 ZFY    male   ENSG00000067646
#> 10 EIF1AY male   ENSG00000198692
getSexMarkers(species = "mouse", assay = "ATAC", genome_build = "mm39")
#> # A tibble: 7 × 4
#>   chrom     start       end class 
#>   <chr>     <int>     <int> <chr> 
#> 1 chrX  102525859 102527860 female
#> 2 chrX   49688000  49690000 female
#> 3 chrX   49700000  49702000 female
#> 4 chrY     896787    898788 male  
#> 5 chrY    1009542   1011543 male  
#> 6 chrY    1244717   1246718 male  
#> 7 chrY    1285662   1287663 male  
getSexMarkers(species = "human", assay = "RNA", genome_build = "hg38")
#> # A tibble: 10 × 5
#>    chrom    start      end class  gene  
#>    <chr>    <dbl>    <dbl> <chr>  <chr> 
#>  1 chrX  73820655 73852714 female XIST  
#>  2 chrX  73792204 73829231 female TSIX  
#>  3 chrY  12903998 12920478 male   DDX3Y 
#>  4 chrY  19703864 19744726 male   KDM5D 
#>  5 chrY  14522615 14845654 male   NLGN4Y
#>  6 chrY   2841601  2867268 male   RPS4Y1
#>  7 chrY  12701230 12860839 male   USP9Y 
#>  8 chrY  13233894 13480670 male   UTY   
#>  9 chrY   2935380  2982506 male   ZFY   
#> 10 chrY  20575775 20593154 male   EIF1AY
```

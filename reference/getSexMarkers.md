# Get the shipped sex markers for a species, modality and genome build

Reads the marker file for `species` and `modality` from
`system.file("extdata", "markers", package = "seq2sex")`. Stops, listing
the available files, if there is none for the combination. For other
genes, regions, species or builds, give both `female_markers` and
`male_markers` to
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Usage

``` r
getSexMarkers(
  species = c("human", "mouse", "chimp", "macaque", "marmoset", "rat"),
  modality = c("RNA", "ATAC", "WGS"),
  genome_build = NULL
)
```

## Arguments

- species:

  one of `"human"`, `"mouse"`, `"chimp"`, `"macaque"` (any *Macaca*),
  `"marmoset"`, `"rat"`. Only human and mouse have markers for every
  modality. The others have RNA markers only. For other modalities,
  species or builds, give both `female_markers` and `male_markers` (for
  an unlisted species, pick the closest one). Gene symbols match exactly
  (`"Xist"` is not `"XIST"`). A marker found only in another letter case
  usually means the wrong species, and the message says so.

- modality:

  one of `"RNA"`, `"ATAC"`, `"WGS"`.

- genome_build:

  needed for `"ATAC"` (`"hg38"`, `"hg19"`, `"mm10"`, `"mm39"`) and for
  RNA BAM files (builds listed in `getSexMarkers()`), unless both
  `female_markers` and `male_markers` are given (as data frames for RNA
  BAM files). Not used for other RNA input or `"WGS"`.

## Value

a tibble of markers. The columns depend on `modality`:

- `RNA` without `genome_build`: `gene`, `class` (`"female"` or `"male"`)
  and `aliases`, other names of the gene separated by `";"` (Ensembl
  IDs, and NCBI `LOC` IDs where a gene has no symbol). A marker missing
  from the data is matched through its first alias that is present
  (Ensembl IDs also match versioned IDs such as `ENSG00000229807.13`)
  and is reported under the marker name.

- `RNA` with `genome_build` (for BAM input): `chrom`, `start`, `end`,
  `class` and `gene`, one row per gene locus. Builds: human hg38, hg19;
  mouse mm10, mm39; chimp panTro6; macaque rheMac10; marmoset calJac4;
  rat rn7, rn6.

- `ATAC`: `chrom`, `start`, `end`, `class` (`"female"` or `"male"`) and
  `name`, a short label for the region (the promoter's gene, such as
  `"DDX3Y"`, or `"FIRRE_3"`), used by
  [`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md).
  Your own regions without a name are labeled by their coordinates
  (`chrX:73850473-73852983`).

- `WGS`: `chrom`, `class` (`"female"` or `"male"`).

## Examples

``` r
getSexMarkers(species = "human", modality = "RNA")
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
getSexMarkers(species = "mouse", modality = "ATAC", genome_build = "mm39")
#> # A tibble: 7 × 5
#>   chrom     start       end class  name   
#>   <chr>     <int>     <int> <chr>  <chr>  
#> 1 chrX  102525859 102527860 female Xist   
#> 2 chrX   49688000  49690000 female Firre_1
#> 3 chrX   49700000  49702000 female Firre_2
#> 4 chrY     896787    898788 male   Kdm5d  
#> 5 chrY    1009542   1011543 male   Eif2s3y
#> 6 chrY    1244717   1246718 male   Uty    
#> 7 chrY    1285662   1287663 male   Ddx3y  
getSexMarkers(species = "human", modality = "RNA", genome_build = "hg38")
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

# Extract RNA signal from a BAM file

Counts reads on each marker gene in an indexed RNA-seq BAM or CRAM file
and returns the male- and female-associated marker signal (CPM). The
whole file is one sample. Needs `samtools` on `PATH` (see
[`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md)).
Most users call it through
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md).

## Usage

``` r
extractRNABam(
  bam_file,
  markers,
  reported_sex = NULL,
  min_marker_reads_per_sample = 20
)
```

## Arguments

- bam_file:

  path to an indexed (`.bai`/`.crai`) BAM or CRAM file of RNA-seq reads
  from one sample (bulk or single-cell).

- markers:

  a markers tibble from
  `getSexMarkers(modality = "RNA", genome_build = ...)`, with columns
  `chrom`, `start`, `end`, `class` and `gene`.

- reported_sex:

  optional: the file's reported sex (one value), added as a
  `reported_sex` column.

- min_marker_reads_per_sample:

  minimum reads on the marker genes (both classes together) for
  `evidence_ok = TRUE`. Default 20. Not applied when the file has none
  of one class's chromosomes.

## Value

a one-row tibble with the columns of
[`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
except `n_cells`. `sample` is the file name, or the folder name for a
standard aligner name such as `possorted_genome_bam.bam`. `library_size`
counts the reads that pass the filters below. The counts behind the
signal, one row per sample and marker, are attached as the attribute
`marker_counts` (see
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)).

## Details

**Counting.** A read counts for a gene if it overlaps the gene's span
(introns included), on either strand. Unmapped, secondary, supplementary
and duplicate reads and reads with mapping quality below 10 are dropped.
Each mate of a pair counts once. Getting the library size reads the
whole file (a few minutes for a large file).

**CRAM files.** No reference genome is needed. If `samtools` still
fails, make the reference available (e.g. with `REF_PATH`) or convert to
BAM.

**Chromosome names.** `"chrX"` matches `"X"`, and the other way round.

**Missing chromosome.** Some references leave out chrY for female data.
If none of one class's chromosomes are in the file, that signal is set
to 0 with a warning and
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
calls sex from the other class.

**Pooled files.** A file with cells from several donors is counted as
one sample. Split it by donor first, or use
[`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
on a cell x gene matrix.

## Examples

``` r
if (FALSE) { # \dontrun{
# needs samtools and an indexed BAM file of RNA-seq reads
markers <- getSexMarkers(species = "human", modality = "RNA", genome_build = "hg38")
extractRNABam("sample1.bam", markers)
} # }
```

# Extract RNA signal from a BAM file

Counts the reads that fall on each marker gene in an aligned RNA-seq BAM
or CRAM file and returns the male- and female-associated marker signal
(in CPM) of the file. The columns match those of
[`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md),
except that there is no `n_cells` column and there is a `library_size`
column. The whole file is one sample. The file must be indexed
(`.bai`/`.crai`) and `samtools` must be on `PATH` (see
[`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md)).

## Usage

``` r
extractRNABam(bam_file, markers, min_marker_reads_per_sample = 20)
```

## Arguments

- bam_file:

  path to an indexed BAM or CRAM file of RNA-seq reads (bulk, or
  single-cell/single-nucleus with all the cells of one sample).

- markers:

  a markers tibble with gene coordinates, from
  `getSexMarkers(assay = "RNA", genome_build = ...)`: columns `chrom`,
  `start`, `end`, `class` (`"female"` or `"male"`) and `gene`.

- min_marker_reads_per_sample:

  minimum number of reads on the marker genes (male and female together)
  for the file to be called; below it the sample is
  `"insufficient_evidence"`. Default 20. Not applied when one marker
  class has none of its chromosomes in the file (see Details).

## Value

a one-row tibble: `sample` (the sample name, from the file name, or from
the folder name when the file has a standard aligner name such as
`possorted_genome_bam.bam`), `male_signal` and `female_signal` (mean CPM
over the marker genes of that class), `library_size` (reads in the file
that pass the same filters as the counted reads), `marker_reads` (reads
on the marker genes, male and female together), `n_male_genes_present`,
`n_female_genes_present`, `n_total_genes_present` (marker genes with at
least one read), `n_male_genes_measured`, `n_female_genes_measured`
(marker genes on a chromosome found in the file), `evidence_ok`
(`marker_reads` at least `min_marker_reads_per_sample`) and
`absent_marker_class` (`NA`, or `"male"`/`"female"` if the file has none
of that class's chromosomes).

## Details

**Counting.** A read is counted for a gene when it overlaps the gene's
span (introns included, so nuclear RNA is counted too), on either
strand. Unmapped, secondary, supplementary and duplicate-flagged reads
are left out, and so are reads with mapping quality below 10. Each mate
of a read pair counts once. CPM is relative to all reads in the file
that pass the same filters, so `samtools` reads the whole file once to
count them (a few minutes for a large file).

**CRAM files.** The reads are only counted, never decoded, so the
reference genome is not needed. If `samtools` still fails on a CRAM
file, make the reference it was compressed with available (for example
with the `REF_PATH` environment variable), or convert the file to BAM.

**Chromosome names.** `"chrX"` in the markers also matches `"X"` in the
file, and the other way round.

**A chromosome missing from the file.** Some references leave out chrY
for female data. If none of one class's chromosomes are in the file,
that class's signal is set to zero with a warning, and
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
calls sex from the other class alone (see `absent_marker_class` and
[`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)'s
`male_threshold`).

**Pooled files.** A file that holds cells from several donors (e.g. one
multiplexed single-cell run) is counted as one sample. Split it by donor
first, or count from a cell-by-gene matrix with
[`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md).

## Examples

``` r
if (FALSE) { # \dontrun{
# needs samtools and an indexed BAM file of RNA-seq reads
markers <- getSexMarkers(species = "human", assay = "RNA", genome_build = "hg38")
extractRNABam("sample1.bam", markers)
} # }
```

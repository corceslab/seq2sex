# extractRNABam() and RNA BAM input to predictSex(). The summary step is
# tested directly; the rest builds small BAM files with samtools.

hg38 <- getSexMarkers(species = "human", assay = "RNA", genome_build = "hg38")

test_that("shipped RNA gene coordinates exist for every listed build", {
  builds <- list(human = c("hg38", "hg19"), mouse = c("mm10", "mm39"), chimp = "panTro6",
                 macaque = "rheMac10", marmoset = "calJac4", rat = c("rn7", "rn6"))
  for (sp in names(builds)) for (b in builds[[sp]]) {
    m <- getSexMarkers(species = sp, assay = "RNA", genome_build = b)
    expect_true(all(c("chrom", "start", "end", "class", "gene") %in% names(m)))
    expect_true(all(c("female", "male") %in% m$class))
    expect_true(all(m$end > m$start))
    expect_true(all(m$chrom[m$class == "female"] == "chrX"))
    expect_true(all(m$chrom[m$class == "male"] == "chrY"))
  }
})

test_that(".summariseRNABam gives mean CPM per class and evidence", {
  reads <- c(XIST = 500, TSIX = 100, DDX3Y = 0, KDM5D = 0)
  out <- seq2sex:::.summariseRNABam(reads, 1e6, hg38, "s1")
  expect_equal(out$female_signal, 300)
  expect_equal(out$male_signal, 0)
  expect_equal(out$n_female_genes_present, 2)
  expect_equal(out$n_male_genes_measured, 2)
  expect_true(out$evidence_ok)
  expect_true(is.na(out$absent_marker_class))
})

test_that(".summariseRNABam flags too few marker reads", {
  out <- seq2sex:::.summariseRNABam(c(XIST = 0, DDX3Y = 0), 1e6, hg38, "s1")
  expect_false(out$evidence_ok)
  out <- seq2sex:::.summariseRNABam(c(XIST = 10, DDX3Y = 0), 1000, hg38, "s1")
  expect_equal(out$marker_reads, 10)
  expect_false(out$evidence_ok)
  out <- seq2sex:::.summariseRNABam(c(XIST = 10, DDX3Y = 0), 1000, hg38, "s1", min_marker_reads_per_replicate = 5)
  expect_true(out$evidence_ok)
})

test_that(".summariseRNABam sets a class missing from the file to zero, with a warning", {
  expect_warning(out <- seq2sex:::.summariseRNABam(c(XIST = 50), 1e6, hg38, "s1"),
                 "male-associated marker chromosomes")
  expect_equal(out$absent_marker_class, "male")
  expect_error(seq2sex:::.summariseRNABam(numeric(0), 1e6, hg38, "s1"), "None of the marker chromosomes")
})

test_that("chromosome names match with or without 'chr'", {
  expect_equal(seq2sex:::.matchChromNames(c("chrX", "chrY", "chr7"), c("X", "Y", "1")), c("X", "Y", NA))
  expect_equal(seq2sex:::.matchChromNames(c("X"), c("chrX")), "chrX")
})

# --- Small BAM files ----------------------------------------------------------

tmp_dir <- function() {
  d <- tempfile("bam")
  dir.create(d)
  d
}

make_bam <- function(dir, name, per_gene, mapq = 60, chr_prefix = TRUE, with_y = TRUE, other = 5000) {
  chrom <- function(x) if (chr_prefix) x else sub("^chr", "", x)
  sq <- c(sprintf("@SQ\tSN:%s\tLN:156040895", chrom("chrX")),
          if (with_y) sprintf("@SQ\tSN:%s\tLN:57227415", chrom("chrY")),
          sprintf("@SQ\tSN:%s\tLN:248956422", chrom("chr1")))
  rd <- character(0)
  k <- 0
  add <- function(chr, pos, n, q) {
    if (n <= 0) return(invisible())
    ids <- k + seq_len(n)
    k <<- k + n
    rd <<- c(rd, sprintf("r%d\t0\t%s\t%d\t%d\t50M\t*\t0\t0\t*\t*", ids, chrom(chr), pos, q))
  }
  for (g in names(per_gene)) {
    m <- hg38[hg38$gene == g, ][1, ]
    if (!with_y && m$chrom == "chrY") next
    add(m$chrom, m$start + 1000, per_gene[[g]], mapq)
  }
  add("chr1", 1e6, other, 60)
  sam <- file.path(dir, paste0(name, ".sam"))
  bam <- file.path(dir, paste0(name, ".bam"))
  writeLines(c("@HD\tVN:1.6\tSO:coordinate", sq, rd), sam)
  system2("samtools", c("sort", "-o", shQuote(bam), shQuote(sam)), stdout = FALSE, stderr = FALSE)
  system2("samtools", c("index", shQuote(bam)), stdout = FALSE, stderr = FALSE)
  bam
}

female_reads <- c(XIST = 300, TSIX = 20)
male_reads <- c(DDX3Y = 40, KDM5D = 30, RPS4Y1 = 80, UTY = 20, EIF1AY = 25)

test_that("extractRNABam counts reads on marker genes from a BAM", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  f <- make_bam(d, "fem", c(female_reads, DDX3Y = 50), mapq = 60)
  out <- extractRNABam(f, hg38)
  expect_equal(out$replicate, "fem")
  expect_equal(out$library_size, 5000 + 320 + 50)
  # XIST and TSIX overlap, so a read on both counts for both
  expect_equal(out$n_female_genes_present, 2)
  expect_gte(out$female_signal, mean(c(300, 20)) / out$library_size * 1e6)
  only_xist <- extractRNABam(f, hg38[hg38$gene %in% c("XIST", "DDX3Y"), ])
  expect_equal(only_xist$male_signal, 50 / out$library_size * 1e6)
  expect_true(out$male_signal > 0)

  # reads with low mapping quality are not counted
  f2 <- make_bam(d, "lowq", c(DDX3Y = 50), mapq = 3)
  expect_equal(extractRNABam(f2, hg38)$n_male_genes_present, 0)
})

test_that("extractRNABam reads files with 'X'/'Y' names and without chrY", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  f <- make_bam(d, "ens", c(female_reads, male_reads), chr_prefix = FALSE)
  out <- extractRNABam(f, hg38)
  expect_true(out$male_signal > 0 && out$female_signal > 0)

  f2 <- make_bam(d, "noY", female_reads, with_y = FALSE)
  expect_warning(out2 <- extractRNABam(f2, hg38), "male-associated marker chromosomes")
  expect_equal(out2$absent_marker_class, "male")
})

test_that("predictSex calls sex from a batch of RNA BAM files", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  files <- c(make_bam(d, "f1", female_reads), make_bam(d, "f2", female_reads * 2),
             make_bam(d, "m1", male_reads), make_bam(d, "m2", male_reads * 2))
  res <- predictSex(files, modality = "RNA", species = "human", genome_build = "hg38",
                    reported_sex = c("F", "F", "M", "F"), verbose = FALSE)
  expect_equal(res$results$predicted_sex, c("F", "F", "M", "M"))
  expect_equal(res$results$sex_mismatch, c(FALSE, FALSE, FALSE, TRUE))
  expect_equal(res$results$replicate, c("f1", "f2", "m1", "m2"))

  one <- predictSex(files[1], modality = "RNA", species = "human", genome_build = "hg38",
                    replicate_labels = "donor1", verbose = FALSE)
  expect_equal(one$results$replicate, "donor1")
  expect_equal(one$results$predicted_sex, "F")
})

test_that("RNA BAM input needs genome_build, or marker coordinates", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  f <- make_bam(d, "f1", female_reads)
  expect_error(predictSex(f, modality = "RNA", species = "human", verbose = FALSE), "genome_build is required")
  xist <- hg38[hg38$gene == "XIST", c("chrom", "start", "end", "gene")]
  ddx <- hg38[hg38$gene == "DDX3Y", c("chrom", "start", "end")]
  res <- predictSex(f, modality = "RNA", species = "human", female_markers = xist, male_markers = ddx,
                    male_threshold = 1, female_threshold = 0.1, verbose = FALSE)
  expect_equal(res$results$predicted_sex, "F")
  expect_error(predictSex(f, modality = "RNA", species = "human", genome_build = "hg38",
                          male_markers = c("NOTAGENE"), verbose = FALSE), "No coordinates for NOTAGENE")
})

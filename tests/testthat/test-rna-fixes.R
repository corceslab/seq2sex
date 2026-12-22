# RNA, WGS and naming fixes: one test per fixed problem.

hs <- getSexMarkers(species = "human", assay = "RNA")

# Cells x genes with the human markers plus 50 other genes; D1-D2 female-like
# (XIST high, Y genes zero), the rest male-like
rna_cells <- function(n_rep = 8, per_rep = 30, seed = 1) {
  set.seed(seed)
  genes <- c(hs$gene, paste0("G", 1:50))
  n <- n_rep * per_rep
  m <- matrix(stats::rpois(length(genes) * n, 3), length(genes), n,
              dimnames = list(genes, paste0("c", seq_len(n))))
  rep <- rep(paste0("D", seq_len(n_rep)), each = per_rep)
  fem <- rep %in% c("D1", "D2")
  m[hs$gene[hs$class == "male"], fem] <- 0
  m[hs$gene[hs$class == "female"], !fem] <- 0
  list(counts = m, rep = rep, sex = ifelse(fem, "F", "M"))
}

tmp_dir <- function() {
  d <- tempfile("rnafix")
  dir.create(d)
  d
}

# --- Sample names (B3) ---------------------------------------------------------

test_that("standard aligner and Cell Ranger file names take the folder name", {
  nm <- seq2sex:::.replicateNameFromPath
  expect_equal(nm("/x/S1/outs/possorted_genome_bam.bam"), "S1")
  expect_equal(nm("/x/S1/outs/possorted_bam.bam"), "S1")
  expect_equal(nm("/x/S1/outs/atac_possorted_bam.bam"), "S1")
  expect_equal(nm("/x/S1/outs/gex_possorted_bam.bam"), "S1")
  expect_equal(nm("/x/S1/Aligned.sortedByCoord.out.bam"), "S1")
  expect_equal(nm("/x/S1_Aligned.sortedByCoord.out.bam"), "S1")
  expect_equal(nm("/x/S1Aligned.sortedByCoord.out.bam"), "S1")
  expect_equal(nm("/x/S1/sorted.bam"), "S1")
  expect_equal(nm("/x/S1/aligned.cram"), "S1")
  expect_equal(nm("/x/S1.sorted.dedup.bam"), "S1")
  expect_equal(nm("/x/S1_sorted_markdup.bam"), "S1")
  expect_equal(nm("/x/S1/outs/fragments.tsv.gz"), "S1")
  expect_equal(nm("/x/S1/outs/atac_fragments.tsv.bgz"), "S1")
  expect_equal(nm("/x/donor7.peaks.bed.gz"), "donor7.peaks")
  expect_equal(nm("/x/S1/outs/filtered_peak_bc_matrix.h5"), "S1")
  expect_equal(nm("/x/cells.h5ad"), "cells")
  # names that only end like a processing step are kept
  expect_equal(nm("/x/consort.bam"), "consort")
  expect_equal(nm("/x/HG00096.chrXY.subset.bam"), "HG00096.chrXY.subset")
})

# --- WGS (A10, D4) ---------------------------------------------------------------

test_that("WGS markers match idxstats chromosome names without 'chr'", {
  idx <- data.frame(chrom = c("1", "X", "Y"), length = c(2e8, 1e6, 5e5),
                    n_mapped = c(1e6, 1000, 50), n_unmapped = 0)
  out <- seq2sex:::.summariseWGS(idx, getSexMarkers(species = "human", assay = "WGS"), "s1")
  expect_equal(out$female_signal, 1000 / 1e6)
  expect_equal(out$male_signal, 50 / 5e5)
  expect_error(seq2sex:::.summariseWGS(idx[1, ], getSexMarkers(species = "human", assay = "WGS"), "s1"),
               "aligned to a genome of the species")
})

test_that("extractWGS reads the shipped sample file and refuses a missing file", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  bam <- system.file("extdata", "sample_data", "WGS", "HG00096.chrXY.subset.bam", package = "seq2sex")
  skip_if(bam == "")
  out <- extractWGS(bam, getSexMarkers(species = "human", assay = "WGS"))
  expect_equal(out$replicate, "HG00096.chrXY.subset")
  expect_true(out$female_signal > 0)
  expect_error(extractWGS(file.path(tempdir(), "missing.bam"), getSexMarkers(species = "human", assay = "WGS")),
               "File not found")
})

# --- RNA BAM (A12, B3, #13) ---------------------------------------------------------

# Two marker genes on short chromosomes, so a reference for CRAM stays small
mk_small <- tibble::tibble(chrom = c("chrX", "chrY"), start = c(1000, 1000), end = c(2000, 2000),
                           class = c("female", "male"), gene = c("XIST", "DDX3Y"))

# A small coordinate-sorted BAM (or CRAM): reads on XIST and DDX3Y, and
# `other` reads on chr1, `dup` of them flagged as duplicates and `lowq` with
# mapping quality 3
write_rna_bam <- function(path, xist = 100, ddx3y = 0, other = 1000, dup = 0, lowq = 0, cram = FALSE) {
  set.seed(1)
  chroms <- c("chrX", "chrY", "chr1")
  seqs <- vapply(chroms, function(i) paste(sample(c("A", "C", "G", "T"), 5000, TRUE), collapse = ""), "")
  rd <- character(0)
  k <- 0
  add <- function(ci, n, flag = 0, q = 60) {
    if (n <= 0) return(invisible())
    ids <- k + seq_len(n)
    k <<- k + n
    rd <<- c(rd, sprintf("r%d\t%d\t%s\t1500\t%d\t50M\t*\t0\t0\t%s\t*", ids, flag, chroms[ci], q,
                         substr(seqs[ci], 1500, 1549)))
  }
  add(1, xist); add(2, ddx3y)
  add(3, other - dup - lowq); add(3, dup, flag = 1024); add(3, lowq, q = 3)
  sam <- sub("\\.(bam|cram)$", ".sam", path)
  writeLines(c("@HD\tVN:1.6\tSO:coordinate", sprintf("@SQ\tSN:%s\tLN:5000", chroms), rd), sam)
  if (cram) {
    # the reference is removed once the CRAM file is written
    fa <- sub("\\.cram$", ".fa", path)
    writeLines(paste0(">", chroms, "\n", seqs), fa)
    system2("samtools", c("faidx", shQuote(fa)), stdout = FALSE, stderr = FALSE)
    system2("samtools", c("sort", "-O", "cram", "--reference", shQuote(fa), "-o", shQuote(path), shQuote(sam)),
            stdout = FALSE, stderr = FALSE)
    unlink(c(fa, paste0(fa, ".fai")))
  } else {
    system2("samtools", c("sort", "-o", shQuote(path), shQuote(sam)), stdout = FALSE, stderr = FALSE)
  }
  system2("samtools", c("index", shQuote(path)), stdout = FALSE, stderr = FALSE)
  path
}

test_that("RNA BAM CPM uses a denominator filtered like the counted reads", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  f <- write_rna_bam(file.path(d, "s1.bam"), xist = 100, other = 1000, dup = 300, lowq = 100)
  out <- extractRNABam(f, mk_small)
  # 100 XIST reads + 600 chr1 reads that are neither duplicates nor low quality
  expect_equal(out$library_size, 700)
  expect_equal(out$female_signal, 100 / 700 * 1e6)
})

test_that("RNA BAM files with a standard aligner name are named after their folder", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  dir.create(file.path(d, "S1", "outs"), recursive = TRUE)
  f <- write_rna_bam(file.path(d, "S1", "outs", "possorted_genome_bam.bam"))
  expect_equal(extractRNABam(f, mk_small)$replicate, "S1")
  g <- write_rna_bam(file.path(d, "S2.sorted.dedup.bam"))
  expect_equal(extractRNABam(g, mk_small)$replicate, "S2")
})

test_that("CRAM files are counted without the reference, and a failure names the reference", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  # no reference can be found or downloaded
  old <- Sys.getenv(c("REF_PATH", "REF_CACHE"), unset = NA)
  Sys.setenv(REF_PATH = file.path(d, "none", "%s"), REF_CACHE = file.path(d, "none", "%s"))
  on.exit(for (v in names(old)) if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, as.list(old[v])),
          add = TRUE)
  f <- write_rna_bam(file.path(d, "c1.cram"), xist = 50, ddx3y = 5, other = 500, cram = TRUE)
  skip_if(!file.exists(paste0(f, ".crai")), "could not write a CRAM file")
  out <- extractRNABam(f, mk_small)
  expect_equal(out$library_size, 555)
  expect_equal(out$n_female_genes_present, 1)

  bad <- file.path(d, "bad.cram")
  writeLines("not a cram file", bad)
  expect_error(seq2sex:::.samtoolsCount(bad, "chrX", 0, 100, 10), "reference genome")
})

# --- SingleCellExperiment / SummarizedExperiment (A9, B8, B9) -----------------------------

test_that("a SingleCellExperiment without a counts assay stops and lists the assays", {
  skip_if_not_installed("SingleCellExperiment")
  x <- rna_cells()
  sce <- SingleCellExperiment::SingleCellExperiment(list(logcounts = log1p(x$counts)))
  sce$rep <- x$rep
  expect_error(extractRNA(sce, hs, replicate_labels = "rep"), "no assay named 'counts'.*logcounts")
  sce2 <- SingleCellExperiment::SingleCellExperiment(list(raw = x$counts))
  sce2$rep <- x$rep
  out <- extractRNA(sce2, hs, replicate_labels = "rep", use_assay = "raw")
  expect_equal(out, extractRNA(x$counts, hs, replicate_labels = x$rep))
})

test_that("bulk SummarizedExperiment replicates have no cell count", {
  skip_if_not_installed("SummarizedExperiment")
  x <- rna_cells(n_rep = 6, per_rep = 1)
  m <- cbind(x$counts, x$counts) * 100
  colnames(m) <- paste0("run", 1:12)
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = m))
  se$sample <- rep(paste0("S", 1:6), 2)
  out <- extractRNA(se, hs, replicate_labels = "sample")
  expect_true(all(is.na(out$n_cells)))
  expect_true(all(out$evidence_ok))
  # one replicate per column (the default): n_cells is NA too
  expect_true(all(is.na(extractRNA(se, hs)$n_cells)))
})

test_that("count files have no cell count", {
  d <- tmp_dir()
  x <- rna_cells(n_rep = 4, per_rep = 1)
  f <- file.path(d, "table.tsv")
  utils::write.table(data.frame(gene = rownames(x$counts), A = x$counts[, 1], B = x$counts[, 3]),
                     f, sep = "\t", quote = FALSE, row.names = FALSE)
  out <- extractRNA(f, hs)
  expect_equal(out$replicate, c("A", "B"))
  expect_true(all(is.na(out$n_cells)))
})

test_that("getMarkerCPM and plotMarkerGenes accept a bulk SummarizedExperiment", {
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("tidyr")
  x <- rna_cells(n_rep = 4, per_rep = 1)
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = x$counts))
  se$sex <- c("F", "F", "M", "M")
  cpm <- getMarkerCPM(se, hs)
  expect_setequal(unique(cpm$replicate), colnames(se))
  xist <- cpm$cpm[cpm$gene == "XIST" & cpm$replicate == "c1"]
  expect_equal(xist, x$counts["XIST", 1] / sum(x$counts[, 1]) * 1e6)
  p <- plotMarkerGenes(se, hs, reported_sex = "sex", verbose = FALSE)
  rs <- unique(p$data[, c("replicate", "reported_sex")])
  expect_equal(rs$reported_sex[match(c("c1", "c2", "c3", "c4"), rs$replicate)], c("F", "F", "M", "M"))
})

test_that("plotMarkerGenes reduces reported_sex given as a column name or per cell to one value per replicate", {
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("tidyr")
  x <- rna_cells()
  so <- suppressWarnings(SeuratObject::CreateSeuratObject(methods::as(x$counts, "CsparseMatrix")))
  so$rep <- x$rep
  so$sex <- x$sex
  expected <- c(D1 = "F", D2 = "F", D3 = "M", D4 = "M", D5 = "M", D6 = "M", D7 = "M", D8 = "M")
  check <- function(p) {
    rs <- unique(p$data[, c("replicate", "reported_sex")])
    expect_equal(nrow(rs), 8)
    expect_equal(rs$reported_sex[match(names(expected), rs$replicate)], unname(expected))
  }
  check(plotMarkerGenes(so, hs, replicate_labels = "rep", reported_sex = "sex", verbose = FALSE))
  check(plotMarkerGenes(so, hs, replicate_labels = "rep", reported_sex = x$sex, verbose = FALSE))
  check(plotMarkerGenes(so, hs, replicate_labels = "rep", reported_sex = expected, verbose = FALSE))
})

# --- Seurat (B5, B6) -------------------------------------------------------------

test_that("Seurat v5 counts split over several layers are read together", {
  skip_if_not_installed("SeuratObject")
  x <- rna_cells()
  so <- suppressWarnings(SeuratObject::CreateSeuratObject(methods::as(x$counts, "CsparseMatrix")))
  so$rep <- x$rep
  split_so <- so
  split_so[["RNA"]] <- split(split_so[["RNA"]], f = rep(c("a", "b"), length.out = ncol(so)))
  expect_true(length(SeuratObject::Layers(split_so[["RNA"]], search = "counts")) == 2)
  expect_equal(extractRNA(split_so, hs, replicate_labels = "rep"), extractRNA(so, hs, replicate_labels = "rep"))
  expect_equal(getMarkerCPM(split_so, hs, replicate_labels = "rep"), getMarkerCPM(so, hs, replicate_labels = "rep"))
})

test_that("cells with an NA replicate label are left out, with a message", {
  x <- rna_cells()
  rep_na <- x$rep
  rep_na[1:5] <- NA
  expect_message(out <- extractRNA(x$counts, hs, replicate_labels = rep_na), "5 of 240 columns")
  expect_equal(out, extractRNA(x$counts[, -(1:5)], hs, replicate_labels = x$rep[-(1:5)]))
  expect_equal(out$n_cells[out$replicate == "D1"], 25)
  expect_error(suppressMessages(extractRNA(x$counts, hs, replicate_labels = rep(NA, ncol(x$counts)))),
               "Every replicate label is NA")
})

test_that("a replicate_labels name that is not a metadata column is an error", {
  skip_if_not_installed("SeuratObject")
  x <- rna_cells()
  so <- suppressWarnings(SeuratObject::CreateSeuratObject(methods::as(x$counts, "CsparseMatrix")))
  so$rep <- x$rep
  expect_error(extractRNA(so, hs, replicate_labels = "donor"), "not a column of the cell metadata")
})

# --- Count tables with numeric gene IDs (#15) ------------------------------------------

test_that("count tables with a numeric gene ID column read it as IDs, not as a replicate", {
  d <- tmp_dir()
  x <- rna_cells(n_rep = 2, per_rep = 1)
  genes <- rownames(x$counts)
  f <- file.path(d, "entrez.tsv")
  utils::write.table(data.frame(entrez = seq_along(genes) + 1000, symbol = genes,
                                A = x$counts[, 1], B = x$counts[, 2]),
                     f, sep = "\t", quote = FALSE, row.names = FALSE)
  m <- seq2sex:::.readRNAFile(f)$counts
  expect_equal(colnames(m), c("A", "B"))
  expect_true("XIST" %in% rownames(m))

  # an unnamed numeric first column of unique whole numbers is an ID column too
  f2 <- file.path(d, "ids.tsv")
  utils::write.table(data.frame(id_number = seq_along(genes), gene_name = genes, A = x$counts[, 1]),
                     f2, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_equal(colnames(seq2sex:::.readRNAFile(f2)$counts), "A")
})

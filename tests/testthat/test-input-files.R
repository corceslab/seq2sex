# RNA count files, Cell Ranger output, SummarizedExperiment objects and ATAC
# BAM files as input. Small files are written to a temporary folder.

tmp_dir <- function() {
  d <- tempfile("seq2sex")
  dir.create(d)
  d
}
hs <- getSexMarkers(species = "human", assay = "RNA")
ens <- c(XIST = "ENSG00000229807", DDX3Y = "ENSG00000067048", KDM5D = "ENSG00000012817",
         RPS4Y1 = "ENSG00000129824", OTHER = "ENSG00000000001")
female <- c(XIST = 500, DDX3Y = 0, KDM5D = 0, RPS4Y1 = 0, OTHER = 1e6)
male <- c(XIST = 0, DDX3Y = 100, KDM5D = 80, RPS4Y1 = 300, OTHER = 1e6)
calls <- function(x) x$results$predicted_sex
run <- function(input, ...) {
  suppressWarnings(predictSex(input, modality = "RNA", species = "human",
                              male_threshold = 1, female_threshold = 0.1, verbose = FALSE, ...))
}

test_that("sample names come from the file or the folder", {
  nm <- seq2sex:::.sampleNameFromPath
  expect_equal(nm("/x/donor1.ReadsPerGene.out.tab"), "donor1")
  expect_equal(nm("/x/donor1/quant.sf"), "donor1")
  expect_equal(nm("/x/donor1/abundance.tsv"), "donor1")
  expect_equal(nm("/x/donor1/outs/filtered_feature_bc_matrix"), "donor1")
  expect_equal(nm("/x/donor1/outs/filtered_feature_bc_matrix.h5"), "donor1")
  expect_equal(nm("/x/donor1.genes.results"), "donor1")
  expect_equal(nm("/x/donor1.htseq.counts.txt"), "donor1.htseq")
})

test_that("STAR ReadsPerGene files are read with the strand column that has the most reads", {
  d <- tmp_dir()
  write_star <- function(file, v) {
    lines <- c("N_unmapped\t10\t10\t10", "N_multimapping\t5\t5\t5", "N_noFeature\t1\t9\t1", "N_ambiguous\t0\t0\t0",
               sprintf("%s\t%d\t%d\t%d", ens[names(v)], round(v / 2), 0, v))
    writeLines(lines, file)
  }
  write_star(file.path(d, "f1.ReadsPerGene.out.tab"), female)
  write_star(file.path(d, "m1.ReadsPerGene.out.tab"), male)
  sig <- extractRNA(file.path(d, "f1.ReadsPerGene.out.tab"), hs)
  expect_equal(sig$replicate, "f1")
  expect_equal(sig$library_size, sum(female))
  res <- run(file.path(d, c("f1.ReadsPerGene.out.tab", "m1.ReadsPerGene.out.tab")), reported_sex = c("F", "M"))
  expect_equal(calls(res), c("F", "M"))
  expect_equal(res$results$sex_mismatch, c(FALSE, FALSE))
})

test_that("featureCounts files with several samples give one replicate per column", {
  d <- tmp_dir()
  f <- file.path(d, "counts.txt")
  writeLines(c("# Program:featureCounts v2.0.6; Command:\"featureCounts\" ...",
               paste("Geneid", "Chr", "Start", "End", "Strand", "Length", "/data/f1.bam", "/data/m1.bam", sep = "\t"),
               sprintf("%s\tchrX\t1\t100\t+\t100\t%d\t%d", names(female), female, male)), f)
  res <- run(f, reported_sex = c(f1 = "F", m1 = "M"))
  expect_equal(res$results$replicate, c("f1", "m1"))
  expect_equal(calls(res), c("F", "M"))
  expect_error(suppressWarnings(predictSex(f, modality = "RNA", species = "human", replicate_labels = "x",
                                           verbose = FALSE)), "holds 2 samples")
})

test_that("HTSeq, RSEM, Salmon, kallisto and merged tables are read", {
  d <- tmp_dir()
  # HTSeq
  writeLines(c(sprintf("%s\t%d", names(female), female), "__no_feature\t100", "__ambiguous\t3"),
             file.path(d, "f1.htseq.txt"))
  expect_equal(calls(run(file.path(d, "f1.htseq.txt"))), "F")
  # RSEM
  writeLines(c("gene_id\ttranscript_id(s)\tlength\teffective_length\texpected_count\tTPM\tFPKM",
               sprintf("%s\tt\t100\t90\t%.2f\t1\t1", ens[names(male)], male)), file.path(d, "m1.genes.results"))
  expect_equal(calls(run(file.path(d, "m1.genes.results"))), "M")
  # Salmon, GENCODE transcript names, given as the folder
  dir.create(file.path(d, "f2"))
  tx <- sprintf("ENST0000000%d.1|%s.5|OTTHUMG|OTTHUMT|%s-201|%s|1000|lncRNA|", seq_along(female), ens[names(female)],
                names(female), names(female))
  writeLines(c("Name\tLength\tEffectiveLength\tTPM\tNumReads", sprintf("%s\t1000\t900\t1\t%.3f", tx, female)),
             file.path(d, "f2", "quant.sf"))
  sig <- extractRNA(file.path(d, "f2"), hs)
  expect_equal(sig$replicate, "f2")
  expect_true(sig$female_signal > 0)
  # kallisto
  dir.create(file.path(d, "m2"))
  writeLines(c("target_id\tlength\teff_length\test_counts\ttpm", sprintf("%s\t1000\t900\t%.1f\t1", tx, male)),
             file.path(d, "m2", "abundance.tsv"))
  expect_equal(calls(run(file.path(d, "m2", "abundance.tsv"))), "M")
  # plain transcript IDs cannot be matched
  writeLines(c("Name\tLength\tEffectiveLength\tTPM\tNumReads", "ENST00000429829.6\t1000\t900\t1\t10"),
             file.path(d, "plain.sf"))
  expect_error(extractRNA(file.path(d, "plain.sf"), hs), "plain transcript IDs")
  # nf-core style merged table
  writeLines(c("gene_id\tgene_name\tf3\tm3", sprintf("%s\t%s\t%.1f\t%.1f", ens[names(female)], names(female), female, male)),
             file.path(d, "salmon.merged.gene_counts.tsv"))
  res <- run(file.path(d, "salmon.merged.gene_counts.tsv"))
  expect_equal(res$results$replicate, c("f3", "m3"))
  expect_equal(calls(res), c("F", "M"))
})

write_cellranger <- function(dir, per_gene, n_cells = 20) {
  dir.create(dir, recursive = TRUE)
  genes <- c(names(per_gene), "CD3E")
  m <- Matrix::Matrix(0, nrow = length(genes), ncol = n_cells, sparse = TRUE)
  for (i in seq_along(per_gene)) m[i, ] <- per_gene[[i]] / n_cells
  m[length(genes), ] <- 5
  Matrix::writeMM(methods::as(m, "CsparseMatrix"), file.path(dir, "matrix.mtx"))
  R.utils_gzip <- function(f) {
    con <- gzfile(paste0(f, ".gz"), "w"); writeLines(readLines(f), con); close(con); unlink(f)
  }
  R.utils_gzip(file.path(dir, "matrix.mtx"))
  ids <- c(ens[names(per_gene)], "ENSG00000198851")
  con <- gzfile(file.path(dir, "features.tsv.gz"), "w")
  writeLines(sprintf("%s\t%s\tGene Expression", ids, genes), con); close(con)
  con <- gzfile(file.path(dir, "barcodes.tsv.gz"), "w")
  writeLines(sprintf("CELL%02d-1", seq_len(n_cells)), con); close(con)
  invisible(dir)
}

test_that("Cell Ranger matrix folders are read as one replicate each", {
  d <- tmp_dir()
  write_cellranger(file.path(d, "f1", "outs", "filtered_feature_bc_matrix"), female[1:4])
  write_cellranger(file.path(d, "m1", "outs", "filtered_feature_bc_matrix"), male[1:4])
  sig <- extractRNA(file.path(d, "f1", "outs"), hs)
  expect_equal(sig$replicate, "f1")
  expect_equal(sig$n_cells, 20)
  res <- run(file.path(d, c("f1", "m1"), "outs", "filtered_feature_bc_matrix"))
  expect_equal(res$results$replicate, c("f1", "m1"))
  expect_equal(calls(res), c("F", "M"))
  # one value per barcode splits a folder into replicates
  split <- suppressWarnings(extractRNA(file.path(d, "f1", "outs"), hs, replicate_labels = rep(c("a", "b"), each = 10)))
  expect_equal(split$replicate, c("a", "b"))
})

test_that("Cell Ranger .h5 files are read", {
  skip_if_not_installed("hdf5r")
  d <- tmp_dir()
  f <- file.path(d, "m1_filtered_feature_bc_matrix.h5")
  m <- methods::as(Matrix::Matrix(c(0, 5, 4, 15, 50, 0, 5, 4, 15, 50), nrow = 5, sparse = TRUE), "CsparseMatrix")
  h5 <- hdf5r::H5File$new(f, mode = "w")
  g <- h5$create_group("matrix")
  g[["data"]] <- as.integer(m@x)
  g[["indices"]] <- as.integer(m@i)
  g[["indptr"]] <- as.integer(m@p)
  g[["shape"]] <- as.integer(dim(m))
  g[["barcodes"]] <- c("AAA-1", "CCC-1")
  fg <- g$create_group("features")
  fg[["id"]] <- unname(ens[c("XIST", "DDX3Y", "KDM5D", "RPS4Y1", "OTHER")])
  fg[["name"]] <- c("XIST", "DDX3Y", "KDM5D", "RPS4Y1", "OTHER")
  fg[["feature_type"]] <- rep("Gene Expression", 5)
  h5$close_all()
  sig <- extractRNA(f, hs, min_cells = 1)
  expect_equal(sig$replicate, "m1")
  expect_equal(sig$n_cells, 2)
  expect_equal(sig$library_size, sum(m))
  expect_equal(sig$female_signal, 0)
})

test_that("SummarizedExperiment and DESeqDataSet objects work, one replicate per column", {
  skip_if_not_installed("SummarizedExperiment")
  counts <- cbind(f1 = female, m1 = male, f2 = female * 2)
  rownames(counts) <- names(female)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(sex = c("female", "male", "male"), row.names = colnames(counts)))
  res <- run(se, reported_sex = "sex")
  expect_equal(res$results$replicate, c("f1", "f2", "m1"))
  expect_equal(calls(res), c("F", "F", "M"))
  expect_equal(res$results$sex_mismatch, c(FALSE, TRUE, FALSE))

  skip_if_not_installed("DESeq2")
  dds <- suppressMessages(suppressWarnings(DESeq2::DESeqDataSetFromMatrix(
    round(counts), colData = data.frame(sex = c("F", "M", "F"), row.names = colnames(counts)), design = ~ 1)))
  expect_equal(calls(run(dds)), c("F", "F", "M"))
})

test_that("ATAC BAM files count each read pair once", {
  skip_if(Sys.which("samtools") == "", "samtools not found")
  d <- tmp_dir()
  atac <- getSexMarkers(species = "human", assay = "ATAC", genome_build = "hg38")
  make_atac_bam <- function(name, n_female, n_male) {
    rd <- character(0)
    k <- 0
    add <- function(m, n) {
      for (j in seq_len(n)) {
        k <<- k + 1
        pos <- m$start + 100
        rd <<- c(rd, sprintf("p%d\t99\t%s\t%d\t60\t50M\t=\t%d\t150\t*\t*", k, m$chrom, pos, pos + 100),
                 sprintf("p%d\t147\t%s\t%d\t60\t50M\t=\t%d\t-150\t*\t*", k, m$chrom, pos + 100, pos))
      }
    }
    add(atac[atac$class == "female", ][1, ], n_female)
    add(atac[atac$class == "male", ][1, ], n_male)
    sam <- file.path(d, paste0(name, ".sam"))
    bam <- file.path(d, paste0(name, ".bam"))
    writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrX\tLN:156040895", "@SQ\tSN:chrY\tLN:57227415", rd), sam)
    system2("samtools", c("sort", "-o", shQuote(bam), shQuote(sam)), stdout = FALSE, stderr = FALSE)
    system2("samtools", c("index", shQuote(bam)), stdout = FALSE, stderr = FALSE)
    bam
  }
  fb <- make_atac_bam("f1", 200, 0)
  mb <- make_atac_bam("m1", 100, 100)
  sig <- extractATAC(fb, atac)
  expect_equal(sig$replicate, "f1")
  expect_equal(sig$female_signal, 200)
  res <- predictSex(c(fb, mb), modality = "ATAC", species = "human", genome_build = "hg38",
                    male_threshold = 0.5, female_threshold = 0.1, verbose = FALSE)
  expect_equal(calls(res), c("F", "M"))
  expect_error(extractATAC(fb, atac, cell_metadata = data.frame(barcode = "A", replicate = "r")),
               "counted as one replicate")
})

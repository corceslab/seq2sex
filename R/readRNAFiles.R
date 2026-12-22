# Reading RNA quantification files ---------------------------
#
# Turns a quantification file or folder into a feature x column count matrix
# that extractRNA() handles like any other matrix:
#   - Cell Ranger: a matrix folder (matrix.mtx, features.tsv/genes.tsv,
#     barcodes.tsv, gzipped or not), a folder holding one (e.g. outs/), or a
#     feature-barcode .h5 file. One column per cell.
#   - Bulk counts, one file per replicate: STAR ReadsPerGene.out.tab, HTSeq,
#     RSEM *.genes.results, Salmon quant.sf / quant.genes.sf, kallisto
#     abundance.tsv (or the folder holding quant.sf / abundance.tsv).
#   - Count tables with several replicates: featureCounts output, or any table
#     with gene columns (ID, name) and one numeric column per replicate (e.g.
#     nf-core/rnaseq *.merged.gene_counts.tsv).

.isBamPath <- function(path) grepl("\\.(bam|cram)$", path, ignore.case = TRUE)

# Replicate name from a file path: the file name without known suffixes, or the
# nearest folder name when the file name is a generic one (quant.sf,
# abundance.tsv, filtered_feature_bc_matrix, outs, possorted_genome_bam.bam,
# Aligned.sortedByCoord.out.bam, ...). Processing steps at the end of a file
# name (.sorted, .dedup, .markdup, ...) are removed too, so S1.sorted.dedup.bam
# gives "S1".
.GENERIC_NAMES <- c("", "quant", "quant.genes", "abundance", "readspergene.out", "filtered_feature_bc_matrix",
                    "raw_feature_bc_matrix", "sample_filtered_feature_bc_matrix", "sample_raw_feature_bc_matrix",
                    "filtered_peak_bc_matrix", "raw_peak_bc_matrix",
                    "outs", "count", "counts", "matrix", "genes", "featurecounts", "htseq", "salmon", "kallisto",
                    "fragments", "atac_fragments", "possorted", "possorted_bam", "possorted_genome_bam",
                    "atac_possorted_bam", "gex_possorted_bam", "sample_alignments", "aligned", "alignments",
                    "accepted_hits", "sorted", "out", "star", "bam", "bams", "cram", "align", "alignment",
                    "per_sample_outs", "multi", "count_matrix")

# Processing steps that aligners and duplicate markers add to a BAM name
.PROCESSING_SUFFIX <- paste0("([._-]?Aligned\\.(sortedByCoord|toTranscriptome)\\.out|[._-]?Aligned\\.out|",
                             "[._-](sortedByCoord\\.out|sortedByCoord|sorted|sort|srt|dedup|deduped|dedupped|",
                             "markdup|markdups|markeddups|mkdup|rmdup))$")

.replicateNameFromPath <- function(path) {
  path <- normalizePath(path, mustWork = FALSE)
  strip <- function(x) {
    x <- sub("\\.b?gz$", "", x, ignore.case = TRUE)
    x <- sub("\\.(h5|h5ad|tsv|txt|tab|sf|csv|mtx|results|bam|cram|sam|bed)$", "", x, ignore.case = TRUE)
    x <- sub("[._-]?(sample_)?(filtered|raw)_(feature|peak)_bc_matrix$", "", x, ignore.case = TRUE)
    x <- sub("[._-]?(ReadsPerGene\\.out|genes|featureCounts|counts|htseq|quant|abundance|(atac_)?fragments)$", "", x,
             ignore.case = TRUE)
    repeat {
      y <- sub(.PROCESSING_SUFFIX, "", x, ignore.case = TRUE)
      if (identical(y, x)) break
      x <- y
    }
    x
  }
  name <- strip(basename(path))
  dir <- dirname(path)
  while (tolower(name) %in% .GENERIC_NAMES && dir != dirname(dir)) {
    name <- strip(basename(dir))
    dir <- dirname(dir)
  }
  if (!nzchar(name)) basename(path) else name
}

# Which reader a path needs
.rnaFileType <- function(path) {
  if (.isBamPath(path)) return("bam")
  if (dir.exists(path)) {
    if (.findFirst(path, c("matrix.mtx.gz", "matrix.mtx")) != "") return("cellranger_dir")
    for (sub in c("filtered_feature_bc_matrix", "sample_filtered_feature_bc_matrix")) {
      if (dir.exists(file.path(path, sub))) return("cellranger_dir")
    }
    if (.findFirst(path, c("quant.genes.sf", "quant.sf", "abundance.tsv")) != "") return("count_file")
    stop("No count data found in the folder ", path, ": expected a Cell Ranger matrix folder ",
         "(matrix.mtx, features.tsv, barcodes.tsv), a Salmon quant.sf or a kallisto abundance.tsv.",
         call. = FALSE)
  }
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  if (grepl("\\.h5$", path, ignore.case = TRUE)) return("cellranger_h5")
  "count_file"
}

.findFirst <- function(dir, files) {
  hit <- file.path(dir, files)[file.exists(file.path(dir, files))]
  if (length(hit)) hit[1] else ""
}

# Reads any supported RNA file or folder. Returns list(counts, replicate_labels,
# kind): counts is a feature x column matrix; replicate_labels names each
# column's replicate (the file or folder name for Cell Ranger, the column name for
# count tables).
.readRNAFile <- function(path) {
  type <- .rnaFileType(path)
  name <- .replicateNameFromPath(path)
  switch(type,
    bam = stop("For an RNA BAM file use extractRNABam(), or predictSex() with genome_build.", call. = FALSE),
    cellranger_dir = {
      m <- .readCellRangerDir(path)
      list(counts = m, replicate_labels = rep(name, ncol(m)), kind = "cells")
    },
    cellranger_h5 = {
      m <- .readCellRangerH5(path)
      list(counts = m, replicate_labels = rep(name, ncol(m)), kind = "cells")
    },
    count_file = {
      m <- .readCountFile(path, name)
      list(counts = m, replicate_labels = colnames(m), kind = "bulk")
    }
  )
}

# Cell Ranger ---------------------------

.readCellRangerDir <- function(path) {
  if (.findFirst(path, c("matrix.mtx.gz", "matrix.mtx")) == "") {
    for (sub in c("filtered_feature_bc_matrix", "sample_filtered_feature_bc_matrix")) {
      if (dir.exists(file.path(path, sub))) { path <- file.path(path, sub); break }
    }
  }
  mtx <- .findFirst(path, c("matrix.mtx.gz", "matrix.mtx"))
  feat <- .findFirst(path, c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
  bc <- .findFirst(path, c("barcodes.tsv.gz", "barcodes.tsv"))
  if (mtx == "" || feat == "" || bc == "") {
    stop("A Cell Ranger matrix folder needs matrix.mtx, features.tsv (or genes.tsv) and barcodes.tsv ",
         "(gzipped or not); not all were found in ", path, ".", call. = FALSE)
  }
  m <- methods::as(Matrix::readMM(mtx), "CsparseMatrix")
  features <- utils::read.delim(feat, header = FALSE, colClasses = "character")
  barcodes <- utils::read.delim(bc, header = FALSE, colClasses = "character")[[1]]
  .nameCellRangerMatrix(m, ids = features[[1]], names = if (ncol(features) >= 2) features[[2]] else features[[1]],
                        types = if (ncol(features) >= 3) features[[3]] else NULL, barcodes = barcodes, path = path)
}

.readCellRangerH5 <- function(path) {
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("Package 'hdf5r' is required to read a Cell Ranger .h5 file. Install it with ",
         "install.packages(\"hdf5r\"), or give the matrix folder (filtered_feature_bc_matrix) instead.",
         call. = FALSE)
  }
  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  # Cell Ranger 3 and later: one "matrix" group; Cell Ranger 2: one group per genome
  grp <- if (h5$exists("matrix")) "matrix" else h5$ls()$name[1]
  g <- h5[[grp]]
  shape <- g[["shape"]][]
  m <- Matrix::sparseMatrix(i = g[["indices"]][] + 1, p = g[["indptr"]][], x = as.numeric(g[["data"]][]),
                            dims = shape)
  if (g$exists("features")) {
    f <- g[["features"]]
    ids <- f[["id"]][]
    names <- f[["name"]][]
    types <- if (f$exists("feature_type")) f[["feature_type"]][] else NULL
  } else {
    ids <- g[["genes"]][]
    names <- g[["gene_names"]][]
    types <- NULL
  }
  .nameCellRangerMatrix(m, ids, names, types, barcodes = g[["barcodes"]][], path = path)
}

# Keeps gene expression rows (not antibody or CRISPR features) and names the
# rows by gene symbol, or by gene ID where the symbol is missing or repeated
.nameCellRangerMatrix <- function(m, ids, names, types, barcodes, path) {
  if (!is.null(types)) {
    keep <- types == "Gene Expression"
    if (!any(keep)) stop("No 'Gene Expression' features in ", path, ".", call. = FALSE)
    m <- m[keep, , drop = FALSE]
    ids <- ids[keep]
    names <- names[keep]
  }
  rn <- ifelse(is.na(names) | !nzchar(names) | duplicated(names) | duplicated(names, fromLast = TRUE),
               ids, names)
  rownames(m) <- make.unique(rn)
  colnames(m) <- barcodes
  m
}

# Bulk count files ---------------------------

.readCountFile <- function(path, name) {
  if (dir.exists(path)) path <- .findFirst(path, c("quant.genes.sf", "quant.sf", "abundance.tsv"))
  first <- readLines(path, n = 2)
  if (length(first) == 0) stop("The file ", path, " is empty.", call. = FALSE)
  header <- strsplit(sub("^#", "", first[1]), "\t", fixed = TRUE)[[1]]

  # STAR ReadsPerGene.out.tab: N_ summary rows, then gene, unstranded,
  # forward, reverse counts. The strand column with the most reads is used.
  if (grepl("^N_(unmapped|multimapping|noFeature|ambiguous)", first[1]) ||
      grepl("ReadsPerGene\\.out\\.tab", path)) {
    d <- utils::read.delim(path, header = FALSE, colClasses = c("character", rep("numeric", 3)))
    d <- d[!grepl("^N_", d[[1]]), , drop = FALSE]
    col <- 1 + which.max(colSums(d[, 2:4, drop = FALSE]))
    return(.countMatrix(d[[1]], d[[col]], name))
  }
  # featureCounts: a "# Program:featureCounts" line, then Geneid, Chr, Start,
  # End, Strand, Length and one column per BAM file
  if (grepl("^# Program:featureCounts", first[1]) ||
      identical(header[1:min(6, length(header))], c("Geneid", "Chr", "Start", "End", "Strand", "Length"))) {
    d <- utils::read.delim(path, comment.char = "#", check.names = FALSE)
    m <- as.matrix(d[, -(1:6), drop = FALSE])
    rownames(m) <- d$Geneid
    colnames(m) <- vapply(colnames(m), .replicateNameFromPath, character(1))
    if (ncol(m) == 1) colnames(m) <- name
    return(m)
  }
  # RSEM genes.results
  if (all(c("gene_id", "expected_count") %in% header)) {
    d <- utils::read.delim(path, check.names = FALSE)
    return(.countMatrix(d$gene_id, d$expected_count, name))
  }
  # Salmon quant.sf / quant.genes.sf and kallisto abundance.tsv
  if (all(c("Name", "NumReads") %in% header) || all(c("target_id", "est_counts") %in% header)) {
    d <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    id <- if ("Name" %in% names(d)) d$Name else d$target_id
    n <- if ("NumReads" %in% names(d)) d$NumReads else d$est_counts
    return(.countMatrix(.transcriptsToGenes(id, path), n, name))
  }
  # HTSeq: gene and count, no header, with __no_feature etc. at the end
  fields <- strsplit(first, "\t", fixed = TRUE)
  if (length(fields[[1]]) == 2 && !is.na(suppressWarnings(as.numeric(fields[[1]][2])))) {
    d <- utils::read.delim(path, header = FALSE, colClasses = c("character", "numeric"))
    d <- d[!grepl("^__", d[[1]]), , drop = FALSE]
    return(.countMatrix(d[[1]], d[[2]], name))
  }
  # A table with gene columns and one numeric column per replicate. Numeric
  # gene ID columns (e.g. Entrez IDs) are IDs, not replicates: a column with a
  # known ID name, or a first column of unique whole numbers.
  d <- utils::read.delim(path, check.names = FALSE, comment.char = "#")
  num <- vapply(d, is.numeric, logical(1))
  num[.idColumns(d)] <- FALSE
  if (!any(num) || all(num)) {
    stop("Could not read ", path, " as a count file. Supported: STAR ReadsPerGene.out.tab, featureCounts, ",
         "HTSeq, RSEM genes.results, Salmon quant.sf, kallisto abundance.tsv, a Cell Ranger matrix ",
         "folder or .h5 file, or a table with a gene column and one count column per replicate.", call. = FALSE)
  }
  id_cols <- names(d)[!num]
  name_col <- id_cols[tolower(id_cols) %in% c("gene_name", "gene_symbol", "symbol", "gene", "genesymbol",
                                              "gene_names", "hgnc_symbol", "mgi_symbol")]
  ids <- as.character(d[[if (length(name_col)) name_col[1] else id_cols[1]]])
  m <- as.matrix(d[, num, drop = FALSE])
  m <- rowsum(m, ids)
  m
}

# Which columns of a count table hold gene IDs rather than counts: columns
# with a known ID name, and a first column of unique whole numbers
.ID_COLUMN_NAMES <- c("gene_id", "geneid", "gene", "gene_name", "gene_symbol", "symbol", "genesymbol", "gene_names",
                      "hgnc_symbol", "mgi_symbol", "id", "ids", "name", "feature", "feature_id", "features",
                      "entrez", "entrezid", "entrez_id", "entrezgene", "entrezgene_id", "ncbi_gene_id", "gene_ids",
                      "ensembl", "ensembl_id", "ensembl_gene_id", "ensembl_gene", "transcript_id", "")

.idColumns <- function(d) {
  id <- tolower(names(d)) %in% .ID_COLUMN_NAMES
  first <- d[[1]]
  if (ncol(d) > 1 && is.numeric(first) && !anyNA(first) && all(first == round(first)) && !anyDuplicated(first)) {
    id[1] <- TRUE
  }
  id
}

# One count column, rows summed per gene
.countMatrix <- function(genes, counts, name) {
  m <- rowsum(matrix(as.numeric(counts), ncol = 1, dimnames = list(NULL, name)), as.character(genes))
  m
}

# Salmon and kallisto report transcripts. GENCODE-style names
# (ENST...|ENSG...|...|XIST-201|XIST|...) carry the gene; the gene symbol
# (6th field) or gene ID (2nd field) is used. Plain transcript IDs cannot be
# matched to marker genes.
.transcriptsToGenes <- function(id, path) {
  if (all(grepl("|", id, fixed = TRUE))) {
    parts <- strsplit(id, "|", fixed = TRUE)
    sym <- vapply(parts, function(p) if (length(p) >= 6) p[6] else NA_character_, character(1))
    gid <- vapply(parts, function(p) if (length(p) >= 2) p[2] else NA_character_, character(1))
    return(ifelse(is.na(sym) | !nzchar(sym), gid, sym))
  }
  if (grepl("quant\\.genes\\.sf$", path) || !any(grepl("^ENS[A-Z]*T[0-9]", id))) return(id)
  stop(path, " has transcript-level counts with plain transcript IDs, which cannot be matched to marker ",
       "genes. Use Salmon's gene-level quant.genes.sf, or sum to genes first (e.g. with tximport) and give ",
       "the gene x replicate count matrix.", call. = FALSE)
}

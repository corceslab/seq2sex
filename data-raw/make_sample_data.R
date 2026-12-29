#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Builds seq2sex's example RNA dataset (data/sample_data.rda) from the human
# dorsal striatum single-nucleus RNA-seq data of Phan et al. 2024, Nat Commun
# (doi:10.1038/s41467-024-45165-7; CELLxGENE collection
# https://cellxgene.cziscience.com/collections/cec4ef8e-1e70-49a2-ae43-1e6bf1fd5978,
# CC BY 4.0): an .h5ad file with raw counts and donor_id / sex in obs.
#
# Every donor, a fixed number of randomly chosen cells each. Features kept:
# the human RNA marker genes, plus one feature "other-genes" holding the sum
# of every other gene's counts in the cell, so that each cell's library size
# (and so the CPM) is the same as in the full data while the object stays tiny.
# Raw counts from raw/X when the file has it, otherwise X (--counts X or raw/X
# to choose). Samples are named S1, S2, ... (donors sorted by donor_id);
# reported_sex is "M" / "F".
#
# Usage:
#   Rscript make_sample_data.R --h5ad <path to .h5ad> --out <dir> [--cells 50] [--seed 1] [--counts raw/X|X]
# Writes <dir>/sample_data.rda, <dir>/sample_data_donors.csv (S name -> donor_id) and prints a check.
# ---------------------------------------------------------------------------

suppressMessages({ library(hdf5r); library(Matrix) })

args <- commandArgs(TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1]
}
h5ad <- opt("h5ad"); out <- opt("out")
n_cells <- as.integer(opt("cells", 50)); seed <- as.integer(opt("seed", 1)); counts_at <- opt("counts")
if (is.null(h5ad) || is.null(out)) stop("give --h5ad and --out")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

h <- H5File$new(h5ad, mode = "r")

# A column of an AnnData dataframe group: categorical (codes + categories, in
# the group itself or under __categories) or plain
read_col <- function(grp, name) {
  x <- grp[[name]]
  if (inherits(x, "H5Group")) {
    codes <- x[["codes"]]$read(); cats <- x[["categories"]]$read()
    return(cats[codes + 1])
  }
  v <- x$read()
  if (grp$exists("__categories") && grp[["__categories"]]$exists(name)) {
    v <- grp[["__categories"]][[name]]$read()[v + 1]
  }
  v
}
index_name <- function(grp) {
  a <- tryCatch(h5attr(grp, "_index"), error = function(e) "_index")
  if (grp$exists(a)) a else "_index"
}

obs <- h[["obs"]]
donor <- as.character(read_col(obs, "donor_id"))
sex <- as.character(read_col(obs, "sex"))
cat("cells:", length(donor), " donors:", length(unique(donor)), "\n")

if (is.null(counts_at)) counts_at <- if (h$exists("raw") && h[["raw"]]$exists("X")) "raw/X" else "X"
cat("counts from:", counts_at, "\n")

# Genes of the count matrix, as symbols (var/feature_name, matched through the IDs)
var <- h[["var"]]
var_ids <- var[[index_name(var)]]$read()
var_sym <- as.character(read_col(var, "feature_name"))
if (counts_at == "raw/X") {
  raw_var <- h[["raw/var"]]
  raw_ids <- raw_var[[index_name(raw_var)]]$read()
  sym <- var_sym[match(raw_ids, var_ids)]
  if (raw_var$exists("feature_name")) sym[is.na(sym)] <- as.character(read_col(raw_var, "feature_name"))[is.na(sym)]
} else {
  sym <- var_sym
}

markers <- seq2sex::getSexMarkers(species = "human", assay = "RNA")
marker_genes <- unique(markers$gene)
col_of <- match(marker_genes, sym)
cat("markers found:", paste(marker_genes[!is.na(col_of)], collapse = ", "),
    if (anyNA(col_of)) paste0(" | missing: ", paste(marker_genes[is.na(col_of)], collapse = ", ")), "\n")

# Pick the cells
set.seed(seed)
donors <- sort(unique(donor))
pick <- unlist(lapply(donors, function(d) {
  idx <- which(donor == d)
  if (length(idx) <= n_cells) idx else sort(sample(idx, n_cells))
}))

# The count matrix is cells x genes, CSR (indptr over cells)
X <- h[[counts_at]]
enc <- tryCatch(h5attr(X, "encoding-type"), error = function(e) NA)
if (!is.na(enc) && enc != "csr_matrix") stop("expected ", counts_at, " as csr_matrix, found ", enc)
indptr <- X[["indptr"]]$read()
present <- which(!is.na(col_of))
M <- matrix(0, length(present) + 1, length(pick))
for (k in seq_along(pick)) {
  i <- pick[k]
  from <- indptr[i] + 1; to <- indptr[i + 1]
  if (to < from) next
  cols <- X[["indices"]][from:to] + 1
  vals <- X[["data"]][from:to]
  hit <- match(col_of[present], cols)
  M[seq_along(present), k] <- ifelse(is.na(hit), 0, vals[hit])
  M[length(present) + 1, k] <- sum(vals) - sum(M[seq_along(present), k])
}
if (any(abs(M - round(M)) > 1e-6)) stop(counts_at, " is not whole-number counts")
rep_of_donor <- stats::setNames(paste0("S", seq_along(donors)), donors)
cells <- paste0("Cell", seq_along(pick))
dimnames(M) <- list(c(marker_genes[present], "other-genes"), cells)
counts <- Matrix(M, sparse = TRUE)

h$close_all()

reported <- ifelse(sex[pick] == "male", "M", ifelse(sex[pick] == "female", "F", NA))
meta <- data.frame(sample = unname(rep_of_donor[donor[pick]]), reported_sex = reported, row.names = cells)
sample_data <- SeuratObject::CreateSeuratObject(counts = counts, meta.data = meta, assay = "RNA")
save(sample_data, file = file.path(out, "sample_data.rda"), compress = "xz")
utils::write.csv(data.frame(sample = rep_of_donor, donor_id = names(rep_of_donor),
                            reported_sex = tapply(reported, donor[pick], `[`, 1)[names(rep_of_donor)],
                            n_cells = as.integer(table(donor[pick])[names(rep_of_donor)])),
                 file.path(out, "sample_data_donors.csv"), row.names = FALSE)

cat("\nwrote", file.path(out, "sample_data.rda"), round(file.size(file.path(out, "sample_data.rda")) / 1024, 1),
    "KB:", nrow(counts), "features x", ncol(counts), "cells\n")
print(table(meta$sample, meta$reported_sex)[paste0("S", seq_along(donors)), ])
res <- seq2sex::predictSex(sample_data, modality = "RNA", species = "human", sample_labels = "sample",
                           reported_sex = "reported_sex", verbose = FALSE)
cat("\nthreshold_method:", res$parameters$threshold_method, "\n")
print(as.data.frame(res$results[, c("sample", "male_signal", "female_signal", "ratio", "marker_reads",
                                     "predicted_sex", "reported_sex")]))

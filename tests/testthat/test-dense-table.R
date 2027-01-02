# Dense tables (one feature per row, one column per cell) give the same
# signal as the same counts given as a matrix in memory.

dense_markers <- getSexMarkers(species = "human", modality = "ATAC", genome_build = "hg38")

# Features x cells counts: marker regions, chr21 peaks, other peaks.
dense_counts <- function(n_cells, chrY = TRUE, seed = 1) {
  set.seed(seed)
  reg <- dense_markers
  if (!chrY) reg <- reg[reg$chrom != "chrY", ]
  st <- sort(sample(1e6:4e7, 300))
  feats <- c(sprintf("chr1-%d-%d", 1:50 * 1000, 1:50 * 1000 + 500),
             sprintf("%s-%d-%d", reg$chrom, reg$start + 10, reg$start + 400),
             sprintf("chr21-%d-%d", st, st + 500))
  m <- matrix(stats::rpois(length(feats) * n_cells, 2), length(feats), n_cells,
              dimnames = list(feats, paste0("c", seq_len(n_cells))))
  m[sample(length(m), length(m) %/% 50)] <- stats::rpois(length(m) %/% 50, 40)
  m
}

write_dense <- function(m, ext = ".tsv.gz", eol = "\n", quote = FALSE, final_eol = TRUE) {
  sep <- if (grepl("csv", ext)) "," else "\t"
  q <- function(x) if (quote) paste0('"', x, '"') else x
  lines <- c(paste(c(q("feature"), q(colnames(m))), collapse = sep),
             paste(q(rownames(m)), apply(m, 1, paste, collapse = sep), sep = sep))
  txt <- paste0(paste(lines, collapse = eol), if (final_eol) eol else "")
  f <- tempfile(fileext = ext)
  con <- if (grepl("gz$", ext)) gzfile(f, "wb") else file(f, "wb")
  writeBin(charToRaw(txt), con)
  close(con)
  f
}

test_that("wide and narrow dense tables match the in-memory matrix", {
  for (n_cells in c(30, 2500)) {
    for (chrY in c(TRUE, FALSE)) {
      m <- dense_counts(n_cells, chrY)
      a <- extractATACMatrix(write_dense(m), dense_markers)
      b <- extractATACMatrix(Matrix::Matrix(m, sparse = TRUE), dense_markers, sample_labels = rep("s", n_cells))
      a$sample <- b$sample
      expect_equal(a, b, ignore_attr = "marker_counts")
    }
  }
})

test_that("CSV, quotes, Windows line ends and a missing final line end are read the same", {
  m <- dense_counts(2500, chrY = FALSE, seed = 2)
  signal <- function(f) extractATACMatrix(f, dense_markers)[, -1]
  ref <- signal(write_dense(m))
  expect_equal(signal(write_dense(m, ".csv.gz", eol = "\r\n", quote = TRUE)), ref, ignore_attr = "marker_counts")
  expect_equal(signal(write_dense(m, ".tsv", final_eol = FALSE)), ref, ignore_attr = "marker_counts")
})

test_that("lines split across read blocks are put back together", {
  m <- dense_counts(400, chrY = FALSE, seed = 3)
  f <- write_dense(m, ".tsv", eol = "\r\n")
  expected <- readLines(f)
  con <- file(f, "rb")
  next_block <- seq2sex:::.denseBlockReader(con, block_bytes = 997)
  got <- character(0)
  repeat {
    b <- next_block()
    if (is.null(b)) break
    got <- c(got, seq2sex:::.denseLines(b$bytes, b$start, b$end))
  }
  close(con)
  expect_identical(got, expected)
})

test_that("values read from bytes match values read as text", {
  fields <- c("0", "7", "12", "3.5", "", "NA", " 4", "1e2", "x", "-1", ".")
  line <- paste(c("chr1-1-2", fields), collapse = "\t")
  expect_identical(seq2sex:::.parseDenseLineBytes(charToRaw(line), "\t", charToRaw("\t"), length(fields)),
                   seq2sex:::.parseDenseRows(line, "\t", charToRaw("\t"), length(fields))[1, ])
})

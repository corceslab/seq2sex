# marker_counts in predictSex() output, and plotMarkers()

test_that("RNA marker_counts hold every marker gene per sample and give back the signal", {
  data(sample_data)
  res <- predictSex(sample_data, modality = "RNA", species = "human", sample_labels = "sample",
                    reported_sex = "reported_sex", verbose = FALSE)
  mc <- res$marker_counts
  expect_s3_class(mc, "tbl_df")
  expect_named(mc, c("sample", "feature", "class", "count", "library_size"))
  expect_setequal(unique(mc$sample), res$results$sample)
  expect_true(all(mc$class %in% c("female", "male")))
  cpm <- mc$count / mc$library_size * 1e6
  male <- tapply(cpm[mc$class == "male"], mc$sample[mc$class == "male"], mean)
  expect_equal(as.vector(male[res$results$sample]), res$results$male_signal)
  expect_null(attr(res$results, "marker_counts"))
})

test_that("a signal table gives no marker_counts", {
  data(sample_data)
  res <- predictSex(sample_data, modality = "RNA", species = "human", sample_labels = "sample", verbose = FALSE)
  sig <- predictSex(res$results[, c("sample", "male_signal", "female_signal")], modality = "RNA",
                    species = "human", verbose = FALSE)
  expect_null(sig$marker_counts)
})

test_that("ATAC marker_counts are fragments per named region and add up to the signal", {
  skip_if_not(nzchar(Sys.which("bedtools")) && nzchar(Sys.which("tabix")))
  atac_dir <- system.file("extdata", "sample_data", "ATAC", package = "seq2sex")
  cm <- utils::read.delim(file.path(atac_dir, "ATAC_cell_metadata.tsv"))
  res <- predictSex(file.path(atac_dir, "ATAC.fragments.tsv.bgz"), modality = "ATAC", species = "human",
                    genome_build = "hg38", cell_metadata = cm, verbose = FALSE)
  mc <- res$marker_counts
  markers <- getSexMarkers("human", "ATAC", genome_build = "hg38")
  expect_setequal(unique(mc$feature), markers$name)
  expect_true("autosomal_reference_counts" %in% names(mc))
  for (cl in c("male", "female")) {
    s <- tapply(mc$count[mc$class == cl], mc$sample[mc$class == cl], sum)
    expect_equal(as.vector(s[res$results$sample]), res$results[[paste0(cl, "_signal")]])
  }
})

test_that("own ATAC regions without names are labeled by their coordinates", {
  m <- tibble::tibble(chrom = c("chrX", "chrY"), start = c(99, 199), end = c(200, 300),
                      class = c("female", "male"))
  expect_equal(seq2sex:::.atacFeatureNames(m), c("chrX:100-200", "chrY:200-300"))
  m$name <- c("A", NA)
  expect_equal(seq2sex:::.atacFeatureNames(m), c("A", "chrY:200-300"))
})

test_that("WGS marker_counts are reads per chromosome with its length", {
  skip_if_not(nzchar(Sys.which("samtools")))
  bams <- list.files(system.file("extdata", "sample_data", "WGS", package = "seq2sex"),
                     pattern = "\\.bam$", full.names = TRUE)
  res <- predictSex(bams[1:2], modality = "WGS", species = "human", verbose = FALSE)
  mc <- res$marker_counts
  expect_named(mc, c("sample", "feature", "class", "count", "length", "file"))
  expect_setequal(mc$file, bams[1:2])
  expect_equal(nrow(mc), 4)
  expect_setequal(unique(mc$sample), res$results$sample)
})

test_that("plotMarkers draws RNA results and refuses results without counts", {
  skip_if_not_installed("ggplot2")
  data(sample_data)
  res <- predictSex(sample_data, modality = "RNA", species = "human", sample_labels = "sample",
                    reported_sex = "reported_sex", verbose = FALSE)
  p <- plotMarkers(res)
  expect_s3_class(p, "ggplot")
  expect_s3_class(plotMarkers(res, plot_type = "histogram", log_scale = FALSE), "ggplot")
  res$marker_counts <- NULL
  expect_error(plotMarkers(res), "no marker_counts")
  expect_error(plotMarkers(res$results), "list returned by predictSex")
})

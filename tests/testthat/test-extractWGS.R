# .summariseWGS() -- the post-`samtools idxstats` step of extractWGS(), tested
# directly since real extraction needs samtools and a real BAM.

makeTestIdxstats <- function(x_mapped = 1000, y_mapped = 50) {
  data.frame(
    chrom = c("chrX", "chrY", "chr1"),
    length = c(1000, 500, 5000),
    n_mapped = c(x_mapped, y_mapped, 9999),
    n_unmapped = 0
  )
}
wgs_markers <- tibble::tibble(chrom = c("chrX", "chrY"), class = c("female", "male"))

test_that(".summariseWGS returns length-normalized signals and evidence_ok = TRUE", {
  out <- seq2sex:::.summariseWGS(makeTestIdxstats(), wgs_markers, "s1")
  expect_equal(out$female_signal, 1)      # 1000 / 1000
  expect_equal(out$male_signal, 0.1)      # 50 / 500
  expect_equal(out$replicate, "s1")
  expect_true(out$evidence_ok)
})

test_that(".summariseWGS marks zero female (chrX) signal as evidence_ok = FALSE", {
  out <- seq2sex:::.summariseWGS(makeTestIdxstats(x_mapped = 0), wgs_markers, "s1")
  expect_equal(out$female_signal, 0)
  expect_false(out$evidence_ok)
})

test_that(".summariseWGS marks a missing female contig as evidence_ok = FALSE", {
  idx <- makeTestIdxstats()[makeTestIdxstats()$chrom != "chrX", ]
  out <- seq2sex:::.summariseWGS(idx, wgs_markers, "s1")
  expect_equal(out$female_signal, 0)
  expect_false(out$evidence_ok)
})

test_that("zero male (chrY) signal does not affect evidence_ok", {
  out <- seq2sex:::.summariseWGS(makeTestIdxstats(y_mapped = 0), wgs_markers, "s1")
  expect_equal(out$male_signal, 0)
  expect_true(out$evidence_ok)
})

test_that(".summariseWGS errors when no marker contigs are in the index", {
  idx <- data.frame(chrom = "chr1", length = 5000, n_mapped = 100, n_unmapped = 0)
  expect_error(seq2sex:::.summariseWGS(idx, wgs_markers, "s1", "x.bam"),
               "None of the marker chromosomes")
})

test_that("a zero-chrX WGS replicate ends up insufficient_evidence even with pseudocount 0", {
  out <- seq2sex:::.summariseWGS(makeTestIdxstats(x_mapped = 0), wgs_markers, "s1")
  cls <- classifySex(out$male_signal, out$female_signal, pseudocount = 0,
                     male_threshold = 0.5, female_threshold = 0.2,
                     evidence_ok = out$evidence_ok)
  expect_equal(cls$predicted_sex, "insufficient_evidence")
})

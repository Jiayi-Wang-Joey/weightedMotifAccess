test_that("peakCountsFromBAM runs without any package attached", {
  # the example of the documentation, and its main variants: this uses the
  # bam-reading helpers (shifting, trimming, resizing...)
  bam <- system.file("extdata", "ex1.bam", package="Rsamtools")
  peaks <- GenomicRanges::GRanges(c("seq1", "seq1", "seq2"), 
                                  IRanges::IRanges(c(400, 900, 500), width=100))
  counts <- function(...) {
    se <- suppressWarnings(peakCountsFromBAM(bam, peaks, verbose=FALSE, ...))
    expect_s4_class(se, "SummarizedExperiment")
    expect_equal(dim(se), c(3L, 1L))
    SummarizedExperiment::assay(se)[,1]
  }
  single <- counts(paired=FALSE)
  expect_true(all(single > 0))
  expect_true(all(counts(paired=FALSE, type="ends") > 0))
  expect_true(all(counts(paired=TRUE) > 0))
  expect_true(all(counts(paired=TRUE, type="center", extend=10L, shift=2L) > 0))
  expect_true(all(counts(paired=FALSE, shift=c(2L, -2L)) > 0))
  # shifting reads by a large amount moves them out of the regions
  expect_lt(sum(counts(paired=FALSE, shift=5000L)), sum(single))
  se <- suppressWarnings(peakCountsFromBAM(bam, peaks, paired=TRUE, 
                          getMedianFragLength=TRUE, verbose=FALSE))
  expect_true(all(is.finite(S4Vectors::mcols(se)$flbias)))
})

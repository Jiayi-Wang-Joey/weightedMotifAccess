test_that("getWeightedCounts returns a SummarizedExperiment with correct dims", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  library(BSgenome.Hsapiens.UCSC.hg38)

  peaks <- rowRanges(peakSE)
  genome <- BSgenome.Hsapiens.UCSC.hg38

  # Use fixed widths spanning multiple cut categories to ensure
  # consistent type columns across samples
  fixedWidths <- rep(c(80L, 200L, 400L), length.out=600)
  makeFrags <- function(seed) {
    set.seed(seed)
    idx <- sample(length(peaks), 600, replace=TRUE)
    s <- GenomicRanges::start(peaks)[idx]
    data.table::data.table(
      seqnames = as.character(GenomicRanges::seqnames(peaks))[idx],
      start    = pmax(1L, s),
      end      = pmax(1L, s + fixedWidths - 1L)
    )
  }
  atacFrag <- list(CTRL1=makeFrags(1), CTRL2=makeFrags(2))

  se <- getWeightedCounts(
    atac       = atacFrag,
    ranges     = peaks,
    genome     = genome,
    fragWeight = FALSE,
    peakWeight = FALSE
  )

  expect_s4_class(se, "SummarizedExperiment")
  expect_equal(nrow(se), length(peaks))
  expect_equal(ncol(se), length(atacFrag))
  expect_true("counts" %in% assayNames(se))
  expect_true(all(assay(se, "counts") >= 0))
})

test_that("getWeightedCounts fragWeight=TRUE returns non-negative counts", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  library(BSgenome.Hsapiens.UCSC.hg38)

  peaks <- rowRanges(peakSE)[seq_len(200)]
  genome <- BSgenome.Hsapiens.UCSC.hg38

  fixedWidths <- rep(c(80L, 200L, 400L), length.out=300)
  makeFrags <- function(seed) {
    set.seed(seed)
    idx <- sample(length(peaks), 300, replace=TRUE)
    s <- GenomicRanges::start(peaks)[idx]
    data.table::data.table(
      seqnames = as.character(GenomicRanges::seqnames(peaks))[idx],
      start    = pmax(1L, s),
      end      = pmax(1L, s + fixedWidths - 1L)
    )
  }
  atacFrag <- list(S1=makeFrags(1), S2=makeFrags(2))

  se <- getWeightedCounts(
    atac       = atacFrag,
    ranges     = peaks,
    genome     = genome,
    fragWeight = TRUE,
    peakWeight = FALSE
  )

  expect_true(all(assay(se, "counts") >= 0))
})

test_that("getWeightedCounts accepts file paths and GRanges for 'atac'", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  library(BSgenome.Hsapiens.UCSC.hg38)

  peaks <- rowRanges(peakSE)[seq_len(200)]
  genome <- BSgenome.Hsapiens.UCSC.hg38

  fixedWidths <- rep(c(80L, 200L, 400L), length.out=300)
  makeFrags <- function(seed) {
    set.seed(seed)
    idx <- sample(length(peaks), 300, replace=TRUE)
    s <- GenomicRanges::start(peaks)[idx]
    data.table::data.table(
      seqnames = as.character(GenomicRanges::seqnames(peaks))[idx],
      start    = pmax(1L, s),
      end      = pmax(1L, s + fixedWidths - 1L)
    )
  }
  atacFrag <- list(S1=makeFrags(1), S2=makeFrags(2))
  ref <- assay(getWeightedCounts(atac=atacFrag, ranges=peaks, genome=genome))

  # the same fragments written out as plain .bed and as gzipped .tsv (with
  # 0-based starts, as in the BED format)
  bedFrag <- lapply(atacFrag, function(x) { x <- data.table::copy(x); 
                                            x[, start := start - 1L]; x })
  beds <- vapply(names(atacFrag), function(n) tempfile(fileext=".bed"), "")
  tsvs <- vapply(names(atacFrag), function(n) tempfile(fileext=".tsv.gz"), "")
  for (n in names(atacFrag)) {
    data.table::fwrite(bedFrag[[n]], beds[[n]], sep="\t", col.names=FALSE)
    data.table::fwrite(bedFrag[[n]], tsvs[[n]], sep="\t", col.names=FALSE)
  }

  expect_equal(assay(getWeightedCounts(atac=beds, ranges=peaks,
                                       genome=genome)), ref)
  expect_equal(assay(getWeightedCounts(atac=tsvs, ranges=peaks,
                                       genome=genome)), ref)

  # list of GRanges, and GRangesList
  grs <- lapply(atacFrag, GenomicRanges::makeGRangesFromDataFrame)
  expect_equal(assay(getWeightedCounts(atac=grs, ranges=peaks,
                                       genome=genome)), ref)
  expect_equal(assay(getWeightedCounts(atac=as(grs, "GRangesList"),
                                       ranges=peaks, genome=genome)), ref)

  # unnamed paths: sample names are derived from the file names
  se <- getWeightedCounts(atac=unname(tsvs), ranges=peaks, genome=genome)
  expect_equal(colnames(se), unname(sub("\\.tsv\\.gz$", "", basename(tsvs))))

  # unsupported extension
  expect_error(getWeightedCounts(atac=c(S1=tempfile(fileext=".foo")),
                                 ranges=peaks, genome=genome),
               "Cannot determine the format")
  # missing coordinate columns
  expect_error(getWeightedCounts(atac=list(S1=data.table::data.table(a=1)),
                                 ranges=peaks, genome=genome),
               "missing the column")
})

test_that("commented headers and extra columns are read without warnings", {
  # leading '#' comment lines plus columns beyond the coordinates: only the
  # first three are used, and no warning is emitted.
  lines <- c("# id=mysample", "# description=whatever",
             "chr1\t100\t200\textra\t2", "chr1\t300\t400\textra\t1")
  # the (0-based) BED starts are converted to 1-based, and chromosomes are
  # read as factors
  expected <- data.table::data.table(seqnames=factor("chr1"), 
                                     start=c(101L, 301L), end=c(200L, 400L))

  plain <- tempfile(fileext=".tsv")
  writeLines(lines, plain)
  expect_silent(got <- weightedMotifAccess:::.importFragments(c(S1=plain)))
  expect_equal(got$S1, expected)

  gz <- paste0(plain, ".gz")
  con <- gzfile(gz, "wt"); writeLines(lines, con); close(con)
  expect_silent(got <- weightedMotifAccess:::.importFragments(c(S1=gz)))
  expect_equal(got$S1, expected)

  # a file with no comment header is still read correctly
  bare <- tempfile(fileext=".bed")
  writeLines(lines[3:4], bare)
  expect_equal(weightedMotifAccess:::.importFragments(c(S1=bare))$S1, expected)
})

test_that("a single sample can be passed to 'atac' without a list", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  library(BSgenome.Hsapiens.UCSC.hg38)

  peaks <- rowRanges(peakSE)[seq_len(200)]
  genome <- BSgenome.Hsapiens.UCSC.hg38

  set.seed(1)
  idx <- sample(length(peaks), 300, replace=TRUE)
  s <- GenomicRanges::start(peaks)[idx]
  dt <- data.table::data.table(
    seqnames = as.character(GenomicRanges::seqnames(peaks))[idx],
    start    = pmax(1L, s),
    end      = pmax(1L, s + rep(c(80L, 200L, 400L), length.out=300) - 1L))

  ref <- assay(getWeightedCounts(atac=list(dt), ranges=peaks, genome=genome))

  # a bare data.table is one sample, not one sample per column: a data.table
  # is also a list, so this guards the branch order in .importFragments().
  bare <- getWeightedCounts(atac=dt, ranges=peaks, genome=genome)
  expect_equal(ncol(bare), 1L)
  expect_equal(assay(bare), ref)

  # same for a bare data.frame, GRanges and file path
  expect_equal(assay(getWeightedCounts(atac=as.data.frame(dt), ranges=peaks,
                                       genome=genome)), ref)
  gr <- GenomicRanges::makeGRangesFromDataFrame(dt)
  expect_equal(assay(getWeightedCounts(atac=gr, ranges=peaks,
                                       genome=genome)), ref)
  # a bare path gives the same counts, but is named after the file rather
  # than falling back to "sample1"
  f <- tempfile(fileext=".bed")
  dt0 <- data.table::copy(dt)[, start := start - 1L]  # 0-based starts
  data.table::fwrite(dt0, f, sep="\t", col.names=FALSE)
  fromFile <- getWeightedCounts(atac=f, ranges=peaks, genome=genome)
  expect_equal(colnames(fromFile), sub("\\.bed$", "", basename(f)))
  expect_equal(unname(assay(fromFile)), unname(ref))
  expect_equal(assay(fromFile, "mean_width"), 
               assay(bare, "mean_width"), ignore_attr=TRUE)

  # 'chr' is accepted as an alias for 'seqnames'
  dt2 <- data.table::copy(dt)
  data.table::setnames(dt2, "seqnames", "chr")
  expect_equal(assay(getWeightedCounts(atac=dt2, ranges=peaks,
                                       genome=genome)), ref)
})

test_that("minFrag and maxFrag filter the fragments", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
  library(BSgenome.Hsapiens.UCSC.hg38)
  genome <- BSgenome.Hsapiens.UCSC.hg38

  # well-separated peaks, so that each fragment overlaps a single peak
  peaks <- GenomicRanges::GRanges("chr1", 
    IRanges::IRanges(seq(1e6, by=1e5, length.out=50), width=200))
  s <- GenomicRanges::start(peaks)
  # per peak, one fragment of each of the lengths 10, 100, 1000 and 4000
  frag <- data.table::rbindlist(lapply(c(10L, 100L, 1000L, 4000L), function(l)
    data.table::data.table(seqnames="chr1", start=s, end=s + l - 1L)))
  count <- function(frag, ...) {
    sum(assay(getWeightedCounts(atac=frag, ranges=peaks, genome=genome, ...),
              "counts"))
  }
  expect_equal(count(frag, minFrag=1, maxFrag=1e6), 4*length(peaks))
  expect_equal(count(frag), 2*length(peaks))   # defaults: 30-3000
  expect_equal(count(frag, minFrag=50, maxFrag=500), length(peaks))
  expect_equal(count(frag, minFrag=100, maxFrag=1000), 2*length(peaks))

  # the same goes with fragment weighting: filtering is equivalent to 
  # removing the fragments beforehand
  set.seed(1)
  frag <- data.table::data.table(seqnames="chr1", start=rep(s, each=40))
  frag[, end := start + sample(10:4000, .N, replace=TRUE)]
  w <- frag$end - frag$start + 1L
  kept <- frag[w >= 50 & w <= 500]
  expect_lt(nrow(kept), nrow(frag))
  a <- getWeightedCounts(frag, peaks, genome, fragWeight=TRUE, minFrag=50, 
                         maxFrag=500)
  b <- getWeightedCounts(kept, peaks, genome, fragWeight=TRUE, minFrag=1, 
                         maxFrag=1e6)
  expect_equal(assay(a, "counts"), assay(b, "counts"))
})

test_that("getWeightedCounts works with a genome given as a FaFile", {
  set.seed(1)
  chrs <- c(chr1=300000L, chr2=200000L)
  seqs <- Biostrings::DNAStringSet(vapply(chrs, function(l)
    paste(sample(c("A", "C", "G", "T"), l, TRUE, prob=c(.3, .2, .2, .3)), 
          collapse=""), character(1)))
  fa <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(seqs, fa)
  Rsamtools::indexFa(fa)
  on.exit(unlink(c(fa, paste0(fa, ".fai"))))
  genome <- Rsamtools::FaFile(fa)

  peaks <- GenomicRanges::GRanges(rep(names(chrs), each=50), 
    IRanges::IRanges(rep(seq(1000, by=3000, length.out=50), 2), width=500))
  n <- 6000
  mkFrags <- function() {
    ch <- sample(names(chrs), n, TRUE, prob=chrs)
    st <- as.integer(runif(n, 1, chrs[ch]-3000))
    data.table::data.table(seqnames=ch, start=st, 
                           end=st + sample(c(40:700, 700:2000), n, TRUE))
  }
  frags <- list(S1=mkFrags(), S2=mkFrags())

  se <- getWeightedCounts(frags, peaks, genome)
  expect_equal(dim(se), c(length(peaks), 2L))
  expect_equal(GenomeInfoDb::seqlengths(se), chrs)
  # without weights: the number of fragments overlapping each peak
  ref <- vapply(frags, function(d) GenomicRanges::countOverlaps(peaks,
    GenomicRanges::GRanges(d$seqnames, IRanges::IRanges(d$start, d$end))), 
    integer(length(peaks)))
  expect_equal(unname(assay(se, "counts")), unname(ref))

  for (smooth in c(FALSE, TRUE)) {
    sew <- getWeightedCounts(frags, peaks, genome, fragWeight=TRUE, 
                             smooth=smooth, nWidthBins=5, nGCBins=4)
    expect_true(all(is.finite(assay(sew, "counts"))))
    expect_true(all(assay(sew, "counts") >= 0))
    # weights are close to 1 for samples drawn from the same distribution
    expect_lt(abs(sum(assay(sew, "counts"))/sum(ref) - 1), 0.2)
  }
})

library(GenomicRanges)

# toy data: chr1 has peaks and motif matches, chr2 only motif matches (and 
# thus no peak), chr3 has fragments but no peak or motif
.wiToyData <- function(seed=1, n=3000) {
  set.seed(seed)
  peaks <- GRanges("chr1", IRanges::IRanges(c(1, 3001, 6001), width=1000))
  mm <- GRanges(c(rep("chr1", 30), rep("chr2", 6)),
    IRanges::IRanges(start=c(sort(sample(c(100:900, 3100:3900, 6100:6900), 30)),
                             seq(500, 3000, by=500)),
                     width=rep(c(8L, 10L), length.out=36)),
    strand=sample(c("+", "-"), 36, replace=TRUE),
    motif_id=rep(c("motifA", "motifB", "motifC"), 12))
  mkFrags <- function() {
    d <- data.frame(chr=sample(c("chr1", "chr2", "chr3"), n, TRUE, 
                               prob=c(.8, .15, .05)),
                    start=sample(7000L, n, TRUE))
    d$end <- d$start + sample(40:300, n, TRUE)
    d[order(d$chr, d$start),]
  }
  lf <- vapply(c(s1="s1", s2="s2"), function(nm) {
    f <- tempfile(fileext=".tsv")
    write.table(mkFrags(), f, col.names=FALSE, row.names=FALSE, sep="\t", 
                quote=FALSE)
    f <- Rsamtools::bgzip(f)
    Rsamtools::indexTabix(f, format="bed")
    f
  }, character(1))
  list(lf=lf, peaks=peaks, mm=mm)
}

# naive version of the profile around each match, per sample
.naiveWindows <- function(f, peaks, mm, extension) {
  d <- read.delim(f, header=FALSE)
  # fragments are bed (0-based start)
  ins <- data.frame(chr=c(d[[1]], d[[1]]), pos=c(d[[2]]+1L, d[[3]]))
  p2 <- sort(mm)
  red <- reduce(c(sort(peaks), p2), ignore.strand=TRUE)
  inRed <- overlapsAny(GRanges(ins$chr, IRanges::IRanges(ins$pos, width=1)), red)
  ins <- ins[inRed,]
  win <- resize(granges(p2), 2*extension+1L, fix="center")
  t(vapply(seq_along(p2), function(i) {
    x <- ins$pos[ins$chr==as.character(seqnames(p2))[i]] - start(win)[i] + 1L
    v <- tabulate(x[x>=1L & x<=width(win)[i]], width(win)[i])
    if (as.character(strand(p2))[i]=="-") rev(v) else v
  }, numeric(2*extension+1L)))   # matches x positions
}

test_that("weightedInsertions agrees with a naive implementation", {
  ext <- 50L
  x <- .wiToyData()
  on.exit(unlink(c(x$lf, paste0(x$lf, ".tbi"))))
  res <- weightedInsertions(x$lf, x$peaks, x$mm, extension=ext, verbose=FALSE,
                            retFull=TRUE)
  expect_named(res, c("peakCounts", "wInsCounts", "peakAnnotation", "profiles",
                      "weights", "fullRes"))
  p2 <- sort(x$mm)

  # insertion counts around each match (here, the matches on all chromosomes)
  for (s in names(x$lf)) {
    naive <- .naiveWindows(x$lf[[s]], x$peaks, x$mm, ext)
    full <- res$fullRes[[s]]
    expect_equal(nrow(full$mat), 2L*ext+1L)
    m <- as.matrix(Matrix::t(full$mat))
    expect_equal(m, naive[full$p2idx,], ignore_attr=TRUE)
    # matches on chr3 (no match) are not included, the others are all there
    expect_setequal(full$p2idx, which(as.character(seqnames(p2)) %in% 
                                        c("chr1", "chr2")))
    expect_equal(as.character(full$motif), p2$motif_id[full$p2idx])
  }

  # peak-level counts: the insertions in peaks
  ins <- lapply(x$lf, function(f) {
    d <- read.delim(f, header=FALSE)
    GRanges(c(d[[1]], d[[1]]), IRanges::IRanges(c(d[[2]]+1L, d[[3]]), width=1))
  })
  expect_equal(unname(SummarizedExperiment::assay(res$peakCounts)),
               unname(vapply(ins, function(i) countOverlaps(sort(x$peaks), i), 
                             integer(3))))
  # the depth only includes the sequences with a peak or a motif (not chr3)
  expect_equal(unname(res$peakCounts$depth), 
               unname(vapply(x$lf, function(f) {
                 sum(read.delim(f, header=FALSE)[[1]] %in% c("chr1", "chr2"))
               }, integer(1))))

  # weighted counts: the best match per peak, summed
  po <- rep(NA_integer_, length(p2))
  h <- distanceToNearest(p2, sort(x$peaks))
  po[S4Vectors::from(h)] <- S4Vectors::to(h)
  for (s in names(x$lf)) {
    naive <- .naiveWindows(x$lf[[s]], x$peaks, x$mm, ext)
    for (mo in levels(factor(p2$motif_id))) {
      i <- which(p2$motif_id==mo & as.character(seqnames(p2)) %in% c("chr1", "chr2"))
      sc <- as.numeric(naive[i,,drop=FALSE] %*% res$weights[,mo])
      # matches without a peak all count
      pk <- ifelse(is.na(po[i]), -seq_along(i), po[i])
      expect_equal(res$wInsCounts[mo, s], sum(tapply(sc, pk, max)),
                   info=paste(mo, s))
    }
  }
  # the toy data does include matches on a sequence without peaks
  expect_true(anyNA(po))

  # profiles are normalized averages
  expect_equal(colnames(res$weights), levels(factor(p2$motif_id)))
  expect_equal(unname(colSums(res$weights)/(2*ext+1)), rep(1, 3))
  expect_equal(dim(res$peakAnnotation), c(3L, 3L))
  expect_equal(rownames(res$wInsCounts), colnames(res$weights))
  expect_equal(colnames(res$wInsCounts), names(x$lf))
})

test_that("weightedInsertions can be rerun from the stored counts", {
  ext <- 50L
  x <- .wiToyData(seed=2)
  on.exit(unlink(c(x$lf, paste0(x$lf, ".tbi"))))
  res <- weightedInsertions(x$lf, x$peaks, x$mm, extension=ext, verbose=FALSE,
                            retFull=TRUE)
  again <- weightedInsertions(x$lf, x$peaks, x$mm, extension=ext, 
                              verbose=FALSE, res=res$fullRes)
  expect_equal(again$wInsCounts, res$wInsCounts)
  expect_equal(again$weights, res$weights)
  # counts stored with the matches in the other orientation (matches as rows)
  old <- lapply(res$fullRes, function(r) { r$mat <- Matrix::t(r$mat); r })
  again <- weightedInsertions(x$lf, x$peaks, x$mm, extension=ext, 
                              verbose=FALSE, res=old)
  expect_equal(again$wInsCounts, res$wInsCounts)
})


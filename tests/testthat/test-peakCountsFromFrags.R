library(GenomicRanges)
`%||%` <- function(a, b) if (is.null(a)) b else a

# fragments of a few "cells" on two chromosomes, written as a tabix-indexed file
.pcfToyData <- function(n=2000, seed=1) {
  set.seed(seed)
  d <- data.frame(chr=sample(c("chrA", "chrB", "chrC"), n, TRUE, 
                             prob=c(.5, .4, .1)),
                  start=sample(3000L, n, TRUE))
  d$end <- d$start + sample(c(1:60, 100:400, 6000), n, TRUE)
  d$bc <- sample(paste0("cell", 1:12), n, TRUE, prob=(1:12)^2)
  d <- d[order(d$chr, d$start),]
  f <- tempfile(fileext=".tsv")
  write.table(d, f, col.names=FALSE, row.names=FALSE, sep="\t", quote=FALSE)
  f <- Rsamtools::bgzip(f)
  Rsamtools::indexTabix(f, format="bed")
  # bed is 0-based
  list(file=f, frags=data.frame(chr=d$chr, start=d$start+1L, end=d$end, bc=d$bc))
}

# naive implementation, based on findOverlaps()
.pcfNaive <- function(frags, regions, insertions=FALSE, barcodes=NULL, 
                      ov.type="any", maxgap=-1L, minoverlap=1L, 
                      minFragLength=1L, maxFragLength=5000L) {
  w <- frags$end - frags$start + 1L
  frags <- frags[w >= minFragLength & w <= maxFragLength,]
  if (!is.null(barcodes)) {
    frags <- frags[frags$bc %in% names(barcodes),]
    frags$bc <- barcodes[frags$bc]
  }
  gr <- GRanges(frags$chr, IRanges::IRanges(frags$start, frags$end), 
                bc=frags$bc, fid=seq_len(nrow(frags)), w=frags$end-frags$start+1L)
  if (!isFALSE(insertions)) gr <- c(resize(gr, 1, fix="start"), 
                                    resize(gr, 1, fix="end"))
  h <- suppressWarnings(findOverlaps(regions, gr, type=ov.type, maxgap=maxgap, 
                    minoverlap=minoverlap, ignore.strand=TRUE))
  q <- S4Vectors::queryHits(h)
  s <- S4Vectors::subjectHits(h)
  if (identical(insertions, "unique")) {
    k <- !duplicated(cbind(q, gr$fid[s]))
    q <- q[k]
    s <- s[k]
  }
  lvls <- if (is.null(barcodes)) sort(unique(gr$bc[s])) else unique(barcodes)
  m <- table(factor(q, seq_along(regions)), factor(gr$bc[s], lvls))
  fl <- tapply(gr$w[s], factor(q, seq_along(regions)), sum)
  fl <- as.numeric(fl)
  fl[is.na(fl)] <- 0
  list(counts=matrix(m, nrow(m), ncol(m), dimnames=list(NULL, colnames(m))), 
       flbias=log10(1 + fl/rowSums(m)), hits=length(q))
}

test_that("peakCountsFromFrags agrees with a naive implementation", {
  x <- .pcfToyData()
  on.exit(unlink(c(x$file, paste0(x$file, ".tbi"))))
  set.seed(2)
  regions <- GRanges(sample(c("chrA", "chrB", "chrD"), 150, TRUE, 
                            prob=c(.5, .4, .1)),
                     IRanges::IRanges(sample(3000L, 150, TRUE), 
                                      width=sample(1:500, 150, TRUE)))
  # some regions that share their start, end or both with fragments
  f <- x$frags[sample(nrow(x$frags), 90),]
  regions <- suppressWarnings(c(regions, GRanges(f$chr[1:30], IRanges::IRanges(f$start[1:30], 
                                                f$end[1:30])),
    GRanges(f$chr[31:60], IRanges::IRanges(f$start[31:60], width=300)),
    GRanges(f$chr[61:90], IRanges::IRanges(f$end[61:90]-200L, f$end[61:90]))))
  # a barcode map, with some barcodes omitted and several cells per group
  bcmap <- setNames(rep(c("PB1", "PB2", "PB3"), length.out=9), 
                    paste0("cell", c(1:4, 6:10)))
  cfg <- list(
    list(),
    list(insertions=TRUE),
    list(insertions="unique"),
    list(minFragLength=50L, maxFragLength=300L),
    list(barcodes=bcmap),
    list(barcodes=bcmap, insertions=TRUE),
    list(barcodes=bcmap, insertions="unique", minFragLength=30L),
    list(ov.type="equal"), list(ov.type="start"), list(ov.type="end"),
    list(ov.type="within"),                       # not the fast path
    list(minoverlap=20L),                         # not the fast path
    list(maxgap=10L, minoverlap=0L),              # not the fast path
    list(insertions=TRUE, ov.type="start")
  )
  for (a in cfg) {
    info <- paste(names(a), sapply(a, function(x) paste(head(x,2), collapse=",")),
                  sep="=", collapse=" ")
    se <- do.call(peakCountsFromFrags, c(list(x$file, regions, progress=FALSE), a))
    ref <- do.call(.pcfNaive, c(list(x$frags, regions), a))
    expect_equal(unname(as.matrix(SummarizedExperiment::assay(se))), 
                 unname(ref$counts), info=info)
    expect_equal(colnames(se), colnames(ref$counts), info=info)
    if (ref$hits > 0)
      expect_equal(S4Vectors::mcols(se)$flbias, unname(ref$flbias), info=info)
    expect_gt(ref$hits, 0)
    if (!is.null(a$barcodes)) {
      w <- x$frags$bc %in% names(a$barcodes) & 
        (x$frags$end-x$frags$start+1L) >= (a$minFragLength %||% 1L)
      expect_equal(se$depth, as.integer(table(factor(a$barcodes[x$frags$bc[w]], 
                                    unique(a$barcodes)))), info=info)
    } else {
      expect_null(se$depth)
    }
  }
  expect_gt(sum(SummarizedExperiment::assay(
    peakCountsFromFrags(x$file, regions, progress=FALSE))), 100)
})

test_that("peakCountsFromFrags works when nothing overlaps", {
  x <- .pcfToyData()
  on.exit(unlink(c(x$file, paste0(x$file, ".tbi"))))
  regions <- GRanges("chrZ", IRanges::IRanges(1, 100))
  se <- peakCountsFromFrags(x$file, regions, progress=FALSE)
  expect_equal(dim(se), c(1L, 1L))
  expect_equal(sum(SummarizedExperiment::assay(se)), 0)
  se <- peakCountsFromFrags(x$file, regions, barcodes=c("cell1", "cell2"),
                            progress=FALSE)
  expect_equal(colnames(se), c("cell1", "cell2"))
  expect_equal(sum(SummarizedExperiment::assay(se)), 0)
})

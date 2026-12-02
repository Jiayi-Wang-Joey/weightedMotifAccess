library(GenomicRanges)

# small genome in a FaFile, random fragments, and peaks
.mkSetup <- function(n=4000, seed=1) {
  set.seed(seed)
  chrs <- c(chr1=300000L, chr2=200000L)
  seqs <- Biostrings::DNAStringSet(vapply(chrs, function(l)
    paste(sample(c("A", "C", "G", "T"), l, TRUE, prob=c(.3, .2, .2, .3)),
          collapse=""), character(1)))
  fa <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(seqs, fa)
  Rsamtools::indexFa(fa)
  peaks <- GRanges(rep(names(chrs), each=50),
    IRanges::IRanges(rep(seq(1000, by=3000, length.out=50), 2), width=500))
  mkFrags <- function() {
    ch <- sample(names(chrs), n, TRUE, prob=chrs)
    st <- as.integer(runif(n, 1, chrs[ch]-3000))
    data.table::data.table(seqnames=ch, start=st,
                           end=st + sample(c(40:700, 700:2000), n, TRUE))
  }
  list(chrs=chrs, seqs=seqs, fa=fa, genome=Rsamtools::FaFile(fa), peaks=peaks,
       frags=list(S1=mkFrags(), S2=mkFrags(), S3=mkFrags()))
}

# weighted number of positions (with weights w) falling in each peak
.refCount <- function(peaks, chr, pos, w) {
  ov <- findOverlaps(peaks, GRanges(chr, IRanges::IRanges(pos, pos)))
  out <- numeric(length(peaks))
  s <- tapply(w[subjectHits(ov)], queryHits(ov), sum)
  out[as.integer(names(s))] <- s
  out
}

# straightforward implementation of the weights: `ent` is a list (one element
# per sample) of data.frames with the width (w) and bias value (v) of the
# fragments/insertions; returns the list of weights
.refWeights <- function(ent, nW, nV) {
  bw <- unique(quantile(unlist(lapply(ent, `[[`, "w")),
                        probs=seq(0, 1, by=1/nW), names=FALSE))
  bv <- unique(quantile(unlist(lapply(ent, `[[`, "v")),
                        probs=seq(0, 1, by=1/nV), names=FALSE))
  nG <- length(bv) - 1L
  nB <- (length(bw) - 1L) * nG
  bins <- lapply(ent, function(e)
    (cut(e$w, bw, include.lowest=TRUE, labels=FALSE) - 1L) * nG +
      cut(e$v, bv, include.lowest=TRUE, labels=FALSE))
  counts <- t(vapply(bins, tabulate, integer(nB), nbins=nB))
  present <- counts > 0L
  freq <- (counts + 1L) / (rowSums(counts) + 1L)
  meanFreq <- colSums(freq * present) / pmax(colSums(present), 1L)
  weights <- rep(meanFreq, each=nrow(freq)) / freq
  lapply(seq_along(ent), function(i) weights[i, bins[[i]]])
}

test_that(".wquantile is equivalent to quantile()", {
  set.seed(1)
  for (x in list(sample(1:50, 1000, TRUE), round(runif(500), 2),
                 c(rep(3L, 20), 5L), sample(30:3000, 2000, TRUE))) {
    tb <- table(x)
    v <- as.numeric(names(tb))
    for (nb in c(2, 5, 10, 30)) {
      p <- seq(0, 1, by=1/nb)
      expect_equal(weightedMotifAccess:::.wquantile(v, as.integer(tb), p),
                   quantile(x, p, names=FALSE))
    }
  }
})

test_that(".fragOverlapStats counts insertions", {
  set.seed(2)
  n <- 2000
  chr <- sample(c("chr1", "chr2"), n, TRUE)
  st <- sample(3000L, n, TRUE)
  en <- st + sample(20:400, n, TRUE)
  peaks <- GRanges(c("chr1", "chr1", "chr2", "chr3"),
                   IRanges::IRanges(c(100, 1000, 500, 1), width=c(300, 50, 700, 9)))
  type <- sample(1:3, n, TRUE)
  w <- runif(n, 0.5, 2)
  w2 <- runif(n, 0.5, 2)
  w2[sample(n, 100)] <- NA   # insertions without a weight are ignored

  got <- weightedMotifAccess:::.fragOverlapStats(chr, st, en, peaks, w=w, w2=w2,
              type=type, nTypes=3L, insertions=TRUE)
  pos <- c(st, en)
  ref <- list(counts=numeric(4), mean=numeric(4), med=numeric(4),
              types=matrix(0, 4, 3))
  ww <- c(w, w2)
  ok <- !is.na(ww)
  for (p in seq_along(peaks)) {
    i <- which(ok & rep(chr, 2) == as.character(seqnames(peaks))[p] &
                 pos >= start(peaks)[p] & pos <= end(peaks)[p])
    if (length(i) == 0) next
    fw <- rep(en - st + 1L, 2)[i]
    ref$counts[p] <- sum(ww[i])
    ref$mean[p] <- mean(fw)
    ref$med[p] <- median(fw)
    for (t in 1:3) ref$types[p, t] <- sum(ww[i][rep(type, 2)[i] == t])
  }
  expect_equal(got$counts, ref$counts)
  expect_equal(got$mean_width, ref$mean)
  expect_equal(got$median_width, ref$med)
  expect_equal(got$types, ref$types)
  expect_gt(sum(got$counts), 0)

  # unweighted, and w2 defaults to w
  got <- weightedMotifAccess:::.fragOverlapStats(chr, st, en, peaks,
                                                 insertions=TRUE)
  expect_equal(got$counts, vapply(seq_along(peaks), function(p)
    sum(rep(chr, 2) == as.character(seqnames(peaks))[p] &
          pos >= start(peaks)[p] & pos <= end(peaks)[p]), numeric(1)))
  got2 <- weightedMotifAccess:::.fragOverlapStats(chr, st, en, peaks, w=w,
                                                  insertions=TRUE)
  expect_equal(got2$counts, .refCount(peaks, rep(chr, 2), pos, c(w, w))
               [seq_along(peaks)])

  expect_error(weightedMotifAccess:::.fragOverlapStats(chr, st, en, peaks,
                 overlap="within", insertions=TRUE), "any")
})

test_that("getWeightedCounts counts insertions", {
  s <- .mkSetup()
  on.exit(unlink(c(s$fa, paste0(s$fa, ".fai"))))
  se <- getWeightedCounts(s$frags, s$peaks, s$genome, insertions=TRUE)
  ref <- vapply(s$frags, function(d) {
    d <- d[end-start+1L >= 30 & end-start+1L <= 3000]
    .refCount(s$peaks, rep(d$seqnames, 2), c(d$start, d$end), 
                rep(1, 2*nrow(d)))
  }, numeric(length(s$peaks)))
  expect_equal(unname(assay(se, "counts")), unname(ref))
  # a fragment contributes up to two insertions, so that there are more
  # insertions than fragments in the peaks, unless the fragments are larger
  fr <- getWeightedCounts(s$frags, s$peaks, s$genome)
  expect_true(all(assay(se, "counts") <= 2 * assay(fr, "counts")))
  # the type assays add up to the counts
  tsum <- Reduce(`+`, assays(se)[grep("^type_", assayNames(se))])
  expect_equal(unname(tsum), unname(assay(se, "counts")))

  expect_error(getWeightedCounts(s$frags, s$peaks, s$genome, insertions=TRUE,
                                 overlap="within"), "any")
  expect_error(getWeightedCounts(s$frags, s$peaks, s$genome,
                                 biasType="tn5", fragWeight=TRUE), "insertions")
})

test_that("two-pass, single-pass and parallel processing are equivalent", {
  s <- .mkSetup(n=2500)
  on.exit(unlink(c(s$fa, paste0(s$fa, ".fai"))))
  # as files, with 0-based starts (as in the BED format)
  files <- vapply(names(s$frags), function(n) tempfile(fileext=".bed.gz"), "")
  for (n in names(files)) {
    d <- data.table::copy(s$frags[[n]])[, start := start - 1L]
    data.table::fwrite(d, files[[n]], sep="\t", col.names=FALSE)
  }
  on.exit(unlink(files), add=TRUE)

  for (ins in c(FALSE, TRUE)) {
    args <- list(atac=files, ranges=s$peaks, genome=s$genome, fragWeight=TRUE,
                 nWidthBins=6, nGCBins=4, insertions=ins)
    a <- do.call(getWeightedCounts, c(args, twoPass=TRUE))
    b <- do.call(getWeightedCounts, c(args, twoPass=FALSE))
    # from memory
    m <- do.call(getWeightedCounts, c(args[-1], list(atac=s$frags)))
    expect_equal(assays(a), assays(b))
    expect_equal(unname(assay(a)), unname(assay(m)))
    # the weights have an effect
    u <- getWeightedCounts(files, s$peaks, s$genome, insertions=ins)
    expect_false(isTRUE(all.equal(assay(a), assay(u))))
    skip_on_os("windows")
    p <- do.call(getWeightedCounts, c(args, twoPass=TRUE,
                       BPPARAM=list(BiocParallel::MulticoreParam(2))))
    expect_equal(assays(a), assays(p))
  }
})

test_that("weights from the GC content are applied to insertions", {
  s <- .mkSetup(n=2500)
  on.exit(unlink(c(s$fa, paste0(s$fa, ".fai"))))
  nW <- 5L
  nG <- 4L
  se <- getWeightedCounts(s$frags, s$peaks, s$genome, fragWeight=TRUE,
                          insertions=TRUE, nWidthBins=nW, nGCBins=nG)

  # reference: the weights are those of the fragments
  ent <- lapply(s$frags, function(d) {
    sq <- s$seqs[GRanges(d$seqnames, IRanges::IRanges(d$start, d$end))]
    data.frame(w=d$end - d$start + 1L,
               v=Biostrings::letterFrequency(sq, "GC", as.prob=TRUE)[,1])
  })
  W <- .refWeights(ent, nW, nG)
  ref <- vapply(seq_along(s$frags), function(i) {
    d <- s$frags[[i]]
    .refCount(s$peaks, rep(d$seqnames, 2), c(d$start, d$end), c(W[[i]], W[[i]]))
  }, numeric(length(s$peaks)))
  expect_equal(unname(assay(se, "counts")), unname(ref))
})

test_that("weights from the Tn5 bias are applied to insertions in peaks", {
  skip_if_not_installed("tn5bias")
  s <- .mkSetup(n=2500)
  on.exit(unlink(c(s$fa, paste0(s$fa, ".fai"))))
  nW <- 5L
  nG <- 4L
  
  for (scale in c(1, 1.5)) {
    se <- getWeightedCounts(s$frags, s$peaks, s$genome, fragWeight=TRUE, 
                            insertions=TRUE, biasType="tn5", tn5Scale=scale,
                            nWidthBins=nW, nGCBins=nG)
    expect_equal(dim(se), c(length(s$peaks), 3L))
    
    # reference: the bias is computed along the sequences with 
    # getFragmentEndBias(), and only the insertions in peaks are used, each 
    # with its own bias and the width of its fragment
    ins <- lapply(s$frags, function(d) {
      b <- tn5bias::getFragmentEndBias(GRanges(d$seqnames, 
              IRanges::IRanges(d$start, d$end)), s$genome, scale=scale, 
              log2=TRUE, verbose=FALSE)
      wd <- d$end - d$start + 1L
      x <- data.frame(chr=rep(d$seqnames, 2), pos=c(d$start, d$end), 
                      w=c(wd, wd), 
                      v=as.integer(round(100*c(b$bias_start, b$bias_end))))
      x[overlapsAny(GRanges(x$chr, IRanges::IRanges(x$pos, x$pos)), s$peaks),]
    })
    expect_true(all(vapply(ins, nrow, integer(1)) > 0))
    W <- .refWeights(ins, nW, nG)
    ref <- vapply(seq_along(ins), function(i) 
      .refCount(s$peaks, ins[[i]]$chr, ins[[i]]$pos, W[[i]]), 
      numeric(length(s$peaks)))
    expect_equal(unname(assay(se, "counts")), unname(ref))
    
    # same without the second pass and in parallel
    se2 <- getWeightedCounts(s$frags, s$peaks, s$genome, fragWeight=TRUE, 
                             insertions=TRUE, biasType="tn5", tn5Scale=scale,
                             nWidthBins=nW, nGCBins=nG, twoPass=FALSE)
    expect_equal(assays(se), assays(se2))
  }
  
  # the bias has a different effect than GC
  gc <- getWeightedCounts(s$frags, s$peaks, s$genome, fragWeight=TRUE, 
                          insertions=TRUE, nWidthBins=nW, nGCBins=nG)
  expect_false(isTRUE(all.equal(assay(se), assay(gc))))
})

test_that(".tn5Lookup gives the bias along the sequence", {
  skip_if_not_installed("tn5bias")
  s <- .mkSetup()
  on.exit(unlink(c(s$fa, paste0(s$fa, ".fai"))))
  # overlapping and adjacent peaks, and peaks at the edge of the sequences
  peaks <- GRanges(c("chr1", "chr1", "chr1", "chr1", "chr2", "chr2"),
    IRanges::IRanges(c(1, 200, 350, 5000, 199900, 1000), 
                     c(250, 300, 400, 5100, 200000, 1010)))
  lk <- weightedMotifAccess:::.tn5Lookup(peaks, s$genome)
  # the bias is stored (and looked up) as integers
  expect_true(is.integer(lk$vals))
  full <- lapply(setNames(names(s$chrs), names(s$chrs)), function(ch)
    as.integer(tn5bias::getSequenceTn5Bias(as.character(s$seqs[[ch]]),
                                           asInteger=TRUE)[[1]]))
  pos <- sort(c(sample(s$chrs[["chr1"]], 3000), 1:20, 5000:5100, 349:351))
  pos <- pos[pos <= s$chrs[["chr1"]]]
  got <- weightedMotifAccess:::.lookupBias(factor(rep("chr1", length(pos))), 
                                           pos, lk)
  inPeak <- overlapsAny(GRanges("chr1", IRanges::IRanges(pos, pos)), peaks)
  expect_true(is.integer(got))
  expect_equal(is.na(got), !inPeak)
  expect_equal(got[inPeak], full$chr1[pos[inPeak]])
  pos <- c(199900:200000, 1000:1010, 5:10)
  got <- weightedMotifAccess:::.lookupBias(factor(rep("chr2", length(pos))), 
                                           pos, lk)
  expect_equal(got[1:101], full$chr2[199900:200000])
  expect_equal(got[102:112], full$chr2[1000:1010])
  expect_true(all(is.na(got[113:118])))
})

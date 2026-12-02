library(GenomicRanges)

# naive reference for .overlapStats, using findOverlaps
.naiveOverlapStats <- function(st, en, w, type, nTypes, peaks, overlap) {
  fr <- IRanges::IRanges(st, en)
  h <- findOverlaps(fr, IRanges::ranges(peaks), type=overlap)
  by <- split(S4Vectors::queryHits(h), S4Vectors::subjectHits(h))
  out <- list(counts=numeric(length(peaks)), mean_width=numeric(length(peaks)),
              median_width=numeric(length(peaks)),
              types=matrix(0, length(peaks), nTypes))
  for (p in names(by)) {
    i <- by[[p]]
    p <- as.integer(p)
    out$counts[p] <- sum(w[i])
    out$mean_width[p] <- mean(en[i]-st[i]+1L)
    out$median_width[p] <- stats::median(en[i]-st[i]+1L)
    for (t in seq_len(nTypes)) out$types[p,t] <- sum(w[i][type[i] %in% t])
  }
  out
}

test_that(".fragOverlapStats agrees with findOverlaps for all overlap types", {
  set.seed(42)
  n <- 3000
  chr <- sample(c("chr1", "chr2", "chr3"), n, replace=TRUE)
  st <- sample(5000L, n, replace=TRUE)
  # a few very long fragments, and some starting/ending at peak boundaries
  en <- st + sample(c(20:300, 2000), n, replace=TRUE)
  peaks <- GRanges(rep(c("chr1", "chr2", "chr4"), each=100),
                   IRanges::IRanges(sample(5000L, 300, replace=TRUE),
                                    width=sample(50:600, 300, replace=TRUE)))
  # make some fragments coincide with peak starts/ends/extents
  k <- sample(n, 300)
  j <- sample(which(as.character(seqnames(peaks)) %in% c("chr1", "chr2")), 300,
              replace=TRUE)
  chr[k] <- as.character(seqnames(peaks))[j]
  st[k[1:100]] <- start(peaks)[j[1:100]]
  en[k[101:200]] <- end(peaks)[j[101:200]]
  st[k[201:300]] <- start(peaks)[j[201:300]]
  en[k[201:300]] <- end(peaks)[j[201:300]]
  en <- pmax(en, st)
  w <- runif(n, 0.5, 2)
  type <- sample(c(1:3, NA), n, replace=TRUE)

  for (ov in weightedMotifAccess:::.overlapModes) {
    got <- weightedMotifAccess:::.fragOverlapStats(chr, st, en, peaks, w=w,
              type=type, nTypes=3L, overlap=ov)
    exp <- lapply(split(seq_len(n), chr), identity)
    # naive: per chromosome, since findOverlaps ignores seqnames on IRanges
    ref <- list(counts=numeric(300), mean_width=numeric(300),
                median_width=numeric(300), types=matrix(0, 300, 3))
    for (ch in names(exp)) {
      p <- which(as.character(seqnames(peaks))==ch)
      if (length(p)==0) next
      i <- exp[[ch]]
      r <- .naiveOverlapStats(st[i], en[i], w[i], type[i], 3L, peaks[p], ov)
      for (nm in names(ref)) {
        if (nm=="types") ref[[nm]][p,] <- r[[nm]] else ref[[nm]][p] <- r[[nm]]
      }
    }
    expect_equal(got, ref, info=ov)
    expect_gt(sum(got$counts), 0)
  }

  # unweighted, no types, no widths
  got <- weightedMotifAccess:::.fragOverlapStats(chr, st, en, peaks, 
            widths=FALSE)
  expect_equal(got$counts, vapply(seq_along(peaks), function(p){
    sum(chr==as.character(seqnames(peaks))[p] & st<=end(peaks)[p] & 
          en>=start(peaks)[p])}, numeric(1)))
  expect_equal(dim(got$types), c(300L, 0L))
})

test_that(".windowCounts agrees with a naive implementation", {
  set.seed(1)
  pos <- sort(sample(1000L, 600, replace=TRUE))
  W <- 41L
  wstart <- c(-30L, 1L, 100L, 500L, 990L, 1100L)
  rev <- c(FALSE, FALSE, TRUE, FALSE, TRUE, TRUE)
  got <- weightedMotifAccess:::.windowCounts(pos, wstart, rev, W)
  m <- Matrix::sparseMatrix(i=got$i+1L, p=got$p, x=got$x, dims=c(W, 6L))
  ref <- vapply(seq_along(wstart), function(k) {
    v <- tabulate(pos[pos>=wstart[k] & pos<wstart[k]+W] - wstart[k] + 1L, W)
    if (rev[k]) rev(v) else v
  }, numeric(W))
  expect_equal(as.matrix(m), ref, ignore_attr=TRUE)
  # rows are sorted within each column, as required by the CSC format
  expect_true(all(unlist(lapply(seq_along(wstart), function(k) {
    i <- got$i[seq_len(got$p[k+1]-got$p[k]) + got$p[k]]
    !is.unsorted(i, strictly=TRUE)
  }))))
})

test_that(".weightedColSums weights columns by their motif", {
  set.seed(2)
  m <- Matrix::rsparsematrix(30, 10, 0.3)
  m@x <- abs(m@x)
  w <- matrix(runif(30*3), 30, 3)
  wcol <- c(1:3, 3:1, 2, 1, NA, 3)
  got <- weightedMotifAccess:::.weightedColSums(m@p, m@i, m@x, w, wcol)
  ref <- vapply(seq_len(10), function(k)
    if (is.na(wcol[k])) 0 else sum(as.matrix(m)[,k]*w[,wcol[k]]), numeric(1))
  expect_equal(got, ref)
})

test_that(".gcContent matches Biostrings, including trimming and unknown seqs", {
  skip_if_not_installed("Biostrings")
  set.seed(3)
  chrs <- c(chrA=3000L, chrB=1500L)
  seqs <- Biostrings::DNAStringSet(vapply(chrs, function(l)
    paste(sample(c("A","C","G","T","N"), l, TRUE, prob=c(.3,.2,.2,.2,.1)),
          collapse=""), character(1)))
  fa <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(seqs, fa)
  Rsamtools::indexFa(fa)
  genome <- Rsamtools::FaFile(fa)

  mk <- function(n) {
    chr <- sample(c("chrA", "chrB", "chrC"), n, TRUE)
    st <- sample(-50:3100, n, TRUE)
    list(chr=factor(chr), start=as.integer(st),
         end=as.integer(st + sample(0:400, n, TRUE)))
  }
  frags <- list(a=mk(500), b=mk(300))
  got <- weightedMotifAccess:::.gcContent(genome, frags)

  ref <- function(f) vapply(seq_along(f$chr), function(i) {
    ch <- as.character(f$chr[i])
    if (!(ch %in% names(chrs))) return(NA_real_)
    s <- max(f$start[i], 1L)
    e <- min(f$end[i], chrs[[ch]])
    if (e < s) return(NA_real_)
    x <- seqs[[ch]][s:e]
    Biostrings::letterFrequency(x, "GC", as.prob=TRUE)[[1]]
  }, numeric(1))
  expect_equal(got$a, ref(frags$a))
  expect_equal(got$b, ref(frags$b))
  expect_true(anyNA(got$a))
  unlink(c(fa, paste0(fa, ".fai")))
})

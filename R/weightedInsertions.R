#' @title Compute weighted Tn5-insertion motif activity scores
#'
#' @description
#' Computes bias-corrected, weighted counts of Tn5 insertion events around
#' motif matches, producing per-motif activity scores that can be used for
#' differential motif activity analysis.
#'
#' @param lf A named vector of paths to files, either (indexed) bam files or
#'   tabix-indexed fragment files.
#' @param peaks A GRanges of peaks.
#' @param motifMatches A GRanges of motif matches, with a motif_id metadata 
#'   column.
#' @param extension How much to extend the profile around the peak center.
#' @param shift Logical; whether to shift fragment ends. If not specified,
#'   shifting is performed for bam inputs.
#' @param smooth Smoothing span for lowess smoothing. If `smooth=TRUE`, Tukey's
#'   running median smoothing (3RS3R) is used.
#' @param ncores The number of threads to use, or a BiocParallelParam object.
#' @param verbose Logical; whether to print progress messages.
#' @param weightMode Either 'sub' (subtract a fraction of the minimum value in
#'   the profile before computing weights) or 'asIs' (use counts as is for 
#'   computing weights).
#' @param symm Logical; whether weights should be made symmetrical.
#' @param retFull Logical; whether to return the full matrices of counts around
#'   all matches.
#' @param res Eventual list of pre-computed counts around matches, bypassing 
#'   reading data. This is meant for debugging/development.
#'
#' @returns A list with the following slots:
#' \describe{
#' \item{\code{peakCounts}:}{A SummarizedExperiment object of insertion counts per peak.}
#' \item{\code{wInsCounts}:}{A matrix of weighted insertion counts per motif (rows) and sample (column).}
#' \item{\code{profiles}:}{A matrix of summed count at each position (row) around matches for each motif (column).}
#' \item{\code{weights}:}{A matrix of weights at each position (row) around matches for each motif (column).}
#' \item{\code{peakAnnotation}:}{A sparse logical matrix of motif (column) annotations for each peak (row).}
#' }
#' @export
#' @importFrom BiocParallel bplapply bpstop MulticoreParam
#' @importFrom GenomicRanges sort reduce resize start end seqnames granges
#' @importFrom GenomicRanges distanceToNearest
#' @importFrom IRanges IRanges overlapsAny
#' @importFrom S4Vectors to
#' @importFrom stats smooth lowess
#' @examples
#' set.seed(1)
#' # two peaks on a toy chromosome
#' peaks <- GenomicRanges::GRanges("chr1",
#'     IRanges::IRanges(c(1, 2501), c(2500, 5000)))
#'
#' # two synthetic motifs, three matches each, all within the peaks
#' motifMatches <- GenomicRanges::GRanges(
#'     "chr1",
#'     IRanges::IRanges(start = c(500, 1500, 2500, 1000, 2000, 3000),
#'                      width = rep(c(8L, 10L), each = 3)),
#'     motif_id = rep(c("motifA", "motifB"), each = 3)
#' )
#'
#' # synthetic ATAC-seq fragments, tabix-indexed (`lf` can also point to
#' # indexed bam files instead)
#' frags <- tempfile(fileext = ".tsv")
#' n <- 2000
#' d <- data.frame(chr = "chr1", start = sample.int(4900, n, replace = TRUE))
#' d$end <- d$start + sample(50:400, n, replace = TRUE)
#' d <- d[order(d$start), ]
#' write.table(d, frags, col.names = FALSE, row.names = FALSE, sep = "\t",
#'             quote = FALSE)
#' frags <- Rsamtools::bgzip(frags)
#' Rsamtools::indexTabix(frags, format = "bed")
#'
#' res <- weightedInsertions(c(sample1 = frags), peaks, motifMatches,
#'                            extension = 50L, verbose = FALSE)
#' res$wInsCounts
#' unlink(c(frags, paste0(frags, ".tbi")))
weightedInsertions <- function(lf, peaks, motifMatches, extension=200L,
                                 shift=NULL, ncores=1, verbose=TRUE,
                                 weightMode=c("sub","asIs"), smooth=1/30,
                                 symm=FALSE, retFull=FALSE, res=NULL){
  weightMode <- match.arg(weightMode)
  if(is.null(shift)){
    if(shift <- all(grepl("bam$", lf, ignore.case=TRUE)))
      message("`shift` argument not specified; as these appear ",
              "to be bam files, the fragments will be shifted.")
  }
  p2 <- sort(motifMatches)
  p2$motif_id <- factor(p2$motif_id)
  mow <- setNames(width(p2)[!duplicated(p2$motif_id)], unique(p2$motif_id))
  
  peaks <- sort(peaks)
  reduced <- reduce(c(peaks,p2))

  if(is.null(res)){
    
    if(verbose) message("Reading data and computing insertion coverage...")
    
    BP <- .wiNcores2BP(ncores, length(lf), progress=verbose)
    
    res <- bplapply(lf, BPPARAM=BP, FUN=\(f){
      if(grepl("bam$", f, ignore.case=TRUE)){
        rl <- bamChrChunkApply(f, paired=TRUE, progress=FALSE,
                               FUN=.wiProcessChunk, shift=shift,
                               extension=extension, p2=p2, peaks=peaks,
                               reduced=reduced, BPPARAM=SerialParam())
      }else{
        rl <- tabixChrApply(f, fn=.wiProcessChunk, shift=shift,
                            extension=extension, p2=p2, peaks=peaks,
                            reduced=reduced, BPPARAM=SerialParam())
      }
      rl <- rl[!sapply(rl, is.null)]
      # chunks are concatenated column-wise (a column is a match)
      p2idx <- unlist(lapply(rl, \(x) x$p2idx), use.names=FALSE)
      mat <- new("dgCMatrix", Dim=c(2L*extension+1L, length(p2idx)),
                 p=c(0L, cumsum(unlist(lapply(rl, \(x) diff(x$prof@p))))),
                 i=unlist(lapply(rl, \(x) x$prof@i), use.names=FALSE),
                 x=unlist(lapply(rl, \(x) x$prof@x), use.names=FALSE))
      peakCounts <- Reduce("+", lapply(rl, \(x) x$peakCounts))
      depth <- Reduce("+", lapply(rl, \(x) x$nfrags))
      list( mat=mat, motif=p2$motif_id[p2idx], p2idx=p2idx, peakCounts=peakCounts, depth=depth )
    })
    bpstop(BP)
    
  }

  res <- lapply(res, .wiUpgradeRes, W=2L*extension+1L)
  peakCounts <- vapply(res, FUN.VALUE=integer(length(peaks)),
                       FUN=\(x) x$peakCounts)
  peakCounts <- SummarizedExperiment(list(counts=peakCounts), rowRanges=peaks)
  peakCounts$depth <- vapply(res, FUN.VALUE=integer(1L), FUN=\(x) x$depth)
  
  if(verbose) message("Computing motif weight profiles")
  
  profiles <- .wiGetProfiles(res, extension, mow, norm=weightMode=="sub",
                             smooth.span=smooth, symm=symm)
  
  if(verbose) message("Computing weighted insertion counts")
  
  # nearest peak of each match (NA if there is none, e.g. on a sequence without
  # peaks)
  po <- rep(NA_integer_, length(p2))
  h <- distanceToNearest(p2, peaks)
  po[from(h)] <- to(h)
  
  wic <- .wiGetWIC(res, weights=profiles$weights, po=po)
  colnames(wic) <- names(res)
  
  if(retFull) profiles$fullRes <- res
  rm(res)
  
  pa <- sapply(split(p2, p2$motif_id), FUN=\(x) overlapsAny(peaks, x))
  pa <- as(pa, "sparseMatrix")
  rm(p2)
  gc()
  c(list(peakCounts=peakCounts, wInsCounts=wic, peakAnnotation=pa), profiles)
}

.wiNcores2BP <- function(ncores, max=Inf, ...){
  if(is.numeric(ncores) && ncores>=1 && round(ncores)==ncores){
    BP <- MulticoreParam(min(max,ncores), ...)
  }else if (inherits(ncores,"BiocParallelParam")){
    BP <- ncores
  }else{
    stop("Unrecognized value for the 'ncores' argument.")
  }
  BP
}

# get insertion coverages across motif matches, as a sparse matrix with one
# column per match (and one row per position around the match, from the 
# perspective of the motif's strand)
.wiProcessChunk <- function(x, peaks, p2, shift, reduced, extension=200L){
  chrs <- as.character(unique(seqnames(x)))
  w <- which(as.character(seqnames(p2)) %in% chrs)
  if(length(w)==0 && !any(as.character(seqnames(peaks)) %in% chrs)) return(NULL)
  frags <- length(x)
  st <- start(x)
  en <- end(x)
  if(shift){
    st <- st+4L
    en <- en-4L
  }
  sn <- as.character(seqnames(x))
  W <- 2L*extension+1L
  p2chr <- as.character(seqnames(p2))
  p2start <- start(p2)
  p2width <- width(p2)
  p2neg <- as.character(strand(p2))=="-"
  peakChr <- as.character(seqnames(peaks))
  
  peakCounts <- integer(length(peaks))
  mats <- list()
  idx <- list()
  for(chr in chrs){
    i <- which(sn==chr)
    # sorted insertion positions
    pos <- sort.int(c(st[i], en[i]), method="radix")
    # only the insertions in peaks or motifs are considered
    rr <- reduce(reduced[as.character(seqnames(reduced))==chr], 
                 ignore.strand=TRUE)
    k <- findInterval(pos, start(rr))
    pos <- pos[k>0L & pos<=end(rr)[pmax(k,1L)]]
    
    wp <- which(peakChr==chr)
    if(length(wp)>0)
      peakCounts[wp] <- as.integer(.overlapStats(pos, pos, numeric(0), 
                         integer(0), 0L, start(peaks)[wp], end(peaks)[wp], 
                         0L, FALSE, integer(0))$counts)
    
    wc <- w[p2chr[w]==chr]
    if(length(wc)==0) next
    # windows centered on the matches
    wstart <- start(resize(IRanges(p2start[wc], width=p2width[wc]), W, 
                           fix="center"))
    mats[[chr]] <- .windowCounts(pos, wstart, p2neg[wc], W)
    idx[[chr]] <- wc
  }
  if(length(mats)==0) return(NULL)
  mat <- new("dgCMatrix", Dim=c(W, length(unlist(idx))),
             p=c(0L, cumsum(unlist(lapply(mats, \(m) diff(m$p))))),
             i=unlist(lapply(mats, `[[`, "i"), use.names=FALSE),
             x=unlist(lapply(mats, `[[`, "x"), use.names=FALSE))
  list(prof=mat, p2idx=unlist(idx, use.names=FALSE), peakCounts=peakCounts, 
       nfrags=frags)
}

# the counts matrix has one column per match; if it is in the other orientation 
# (as used in previous versions), transposes it.
.wiUpgradeRes <- function(x, W){
  if(nrow(x$mat)!=W && ncol(x$mat)==W) x$mat <- as(Matrix::t(x$mat), "CsparseMatrix")
  x
}

# based on insertion coverages across motif matches, get the summed profile and
# weight profile for each motif
.wiGetProfiles <- function(res, extension, mow, norm=TRUE, smooth.span=1/30, symm=FALSE){
  profiles <- Reduce("+", lapply(res, \(x){
    # positions x motifs
    m <- as.matrix(x$mat %*% Matrix::t(fac2sparse(x$motif)))
    1000*m/sum(m)
  }))/length(res)
  # motifs without any insertion in their windows
  profiles <- profiles[,colSums(profiles)>0,drop=FALSE]
  meanProf <- rowMeans(profiles)
  weights <- vapply(setNames(colnames(profiles),colnames(profiles)),
              FUN.VALUE=vector("double", 2L*extension+1L),
              FUN=\(n){
    mhw <- floor(mow[n]/2)
    mhw <- seq(from=extension-mhw, to=extension+1L+mhw)
    x <- profiles[,n]
    x[mhw] <- wmed <- median(x[mhw])
    if(isTRUE(smooth.span)){
      x <- as.numeric(smooth(x))
    }else{
      x <- lowess(x, f=smooth.span)$y
    }
    x[mhw] <- pmin(mean(x),(wmed+mean(x[mhw]))/2)
    if(norm) x <- x-(1-abs(cor(meanProf, x)))*min(x)
    (1+2*extension)*x/sum(x)
  })
  if(symm) weights <- (weights+weights[rev(seq_len(nrow(weights))),])/2
  list(profiles=profiles, weights=weights)
}

# based on insertion coverages across motif matches and weight profiles, get 
# the sum weighted insertion counts for each motif (rows) and sample (columns).
# Among the matches that have the same nearest peak, only the one with the 
# highest weighted count is considered.
.wiGetWIC <- function(res, weights, po){
  vapply(res, FUN.VALUE=numeric(ncol(weights)), FUN=\(x){
    m <- x$mat
    wcol <- match(as.character(x$motif), colnames(weights))
    s <- .weightedColSums(m@p, m@i, m@x, weights, wcol)
    pk <- po[x$p2idx]
    # matches without a peak are all kept
    pk[is.na(pk)] <- -seq_len(sum(is.na(pk)))
    d <- data.table(m=wcol, pk=pk, s=s)
    d <- d[!is.na(m), .(s=max(s)), by=.(m, pk)][, .(s=sum(s)), by=m]
    out <- setNames(numeric(ncol(weights)), colnames(weights))
    out[d$m] <- d$s
    out
  })
}

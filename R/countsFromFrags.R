#' peakCountsFromFrags
#' 
#' Creates a SummarizedExperiment of cell-level or pseudo-bulk-level fragment 
#' (or insertion) counts from a tabix-indexed fragment file and a set of 
#' regions of interest.
#'
#' @param fragfile A path to the tabix-indexed fragment file.
#' @param regions A \code{\link[GenomicRanges]{GRanges}} of regions in which to 
#'   count overlaps.
#' @param barcodes An optional character vector of cell barcodes to include. 
#'   If provided, only these barcodes will be considered, if `NULL`, all 
#'   barcodes included in the file are used. If `barcodes` is a named vector,
#'   the names will be considered to represent the cell barcode, the values
#'   to represent the pseudo-bulk sample in which to include the respective 
#'   barcodes, and pseudo-bulk counts will be returned.
#' @param insertions Whether to count insertion events rather than fragment
#'   overlaps. If \code{TRUE}, the ends of the fragments are counted instead of
#'   the entire fragment. This means each fragment can contribute up to two 
#'   counts. \code{FALSE} means that a peak gets a count if the fragment 
#'   overlaps it (even the ends of the fragment do not). `insertions="unique"`
#'   counts the ends only, but prevent a fragment from contribution two counts
#'   to the same peak (if both ends are within the peak).
#' @param minFragLength Minimum fragment length to be considered. Default 1.
#' @param maxFragLength Maximum fragment length to be considered. Default 5000.
#' @param ... Passed to \code{\link{tabixChrApply}}.
#' @inheritParams peakCountsFromBAM
#' 
#' @return A \code{\link[SummarizedExperiment]{RangedSummarizedExperiment}} 
#'   with a 'counts' assay. The mean fragment length per region is also stored
#'   in the `rowData` of the object.
#' @export
#' @importFrom GenomicRanges GRanges findOverlaps width granges
#' @importFrom IRanges IRanges median
#' @importFrom S4Vectors queryHits subjectHits mcols<-
#' @importFrom Matrix sparseMatrix
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @examples
#' # generate dummy regions and save them to a temp file:
#' frags <- tempfile(fileext = ".tsv")
#' d <- data.frame(chr=rep(letters[1:2], each=10), start=rep(100*(1:10),2))
#' d$end <- d$start + 15L
#' d$cell <- paste0("barcode",sample.int(3, nrow(d), replace=TRUE))
#' write.table(d, frags, col.names=FALSE, row.names=FALSE, sep="\t", quote=FALSE)
#' # tabix-index it
#' frags <- Rsamtools::bgzip(frags)
#' Rsamtools::indexTabix(frags, format = "bed")
#' # we create regions of interest:
#' regions <- GRanges(c("a","b"), IRanges(400,width=300))
#' # we get the counts:
#' se <- peakCountsFromFrags(frags, regions)
#' se
#' # we could also get pseudobulk counts by passing a barcode map:
#' bcmap <- setNames(c("PB1","PB1","PB2"),paste0("barcode",1:3))
#' pb <- peakCountsFromFrags(frags, regions, barcodes=bcmap)
#' pb
peakCountsFromFrags <- function(fragfile, regions, barcodes = NULL, 
                                insertions = FALSE, minFragLength = 1L, 
                                maxFragLength = 5000L, ov.type="any",
                                maxgap=-1L, minoverlap=1L,
                                ignore.strand=TRUE, ...){
  
  stopifnot(is(regions, "GRanges"))
  stopifnot(isTRUE(insertions) || isFALSE(insertions) ||
              identical(insertions, "unique"))
  if(!is(fragfile, "TabixFile")){
    if(length(fragfile)>1)
      stop("Please pass a single filepath into `fragfile`.")
    stopifnot(file.exists(fragfile))
  }

  if(!is.null(barcodes)){
    if(!is.character(barcodes)) barcodes <- as.character(barcodes)
    if(!is.null(names(barcodes))){
      stopifnot(sum(duplicated(names(barcodes)))==0)
    }else{
      barcodes <- unique(barcodes)
      names(barcodes) <- barcodes
    }
  }
  bc_lvls <- unique(barcodes)
  
  depth <- NULL
  
  res <- tabixChrApply(fragfile, fn=.pcfChunk, regions=regions, 
                       barcodes=barcodes, bc_lvls=bc_lvls, 
                       insertions=insertions, minFragLength=minFragLength,
                       maxFragLength=maxFragLength, ov.type=ov.type, 
                       maxgap=maxgap, minoverlap=minoverlap,
                       ignore.strand=ignore.strand, ...)

  if(!is.null(barcodes)) depth <- Reduce("+", lapply(res, \(x) x$depth))
  fl <- Reduce("+",lapply(res, \(x) x$fl))
  if(is.null(barcodes)){
    # the columns are the barcodes with at least one count, in sorted order
    bc_lvls <- sort(unique(unlist(lapply(res, \(x) x$levels[unique(x$j)]))))
    for(k in seq_along(res)) 
      res[[k]]$j <- match(res[[k]]$levels, bc_lvls)[res[[k]]$j]
  }
  i <- unlist(lapply(res, \(x) x$i), use.names=FALSE)
  j <- unlist(lapply(res, \(x) x$j), use.names=FALSE)
  x <- unlist(lapply(res, \(x) x$x), use.names=FALSE)
  rm(res)
  if(length(i)==0){
    if(is.null(barcodes)){
      mat <- sparseMatrix(i=integer(0), j=integer(0),
                          dims=c(length(regions), 1))
    }else{
      mat <- sparseMatrix(i=integer(0), j=integer(0), 
                          dims=c(length(regions), length(bc_lvls)),
                          dimnames=list(NULL, bc_lvls))
    }
  }else{
    mat <- sparseMatrix(i=i, j=j, x=as.numeric(x),
                        dims=c(length(regions), length(bc_lvls)),
                        dimnames=list(NULL, bc_lvls))
    fl <- fl/Matrix::rowSums(mat)
    regions$flbias <- log10(1+fl)
  }
  if(is.null(names(regions))){
    names(regions) <- row.names(mat) <- as.character(granges(regions))
  }else{
    row.names(mat) <- names(regions)
  }
  se <- SummarizedExperiment(list(counts=mat), rowRanges=regions)
  if(!is.null(depth)) se$depth <- depth
  se
}

# Counts the overlaps of the fragments (or insertions) of a chunk of a fragment
# file (a GRanges with a `name` column containing the barcodes) with the 
# regions. Returns the triplets (i=region, j=group, x=count) of a sparse 
# regions x groups matrix, the sum of the fragment lengths per region (`fl`), 
# and the group labels (`levels`; if `barcodes` is given, the groups are 
# those of `bc_lvls`), as well as the number of fragments per group (`depth`)
.pcfChunk <- function(x, regions, barcodes, bc_lvls, insertions, minFragLength, 
                      maxFragLength, ov.type, maxgap, minoverlap, 
                      ignore.strand){
  wi <- width(x)
  keep <- wi >= minFragLength & wi <= maxFragLength
  nm <- x$name
  if(is.null(nm)) 
    stop("The fragment file should have the cell barcodes in its 4th column.")
  if(!is.factor(nm)) nm <- factor(nm)
  lv <- levels(nm)
  depth <- NULL
  if(!is.null(barcodes)){
    # group of each barcode (NA for the barcodes that are not used)
    g <- match(as.character(barcodes)[match(lv, names(barcodes))], 
               bc_lvls)[as.integer(nm)]
    keep <- keep & !is.na(g)
    depth <- tabulate(g[keep], length(bc_lvls))
    lv <- bc_lvls
  }else{
    g <- as.integer(nm)
  }
  x <- x[keep]
  g <- g[keep]
  wi <- wi[keep]
  
  modes <- c(any=0L, equal=2L, start=3L, end=4L)
  if(ov.type %in% names(modes) && maxgap==-1L && minoverlap<=1L){
    r <- .pcfOverlapsFast(x, g, wi, regions, insertions, modes[[ov.type]])
  }else{
    r <- .pcfOverlapsGeneral(x, g, wi, regions, insertions, ov.type, maxgap, 
                             minoverlap, ignore.strand)
  }
  r$levels <- lv
  r$depth <- depth
  r
}

# fast version of the overlaps of .pcfChunk, for the simplest types of overlap 
.pcfOverlapsFast <- function(x, g, wi, regions, insertions, mode){
  st <- start(x)
  en <- end(x)
  chr <- as.character(seqnames(x))
  fid <- integer(0)
  if(!isFALSE(insertions)){
    # each fragment end is a range of width 1
    if(insertions=="unique") fid <- rep(seq_along(x), 2L)
    st <- en <- c(st, en)
    g <- rep(g, 2L)
    wi <- rep(wi, 2L)
    chr <- rep(chr, 2L)
  }
  regChr <- as.character(seqnames(regions))
  fl <- numeric(length(regions))
  out <- list()
  for(ch in intersect(unique(chr), unique(regChr))){
    i <- which(chr==ch)
    i <- i[order(st[i], method="radix")]
    p <- which(regChr==ch)
    r <- .overlapGroups(st[i], en[i], g[i], wi[i], 
                        if(length(fid)>0) fid[i] else fid, start(regions)[p],
                        end(regions)[p], mode)
    r$i <- p[r$i]
    fl[p] <- r$fl
    out[[ch]] <- r
  }
  list(i=unlist(lapply(out, `[[`, "i"), use.names=FALSE), 
       j=unlist(lapply(out, `[[`, "j"), use.names=FALSE),
       x=unlist(lapply(out, `[[`, "x"), use.names=FALSE), fl=fl)
}

# general version of the overlaps of .pcfChunk, relying on findOverlaps()
.pcfOverlapsGeneral <- function(x, g, wi, regions, insertions, ov.type, maxgap, 
                                minoverlap, ignore.strand){
  mcols(x) <- NULL
  x$fid <- seq_along(x)
  x$g <- g
  x$wi <- wi
  if(!isFALSE(insertions)) x <- .align2cuts(x)
  ov <- findOverlaps(regions, x, type=ov.type, maxgap=maxgap, 
                     minoverlap=minoverlap, ignore.strand=ignore.strand)
  i <- queryHits(ov)
  s <- subjectHits(ov)
  if(identical(insertions, "unique")){
    keep <- !duplicated(cbind(i, x$fid[s]))
    i <- i[keep]
    s <- s[keep]
  }
  fl <- numeric(length(regions))
  if(length(i)==0) return(list(i=integer(0), j=integer(0), x=integer(0), fl=fl))
  d <- data.table(i=i, j=x$g[s])[, list(x=.N), by=c("i","j")]
  setorder(d, i, j)
  w <- tapply(x$wi[s], i, sum)
  fl[as.integer(names(w))] <- w
  list(i=d$i, j=d$j, x=d$x, fl=fl)
}

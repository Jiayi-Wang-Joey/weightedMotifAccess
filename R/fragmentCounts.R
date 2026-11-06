#' @useDynLib weightedMotifAccess, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

# Helpers built on the compiled code in src/fragmentCounts.cpp, shared by
# getWeightedCounts() and weightedInsertions().

.overlapModes <- c("any", "within", "equal", "start", "end")

# Aggregates fragments across a set of regions, without going through
# GRanges/findOverlaps/data.table.
#
# chr, st, en: chromosome (factor or character), start and end of the fragments
# peaks:       a GRanges of regions
# w:           optional weights of the fragments
# type:        optional integer type (1..nTypes) of each fragment
# overlap:     type of overlap (see ?GenomicRanges::findOverlaps)
# insertions:  if TRUE, the insertion events (i.e. the start and the end of each
#              fragment) are counted instead of the fragments. Each fragment 
#              then contributes up to two counts, of weight `w` (for its start)
#              and `w2` (for its end; `w` if NULL), and insertions with an NA
#              weight are ignored. The widths (and types) are those of the
#              fragments. Only the "any" overlap makes sense in this case.
#
# Returns a list with one element per region (and, for 'types', one column per
# type): the summed weight of the overlapping fragments ('counts'), the
# 'mean_width' and 'median_width' of those fragments, and the summed weight of
# each fragment type ('types'). All are 0 for regions with no overlap.
.fragOverlapStats <- function(chr, st, en, peaks, w=NULL, type=NULL, nTypes=0L,
                              overlap="any", widths=TRUE, insertions=FALSE,
                              w2=NULL){
  mode <- match(match.arg(overlap, .overlapModes), .overlapModes) - 1L
  if(insertions && mode!=0L) 
    stop("Only overlap='any' is meaningful when counting insertions.")
  np <- length(peaks)
  out <- list(counts=numeric(np), mean_width=numeric(np),
              median_width=numeric(np), types=matrix(0, np, nTypes))
  fi <- split(seq_along(chr), chr)
  pi <- split(seq_along(peaks), as.character(seqnames(peaks)))
  ps <- start(peaks)
  pe <- end(peaks)
  for(ch in intersect(names(fi), names(pi))){
    i <- fi[[ch]]
    p <- pi[[ch]]
    if(insertions){
      s1 <- st[i]
      e1 <- en[i]
      fw <- e1-s1+1L
      pos <- c(s1, e1)
      rm(s1, e1)
      fw <- c(fw, fw)
      ww <- if(is.null(w)) NULL else c(w[i], if(is.null(w2)) w[i] else w2[i])
      tt <- if(is.null(type)) NULL else rep(type[i], 2L)
      if(!is.null(ww) && anyNA(ww)){
        ok <- !is.na(ww)
        pos <- pos[ok]; fw <- fw[ok]; ww <- ww[ok]
        if(!is.null(tt)) tt <- tt[ok]
      }
      o <- order(pos, method="radix")
      r <- .overlapStats(pos[o], pos[o], if(is.null(ww)) numeric(0) else ww[o],
                         if(is.null(tt)) integer(0) else tt[o], nTypes, ps[p], 
                         pe[p], mode, widths, fw[o])
      rm(pos, fw, ww, tt, o)
    }else{
      i <- i[order(st[i], method="radix")]
      r <- .overlapStats(st[i], en[i], if(is.null(w)) numeric(0) else w[i],
                         if(is.null(type)) integer(0) else type[i], nTypes,
                         ps[p], pe[p], mode, widths, integer(0))
    }
    out$counts[p] <- r$counts
    if(widths){
      out$mean_width[p] <- r$mean_width
      out$median_width[p] <- r$median_width
    }
    if(nTypes>0L) out$types[p,] <- r$types
  }
  out
}

# GC fraction of the fragments of several samples (a list of lists with the 
# elements chr, start and end), as a list of numeric vectors. The fragments are
# trimmed to the sequence, and the GC fraction is NA for fragments that are
# not on the genome or fall completely outside of their sequence. 
#
# Rather than extracting the sequence of each fragment, only the stretches of 
# the genome that are covered by (any of) the fragments are extracted, once for 
# all samples, in tiles of `tileSize`. The GC content of the fragments is then
# counted directly in this sequence. 
.gcContent <- function(genome, frags, tileSize=64L){
  slen <- seqlengths(GenomeInfoDb::seqinfo(genome))
  gc <- lapply(frags, function(f) rep(NA_real_, length(f$chr)))
  fi <- lapply(frags, function(f) split(seq_along(f$chr), f$chr))
  chrs <- intersect(unique(unlist(lapply(fi, names))), seqlevels(genome))
  for(ch in chrs){
    L <- as.integer(slen[[ch]])
    nT <- (L-1L) %/% tileSize + 1L
    # trimmed coordinates of the fragments on this chromosome, per sample
    fr <- lapply(seq_along(frags), function(s){
      i <- fi[[s]][[ch]]
      s1 <- pmax(frags[[s]]$start[i], 1L)
      e1 <- pmin(frags[[s]]$end[i], L)
      valid <- e1>=s1
      if(all(valid)) return(list(i=i, start=s1, end=e1))
      list(i=i[valid], start=s1[valid], end=e1[valid])
    })
    # tiles covered by at least one fragment
    d <- integer(nT+1L)
    for(f in fr){
      d <- d + tabulate((f$start-1L) %/% tileSize + 1L, nT+1L) - 
        tabulate((f$end-1L) %/% tileSize + 2L, nT+1L)
    }
    covered <- cumsum(d)[seq_len(nT)] > 0L
    if(!any(covered)) next
    # contiguous stretches of covered tiles, and the stretch of each tile
    r <- rle(covered)
    tend <- cumsum(r$lengths)
    tstart <- (tend - r$lengths + 1L)[r$values]
    tend <- tend[r$values]
    stretchOf <- integer(nT)
    stretchOf[covered] <- rep(seq_along(tstart), tend-tstart+1L)
    stretchStart <- (tstart-1L)*tileSize   # genomic position before the start
    seqs <- as.character(Biostrings::getSeq(genome, GRanges(ch, 
      IRanges(stretchStart+1L, pmin(tend*tileSize, L)))), use.names=FALSE)
    for(s in seq_along(fr)){
      f <- fr[[s]]
      island <- stretchOf[(f$start-1L) %/% tileSize + 1L]
      gc[[s]][f$i] <- .gcFraction(seqs, island, f$start-stretchStart[island], 
                                  f$end-stretchStart[island])
    }
  }
  gc
}

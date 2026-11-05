#source("~/weightedMotifAccess/R/utils.R")
#source("~/weightedMotifAccess/R/peakWeight.R")

#' @title Define fragment type
#'
#' @description To classify fragments into nucleosome-free, mononucleosome,
#' etc.. according to their lengths
#' @param width the fragment widths
#' @param cuts the length interval for fragments classification
#' @return an integer vector with the type (the index of the interval in which
#' the width falls) of each fragment, NA for fragments with a width <= 0.
#' Fragments longer than the last cut make up one more type.
#' @author Jiayi Wang
#' @noRd
.getType <- function(width, cuts=c(0,120,300,500)) {
    # check the min of cuts
    if (cuts[1] != 0) cuts <- c(0,cuts)
    type <- .bincode(width, c(cuts, Inf), right=TRUE, include.lowest=FALSE)
    if (length(unique(type)) >= 6) stop("Too many types!")
    type
}

#' @title Fragment Weighting for Bias Correction
#'
#' @description
#' Internal function to compute weights based on Fragment Length and GC content
#' bins to align sample frequencies. Fragments are binned according to their
#' length and GC content (by quantile binning), and the weight of a fragment
#' is the (across-sample) mean frequency of its bin divided by the frequency
#' of its bin in its own sample.
#'
#' @param frags A \code{list} (one element per sample) of lists with the
#'   elements \code{chr}, \code{start} and \code{end} of the fragments.
#' @param genome A \code{BSgenome} object or \code{FaFile}.
#' @param smooth Logical; whether to apply 2D smoothing to weights.
#' @param nWidthBins,nGCBins Integer; number of bins for FL and GC.
#' @param aRange Numeric; bandwidth for smoothing.
#' @return A list (one element per sample) of lists with the elements
#'   \code{chr}, \code{start}, \code{end} (trimmed to the genome) and \code{w}
#'   (the weight) of the fragments. Fragments for which the GC content could 
#'   not be computed (e.g. on sequences that are not in the genome) are dropped.
#' @author Jiayi Wang
#' @importFrom fields smooth.2d
#' @noRd
.weightFragments <- function (frags,
    genome,
    smooth,
    nWidthBins=30,
    nGCBins=10,
    aRange=0) {

    slen <- seqlengths(GenomeInfoDb::seqinfo(genome))
    gcs <- .gcContent(genome, frags)
    frags <- lapply(seq_along(frags), function(i) {
        f <- frags[[i]]
        gc <- gcs[[i]]
        ok <- which(!is.na(gc))
        chr <- f$chr[ok]
        len <- if (is.factor(chr)) unname(slen[levels(chr)])[as.integer(chr)] else
            unname(slen[chr])
        # as in trim(): fragments are clipped to the sequence
        start <- pmax(f$start[ok], 1L)
        end <- pmin(f$end[ok], len)
        list(chr=chr, start=start, end=end, fragWidth=end - start + 1L,
             gc=gc[ok])
    }) |> setNames(names(frags))
    rm(gcs)

    widthIntervals <- unique(quantile(unlist(lapply(frags, `[[`, "fragWidth"), 
            use.names=FALSE), probs = seq(0,1,by=1/nWidthBins), names=FALSE))
    GCIntervals <- unique(quantile(unlist(lapply(frags, `[[`, "gc"), 
            use.names=FALSE), probs = seq(0,1,by=1/nGCBins), names=FALSE))
    nW <- length(widthIntervals) - 1L
    nG <- length(GCIntervals) - 1L

    # joint bin (widthBin, GCBin) of each fragment, and counts per sample & bin
    bins <- lapply(frags, function(f) {
        widthBin <- cut(f$fragWidth, breaks=widthIntervals,
            include.lowest=TRUE, labels=FALSE)
        GCBin <- cut(f$gc, breaks=GCIntervals, include.lowest=TRUE, labels=FALSE)
        (widthBin - 1L) * nG + GCBin
    })
    counts <- t(vapply(bins, tabulate, integer(nW*nG), nbins=nW*nG))
    present <- counts > 0L
    freq <- (counts + 1L) / (rowSums(counts) + 1L)
    # mean frequency of each bin across the samples in which it is observed
    meanFreq <- colSums(freq * present) / pmax(colSums(present), 1L)
    weights <- rep(meanFreq, each=nrow(freq)) / freq

    if (smooth) {
        for (i in seq_along(frags)) {
            cells <- which(present[i,])
            sm <- smooth.2d(log2(weights[i,cells]),
                x=cbind((cells-1L) %/% nG + 1L, (cells-1L) %% nG + 1L),
                surface=FALSE, nrow=nW, ncol=nG, aRange=aRange)
            # matrix of (widthBin, GCBin) -> same order as the joint bins
            weights[i,] <- 2^as.vector(t(sm))
        }
    }

    lapply(seq_along(frags), function(i) {
        f <- frags[[i]]
        list(chr=f$chr, start=f$start, end=f$end, w=weights[i, bins[[i]]])
    }) |> setNames(names(frags))
}

#' @title .weightPeaks
#'
#' @description
#' Weight each peak by normalizing arrays by cyclic loess
#'
#' @param counts peak-level accessibility count matrix
#' @param nSamples the number of peaks used for loess fitting
#' @param family.loess if "gaussian" fitting is by least-squares, and if
#' "symmetric" a re-descending M estimator is used with Tukey's biweight function
#' @param span loess parameter, controls the degree of smoothing
#' @importFrom affy normalize.loess
#' @author Jiayi Wang
#' @noRd

.weightPeaks <- function(counts,
    nSample=1e4,
    nBins=100,
    family.loess="symmetric",
    span=0.3) {

    if(nrow(counts) <= nSample) {
        res <- affy::normalize.loess(counts+1L, span=span,
            subset=1:nrow(counts), family.loess=family.loess)
    } else {
        allAvg <- log2(rowMeans(counts+1L))
        bins <- cut(allAvg,
            breaks = seq(min(allAvg), max(allAvg), (max(allAvg)-min(allAvg))/nBins),
            include.lowest = TRUE)
        idx <- unlist(sapply(seq_len(length(levels(bins))), \(i) {
            ids <- which(bins==levels(bins)[i])
            if (length(ids) > 1)
                sample(ids,
                    size = min(length(ids), round(nSample/nBins)))
            else if (length(ids)==1)
                ids
            else NULL
        }))
        res <- affy::normalize.loess(counts+1L, span=span,
            subset=idx, family.loess=family.loess)
        }

}



.getOverlapCounts <- function(peakRanges,
    atacFrag,
    fragWeight = FALSE,
    peakWeight = FALSE,
    insertWeight =FALSE,
    cuts=c(0,120,300,500),
    genome,
    overlap = c("any", "start", "end", "within", "equal"),
    smooth = FALSE,
    aRange = 1.5,
    nWidthBins = 30,
    nGCBins = 10,
    motifRanges = NULL,
    profiles = NULL,
    ...
) {

    overlap <- match.arg(overlap)
    frags <- lapply(atacFrag, function(dt) {
        list(chr=dt$seqnames, start=as.integer(dt$start), end=as.integer(dt$end))
    })

    if (fragWeight) {
        frags <- .weightFragments(frags,
            genome = genome,
            smooth = smooth,
            nGCBins = nGCBins,
            nWidthBins = nWidthBins,
            aRange = aRange)
    }

    for (n in names(frags)) {
        frags[[n]]$type <- .getType(frags[[n]]$end - frags[[n]]$start + 1L,
                                    cuts = cuts)
    }
    # the types that are observed, in order of appearance
    types <- unique(unlist(lapply(frags, function(f) unique(f$type[!is.na(f$type)]))))
    nTypes <- if (length(types)) max(types) else 0L

    stats <- lapply(frags, function(f) {
        .fragOverlapStats(f$chr, f$start, f$end, peakRanges, w = f$w,
                          type = f$type, nTypes = nTypes, overlap = overlap)
    })

    bySample <- function(FUN) {
        mat <- do.call(cbind, lapply(stats, FUN))
        colnames(mat) <- names(frags)
        mat
    }
    allCounts <- list(
        counts = bySample(\(x) x$counts),
        mean_width = bySample(\(x) x$mean_width),
        median_width = bySample(\(x) x$median_width))
    for (i in types) {
        allCounts[[paste0("type_", i)]] <- bySample(\(x) x$types[, i])
    }

    if (peakWeight) {
        allCounts[["counts"]] <- .weightPeaks(allCounts[["counts"]])
        allCounts[["type_1"]] <- .weightPeaks(allCounts[["type_1"]])
    }
    return(SummarizedExperiment(assays = allCounts, rowRanges = peakRanges))
}

.coerceFragStyle <- function(dt, genome, coerceToGenome = TRUE) {
    sn <- dt$seqnames
    lvls <- if (is.factor(sn)) levels(sn) else unique(as.character(sn))
    tmp <- GRanges(lvls, IRanges(1L, 1L))
    newlvls <- as.character(seqnames(
        .coerceSeqlevelsStyle(tmp, genome = genome,
                              coerceToGenome = coerceToGenome)))
    sn <- if (is.factor(sn)) as.integer(sn) else match(as.character(sn), lvls)
    data.table(seqnames=factor(newlvls[sn], levels=unique(newlvls)),
               start=as.integer(dt$start), end=as.integer(dt$end))
}

#' @title Count (Weighted) Fragments in Peak Regions
#'
#' @description
#' Count the number of fragments in each peak region, with or without
#' fragment-level and peak-level weighting (normalization).
#'
#' @param atac The ATAC-seq fragments, one entry per sample. Either a named
#' \code{list} of \code{data.table}s (or \code{data.frame}s) with
#' \code{seqnames} (or \code{chr}), \code{start} and \code{end} columns; a named
#' \code{list} of \code{GRanges} or a \code{\link[GenomicRanges]{GRangesList}};
#' or a named character vector of file paths. Recognized file formats are
#' \code{.bam} (paired-end; fragments are assembled from read pairs and
#' ATAC-shifted), \code{.bed}/\code{.tsv}/\code{.txt} (optionally
#' \code{.gz}-compressed; the first three columns are read as chromosome, start
#' and end, and leading \code{#} comment lines are skipped) and \code{.rds}
#' (holding a \code{GRanges} or a \code{data.table}). Only the coordinates are
#' used; any further columns are ignored.
#' The names are used as sample names; if absent, they are derived from the file
#' names. For a single sample the bare object may be passed unwrapped, i.e. one
#' \code{data.table}/\code{data.frame}, one \code{GRanges}, or one file path.
#' @param ranges A \code{GRanges} or \code{data.table} object containing peak regions.
#' @param genome A \code{BSgenome} object or string (e.g., "hg38") for GC content.
#' @param fragWeight Logical; whether to apply fragment-level bias correction.
#' @param peakWeight Logical; whether to apply cyclic loess normalization on counts.
#' @param resize Logical; whether to resize peak ranges to a fixed width.
#' @param width Integer; width to resize peaks to if \code{resize=TRUE}.
#' @param nWidthBins,nGCBins Integer; number of bins for fragment weighting.
#' @param cuts Numeric vector; fragment length thresholds for classification.
#' @param minFrag,maxFrag Integer; fragment length filters.
#' @param smooth Logical; whether to apply smoothing on fragment weights.
#' @param aRange Numeric; bandwidth for smoothing.
#' @param coerceToGenome Logical; whether to coerce the seqlevels style
#' (e.g. UCSC vs Ensembl) of \code{ranges}/\code{atacFrag} to match \code{genome}.
#' Chromosome filtering (e.g. to standard chromosomes for a given species) is
#' left to the caller; see the package vignette for the recommended way to do
#' this with \code{\link[GenomeInfoDb]{keepStandardChromosomes}} before calling
#' this function.
#' @param ... Additional arguments passed to internal weighting functions.
#' @author Jiayi Wang
#' @return A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object
#' containing assays for different fragment types.
#' @import SummarizedExperiment
#' @importFrom fields smooth.2d
#' @importFrom data.table as.data.table
#' @importFrom GenomicRanges findOverlaps GPos resize GRanges
#' @importFrom GenomeInfoDb seqlengths seqlengths<-
#' @importFrom Rsamtools FaFile
#'
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
#'   library(BSgenome.Hsapiens.UCSC.hg38)
#'   library(SummarizedExperiment)
#'   data(NR3C1example, package = "weightedMotifAccess")
#'   peaks <- rowRanges(peakSE)
#'   set.seed(1)
#'   idx <- sample(length(peaks), 200, replace = TRUE)
#'   frag <- data.table::data.table(
#'     seqnames = as.character(GenomicRanges::seqnames(peaks))[idx],
#'     start    = GenomicRanges::start(peaks)[idx],
#'     end      = GenomicRanges::start(peaks)[idx] + 199L
#'   )
#'   se <- getWeightedCounts(atac = list(S1 = frag),
#'                           ranges = peaks, genome = BSgenome.Hsapiens.UCSC.hg38)
#'   se
#' }
#' @export
#'
getWeightedCounts <- function(
    atac,
    ranges,
    genome,
    fragWeight = FALSE,
    peakWeight = FALSE,
    resize = FALSE,
    width = 300,
    nWidthBins = 30,
    nGCBins = 10,
    cuts = c(0, 120, 300, 500),
    minFrag = 30,
    maxFrag = 3000,
    smooth = FALSE,
    aRange = 1.5,
    coerceToGenome = TRUE,
    ...
) {
    if (!inherits(genome, c("BSgenome", "FaFile"))) {
        stop(
            "The 'genome' argument must be either a BSgenome object or an Rsamtools::FaFile."
        )
    }

    atacFrag <- .importFragments(atac)

    .sanityCheck(atacFrag, ranges)

    ranges <- .coerceSeqlevelsStyle(
        ranges,
        genome = genome,
        coerceToGenome = coerceToGenome
    )

    atacFrag <- lapply(atacFrag, .coerceFragStyle, genome = genome,
                       coerceToGenome = coerceToGenome)

    atacFrag <- .filterFrags(atacFrag, min = minFrag, max = maxFrag)

    res <- .matchSeqlevels(atacFrag, ranges)
    atacFrag <- res$atacFrag
    ranges <- res$ranges
    seqlengths(ranges) <- seqlengths(genome)[seqlevels(ranges)]

    if (resize) {
        ranges <- .resizeRanges(peakRanges = ranges, width = width)
    }

    asy <- .getOverlapCounts(
        peakRanges = ranges,
        atacFrag = atacFrag,
        fragWeight = fragWeight,
        cuts = cuts,
        genome = genome,
        smooth = smooth,
        aRange = aRange,
        nWidthBins = nWidthBins,
        nGCBins = nGCBins,
        peakWeight = peakWeight,
        ...
    )

    asy
}





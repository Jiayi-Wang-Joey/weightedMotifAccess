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

# number of fragment types defined by `cuts` (see .getType)
.nTypes <- function(cuts) length(cuts) + (cuts[1] != 0)

# Quantiles (type 7, as stats::quantile) of a sample given as unique values `x` 
# with their counts `n`, without expanding it.
.wquantile <- function(x, n, probs) {
    o <- order(x)
    x <- x[o]
    cs <- cumsum(as.numeric(n[o]))
    index <- 1 + (cs[length(cs)] - 1) * probs
    lo <- floor(index)
    hi <- ceiling(index)
    at <- function(k) x[findInterval(k, cs, left.open = TRUE) + 1L]
    qs <- at(lo)
    xh <- at(hi)
    i <- which(index > lo & xh != qs)
    h <- (index - lo)[i]
    qs[i] <- (1 - h) * qs[i] + h * xh[i]
    qs
}

# Reads a sample (see .importFragment) and reduces it to the bare vectors
# chr (factor), start and end of the fragments that pass the length filter and 
# that are on a sequence of `rangeSeq` (after coercing the style of the seqlevels
# to that of the genome). This is done in a way that avoids copies of the data,
# since this is called on each sample, which are potentially many and large.
.prepFrag <- function(dt, genome, coerceToGenome, minFrag, maxFrag, rangeSeq) {
    sn <- dt$seqnames
    st <- as.integer(dt$start)
    en <- as.integer(dt$end)
    rm(dt)
    if (!is.factor(sn)) sn <- factor(sn)
    lvls <- levels(sn)
    newlvls <- as.character(seqnames(
        .coerceSeqlevelsStyle(GRanges(lvls, IRanges(1L, 1L)), genome = genome,
                              coerceToGenome = coerceToGenome)))
    ci <- as.integer(sn)
    rm(sn)
    w <- en - st + 1L
    keep <- w >= minFrag & w <= maxFrag & (newlvls %in% rangeSeq)[ci]
    rm(w)
    ci <- ci[keep]
    st <- st[keep]
    en <- en[keep]
    rm(keep)
    # drop the unused levels
    used <- which(tabulate(ci, length(lvls)) > 0L)
    map <- integer(length(lvls))
    map[used] <- seq_along(used)
    ci <- map[ci]
    list(chr = structure(ci, levels = newlvls[used], class = "factor"),
         start = st, end = en)
}

# Tn5 bias (100*log2 of the odds ratio, as computed by 
# tn5bias::getSequenceTn5Bias at the insertion site) at each position covered by
# the peaks, computed once for all samples. The sequences are extracted with a 
# flank (the bias of a position depends on the sequence up to 9 bp away, as 
# verified empirically; we use 10), so that the values are the same as when 
# computing the bias along the whole genome. The values are integers 
# (100*log2 of the odds ratio), which is also how they are stored. Returns the bias values (`vals`), and for each sequence the merged 
# peaks (`start`, `end`), together with the start of the extracted sequence 
# (`fstart`) and its offset (`off`) in `vals`, to look up positions.
.tn5Lookup <- function(peaks, genome, scale = 1, BPPARAM = SerialParam(), 
                       flank = 10L) {
    slen <- seqlengths(GenomeInfoDb::seqinfo(genome))
    rr <- reduce(granges(peaks), ignore.strand = TRUE)
    chr <- as.character(seqnames(rr))
    L <- unname(slen[chr])
    st <- pmax(start(rr), 1L)
    en <- pmin(end(rr), L)
    ok <- !is.na(L) & st <= en
    chr <- chr[ok]; st <- st[ok]; en <- en[ok]; L <- L[ok]
    fs <- pmax(st - flank, 1L)
    fe <- pmin(en + flank, L)
    seqs <- Biostrings::getSeq(genome, GRanges(chr, IRanges(fs, fe)))
    b <- tn5bias::getSequenceTn5Bias(seqs, nthreads = BPPARAM, 
                                     asInteger = TRUE, shift = TRUE, 
                                     scale = scale, verbose = FALSE)
    off <- cumsum(c(0, as.numeric(fe - fs + 1L)))[seq_along(chr)]
    rm(seqs)
    per <- split(seq_along(chr), factor(chr, unique(chr)))
    vals <- unlist(b, use.names = FALSE)
    stopifnot(is.integer(vals))
    list(vals = vals,
         chr = lapply(per, function(i) list(start = st[i], end = en[i], 
                                            fstart = fs[i], off = off[i])))
}

# Looks up the Tn5 bias (see .tn5Lookup) at positions `pos` of the sequences 
# `chr` (a factor), NA for the positions that are not in a peak.
.lookupBias <- function(chr, pos, lk) {
    out <- rep(NA_integer_, length(pos))
    ci <- as.integer(chr)
    for (ch in intersect(levels(chr), names(lk$chr))) {
        i <- which(ci == match(ch, levels(chr)))
        r <- lk$chr[[ch]]
        p <- pos[i]
        k <- findInterval(p, r$start)
        ok <- k > 0L & p <= r$end[pmax(k, 1L)]
        k <- k[ok]
        out[i[ok]] <- lk$vals[r$off[k] + (p[ok] - r$fstart[k]) + 1]
    }
    out
}

# Adds to a prepared sample (see .prepFrag) the integer data on which the 
# weights are based, in `v1` (and `v2`):
# * biasType="gc": the number of G/C nucleotides in each fragment. The 
#   fragments are trimmed to the genome, and those for which this cannot be 
#   computed (e.g. that are not on the genome) are dropped.
# * biasType="tn5": the Tn5 bias at the start (`v1`) and end (`v2`) of each 
#   fragment, which are taken to be the insertion sites, as looked up in `lk` 
#   (see .tn5Lookup). Only the insertions within peaks have a bias (the others 
#   are NA and ignored), and the fragments with no insertion in a peak are 
#   dropped.
.sampleBias <- function(s, genome, biasType, lk) {
    if (biasType == "tn5") {
        s$v1 <- .lookupBias(s$chr, s$start, lk)
        s$v2 <- .lookupBias(s$chr, s$end, lk)
        keep <- which(!(is.na(s$v1) & is.na(s$v2)))
        if (length(keep) < length(s$v1)) 
            s <- lapply(s, function(x) x[keep])
        return(s)
    }
    gc <- .gcContent(genome, list(s))[[1]]
    if (anyNA(gc)) {
        ok <- which(!is.na(gc))
        s <- list(chr = s$chr[ok], start = s$start[ok], end = s$end[ok])
        gc <- gc[ok]
    }
    len <- unname(seqlengths(GenomeInfoDb::seqinfo(genome))[levels(s$chr)])[
        as.integer(s$chr)]
    # as in trim(): fragments are clipped to the sequence
    if (any(s$start < 1L)) s$start <- pmax(s$start, 1L)
    if (any(s$end > len)) s$end <- pmin(s$end, len)
    s$v1 <- as.integer(round(gc * (s$end - s$start + 1L)))
    s
}

# The value on which the second dimension of the weight bins is based, from the
# fragment width and the integer data of .sampleBias
.biasValue <- function(w, v, biasType) if (biasType == "gc") v / w else v

# Number of fragments (or insertions) of a sample having each combination of 
# width and bias data (v). This is what is needed to compute the weights, and
# is (much) smaller than the data itself.
.sampleTable <- function(s, biasType) {
    wd <- s$end - s$start + 1L
    tab <- function(v) {
        d <- setDT(list(w = wd, v = v))
        d <- d[!is.na(v), list(n = .N), by = c("w", "v")]
    }
    if (is.null(s$v2)) return(tab(s$v1))
    d <- rbindlist(list(tab(s$v1), tab(s$v2)))
    d[, list(n = sum(n)), by = c("w", "v")]
}

# joint (width, bias) bin of fragments
.fragBins <- function(w, val, brk) {
    wb <- cut(w, breaks = brk$w, include.lowest = TRUE, labels = FALSE)
    (wb - 1L) * (length(brk$v) - 1L) +
        cut(val, breaks = brk$v, include.lowest = TRUE, labels = FALSE)
}

#' @title Fragment Weighting for Bias Correction
#'
#' @description
#' Internal function to compute weights based on Fragment Length and GC content
#' (or Tn5 bias) bins to align sample frequencies. Fragments are binned 
#' according to their length and GC content (by quantile binning), and the 
#' weight of a fragment is the (across-sample) mean frequency of its bin 
#' divided by the frequency of its bin in its own sample.
#'
#' @param tabs A \code{list} (one element per sample) of the tables of 
#'   \code{.sampleTable}.
#' @param biasType Either "gc" or "tn5".
#' @param smooth Logical; whether to apply 2D smoothing to weights.
#' @param nWidthBins,nGCBins Integer; number of bins for FL and GC (or bias).
#' @param aRange Numeric; bandwidth for smoothing.
#' @return A list with the bin breaks (`breaks`) and the matrix of weights of 
#'   each bin (columns) in each sample (rows).
#' @author Jiayi Wang
#' @importFrom fields smooth.2d
#' @noRd
.weightFragments <- function (tabs,
    biasType = "gc",
    smooth = FALSE,
    nWidthBins=30,
    nGCBins=10,
    aRange=0) {

    all <- rbindlist(tabs)
    if (nrow(all) == 0L) stop("No fragments left to count after filtering.")
    wt <- all[, list(n = sum(n)), by = "w"]
    vt <- data.table(val = .biasValue(all$w, all$v, biasType), n = all$n)
    vt <- vt[, list(n = sum(n)), by = "val"]
    rm(all)
    brk <- list(
        w = unique(.wquantile(wt$w, wt$n, seq(0, 1, by = 1 / nWidthBins))),
        v = unique(.wquantile(vt$val, vt$n, seq(0, 1, by = 1 / nGCBins))))
    nW <- length(brk$w) - 1L
    nG <- length(brk$v) - 1L

    # counts per sample & joint bin
    counts <- t(vapply(tabs, function(tb) {
        b <- .fragBins(tb$w, .biasValue(tb$w, tb$v, biasType), brk)
        agg <- rowsum(tb$n, b)
        out <- integer(nW * nG)
        out[as.integer(rownames(agg))] <- agg[, 1]
        out
    }, integer(nW * nG)))
    present <- counts > 0L
    freq <- (counts + 1L) / (rowSums(counts) + 1L)
    # mean frequency of each bin across the samples in which it is observed
    meanFreq <- colSums(freq * present) / pmax(colSums(present), 1L)
    weights <- rep(meanFreq, each=nrow(freq)) / freq

    if (smooth) {
        for (i in seq_len(nrow(weights))) {
            cells <- which(present[i,])
            sm <- smooth.2d(log2(weights[i,cells]),
                x=cbind((cells-1L) %/% nG + 1L, (cells-1L) %% nG + 1L),
                surface=FALSE, nrow=nW, ncol=nG, aRange=aRange)
            # matrix of (widthBin, GCBin) -> same order as the joint bins
            weights[i,] <- 2^as.vector(t(sm))
        }
    }
    list(breaks = brk, weights = weights)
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



# Loads a sample and, if needed for the weighting, the data for the bias.
.loadSample <- function(x, cfg) {
    s <- .prepFrag(.importFragment(x), cfg$genome, cfg$coerceToGenome,
                   cfg$minFrag, cfg$maxFrag, cfg$rangeSeq)
    if (cfg$fragWeight) s <- .sampleBias(s, cfg$genome, cfg$biasType, 
                                         cfg$tn5lk)
    s
}

# First pass: the table of the data on which the weights are based
.pass1Sample <- function(x, cfg) {
    s <- .loadSample(x, cfg)
    list(tab = .sampleTable(s, cfg$biasType), levels = levels(s$chr))
}

# Counts the fragments (or insertions) of a loaded sample in the peaks, with the
# weights of the sample `k` of `winfo` (see .weightFragments) if not NULL.
.countSample <- function(s, k, winfo, peaks, cfg, cuts, overlap, insertions) {
    wd <- s$end - s$start + 1L
    type <- .getType(wd, cuts = cuts)
    typeOrder <- unique(type[!is.na(type)])
    w <- w2 <- NULL
    if (!is.null(winfo)) {
        wrow <- winfo$weights[k, ]
        w <- wrow[.fragBins(wd, .biasValue(wd, s$v1, cfg$biasType), 
                            winfo$breaks)]
        if (!is.null(s$v2)) 
            w2 <- wrow[.fragBins(wd, s$v2, winfo$breaks)]
    }
    st <- .fragOverlapStats(s$chr, s$start, s$end, peaks, w = w, w2 = w2,
                            type = type, nTypes = .nTypes(cuts), 
                            overlap = overlap, insertions = insertions)
    list(stats = st, typeOrder = typeOrder, levels = levels(s$chr))
}

# Second pass: loads a sample and counts it
.pass2Sample <- function(x, k, winfo, peaks, cfg, cuts, overlap, insertions) {
    .countSample(.loadSample(x, cfg), k, winfo, peaks, cfg, cuts, overlap,
                 insertions)
}

# Counts the fragments (or insertions) of all the samples in the peaks, one 
# sample at a time to keep the memory usage low. If the fragments are weighted, 
# the weights depend on all the samples, and the data of the samples are 
# therefore processed twice, unless twoPass=FALSE (in which case the data of 
# all samples is kept in memory).
.getOverlapCounts <- function(sources, peakRanges, genome, coerceToGenome, 
    minFrag, maxFrag,
    fragWeight = FALSE,
    peakWeight = FALSE,
    insertions = FALSE,
    biasType = "gc",
    tn5Scale = 1,
    twoPass = TRUE,
    BPPARAM = SerialParam(),
    cuts=c(0,120,300,500),
    overlap = c("any", "start", "end", "within", "equal"),
    smooth = FALSE,
    aRange = 1.5,
    nWidthBins = 30,
    nGCBins = 10,
    ...
) {
    overlap <- match.arg(overlap)
    cfg <- list(genome = genome, coerceToGenome = coerceToGenome, 
                minFrag = minFrag, maxFrag = maxFrag, fragWeight = fragWeight,
                rangeSeq = unique(as.character(seqnames(peakRanges))),
                biasType = biasType)
    if (fragWeight && biasType == "tn5")
        cfg$tn5lk <- .tn5Lookup(peakRanges, genome, tn5Scale, BPPARAM)
    ks <- seq_along(sources)
    
    if (!fragWeight) {
        res <- bplapply(ks, function(k, ...) 
            .pass2Sample(sources[[k]], k, NULL, ...), peaks = peakRanges, 
            cfg = cfg, cuts = cuts, overlap = overlap, insertions = insertions,
            BPPARAM = BPPARAM)
    } else if (twoPass) {
        tabs <- bplapply(sources, .pass1Sample, cfg = cfg, BPPARAM = BPPARAM)
        winfo <- .weightFragments(lapply(tabs, `[[`, "tab"), biasType = biasType,
                                  smooth = smooth, nWidthBins = nWidthBins,
                                  nGCBins = nGCBins, aRange = aRange)
        rm(tabs)
        res <- bplapply(ks, function(k, ...) 
            .pass2Sample(sources[[k]], k, ...), winfo = winfo, 
            peaks = peakRanges, cfg = cfg, cuts = cuts, overlap = overlap, 
            insertions = insertions, BPPARAM = BPPARAM)
    } else {
        samples <- lapply(sources, .loadSample, cfg = cfg)
        winfo <- .weightFragments(lapply(samples, .sampleTable, 
                                         biasType = biasType), 
                                  biasType = biasType, smooth = smooth, 
                                  nWidthBins = nWidthBins, nGCBins = nGCBins, 
                                  aRange = aRange)
        res <- vector("list", length(samples))
        for (k in ks) {
            res[[k]] <- .countSample(samples[[k]], k, winfo, peakRanges, cfg, 
                                     cuts, overlap, insertions)
            samples[k] <- list(NULL)
        }
    }

    # the types that are observed, in order of appearance
    types <- unique(unlist(lapply(res, `[[`, "typeOrder")))
    # only the peaks on a sequence on which there are fragments are kept
    keep <- as.character(seqnames(peakRanges)) %in% 
        unique(unlist(lapply(res, `[[`, "levels")))
    peakRanges <- peakRanges[keep]
    stats <- lapply(res, `[[`, "stats")
    rm(res)

    bySample <- function(FUN) {
        mat <- do.call(cbind, lapply(stats, FUN))[keep, , drop = FALSE]
        colnames(mat) <- names(sources)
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
#' @param insertions Logical; whether to count insertion events rather than 
#' fragments. If \code{TRUE}, the start and the end of each fragment are taken
#' to be the (already shifted) insertion sites, and are counted separately (so 
#' that a fragment can contribute up to two counts to a peak, or one count 
#' to each of two peaks). The fragment lengths (and types) of the assays are 
#' still those of the fragments from which the insertions come. Only the 
#' \code{"any"} overlap type applies to insertions. Note that, for the 
#' \code{.bed}/\code{.tsv}/\code{.txt} files, the start position is taken to 
#' be 0-based (as in the BED format) and converted to 1-based, so that the 
#' coordinates of the two insertion sites are \code{start+1} and \code{end}.
#' @param biasType The type of bias used (along with the fragment length) to 
#' weigh the fragments if \code{fragWeight=TRUE}: either "gc" for the GC content
#' of the fragment, or "tn5" for the Tn5 bias of the insertion site (computed 
#' with \code{\link[tn5bias]{getSequenceTn5Bias}}, as in 
#' \code{\link[tn5bias]{getFragmentEndBias}}). The latter requires 
#' \code{insertions=TRUE}, in which case each insertion is weighted according 
#' to the bias at its own site and the length of its fragment. Only the 
#' insertions within the peaks are considered (they are the only ones that are 
#' counted, and the only ones from which the weights are estimated), so that the
#' bias is computed only once for each position covered by the peaks, and then 
#' looked up.
#' @param tn5Scale The scale of the Tn5 bias (see 
#' \code{\link[tn5bias]{estimateBiasScale}}). Ignored unless 
#' \code{biasType="tn5"}.
#' @param twoPass Logical; whether to process the data in two passes when 
#' \code{fragWeight=TRUE}. The weights depend on all samples, so that they can 
#' not be computed without either keeping the fragments of all samples in memory
#' or reading them twice. By default (\code{twoPass=TRUE}), the first pass 
#' reads each sample to tabulate the data from which the weights are computed
#' (this can be done in parallel, see \code{BPPARAM}), and a second pass reads 
#' the samples again to count the weighted fragments, so that at most one 
#' sample per worker is in memory at any time. With \code{twoPass=FALSE}, each 
#' sample is read only once, but the (compact) fragments of all samples are 
#' held in memory. This is faster if memory allows, and \code{BPPARAM} is then 
#' not used. Without weighting, each sample is read once and then discarded, 
#' whatever the value of \code{twoPass}.
#' @param BPPARAM A \code{\link[BiocParallel]{BiocParallelParam}} object 
#' defining how to parallelize the processing of the samples. Note that 
#' each worker holds a sample in memory.
#' @param ... Additional arguments passed to internal functions (e.g. 
#' \code{overlap}, the type of overlap, which can be "any" (default), "start",
#' "end", "within" or "equal").
#' @author Jiayi Wang
#' @return A \code{\link[SummarizedExperiment]{SummarizedExperiment}} object
#' containing assays for different fragment types.
#' @import SummarizedExperiment
#' @importFrom fields smooth.2d
#' @importFrom data.table as.data.table
#' @importFrom GenomicRanges findOverlaps GPos resize GRanges
#' @importFrom GenomeInfoDb seqlengths seqlengths<-
#' @importFrom Rsamtools FaFile
#' @importFrom BiocParallel bplapply SerialParam
#' @importFrom data.table setDT rbindlist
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
    insertions = FALSE,
    biasType = c("gc", "tn5"),
    tn5Scale = 1,
    twoPass = TRUE,
    BPPARAM = SerialParam(),
    ...
) {
    if (!inherits(genome, c("BSgenome", "FaFile"))) {
        stop(
            "The 'genome' argument must be either a BSgenome object or an Rsamtools::FaFile."
        )
    }
    biasType <- match.arg(biasType)
    if (!is(ranges, "GRanges")) stop("ranges should be a GRanges object")
    stopifnot(isTRUE(insertions) || isFALSE(insertions))
    if (biasType == "tn5") {
        if (!insertions) 
            stop("biasType='tn5' requires counting insertions (`insertions=TRUE`).")
        if (fragWeight && !requireNamespace("tn5bias", quietly = TRUE))
            stop("biasType='tn5' requires the 'tn5bias' package.")
    }

    sources <- .fragSources(atac)

    ranges <- .coerceSeqlevelsStyle(
        ranges,
        genome = genome,
        coerceToGenome = coerceToGenome
    )
    seqlengths(ranges) <- seqlengths(genome)[seqlevels(ranges)]

    if (resize) {
        ranges <- .resizeRanges(peakRanges = ranges, width = width)
    }

    .getOverlapCounts(
        sources = sources,
        peakRanges = ranges,
        genome = genome,
        coerceToGenome = coerceToGenome,
        minFrag = minFrag,
        maxFrag = maxFrag,
        fragWeight = fragWeight,
        peakWeight = peakWeight,
        insertions = insertions,
        biasType = biasType,
        tn5Scale = tn5Scale,
        twoPass = twoPass,
        BPPARAM = BPPARAM,
        cuts = cuts,
        smooth = smooth,
        aRange = aRange,
        nWidthBins = nWidthBins,
        nGCBins = nGCBins,
        ...
    )
}

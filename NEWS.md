# weightedMotifAccess 0.99.1

* `getWeightedCounts()` now processes the samples one at a time and keeps only 
  compact vectors in memory, which greatly reduces its memory usage (it no 
  longer grows with the number of samples with the default `twoPass=TRUE`). With `fragWeight=TRUE`, the weights are computed from
  an exact tabulation of the (fragment length, bias) values of each sample, 
  hence the output is unchanged. By default (`twoPass=TRUE`) the samples are
  read twice for this (the first pass, which only needs to keep a small table 
  per sample, and the second pass can be parallelized with `BPPARAM`), and 
  `twoPass=FALSE` reads them once but keeps their fragments in memory.
* `getWeightedCounts()`: new `insertions` argument to count insertion events 
  (the two ends of the fragments) rather than fragments, and new `biasType` 
  (and `tn5Scale`) arguments to weigh the insertions on the basis of the Tn5 
  bias of their insertion site (computed with `tn5bias`, once for each position
  covered by the peaks, with only the insertions in peaks being used) instead of 
  the GC content of the fragments.
* `getWeightedCounts()`: the start of the fragments read from `.bed`/`.tsv`/
  `.txt` files is now taken to be 0-based (as in the BED format) and converted 
  to 1-based, consistently with the other types of input.
* `getWeightedCounts()`: the `files` and `atacFrag` arguments are replaced by a
  single `atac` argument which accepts multiple inputs.
* Faster `weightedInsertions()`, `getWeightedCounts()` and 
  `peakCountsFromFrags()`using Rcpp
* fixed missing size filtering in `getWeightedCounts()`
* adding missing helper functions needed by `peakCountsFromBAM()`

# weightedMotifAccess 0.99.0

* Initial version.
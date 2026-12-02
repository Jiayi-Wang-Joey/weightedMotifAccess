# weightedMotifAccess 0.99.2

* cleaned up unnecessary memory in `getWeightedCounts()` and added a twoPass 
  mode (default on). Also added an option to count insertion sites and 
  compute tn5 bias instead of GC

# weightedMotifAccess 0.99.1

* `getWeightedCounts()`: the `files` and `atacFrag` arguments are replaced by a
  single `atac` argument which accepts multiple inputs.
* Faster `weightedInsertions()`, `getWeightedCounts()` and 
  `peakCountsFromFrags()`using Rcpp
* fixed missing size filtering in `getWeightedCounts()`
* adding missing helper functions needed by `peakCountsFromBAM()`

# weightedMotifAccess 0.99.0

* Initial version.

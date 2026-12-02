// Compiled helpers shared by getWeightedCounts() and weightedInsertions().
//
// They all work on integer coordinates sorted along a chromosome, and replace
// the corresponding generic (but much slower) GenomicRanges/Views/data.table
// operations.
#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <vector>
using namespace Rcpp;

// Insertion counts in fixed-width windows, returned as the CSC representation
// of a (W x nWindows) matrix: one column per window, rows being the 0-based
// positions within the window (reversed for windows with rev=TRUE).
//
// pos:    sorted insertion positions (one chromosome)
// wstart: window starts
// [[Rcpp::export(name=".windowCounts")]]
List windowCounts(IntegerVector pos, IntegerVector wstart, LogicalVector rev,
                  int W) {
  R_xlen_t n = wstart.size();
  if (rev.size() != n) stop("`rev` and `wstart` should have the same length");
  const int *p = pos.begin(), *pe = pos.end();

  // first pass: window boundaries within `pos`, and number of distinct
  // positions (i.e. non-zero entries) in each window
  std::vector<const int *> lo(n), hi(n);
  IntegerVector colptr(n + 1);
  double nnz = 0;
  for (R_xlen_t k = 0; k < n; ++k) {
    int s = wstart[k];
    lo[k] = std::lower_bound(p, pe, s);
    hi[k] = std::upper_bound(lo[k], pe, s + W - 1);
    int d = 0;
    for (const int *q = lo[k]; q < hi[k]; ++q)
      if (q == lo[k] || *q != *(q - 1)) ++d;
    nnz += d;
    if (nnz > INT_MAX) stop("Too many non-zero entries for a sparse matrix");
    colptr[k + 1] = (int)nnz;
  }

  // second pass: fill
  IntegerVector ri((R_xlen_t)nnz);
  NumericVector xv((R_xlen_t)nnz);
  for (R_xlen_t k = 0; k < n; ++k) {
    int s = wstart[k], e = s + W - 1;
    int j = colptr[k];
    for (const int *q = lo[k]; q < hi[k];) {
      int v = *q, c = 0;
      while (q < hi[k] && *q == v) { ++c; ++q; }
      ri[j] = rev[k] ? (e - v) : (v - s);
      xv[j++] = c;
    }
    if (rev[k]) {  // restore ascending row order
      std::reverse(ri.begin() + colptr[k], ri.begin() + colptr[k + 1]);
      std::reverse(xv.begin() + colptr[k], xv.begin() + colptr[k + 1]);
    }
  }
  return List::create(_["p"] = colptr, _["i"] = ri, _["x"] = xv);
}

// Weighted sum of each column of a CSC matrix (p, i, x), where column k is
// weighted by the column wcol[k] (1-based) of the dense matrix `w` (which has
// as many rows as the sparse matrix). Columns with an NA index get 0.
// [[Rcpp::export(name=".weightedColSums")]]
NumericVector weightedColSums(IntegerVector p, IntegerVector i, NumericVector x,
                              NumericMatrix w, IntegerVector wcol) {
  R_xlen_t n = p.size() - 1;
  if (wcol.size() != n) stop("`wcol` should have one entry per column");
  R_xlen_t nr = w.nrow();
  NumericVector out(n);
  for (R_xlen_t k = 0; k < n; ++k) {
    if (wcol[k] == NA_INTEGER) continue;  // no weights: ignored
    if (wcol[k] < 1 || wcol[k] > w.ncol()) stop("`wcol` out of range");
    const double *wc = &w[(wcol[k] - 1) * nr];
    double s = 0;
    for (int j = p[k]; j < p[k + 1]; ++j) s += wc[i[j]] * x[j];
    out[k] = s;
  }
  return out;
}

// Index of ranges (sorted by start) for finding the ones overlapping a query
// range of a given type: 0=any, 1=within (range within the query), 2=equal,
// 3=start, 4=end (as in GenomicRanges::findOverlaps with the ranges as query).
// The candidates are bounded using the sorted starts and the running maximum
// of the ends, and then confirmed with ok().
struct RangeIndex {
  const int *s, *send;
  const IntegerVector &fe;
  std::vector<int> maxEnd;
  int mode;
  RangeIndex(const IntegerVector &fs, const IntegerVector &fe_, int mode_)
    : s(fs.begin()), send(fs.end()), fe(fe_), mode(mode_) {
    if (mode < 0 || mode > 4) stop("Unknown overlap mode");
    if (mode == 0 || mode == 4) {
      maxEnd.resize(fs.size());
      int m = INT_MIN;
      for (R_xlen_t i = 0; i < fs.size(); ++i) {
        m = std::max(m, fe[i]);
        maxEnd[i] = m;
      }
    }
  }
  // candidate indices [lo, hi) for the query range [a, b]
  void bounds(int a, int b, R_xlen_t &lo, R_xlen_t &hi) const {
    hi = std::upper_bound(s, send, b) - s;  // starts <= b
    switch (mode) {
      case 0: lo = std::lower_bound(maxEnd.begin(), maxEnd.end(), a) - maxEnd.begin(); break;
      case 4: lo = std::lower_bound(maxEnd.begin(), maxEnd.end(), b) - maxEnd.begin(); break;
      case 1: lo = std::lower_bound(s, send, a) - s; break;
      default:  // equal, start
        lo = std::lower_bound(s, send, a) - s;
        hi = std::min(hi, (R_xlen_t)(std::upper_bound(s, send, a) - s));
    }
  }
  bool ok(R_xlen_t i, int a, int b) const {
    switch (mode) {
      case 0: return fe[i] >= a;
      case 1: return fe[i] <= b;
      case 3: return true;
      default: return fe[i] == b;  // equal, end
    }
  }
};

// Aggregates the (weighted) ranges overlapping each of a set of query ranges,
// the ranges being given by start and end coordinates sorted by start (one
// chromosome). For each query range it returns the sum of the weights, the
// sum of weights per range type, and the mean and median width of the
// overlapping ranges. Points (start == end) are valid ranges, which makes this
// a counter of insertions per region.
//
// fs, fe:  start and end of the ranges, sorted by start
// w:       weights of the ranges (if of length 0, all weights are 1)
// ftype:   integer type (in 1..nTypes) of each range; types outside of that
//          interval (including NA) are not tallied. Ignored if nTypes==0.
// ps, pe:  start and end of the query ranges (need not be sorted)
// mode:    overlap type (see RangeIndex)
// widths:  whether to compute the mean and median widths
// fw:      if of non-zero length, the width to attribute to each range (e.g.
//          that of the fragment from which an insertion comes) in the mean and
//          median widths, instead of the width of the range itself
// [[Rcpp::export(name=".overlapStats")]]
List overlapStats(IntegerVector fs, IntegerVector fe, NumericVector w,
                  IntegerVector ftype, int nTypes, IntegerVector ps,
                  IntegerVector pe, int mode, bool widths, IntegerVector fw) {
  R_xlen_t nf = fs.size(), np = ps.size();
  if (fe.size() != nf) stop("`fs` and `fe` should have the same length");
  if (pe.size() != np) stop("`ps` and `pe` should have the same length");
  bool useW = w.size() > 0, useT = nTypes > 0;
  if (useW && w.size() != nf) stop("`w` should be empty or as long as `fs`");
  if (useT && ftype.size() != nf) stop("`ftype` should be as long as `fs`");
  bool useFw = fw.size() > 0;
  if (useFw && fw.size() != nf) stop("`fw` should be empty or as long as `fs`");
  RangeIndex idx(fs, fe, mode);

  NumericVector counts(np), meanW(widths ? np : 0), medW(widths ? np : 0);
  NumericMatrix types(np, nTypes);
  std::vector<int> buf;
  for (R_xlen_t k = 0; k < np; ++k) {
    int a = ps[k], b = pe[k];
    R_xlen_t lo, hi;
    idx.bounds(a, b, lo, hi);
    double cnt = 0, sw = 0;
    buf.clear();
    for (R_xlen_t i = lo; i < hi; ++i) {
      if (!idx.ok(i, a, b)) continue;
      double wi = useW ? w[i] : 1.0;
      cnt += wi;
      if (useT && ftype[i] != NA_INTEGER && ftype[i] >= 1 && ftype[i] <= nTypes)
        types(k, ftype[i] - 1) += wi;
      if (widths) {
        int wd = useFw ? fw[i] : fe[i] - fs[i] + 1;
        sw += wd;
        buf.push_back(wd);
      }
    }
    counts[k] = cnt;
    if (widths && !buf.empty()) {
      size_t n = buf.size(), h = n / 2;
      meanW[k] = sw / n;
      std::nth_element(buf.begin(), buf.begin() + h, buf.end());
      double m = buf[h];
      if (n % 2 == 0) {
        int m1 = *std::max_element(buf.begin(), buf.begin() + h);
        m = (m + m1) / 2.0;
      }
      medW[k] = m;
    }
  }
  return List::create(_["counts"] = counts, _["mean_width"] = meanW,
                      _["median_width"] = medW, _["types"] = types);
}

// Counts, for each of a set of query ranges, the overlapping ranges of each
// group (e.g. the fragments or insertions of each cell), as the triplets of a
// sparse (query ranges x groups) matrix.
//
// fs, fe: start and end of the ranges, sorted by start
// grp:    group (1-based) of each range
// wi:     a width to attribute to each range (e.g. of the fragment from which
//         it comes); the widths of all the overlaps of a query are summed
// fid:    if of non-zero length, the (1-based) id of the fragment from which
//         each range comes, and only one overlap per fragment and query is 
//         counted
// ps, pe: start and end of the query ranges (need not be sorted)
// mode:   overlap type (see RangeIndex)
//
// Returns the (1-based) index of the query `i`, the group `j` and the number of
// overlaps `x` of the non-zero entries (ordered by i and j), and the summed
// widths `fl` of the overlaps of each query.
// [[Rcpp::export(name=".overlapGroups")]]
List overlapGroups(IntegerVector fs, IntegerVector fe, IntegerVector grp,
                   IntegerVector wi, IntegerVector fid, IntegerVector ps,
                   IntegerVector pe, int mode) {
  R_xlen_t nf = fs.size(), np = ps.size();
  if (fe.size() != nf || grp.size() != nf || wi.size() != nf)
    stop("`fs`, `fe`, `grp` and `wi` should have the same length");
  if (pe.size() != np) stop("`ps` and `pe` should have the same length");
  bool uniq = fid.size() > 0;
  if (uniq && fid.size() != nf) stop("`fid` should be empty or as long as `fs`");
  RangeIndex idx(fs, fe, mode);

  // for each fragment, the last query in which it was counted
  std::vector<R_xlen_t> last;
  if (uniq && nf > 0) last.assign(*std::max_element(fid.begin(), fid.end()) + 1, -1);
  std::vector<int> ri, rj, rx, buf;
  NumericVector fl(np);
  for (R_xlen_t k = 0; k < np; ++k) {
    int a = ps[k], b = pe[k];
    R_xlen_t lo, hi;
    idx.bounds(a, b, lo, hi);
    buf.clear();
    double sw = 0;
    for (R_xlen_t i = lo; i < hi; ++i) {
      if (!idx.ok(i, a, b)) continue;
      if (uniq) {
        if (last[fid[i]] == k) continue;
        last[fid[i]] = k;
      }
      buf.push_back(grp[i]);
      sw += wi[i];
    }
    fl[k] = sw;
    std::sort(buf.begin(), buf.end());
    for (size_t u = 0; u < buf.size();) {
      size_t v = u;
      while (v < buf.size() && buf[v] == buf[u]) ++v;
      ri.push_back(k + 1);
      rj.push_back(buf[u]);
      rx.push_back(v - u);
      u = v;
    }
  }
  return List::create(_["i"] = IntegerVector(ri.begin(), ri.end()),
                      _["j"] = IntegerVector(rj.begin(), rj.end()),
                      _["x"] = IntegerVector(rx.begin(), rx.end()), _["fl"] = fl);
}

// GC fraction of regions of a set of sequences.
//
// seqs:       character vector of sequences
// island:     for each region, the (1-based) index of the sequence it is in
// start, end: 1-based coordinates of the regions within that sequence; regions
//             are trimmed to the sequence, and those that do not overlap it get NaN
// [[Rcpp::export(name=".gcFraction")]]
NumericVector gcFraction(CharacterVector seqs, IntegerVector island,
                         IntegerVector start, IntegerVector end) {
  R_xlen_t n = start.size(), ns = seqs.size();
  if (end.size() != n || island.size() != n)
    stop("`island`, `start` and `end` should have the same length");
  std::vector<const char *> sq(ns);
  std::vector<R_xlen_t> len(ns);
  for (R_xlen_t i = 0; i < ns; ++i) {
    sq[i] = CHAR(STRING_ELT(seqs, i));
    len[i] = LENGTH(STRING_ELT(seqs, i));
  }
  unsigned char isGC[256] = {0};
  isGC[(unsigned char)'C'] = isGC[(unsigned char)'G'] = 1;
  NumericVector out(n);
  for (R_xlen_t k = 0; k < n; ++k) {
    if (island[k] < 1 || island[k] > ns) stop("`island` out of range");
    const char *p = sq[island[k] - 1];
    R_xlen_t s = std::max<R_xlen_t>(start[k], 1);
    R_xlen_t e = std::min<R_xlen_t>(end[k], len[island[k] - 1]);
    if (e < s) { out[k] = R_NaN; continue; }
    unsigned gc = 0;
    for (R_xlen_t j = s - 1; j < e; ++j) gc += isGC[(unsigned char)p[j]];
    out[k] = (double)gc / (e - s + 1);
  }
  return out;
}

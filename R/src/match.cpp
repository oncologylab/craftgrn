// Openness matching for the TF-specific metric: bound regions (already ordered: highest signal first) each take
// the free unbound region with the nearest signal (unbound ordered by signal); ties go to the higher-signal side
// unless the lower side is strictly closer. Same algorithm as the Python implementation (union-find over slots).
#include <Rcpp.h>
#include <algorithm>
#include <vector>
using namespace Rcpp;

static int find(std::vector<int>& p, int x) {
  while (p[x] != x) {
    p[x] = p[p[x]];
    x = p[x];
  }
  return x;
}

// [[Rcpp::export(rng = false)]]
IntegerVector match_slots_cpp(NumericVector unbound_sorted, NumericVector bound_ordered) {
  const int n = unbound_sorted.size(), m = bound_ordered.size();
  std::vector<int> right(n + 1), left(n + 1);
  for (int i = 0; i <= n; ++i) right[i] = left[i] = i;
  IntegerVector out(m, NA_INTEGER);
  for (int k = 0; k < m; ++k) {
    const double a = bound_ordered[k];
    const int pos = std::lower_bound(unbound_sorted.begin(), unbound_sorted.end(), a) - unbound_sorted.begin();
    const int r = find(right, pos);
    const int l = find(left, pos) - 1;
    if (r >= n && l < 0) break;
    int c;
    if (r >= n) c = l;
    else if (l < 0) c = r;
    else c = (a - unbound_sorted[l] < unbound_sorted[r] - a) ? l : r;
    right[c] = c + 1;
    left[c + 1] = c;
    out[k] = c;  // 0-based slot in unbound_sorted
  }
  return out;
}

#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
using namespace Rcpp;

// Null-model randomisations of a presence/absence matrix for ses(). They draw
// from R's RNG exactly as the R code they implement: sample.int(n, k) without
// replacement is R's own algorithm (one R_unif_index() draw per element taken
// from a shrinking pool of 0..n-1), so set.seed() gives the same matrices and
// leaves the RNG in the same state.

namespace {

// sample.int(n, k), 1-based, k <= n.
class SampleInt {
public:
  const std::vector<int>& draw(int n, int k) {
    out_.resize(k);
    if (k < 2) {
      for (int i = 0; i < k; i++) out_[i] = static_cast<int>(R_unif_index(n)) + 1;
    } else if (k == 2) {
      // The pool after the first draw j1 holds n - 1 at position j1.
      const int j1 = static_cast<int>(R_unif_index(n));
      const int j2 = static_cast<int>(R_unif_index(n - 1));
      out_[0] = j1 + 1;
      out_[1] = (j2 == j1 ? n - 1 : j2) + 1;
    } else {
      pool_.resize(n);
      std::iota(pool_.begin(), pool_.end(), 0);
      int m = n;
      for (int i = 0; i < k; i++) {
        const int j = static_cast<int>(R_unif_index(m));
        out_[i] = pool_[j] + 1;
        pool_[j] = pool_[--m];
      }
    }
    return out_;
  }

private:
  std::vector<int> out_, pool_;
};

void check_population(int n, int k) {
  if (k > n) Rcpp::stop("cannot take a sample larger than the population when 'replace = FALSE'");
}

} // namespace


// Curveball algorithm (Strona et al. 2014): n_trades trades between two
// random rows of the species each holds alone.
// [[Rcpp::export]]
IntegerMatrix cpp_curveball(IntegerMatrix pa, int n_trades) {
  const int nr = pa.nrow(), nc = pa.ncol();
  std::vector<std::vector<int>> cols(nr);   // 1-based columns of the 1s, ascending
  for (int i = 0; i < nr; i++) {
    for (int j = 0; j < nc; j++) if (pa(i, j) == 1) cols[i].push_back(j + 1);
  }
  SampleInt sampler;
  std::vector<int> only_a, only_b, swap_a, swap_b, kept;
  for (int t = 0; t < n_trades; t++) {
    check_population(nr, 2);
    const std::vector<int>& ab = sampler.draw(nr, 2);
    const int a = ab[0] - 1, b = ab[1] - 1;
    only_a.clear();
    only_b.clear();
    std::set_difference(cols[a].begin(), cols[a].end(), cols[b].begin(), cols[b].end(),
                        std::back_inserter(only_a));
    std::set_difference(cols[b].begin(), cols[b].end(), cols[a].begin(), cols[a].end(),
                        std::back_inserter(only_b));
    const int n_a = only_a.size(), n_b = only_b.size();
    const int n_trade = std::min(n_a, n_b);
    if (n_trade == 0) continue;

    const int n_swap = sampler.draw(n_trade, 1)[0];
    auto pick = [&](const std::vector<int>& only, int n_only, std::vector<int>& swap) {
      if (n_only == 1) {
        swap = only;
      } else {
        const std::vector<int>& idx = sampler.draw(n_only, n_swap);
        swap.resize(n_swap);
        for (int i = 0; i < n_swap; i++) swap[i] = only[idx[i] - 1];
      }
      std::sort(swap.begin(), swap.end());
    };
    pick(only_a, n_a, swap_a);
    pick(only_b, n_b, swap_b);

    // row a gives swap_a and receives swap_b; row b the reverse
    auto trade = [&](std::vector<int>& row, const std::vector<int>& give,
                     const std::vector<int>& take) {
      kept.clear();
      std::set_difference(row.begin(), row.end(), give.begin(), give.end(),
                          std::back_inserter(kept));
      row.clear();
      std::merge(kept.begin(), kept.end(), take.begin(), take.end(), std::back_inserter(row));
    };
    trade(cols[a], swap_a, swap_b);
    trade(cols[b], swap_b, swap_a);
  }
  IntegerMatrix result(nr, nc);
  for (int i = 0; i < nr; i++) for (int j : cols[i]) result(i, j - 1) = 1;
  return result;
}


// Independent swap (Gotelli 2000): n_swaps attempts, each on two random
// columns and two rows, flipping a 2 x 2 checkerboard. The rows are two
// random rows, or, when `pairs` (one 1-based row pair per row) is given, a
// random one of those pairs.
// [[Rcpp::export]]
IntegerMatrix cpp_independent_swap(IntegerMatrix pa, double n_swaps,
                                   Rcpp::Nullable<IntegerMatrix> pairs = R_NilValue) {
  IntegerMatrix m = Rcpp::clone(pa);
  const int nr = m.nrow(), nc = m.ncol();
  const bool restricted = pairs.isNotNull();
  IntegerMatrix pair_rows = restricted ? IntegerMatrix(pairs.get()) : IntegerMatrix(0, 2);
  const int n_pairs = pair_rows.nrow();
  SampleInt sampler;
  for (double s = 0; s < n_swaps; s++) {
    int r1, r2;
    if (restricted) {
      const int p = sampler.draw(n_pairs, 1)[0] - 1;
      r1 = pair_rows(p, 0) - 1;
      r2 = pair_rows(p, 1) - 1;
    } else {
      check_population(nr, 2);
      const std::vector<int>& rows = sampler.draw(nr, 2);
      r1 = rows[0] - 1;
      r2 = rows[1] - 1;
    }
    check_population(nc, 2);
    const std::vector<int>& cols = sampler.draw(nc, 2);
    const int c1 = cols[0] - 1, c2 = cols[1] - 1;
    const int a = m(r1, c1), b = m(r1, c2), c = m(r2, c1), d = m(r2, c2);
    if ((a == 1 && d == 1 && b == 0 && c == 0) || (a == 0 && d == 0 && b == 1 && c == 1)) {
      m(r1, c1) = 1 - a;
      m(r2, c2) = 1 - d;
      m(r1, c2) = 1 - b;
      m(r2, c1) = 1 - c;
    }
  }
  return m;
}


// For each point (qx, qy), the 1-based index of the nearest of (x, y) by
// squared distance, the first one among ties; NaN distances are skipped as
// which.min() skips them.
// [[Rcpp::export]]
IntegerVector cpp_nearest_point(NumericVector qx, NumericVector qy,
                                NumericVector x, NumericVector y) {
  const int nq = qx.size(), n = x.size();
  IntegerVector out(nq, NA_INTEGER);
  for (int i = 0; i < nq; i++) {
    double best = 0.0;
    int idx = NA_INTEGER;
    for (int j = 0; j < n; j++) {
      const double dx = qx[i] - x[j], dy = qy[i] - y[j];
      const double d = dx * dx + dy * dy;
      if (!std::isnan(d) && (idx == NA_INTEGER || d < best)) {
        best = d;
        idx = j + 1;
      }
    }
    out[i] = idx;
  }
  return out;
}

// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <utility>
#include <vector>
#include "core/distance_core.h"
#include "parallel_utils.h"
using namespace Rcpp;

// Full symmetric site distance matrix. For haversine: x = longitude,
// y = latitude in degrees, result in kilometres.
// [[Rcpp::export]]
NumericMatrix cpp_distance_matrix(NumericVector x, NumericVector y,
                                  std::string method = "euclidean") {
  const int n = x.size();
  NumericMatrix dist(n, n);
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const spacc::SiteDistance site_dist{xs, ys, spacc::PointDistance{method == "haversine"}};
  for (int j = 0; j < n; j++) {
    for (int i = j + 1; i < n; i++) {
      const double d = site_dist(j, i);
      dist(i, j) = d;
      dist(j, i) = d;
    }
  }
  return dist;
}


// ---------------------------------------------------------------------------
// Statistics over all site pairs without storing the distance matrix. The
// pairs (i, j), i < j, are visited row by row in blocks of near-equal pair
// counts, one block per thread; each pair is evaluated as cpp_distance_matrix()
// evaluates it. Under Euclidean distance the squared distance is used: the
// square root is monotone and correctly rounded, so it maps the maximum or an
// order statistic of the squared distances to that of the distances.
// ---------------------------------------------------------------------------

namespace {

struct PairValue {
  const std::vector<double>& x;
  const std::vector<double>& y;
  bool haversine;

  double operator()(int i, int j) const {
    return haversine ? spacc::PointDistance{true}(x[i], y[i], x[j], y[j])
                     : spacc::squared_euclidean(x[i], y[i], x[j], y[j]);
  }
  double distance(double v) const { return haversine ? v : std::sqrt(v); }
};

// First row of each of n_blocks blocks of near-equal pair counts, plus n.
std::vector<int> pair_blocks(int n, int n_blocks) {
  const double total = 0.5 * n * (n - 1.0);
  std::vector<int> first(1, 0);
  double pairs = 0.0;
  for (int i = 0; i < n; i++) {
    if (pairs >= total * first.size() / n_blocks && i > first.back()) first.push_back(i);
    pairs += n - 1 - i;
  }
  first.push_back(n);
  return first;
}

// Calls visit(block, i, j, value) for every pair, the blocks in parallel.
template<typename Visit>
struct PairWorker : public RcppParallel::Worker {
  const PairValue& value;
  const std::vector<int>& first;
  Visit& visit;

  PairWorker(const PairValue& value_, const std::vector<int>& first_, Visit& visit_)
    : value(value_), first(first_), visit(visit_) {}

  void operator()(std::size_t begin, std::size_t end) {
    const int n = static_cast<int>(value.x.size());
    for (std::size_t b = begin; b < end; b++) {
      for (int i = first[b]; i < first[b + 1]; i++) {
        for (int j = i + 1; j < n; j++) visit(b, value(i, j));
      }
    }
  }
};

template<typename Visit>
void for_each_pair(const PairValue& value, const std::vector<int>& first, Visit& visit) {
  PairWorker<Visit> worker(value, first, visit);
  const std::size_t n_blocks = first.size() - 1;
  run_workers(n_blocks, static_cast<int>(n_blocks), worker);
}

std::uint64_t bits_of(double v) {
  std::uint64_t b;
  std::memcpy(&b, &v, sizeof b);
  return b;
}

double double_of(std::uint64_t b) {
  double v;
  std::memcpy(&v, &b, sizeof v);
  return v;
}

} // namespace


// Largest distance between two sites: the maximum of cpp_distance_matrix(),
// found without storing the matrix. NaN when a distance is NaN.
// [[Rcpp::export]]
double cpp_max_site_distance(NumericVector x, NumericVector y,
                             std::string method = "euclidean", int n_cores = 1) {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const PairValue value{xs, ys, method == "haversine"};
  const std::vector<int> first = pair_blocks(x.size(), std::max(n_cores, 1));
  std::vector<double> best(first.size() - 1, 0.0);
  std::vector<char> nan(first.size() - 1, 0);
  auto visit = [&](std::size_t b, double v) {
    if (std::isnan(v)) nan[b] = 1;
    else if (v > best[b]) best[b] = v;
  };
  for_each_pair(value, first, visit);
  if (std::find(nan.begin(), nan.end(), 1) != nan.end()) return R_NaN;
  return value.distance(*std::max_element(best.begin(), best.end()));
}


// The two middle order statistics of the positive distances between sites:
// c(m, the values of 1-based ranks ceiling(m / 2) and ceiling((m + 1) / 2))
// among the m positive pair distances; their mean is the median of the
// positive entries of the distance matrix, which holds every pair twice. NA
// values when a distance is NaN or m is 0. Each rank is found by radix
// selection on the bit patterns of the (positive, so order-preserving)
// doubles, 16 bits per pass over the pairs.
// [[Rcpp::export]]
NumericVector cpp_positive_distance_middle(NumericVector x, NumericVector y,
                                           std::string method = "euclidean",
                                           int n_cores = 1) {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const PairValue value{xs, ys, method == "haversine"};
  const std::vector<int> first = pair_blocks(x.size(), std::max(n_cores, 1));
  const std::size_t n_blocks = first.size() - 1, n_ranks = 2;
  const std::size_t n_buckets = 1u << 16;

  NumericVector out(n_ranks + 1, NA_REAL);
  std::vector<double> count(n_blocks, 0.0);
  std::vector<char> nan(n_blocks, 0);
  auto count_visit = [&](std::size_t b, double v) {
    if (std::isnan(v)) nan[b] = 1;
    else if (v > 0) count[b] += 1.0;
  };
  for_each_pair(value, first, count_visit);
  double total = 0.0;
  for (double c : count) total += c;
  out[0] = total;
  if (std::find(nan.begin(), nan.end(), 1) != nan.end()) return out;

  std::vector<std::uint64_t> prefix(n_ranks, 0), mask(n_ranks, 0);
  std::vector<double> remaining(n_ranks);
  std::vector<char> active(n_ranks, 0);
  const double ranks[2] = {std::ceil(total / 2), std::ceil((total + 1) / 2)};
  for (std::size_t r = 0; r < n_ranks; r++) {
    remaining[r] = ranks[r];
    active[r] = ranks[r] >= 1 && ranks[r] <= total;
  }
  std::vector<std::vector<double>> hist(n_blocks * n_ranks);
  for (int shift = 48; shift >= 0; shift -= 16) {
    for (auto& h : hist) h.assign(n_buckets, 0.0);
    auto visit = [&](std::size_t b, double v) {
      if (!(v > 0)) return;
      const std::uint64_t bits = bits_of(v);
      for (std::size_t r = 0; r < n_ranks; r++) {
        if (active[r] && (bits & mask[r]) == prefix[r]) {
          hist[b * n_ranks + r][(bits >> shift) & 0xFFFF] += 1.0;
        }
      }
    };
    for_each_pair(value, first, visit);
    for (std::size_t r = 0; r < n_ranks; r++) {
      if (!active[r]) continue;
      std::size_t bucket = 0;
      for (; bucket < n_buckets; bucket++) {
        double c = 0.0;
        for (std::size_t b = 0; b < n_blocks; b++) c += hist[b * n_ranks + r][bucket];
        if (remaining[r] <= c) break;
        remaining[r] -= c;
      }
      prefix[r] |= static_cast<std::uint64_t>(bucket) << shift;
      mask[r] |= static_cast<std::uint64_t>(0xFFFF) << shift;
    }
  }
  for (std::size_t r = 0; r < n_ranks; r++) {
    if (active[r]) out[r + 1] = value.distance(double_of(prefix[r]));
  }
  return out;
}


// The k sites nearest to site `focal` (both 1-based), nearest first, ties in
// distance by site index and NaN distances last: the first k entries of
// order() on row `focal` of the distance matrix.
// [[Rcpp::export]]
IntegerVector cpp_nearest_sites(NumericVector x, NumericVector y, int focal, int k,
                                std::string method = "euclidean") {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const spacc::SiteDistance site_dist{xs, ys, spacc::PointDistance{method == "haversine"}};
  const int n = x.size();
  k = std::min(std::max(k, 0), n);
  std::vector<std::pair<double, int>> ranked(n);
  for (int j = 0; j < n; j++) ranked[j] = std::make_pair(site_dist(focal - 1, j), j);
  auto before = [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
    const bool na = std::isnan(a.first), nb = std::isnan(b.first);
    if (na != nb) return nb;
    if (!na && a.first != b.first) return a.first < b.first;
    return a.second < b.second;
  };
  std::partial_sort(ranked.begin(), ranked.begin() + k, ranked.end(), before);
  IntegerVector out(k);
  for (int i = 0; i < k; i++) out[i] = ranked[i].second + 1;
  return out;
}

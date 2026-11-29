// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
#include <string>
#include <vector>
#include "core/beta_core.h"
#include "core/exp_core.h"
#include "parallel_utils.h"
using namespace Rcpp;
using namespace RcppParallel;


// Baselga (2010) partition of the dissimilarity between the accumulated
// species pool and each newly added site, along each order. Step k compares
// the pool of the first k sites with site k + 1, so outputs have n_sites - 1
// columns. `dist(i, j)` gives the distance between two sites.
template<typename DistFn>
struct BetaMetric {
  DistFn dist;
  RMatrix<double> beta_total;
  RMatrix<double> beta_turnover;
  RMatrix<double> beta_nestedness;
  RMatrix<double> distance;
  bool use_jaccard;

  BetaMetric(const DistFn& dist_, NumericMatrix& total_, NumericMatrix& turnover_,
             NumericMatrix& nestedness_, NumericMatrix& distance_, bool jaccard)
    : dist(dist_), beta_total(total_), beta_turnover(turnover_),
      beta_nestedness(nestedness_), distance(distance_), use_jaccard(jaccard) {}

  struct Scratch {
    std::vector<char> pool;   // species present in the accumulated sites
    int pool_size;
    int current;
    double cum_distance;
  };
  Scratch scratch(int n_species) const {
    Scratch sc;
    sc.pool.assign(n_species, 0);
    sc.pool_size = 0;
    sc.current = -1;
    sc.cum_distance = 0.0;
    return sc;
  }

  void at_step(std::size_t s, int step, const spacc::SiteRow<int>& row,
               const std::vector<int>&, Scratch& sc) {
    if (step > 0) {
      sc.cum_distance += dist(sc.current, row.site);
      distance(s, step - 1) = sc.cum_distance;
    }

    // a: species of the site already in the pool, c: species new to the pool
    int a = 0, c = 0;
    for (std::size_t k = 0; k < row.size; k++) {
      if (row.value[k] <= 0) continue;
      char& in_pool = sc.pool[row.species[k]];
      if (in_pool) a++;
      else c++;
      in_pool = 1;
    }
    const int b = sc.pool_size - a;
    sc.pool_size += c;
    sc.current = row.site;
    if (step == 0) return;

    spacc::BetaComponents beta = use_jaccard
      ? spacc::calc_beta_jaccard(a, b, c)
      : spacc::calc_beta_sorensen(a, b, c);
    beta_total(s, step - 1) = beta.total;
    beta_turnover(s, step - 1) = beta.turnover;
    beta_nestedness(s, step - 1) = beta.nestedness;
  }
};

template<typename DistFn>
List beta_along_orders(const IntegerMatrix& species_pa, const DistFn& dist,
                       const IntegerMatrix& orders, bool use_jaccard, int n_cores) {
  const int n_seeds = orders.nrow();
  const int n_steps = species_pa.nrow() - 1;
  NumericMatrix beta_total(n_seeds, n_steps);
  NumericMatrix beta_turnover(n_seeds, n_steps);
  NumericMatrix beta_nestedness(n_seeds, n_steps);
  NumericMatrix distance(n_seeds, n_steps);
  BetaMetric<DistFn> metric(dist, beta_total, beta_turnover, beta_nestedness, distance,
                            use_jaccard);
  run_order_metric<int>(site_rows<int>(species_pa), orders, metric, n_cores);
  return List::create(
    Named("beta_total") = beta_total,
    Named("beta_turnover") = beta_turnover,
    Named("beta_nestedness") = beta_nestedness,
    Named("distance") = distance
  );
}

// Distances between consecutive sites read from a site distance matrix.
// [[Rcpp::export]]
List cpp_beta_order_parallel(IntegerMatrix species_pa, NumericMatrix dist_mat,
                             IntegerMatrix orders, bool use_jaccard = false,
                             int n_cores = 1) {
  const RMatrix<double> d(dist_mat);
  return beta_along_orders(species_pa, [d](int i, int j) { return d(i, j); }, orders,
                           use_jaccard, n_cores);
}

// Distances between consecutive sites from the coordinates, each pair
// evaluated as the distance matrix evaluates it.
// [[Rcpp::export]]
List cpp_beta_coords_order_parallel(IntegerMatrix species_pa, NumericVector x,
                                    NumericVector y, IntegerMatrix orders,
                                    bool use_jaccard = false,
                                    std::string distance = "euclidean", int n_cores = 1) {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const spacc::SiteDistance dist{xs, ys, spacc::PointDistance{distance == "haversine"}};
  return beta_along_orders(species_pa, dist, orders, use_jaccard, n_cores);
}


// Pairwise Sorensen or Jaccard dissimilarity and distance of every site pair
// (i < j, i in the outer loop), as columns distance, dissimilarity, site_i and
// site_j (1-based). The shared species of a pair are counted by merging the
// two sites' sorted species lists.
template<typename DistFn>
List pairwise_beta(const IntegerMatrix& species_pa, const DistFn& dist, bool use_jaccard) {
  const spacc::SiteRows<int> rows = site_rows<int>(species_pa);
  const int n = rows.n_sites;
  std::vector<std::vector<int>> present(n);
  for (int i = 0; i < n; i++) {
    for (std::size_t e = rows.begin(i); e < rows.end(i); e++) {
      if (rows.value[e] > 0) present[i].push_back(rows.species[e]);
    }
  }
  const R_xlen_t n_pairs = static_cast<R_xlen_t>(n) * (n - 1) / 2;
  NumericVector distance(n_pairs), dissimilarity(n_pairs);
  IntegerVector site_i(n_pairs), site_j(n_pairs);
  R_xlen_t idx = 0;
  for (int i = 0; i < n - 1; i++) {
    const std::vector<int>& pi = present[i];
    for (int j = i + 1; j < n; j++, idx++) {
      const std::vector<int>& pj = present[j];
      int a = 0;
      for (std::size_t u = 0, v = 0; u < pi.size() && v < pj.size();) {
        if (pi[u] < pj[v]) u++;
        else if (pj[v] < pi[u]) v++;
        else { a++; u++; v++; }
      }
      const int b = static_cast<int>(pi.size()) - a, c = static_cast<int>(pj.size()) - a;
      const double denom = use_jaccard ? static_cast<double>(a + b + c) : 2.0 * a + b + c;
      dissimilarity[idx] = denom > 0 ? (b + c) / denom : 0.0;
      distance[idx] = dist(i, j);
      site_i[idx] = i + 1;
      site_j[idx] = j + 1;
    }
  }
  return List::create(Named("distance") = distance, Named("dissimilarity") = dissimilarity,
                      Named("site_i") = site_i, Named("site_j") = site_j);
}

// [[Rcpp::export]]
List cpp_pairwise_beta(IntegerMatrix species_pa, NumericVector x, NumericVector y,
                       bool use_jaccard = false, std::string distance = "euclidean") {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const spacc::SiteDistance dist{xs, ys, spacc::PointDistance{distance == "haversine"}};
  return pairwise_beta(species_pa, dist, use_jaccard);
}

// [[Rcpp::export]]
List cpp_pairwise_beta_matrix(IntegerMatrix species_pa, NumericMatrix dist_mat,
                              bool use_jaccard = false) {
  const RMatrix<double> d(dist_mat);
  return pairwise_beta(species_pa, [d](int i, int j) { return d(i, j); }, use_jaccard);
}

// Distance-decay curve and its gradient in (a, b) at distances d > 0, the
// model function of the nls() fits in betaDecay():
//   exponential  1 - a exp(-b d),  gradient (-exp(-b d), a d exp(-b d))
//   power        a d^b,            gradient (d^b, a d^b log d)
// [[Rcpp::export]]
NumericVector cpp_decay_curve(NumericVector d, double a, double b, bool power) {
  const R_xlen_t n = d.size();
  NumericVector value(n);
  NumericMatrix gradient(n, 2);
  for (R_xlen_t i = 0; i < n; i++) {
    if (power) {
      const double log_d = std::log(d[i]), p = spacc::expd(b * log_d);
      value[i] = a * p;
      gradient(i, 0) = p;
      gradient(i, 1) = value[i] * log_d;
    } else {
      const double e = spacc::expd(-b * d[i]);
      value[i] = 1.0 - a * e;
      gradient(i, 0) = -e;
      gradient(i, 1) = a * d[i] * e;
    }
  }
  colnames(gradient) = CharacterVector::create("a", "b");
  value.attr("gradient") = gradient;
  return value;
}

// Least-squares fit of a decay curve (as cpp_decay_curve) to dissimilarities
// at distances d > 0, within a >= 0 (and a <= 1, b >= 0 for the
// exponential). The power fit starts from the log-log regression on the
// pairs with beta > 0, the exponential from (a0, b0). Returns (a, b), the
// start of the nls() fit in betaDecay().
// [[Rcpp::export]]
NumericVector cpp_decay_fit(NumericVector d, NumericVector beta, bool power,
                            double a0 = 1.0, double b0 = 1.0) {
  const std::size_t n = d.size();
  const std::vector<double> y(beta.begin(), beta.end());
  const double inf = std::numeric_limits<double>::infinity();
  spacc::TwoParameterFit fit;
  if (power) {
    std::vector<double> log_d(n);
    for (std::size_t i = 0; i < n; i++) log_d[i] = std::log(d[i]);
    double sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
    for (std::size_t i = 0; i < n; i++) {
      if (!(y[i] > 0)) continue;
      const double ly = std::log(y[i]);
      sx += log_d[i]; sy += ly; sxx += log_d[i] * log_d[i]; sxy += log_d[i] * ly; m++;
    }
    const double slope = (sxy - sx * sy / m) / (sxx - sx * sx / m);
    const double start_a = std::exp((sy - slope * sx) / m);
    const double lo[2] = {0.0, -inf}, hi[2] = {inf, inf};
    fit = spacc::least_squares_2(y,
      [&](std::size_t i, double a, double b, double& f, double& fa, double& fb) {
        const double p = spacc::expd(b * log_d[i]);
        f = a * p; fa = p; fb = f * log_d[i];
      }, start_a, slope, lo, hi);
  } else {
    const double lo[2] = {0.0, 0.0}, hi[2] = {1.0, inf};
    fit = spacc::least_squares_2(y,
      [&](std::size_t i, double a, double b, double& f, double& fa, double& fb) {
        const double e = spacc::expd(-b * d[i]);
        f = 1.0 - a * e; fa = -e; fb = a * d[i] * e;
      }, a0, b0, lo, hi);
  }
  return NumericVector::create(Named("a") = fit.a, Named("b") = fit.b);
}

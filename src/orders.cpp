// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
#include <string>
#include <vector>
#include "parallel_utils.h"
#include "balltree.h"
using namespace Rcpp;
using namespace RcppParallel;

// Site-visitation orders, one row per seed (or focal point), 0-based.
// Every accumulation method in spacc is an order generator; the species data
// are only read afterwards, by cpp_order_parallel() and the metric workers.
//
// A generator provides
//   Context context() const;                       built once per worker chunk
//   void generate(Context&, std::size_t s, std::vector<int>& order) const;
// and the OrderWorker below writes each order into its row.

template<typename Gen>
struct OrderWorker : public Worker {
  const Gen gen;
  RMatrix<int> orders;

  OrderWorker(const Gen& gen_, IntegerMatrix& orders_) : gen(gen_), orders(orders_) {}

  void operator()(std::size_t begin, std::size_t end) {
    auto ctx = gen.context();
    std::vector<int> order;
    for (std::size_t s = begin; s < end; s++) {
      gen.generate(ctx, s, order);
      for (std::size_t k = 0; k < order.size(); k++) orders(s, k) = order[k];
    }
  }
};

template<typename Gen>
IntegerMatrix generate_orders(const Gen& gen, int n_orders, int n_sites, int n_cores) {
  IntegerMatrix orders(n_orders, n_sites);
  OrderWorker<Gen> worker(gen, orders);
  run_workers(static_cast<std::size_t>(n_orders), n_cores, worker);
  return orders;
}

struct NoContext {};


// ---------------------------------------------------------------------------
// Fixed focus: rank all sites by distance from one continuous focal point.
// ---------------------------------------------------------------------------

struct FocalGen {
  std::vector<double> x, y;
  RVector<double> fx, fy;
  spacc::PointDistance dist;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t f, std::vector<int>& order) const {
    const double qx = fx[f], qy = fy[f];
    spacc::focal_order(static_cast<int>(x.size()),
      [&](int site) { return dist(qx, qy, x[site], y[site]); }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_focal_order(NumericVector x, NumericVector y,
                              NumericVector focus_x, NumericVector focus_y,
                              std::string distance = "euclidean",
                              int n_cores = 1) {
  FocalGen gen{to_std(x), to_std(y), RVector<double>(focus_x), RVector<double>(focus_y),
               spacc::PointDistance{distance == "haversine"}};
  return generate_orders(gen, focus_x.size(), x.size(), n_cores);
}

struct FocalMatrixGen {
  const DistanceRows& d;
  RVector<int> focus;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t f, std::vector<int>& order) const {
    const int site_f = focus[f];
    spacc::focal_order(static_cast<int>(d.nrow()),
      [&](int site) { return d(site_f, site); }, order);
  }
};

// The focus of each order is a site; distances come from the matrix.
// [[Rcpp::export]]
IntegerMatrix cpp_focal_matrix_order(NumericMatrix dist_mat, IntegerVector focus,
                                     int n_cores = 1) {
  const DistanceRows d(dist_mat);
  FocalMatrixGen gen{d, RVector<int>(focus)};
  return generate_orders(gen, focus.size(), dist_mat.nrow(), n_cores);
}


// ---------------------------------------------------------------------------
// Nearest-neighbour walk
// ---------------------------------------------------------------------------

struct NnWalkMatrixGen {
  const DistanceRows& d;
  RVector<int> seeds;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    const int n = static_cast<int>(d.nrow());
    spacc::nn_walk_order(n, seeds[s],
      [&](int current, const spacc::VisitedFlags& visited) {
        return spacc::nearest_unvisited(d, current, n, visited);
      }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_nn_walk_order(NumericMatrix dist_mat, IntegerVector seeds,
                                int n_cores = 1) {
  const DistanceRows d(dist_mat);
  NnWalkMatrixGen gen{d, RVector<int>(seeds)};
  return generate_orders(gen, seeds.size(), dist_mat.nrow(), n_cores);
}

// The tree generators query a BallTree from which each visited site is
// removed; reset() restores it for the next seed.
struct NnWalkTreeGen {
  std::vector<double> x, y;
  RVector<int> seeds;
  spacc::PointDistance dist;

  typedef BallTree Context;
  Context context() const { return BallTree(x, y, dist); }

  void generate(Context& tree, std::size_t s, std::vector<int>& order) const {
    tree.reset();
    tree.remove(seeds[s]);
    spacc::nn_walk_order(static_cast<int>(x.size()), seeds[s],
      [&](int current, const spacc::VisitedFlags& visited) {
        int next = tree.nearest(x[current], y[current]);
        if (next < 0) next = spacc::first_unvisited(visited);
        tree.remove(next);
        return next;
      }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_nn_walk_tree_order(NumericVector x, NumericVector y,
                                     IntegerVector seeds,
                                     std::string distance = "euclidean",
                                     int n_cores = 1) {
  NnWalkTreeGen gen{to_std(x), to_std(y), RVector<int>(seeds),
                    spacc::PointDistance{distance == "haversine"}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}


// ---------------------------------------------------------------------------
// Nearest-centroid walk (kNCN)
// ---------------------------------------------------------------------------

struct KncnGen {
  std::vector<double> x, y;
  RVector<int> seeds;
  spacc::PointDistance dist;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    spacc::kncn_order(x, y, seeds[s],
      [&](double cx, double cy, const spacc::VisitedFlags& visited) {
        return spacc::nearest_unvisited_point(cx, cy, x, y, visited, dist);
      }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_kncn_order(NumericVector x, NumericVector y, IntegerVector seeds,
                             std::string distance = "euclidean", int n_cores = 1) {
  KncnGen gen{to_std(x), to_std(y), RVector<int>(seeds),
              spacc::PointDistance{distance == "haversine"}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}

// The centroid moves little per step, so the nearest unvisited site is found
// from bounds on the distances evaluated at earlier steps
// (spacc::DriftBoundNearest). Haversine distances are in kilometres; 1 m of
// slack covers their rounding.
struct KncnBoundGen {
  std::vector<double> x, y;
  RVector<int> seeds;
  spacc::PointDistance dist;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    spacc::DriftBoundNearest<spacc::PointDistance> nearest(x, y, dist,
                                                           dist.haversine ? 1e-3 : 0.0);
    spacc::kncn_order(x, y, seeds[s],
      [&](double cx, double cy, const spacc::VisitedFlags& visited) {
        return nearest(cx, cy, visited);
      }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_kncn_bound_order(NumericVector x, NumericVector y, IntegerVector seeds,
                                   std::string distance = "euclidean", int n_cores = 1) {
  KncnBoundGen gen{to_std(x), to_std(y), RVector<int>(seeds),
                   spacc::PointDistance{distance == "haversine"}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}

struct KncnMatrixGen {
  const DistanceRows& d;
  RVector<int> seeds;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    spacc::kncn_matrix_order(d, static_cast<int>(d.nrow()), seeds[s], order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_kncn_matrix_order(NumericMatrix dist_mat, IntegerVector seeds,
                                    int n_cores = 1) {
  const DistanceRows d(dist_mat);
  KncnMatrixGen gen{d, RVector<int>(seeds)};
  return generate_orders(gen, seeds.size(), dist_mat.nrow(), n_cores);
}


// ---------------------------------------------------------------------------
// Gaussian-weighted walk. The uniform draws come from R's RNG, drawn in R
// before the call (`draws`, n_sites - 1 per order, the most an order can take)
// and consumed in seed order exactly as a serial walk calling the RNG would:
// each order starts reading where the previous one stopped. An order takes
// one draw per step except at steps whose weights all underflow, so the
// orders first run in parallel from offsets that assume n_sites - 1 draws
// each; the orders whose true offset (the draws taken by all orders before
// them) differs run once more in parallel from the offsets that round
// implies, and any still off are then settled one by one in seed order. The
// result carries the number of draws used, which R then takes from its RNG
// stream.
// ---------------------------------------------------------------------------

template<typename DistFn>
struct GaussianGen {
  const DistFn& dist;
  int n_sites;
  RVector<int> seeds;
  double sigma;
  const double* draws;
  const std::vector<int>& pick;          // order computed at each position
  const std::vector<std::size_t>& offset;
  std::vector<int>& used;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t p, std::vector<int>& order) const {
    const int s = pick[p];
    const double* u = draws + offset[s];
    int k = 0;
    spacc::gaussian_order(dist, n_sites, seeds[s], sigma, [&]() { return u[k++]; }, order);
    used[s] = k;
  }
};

template<typename DistFn>
List gaussian_orders(const DistFn& dist, int n_sites, const IntegerVector& seeds,
                     double sigma, const NumericVector& draws, int n_cores) {
  const int n_orders = seeds.size();
  const std::size_t per_order = n_sites > 0 ? static_cast<std::size_t>(n_sites - 1) : 0;
  if (static_cast<std::size_t>(draws.size()) < n_orders * per_order) {
    Rcpp::stop("one draw per step of every order is needed");
  }
  std::vector<std::size_t> offset(n_orders);
  for (int s = 0; s < n_orders; s++) offset[s] = s * per_order;
  std::vector<int> used(n_orders, 0), pick(n_orders);
  for (int s = 0; s < n_orders; s++) pick[s] = s;
  IntegerMatrix orders(n_orders, n_sites);

  // Offsets implied by the draws each order took; the orders whose offset
  // changes go into `again`.
  auto settle = [&](std::vector<int>& again) {
    again.clear();
    std::size_t next = 0;
    for (int s = 0; s < n_orders; s++) {
      if (offset[s] != next) {
        offset[s] = next;
        again.push_back(s);
      }
      next = offset[s] + static_cast<std::size_t>(used[s]);
    }
  };

  for (int round = 0; round < 2 && !pick.empty(); round++) {
    GaussianGen<DistFn> gen{dist, n_sites, RVector<int>(seeds), sigma, draws.begin(),
                            pick, offset, used};
    const IntegerMatrix batch = generate_orders(gen, static_cast<int>(pick.size()),
                                                n_sites, n_cores);
    for (std::size_t p = 0; p < pick.size(); p++) {
      for (int k = 0; k < n_sites; k++) orders(pick[p], k) = batch(p, k);
    }
    std::vector<int> again;
    settle(again);
    pick.swap(again);
  }

  // Orders still to run (their offsets were reset but not yet used) and any
  // whose offset moves meanwhile, one by one in seed order.
  std::vector<char> stale(n_orders, 0);
  for (int s : pick) stale[s] = 1;
  std::vector<int> one(1);
  std::vector<int> order;
  NoContext ctx;
  GaussianGen<DistFn> single{dist, n_sites, RVector<int>(seeds), sigma, draws.begin(),
                             one, offset, used};
  std::size_t next = 0;
  for (int s = 0; s < n_orders; s++) {
    if (stale[s] || offset[s] != next) {
      offset[s] = next;
      one[0] = s;
      single.generate(ctx, 0, order);
      for (int k = 0; k < n_sites; k++) orders(s, k) = order[k];
    }
    next = offset[s] + static_cast<std::size_t>(used[s]);
  }

  std::size_t total = 0;
  for (int s = 0; s < n_orders; s++) total += static_cast<std::size_t>(used[s]);
  return List::create(Named("orders") = orders,
                      Named("draws_used") = static_cast<double>(total));
}

// Distances from the coordinates, each pair evaluated as the distance matrix
// evaluates it.
// [[Rcpp::export]]
List cpp_gaussian_order(NumericVector x, NumericVector y, IntegerVector seeds,
                        double sigma, NumericVector draws,
                        std::string distance = "euclidean", int n_cores = 1) {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const spacc::SiteDistance dist{xs, ys, spacc::PointDistance{distance == "haversine"}};
  return gaussian_orders(dist, x.size(), seeds, sigma, draws, n_cores);
}

// [[Rcpp::export]]
List cpp_gaussian_matrix_order(NumericMatrix dist_mat, IntegerVector seeds, double sigma,
                               NumericVector draws, int n_cores = 1) {
  const DistanceRows d(dist_mat);
  return gaussian_orders(d, dist_mat.nrow(), seeds, sigma, draws, n_cores);
}


// ---------------------------------------------------------------------------
// Directional cone from each seed along a given angle. The direction of a
// site is read from the coordinates (planar angle, or great-circle bearing
// for haversine); its distance from the coordinates or from a matrix.
// ---------------------------------------------------------------------------

struct CoordinateDistance {
  spacc::PointDistance dist;
  double operator()(const std::vector<double>& x, const std::vector<double>& y,
                    int i, int j) const {
    return dist(x[i], y[i], x[j], y[j]);
  }
};

struct MatrixDistance {
  const DistanceRows& d;
  double operator()(const std::vector<double>&, const std::vector<double>&,
                    int i, int j) const {
    return d(i, j);
  }
};

template<typename SiteDistance>
struct ConeGen {
  std::vector<double> x, y;
  RVector<int> seeds;
  RVector<double> angles;
  double width;
  spacc::PointDirection direction;
  SiteDistance dist;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    const int seed = seeds[s];
    spacc::cone_order(static_cast<int>(x.size()), seed, angles[s], width,
      [&](int i) { return dist(x, y, seed, i); },
      [&](int i) { return direction(x[seed], y[seed], x[i], y[i]); }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_cone_order(NumericVector x, NumericVector y, IntegerVector seeds,
                             NumericVector angles, double width,
                             std::string distance = "euclidean", int n_cores = 1) {
  const bool haversine = distance == "haversine";
  ConeGen<CoordinateDistance> gen{to_std(x), to_std(y), RVector<int>(seeds),
                                  RVector<double>(angles), width,
                                  spacc::PointDirection{haversine},
                                  CoordinateDistance{spacc::PointDistance{haversine}}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}

// [[Rcpp::export]]
IntegerMatrix cpp_cone_matrix_order(NumericMatrix dist_mat, NumericVector x, NumericVector y,
                                    IntegerVector seeds, NumericVector angles, double width,
                                    std::string direction = "euclidean", int n_cores = 1) {
  const DistanceRows d(dist_mat);
  ConeGen<MatrixDistance> gen{to_std(x), to_std(y), RVector<int>(seeds),
                              RVector<double>(angles), width,
                              spacc::PointDirection{direction == "haversine"},
                              MatrixDistance{d}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}

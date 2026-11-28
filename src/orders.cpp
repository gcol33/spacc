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
  RMatrix<double> d;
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
  FocalMatrixGen gen{RMatrix<double>(dist_mat), RVector<int>(focus)};
  return generate_orders(gen, focus.size(), dist_mat.nrow(), n_cores);
}


// ---------------------------------------------------------------------------
// Nearest-neighbour walk
// ---------------------------------------------------------------------------

struct NnWalkMatrixGen {
  RMatrix<double> d;
  RVector<int> seeds;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    const int n = static_cast<int>(d.nrow());
    auto dist = [&](int i, int j) { return d(i, j); };
    spacc::nn_walk_order(n, seeds[s],
      [&](int current, const spacc::VisitedFlags& visited) {
        return spacc::nearest_unvisited(dist, current, n, visited);
      }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_nn_walk_order(NumericMatrix dist_mat, IntegerVector seeds,
                                int n_cores = 1) {
  NnWalkMatrixGen gen{RMatrix<double>(dist_mat), RVector<int>(seeds)};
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
      [&](int current, const spacc::VisitedFlags&) {
        const int next = tree.nearest(x[current], y[current]);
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

struct KncnTreeGen {
  std::vector<double> x, y;
  RVector<int> seeds;
  spacc::PointDistance dist;

  typedef BallTree Context;
  Context context() const { return BallTree(x, y, dist); }

  void generate(Context& tree, std::size_t s, std::vector<int>& order) const {
    tree.reset();
    tree.remove(seeds[s]);
    spacc::kncn_order(x, y, seeds[s],
      [&](double cx, double cy, const spacc::VisitedFlags&) {
        const int next = tree.nearest(cx, cy);
        tree.remove(next);
        return next;
      }, order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_kncn_tree_order(NumericVector x, NumericVector y, IntegerVector seeds,
                                  std::string distance = "euclidean", int n_cores = 1) {
  KncnTreeGen gen{to_std(x), to_std(y), RVector<int>(seeds),
                  spacc::PointDistance{distance == "haversine"}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}

struct KncnMatrixGen {
  RMatrix<double> d;
  RVector<int> seeds;

  typedef NoContext Context;
  Context context() const { return Context(); }

  void generate(Context&, std::size_t s, std::vector<int>& order) const {
    spacc::kncn_matrix_order([&](int i, int j) { return d(i, j); },
                             static_cast<int>(d.nrow()), seeds[s], order);
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_kncn_matrix_order(NumericMatrix dist_mat, IntegerVector seeds,
                                    int n_cores = 1) {
  KncnMatrixGen gen{RMatrix<double>(dist_mat), RVector<int>(seeds)};
  return generate_orders(gen, seeds.size(), dist_mat.nrow(), n_cores);
}


// ---------------------------------------------------------------------------
// Gaussian-weighted walk. Draws come from R's RNG, so set.seed() reproduces
// the orders; this runs serially because R's RNG is not thread-safe.
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
IntegerMatrix cpp_gaussian_order(NumericMatrix dist_mat, IntegerVector seeds, double sigma) {
  const int n = dist_mat.nrow();
  IntegerMatrix orders(seeds.size(), n);
  std::vector<int> order;
  auto dist = [&](int i, int j) { return dist_mat(i, j); };
  auto unif = []() { return R::unif_rand(); };
  for (int s = 0; s < seeds.size(); s++) {
    spacc::gaussian_order(dist, n, seeds[s], sigma, unif, order);
    for (int k = 0; k < n; k++) orders(s, k) = order[k];
  }
  return orders;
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
  RMatrix<double> d;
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
  ConeGen<MatrixDistance> gen{to_std(x), to_std(y), RVector<int>(seeds),
                              RVector<double>(angles), width,
                              spacc::PointDirection{direction == "haversine"},
                              MatrixDistance{RMatrix<double>(dist_mat)}};
  return generate_orders(gen, seeds.size(), x.size(), n_cores);
}

// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
#include <string>
#include <utility>
#include <vector>
#include "parallel_utils.h"
#include "core/geometry_core.h"
using namespace Rcpp;
using namespace RcppParallel;

// Species richness accumulated along site orders (one curve per order).
struct RichnessWorker : public Worker {
  const spacc::SiteRows<int>& rows;
  const RMatrix<int> orders;
  RMatrix<int> curves;

  RichnessWorker(const spacc::SiteRows<int>& rows_, const IntegerMatrix& orders_,
                 IntegerMatrix& curves_)
    : rows(rows_), orders(orders_), curves(curves_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t s = begin; s < end; s++) {
      spacc::richness_along_order(
        rows, [&](int step) { return orders(s, step); },
        [&](int step, int richness) { curves(s, step) = richness; });
    }
  }
};

// [[Rcpp::export]]
IntegerMatrix cpp_order_parallel(IntegerMatrix species_pa, IntegerMatrix orders,
                                 int n_cores = 1) {
  IntegerMatrix curves(orders.nrow(), species_pa.nrow());
  const spacc::SiteRows<int> rows = site_rows<int>(species_pa);
  RichnessWorker worker(rows, orders, curves);
  run_workers(static_cast<std::size_t>(orders.nrow()), n_cores, worker);
  return curves;
}


// Species richness within expanding radii around each seed (wavefront and
// distance-decay curves). The sites are ranked once per seed by their
// distance from it, read by `dist(seed, site)`, and the radii are swept in
// increasing order.
template<typename DistFn>
struct RadiusWorker : public Worker {
  const spacc::SiteRows<int>& rows;
  const DistFn dist;
  const RVector<int> seeds;
  const std::vector<double> radii;
  RMatrix<int> curves;
  RMatrix<int> sites_included;

  RadiusWorker(const spacc::SiteRows<int>& rows_, const DistFn& dist_,
               const IntegerVector& seeds_, const NumericVector& radii_,
               IntegerMatrix& curves_, IntegerMatrix& sites_included_)
    : rows(rows_), dist(dist_), seeds(seeds_), radii(to_std(radii_)),
      curves(curves_), sites_included(sites_included_) {}

  void operator()(std::size_t begin, std::size_t end) {
    std::vector<std::pair<double, int>> ranked;
    for (std::size_t s = begin; s < end; s++) {
      const int seed = seeds[s];
      spacc::rank_by_distance(rows.n_sites, [&](int site) { return dist(seed, site); },
                              ranked);
      spacc::richness_within_radii(rows, ranked, radii,
        [&](int r, int richness, int included) {
          curves(s, r) = richness;
          sites_included(s, r) = included;
        });
    }
  }
};

template<typename DistFn>
List radius_curves(const IntegerMatrix& species_pa, const DistFn& dist,
                   const IntegerVector& seeds, const NumericVector& radii, int n_cores) {
  IntegerMatrix curves(seeds.size(), radii.size());
  IntegerMatrix sites_included(seeds.size(), radii.size());
  const spacc::SiteRows<int> rows = site_rows<int>(species_pa);
  RadiusWorker<DistFn> worker(rows, dist, seeds, radii, curves, sites_included);
  run_workers(static_cast<std::size_t>(seeds.size()), n_cores, worker);
  return List::create(Named("curves") = curves,
                      Named("sites_included") = sites_included);
}

// Distances from the coordinates, each pair evaluated as the distance matrix
// evaluates it.
// [[Rcpp::export]]
List cpp_radius_parallel(IntegerMatrix species_pa, NumericVector x, NumericVector y,
                         IntegerVector seeds, NumericVector radii,
                         std::string distance = "euclidean", int n_cores = 1) {
  const std::vector<double> xs = to_std(x), ys = to_std(y);
  const spacc::SiteDistance dist{xs, ys, spacc::PointDistance{distance == "haversine"}};
  return radius_curves(species_pa, dist, seeds, radii, n_cores);
}

// Distances read from a site distance matrix, row `seed`.
// [[Rcpp::export]]
List cpp_radius_matrix_parallel(IntegerMatrix species_pa, NumericMatrix dist_mat,
                                IntegerVector seeds, NumericVector radii, int n_cores = 1) {
  const RMatrix<double> d(dist_mat);
  return radius_curves(species_pa, [d](int i, int j) { return d(i, j); },
                       seeds, radii, n_cores);
}


// Cumulative area of the sites visited along each order (n_orders x n_steps,
// orders 0-based): the convex hull of the first k sites, or the summed
// Voronoi cells of the first k sites within the bounding box of all sites.
// [[Rcpp::export]]
NumericMatrix cpp_area_along_orders(NumericVector x, NumericVector y, IntegerMatrix orders,
                                    std::string method) {
  const int n_orders = orders.nrow(), n_steps = orders.ncol();
  NumericMatrix area(n_orders, n_steps);
  auto xs = [&](int i) { return x[i]; };
  auto ys = [&](int i) { return y[i]; };
  if (method == "convex_hull") {
    std::vector<double> row(n_steps);
    for (int s = 0; s < n_orders; s++) {
      spacc::hull_area_along_order(xs, ys, [&](int k) { return orders(s, k); }, n_steps,
                                   row.data());
      for (int k = 0; k < n_steps; k++) area(s, k) = row[k];
    }
  } else if (method == "voronoi") {
    const std::vector<double> cell = spacc::voronoi_cell_areas(
      xs, ys, x.size(), Rcpp::min(x), Rcpp::max(x), Rcpp::min(y), Rcpp::max(y));
    for (int s = 0; s < n_orders; s++) {
      double total = 0.0;
      for (int k = 0; k < n_steps; k++) {
        total += cell[orders(s, k)];
        area(s, k) = total;
      }
    }
  } else {
    Rcpp::stop("unknown area method");
  }
  return area;
}

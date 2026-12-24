// core/accumulation_core.h
// Site-visitation orders and accumulation along an order.
// Pure C++ (no Rcpp): every routine takes accessors (lambdas or functors) so
// the same code runs on Rcpp views inside the package and on std::vector
// containers in the Catch2 tests.
//
// Accessor conventions
//   species(site, sp)   abundance (> 0 means present)
//   d(i, j)             distance between sites i and j
//   order(step)         0-based site visited at `step`
//   next(current, vis)  nearest unvisited site to site `current`
//   nearest(qx, qy, vis) nearest unvisited site to the point (qx, qy)

#ifndef SPACC_CORE_ACCUMULATION_H
#define SPACC_CORE_ACCUMULATION_H

#include "types.h"
#include "distance_core.h"
#include "exp_core.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace spacc {

// ---------------------------------------------------------------------------
// Nearest-unvisited searches (brute force)
// ---------------------------------------------------------------------------

template<class DistFn>
int nearest_unvisited(const DistFn& d, int current, int n_sites,
                      const VisitedFlags& visited) {
  double best = std::numeric_limits<double>::infinity();
  int nearest = -1;
  for (int j = 0; j < n_sites; j++) {
    if (!visited[j] && d(current, j) < best) {
      best = d(current, j);
      nearest = j;
    }
  }
  return nearest;
}

template<class PointDistFn>
int nearest_unvisited_point(double qx, double qy,
                            const std::vector<double>& x,
                            const std::vector<double>& y,
                            const VisitedFlags& visited,
                            const PointDistFn& dist) {
  double best = std::numeric_limits<double>::infinity();
  int nearest = -1;
  const int n = static_cast<int>(x.size());
  for (int j = 0; j < n; j++) {
    if (visited[j]) continue;
    double dj = dist(qx, qy, x[j], y[j]);
    if (dj < best) {
      best = dj;
      nearest = j;
    }
  }
  return nearest;
}

// Unvisited site of lowest index, -1 when every site is visited. A walk takes
// it when no unvisited site has a finite distance (sites out of reach in a
// supplied distance matrix), so that every order stays a permutation.
inline int first_unvisited(const VisitedFlags& visited) {
  for (std::size_t j = 0; j < visited.size(); j++) {
    if (!visited[j]) return static_cast<int>(j);
  }
  return -1;
}

// ---------------------------------------------------------------------------
// Order generators. Each fills `order` (length n_sites) with 0-based sites.
// ---------------------------------------------------------------------------

// Nearest-neighbour walk: the reference point moves to the last visited site.
template<class NextFn>
void nn_walk_order(int n_sites, int seed, const NextFn& next,
                   std::vector<int>& order) {
  order.assign(n_sites, -1);
  VisitedFlags visited(n_sites, false);
  int current = seed;
  visited[current] = true;
  order[0] = current;
  for (int step = 1; step < n_sites; step++) {
    current = next(current, visited);
    if (current < 0) current = first_unvisited(visited);
    visited[current] = true;
    order[step] = current;
  }
}

// Nearest-centroid walk: the reference point is the running centroid of the
// visited sites.
template<class NearestFn>
void kncn_order(const std::vector<double>& x, const std::vector<double>& y,
                int seed, const NearestFn& nearest, std::vector<int>& order) {
  const int n_sites = static_cast<int>(x.size());
  order.assign(n_sites, -1);
  VisitedFlags visited(n_sites, false);
  double sum_x = x[seed], sum_y = y[seed];
  int current = seed;
  visited[current] = true;
  order[0] = current;
  for (int step = 1; step < n_sites; step++) {
    double cx = sum_x / step, cy = sum_y / step;
    current = nearest(cx, cy, visited);
    if (current < 0) current = first_unvisited(visited);
    visited[current] = true;
    sum_x += x[current];
    sum_y += y[current];
    order[step] = current;
  }
}

// Nearest unvisited point to a query point that moves a little between calls
// (the centroid of a nearest-centroid walk), with the result of
// nearest_unvisited_point(), ties to the lowest index included. One instance
// serves one walk: the point returned is taken out, and the first call
// enters every point not yet visited.
//
// Each waiting point is keyed by its distance at its last evaluation plus
// the path length the query point had travelled by then. The query point
// has since moved by at most the rest of that path, so by the triangle
// inequality the point is now no nearer than its key minus the path
// travelled. Only points whose bound could reach the best distance found are
// evaluated again, each at most once per call. The slack covers the
// rounding of keys and path, relative to their size, and `abs_slack`, an
// absolute error bound of a single distance (the haversine formula loses up
// to about 1e-8 of the earth's radius near antipodal points).
template<class PointDistFn>
class DriftBoundNearest {
public:
  DriftBoundNearest(const std::vector<double>& x, const std::vector<double>& y,
                    const PointDistFn& dist, double abs_slack)
    : x_(x), y_(y), dist_(dist), abs_slack_(abs_slack) {}

  int operator()(double qx, double qy, const VisitedFlags& visited) {
    if (!started_) {
      for (int j = 0; j < static_cast<int>(x_.size()); j++) {
        if (!visited[j]) heap_.emplace_back(dist_(qx, qy, x_[j], y_[j]), j);
      }
      std::make_heap(heap_.begin(), heap_.end(), Later());
      started_ = true;
    } else {
      travelled_ += dist_(last_x_, last_y_, qx, qy);
    }
    last_x_ = qx;
    last_y_ = qy;
    double best_dist = std::numeric_limits<double>::infinity();
    int best = -1;
    while (!heap_.empty()) {
      const double key = heap_.front().first;
      const double bound = key - travelled_ - 1e-9 * (key + travelled_) - abs_slack_;
      if (best >= 0 && bound > best_dist) break;
      std::pop_heap(heap_.begin(), heap_.end(), Later());
      const int j = heap_.back().second;
      heap_.pop_back();
      const double d = dist_(qx, qy, x_[j], y_[j]);
      if (best < 0 || d < best_dist || (d == best_dist && j < best)) {
        if (best >= 0) evaluated_.emplace_back(best_dist + travelled_, best);
        best = j;
        best_dist = d;
      } else {
        evaluated_.emplace_back(d + travelled_, j);
      }
    }
    for (const Entry& e : evaluated_) {
      heap_.push_back(e);
      std::push_heap(heap_.begin(), heap_.end(), Later());
    }
    evaluated_.clear();
    return best;
  }

private:
  typedef std::pair<double, int> Entry;
  struct Later {
    bool operator()(const Entry& a, const Entry& b) const { return a.first > b.first; }
  };

  const std::vector<double>& x_;
  const std::vector<double>& y_;
  PointDistFn dist_;
  double abs_slack_;
  std::vector<Entry> heap_, evaluated_;
  double travelled_ = 0.0, last_x_ = 0.0, last_y_ = 0.0;
  bool started_ = false;
};

// Nearest-centroid walk from pairwise distances alone: the next site is the
// unvisited one with the smallest sum of squared distances to the visited
// sites. For Euclidean distances this is the site nearest their centroid,
// because sum_i |x - x_i|^2 = k |x - c|^2 + sum_i |x_i - c|^2 for the centroid
// c of x_1..x_k, and the last term does not depend on x.
template<class DistFn>
void kncn_matrix_order(const DistFn& d, int n_sites, int seed,
                       std::vector<int>& order) {
  order.assign(n_sites, -1);
  VisitedFlags visited(n_sites, false);
  std::vector<double> sum_sq(n_sites, 0.0);
  int current = seed;
  visited[current] = true;
  order[0] = current;
  for (int step = 1; step < n_sites; step++) {
    double best = std::numeric_limits<double>::infinity();
    int nearest = -1;
    for (int j = 0; j < n_sites; j++) {
      if (visited[j]) continue;
      const double dj = d(current, j);
      sum_sq[j] += dj * dj;
      if (sum_sq[j] < best) {
        best = sum_sq[j];
        nearest = j;
      }
    }
    current = nearest < 0 ? first_unvisited(visited) : nearest;
    visited[current] = true;
    order[step] = current;
  }
}

// Every site paired with its distance from one focal point, sorted by
// distance, ties broken by site index.
template<class DistToFocusFn>
void rank_by_distance(int n_sites, const DistToFocusFn& dist_to_focus,
                      std::vector<std::pair<double, int>>& ranked) {
  ranked.resize(n_sites);
  for (int site = 0; site < n_sites; site++) {
    ranked[site] = std::make_pair(dist_to_focus(site), site);
  }
  std::sort(ranked.begin(), ranked.end());
}

// Fixed-focus order: every site ranked by its distance from one focal point,
// ties broken by site index.
template<class DistToFocusFn>
void focal_order(int n_sites, const DistToFocusFn& dist_to_focus,
                 std::vector<int>& order) {
  std::vector<std::pair<double, int>> ranked;
  rank_by_distance(n_sites, dist_to_focus, ranked);
  order.resize(n_sites);
  for (int step = 0; step < n_sites; step++) order[step] = ranked[step].second;
}

// Gaussian-weighted walk: the next site is drawn among the unvisited ones with
// probability proportional to exp(-d^2 / (2 sigma^2)) from the current site.
// `unif()` returns a uniform deviate in [0, 1); it is called once per step
// whose weights do not all underflow. The unvisited sites are kept in index
// order, so weights are summed and scanned in the order of the sites while
// visited sites cost nothing.
template<class DistFn, class UnifFn>
void gaussian_order(const DistFn& d, int n_sites, int seed, double sigma,
                    const UnifFn& unif, std::vector<int>& order) {
  order.assign(n_sites, -1);
  const double two_sigma2 = 2.0 * sigma * sigma;
  std::vector<int> unvisited;
  unvisited.reserve(n_sites);
  for (int j = 0; j < n_sites; j++) if (j != seed) unvisited.push_back(j);
  std::vector<double> dist(n_sites), weight(n_sites);
  int current = seed;
  order[0] = current;
  for (int step = 1; step < n_sites; step++) {
    const std::size_t n_left = unvisited.size();
    double total = 0.0;
    for (std::size_t k = 0; k < n_left; k++) {
      const double dj = d(current, unvisited[k]);
      dist[k] = dj;
      const double w = expd(-(dj * dj) / two_sigma2);
      weight[k] = w;
      total += w;
    }
    std::size_t chosen = n_left;
    if (total > 0.0) {
      const double u = unif() * total;
      double acc = 0.0;
      for (std::size_t k = 0; k < n_left; k++) {
        acc += weight[k];
        if (u < acc) { chosen = k; break; }
      }
    }
    if (chosen == n_left) {
      // All weights underflowed to zero (or rounding at the top end): take the
      // nearest unvisited site, which is also the argmax of the weights.
      double best = std::numeric_limits<double>::infinity();
      for (std::size_t k = 0; k < n_left; k++) {
        if (dist[k] < best) { best = dist[k]; chosen = k; }
      }
      // No finite distance left: take the unvisited site of lowest index.
      if (chosen == n_left) chosen = 0;
    }
    current = unvisited[chosen];
    unvisited.erase(unvisited.begin() + static_cast<std::ptrdiff_t>(chosen));
    order[step] = current;
  }
}

// Directional cone: sites whose direction from the seed lies within `width`
// of `angle` are visited first by increasing distance, then the remaining
// sites by increasing distance. `dist_from_seed(i)` is the distance of site i
// from the seed and `direction_from_seed(i)` its direction in radians (any
// fixed zero and sense, shared with `angle`); ties in distance go to the
// lower site index.
template<class DistFn, class DirFn>
void cone_order(int n_sites, int seed, double angle, double width,
                const DistFn& dist_from_seed, const DirFn& direction_from_seed,
                std::vector<int>& order) {
  std::vector<std::pair<double, int>> in_cone, out_cone;
  in_cone.reserve(n_sites);
  out_cone.reserve(n_sites);
  for (int i = 0; i < n_sites; i++) {
    if (i == seed) {
      in_cone.emplace_back(0.0, i);
      continue;
    }
    const double diff = std::fabs(std::remainder(direction_from_seed(i) - angle, 2.0 * PI));
    if (diff <= width) in_cone.emplace_back(dist_from_seed(i), i);
    else out_cone.emplace_back(dist_from_seed(i), i);
  }
  std::sort(in_cone.begin(), in_cone.end());
  std::sort(out_cone.begin(), out_cone.end());
  order.clear();
  order.reserve(n_sites);
  for (const auto& p : in_cone) order.push_back(p.second);
  for (const auto& p : out_cone) order.push_back(p.second);
}

// ---------------------------------------------------------------------------
// Accumulation along an order
// ---------------------------------------------------------------------------

// Nonzero entries of a site-by-species matrix, stored site by site: the
// entries of site i are [start[i], start[i + 1]), their species in increasing
// index order. Accumulating a site then costs its number of species instead
// of the width of the matrix.
template<class T>
struct SiteRows {
  std::vector<std::size_t> start;
  std::vector<int> species;
  std::vector<T> value;
  int n_sites = 0;
  int n_species = 0;
  int n_occurring = 0;   // species with a positive value at one site or more
  double max_total = 0;  // largest sum of the positive values of one species

  SiteRows() = default;

  // `at(site, sp)` reads the matrix; it is scanned species by species, the
  // storage order of R matrices.
  template<class SpeciesFn>
  SiteRows(const SpeciesFn& at, int n_sites_, int n_species_)
    : start(static_cast<std::size_t>(n_sites_) + 1, 0),
      n_sites(n_sites_), n_species(n_species_) {
    for (int sp = 0; sp < n_species; sp++) {
      double total = 0;
      for (int site = 0; site < n_sites; site++) {
        const T v = static_cast<T>(at(site, sp));
        if (v != T(0)) start[site + 1]++;
        if (v > T(0)) total += static_cast<double>(v);
      }
      if (total > 0) n_occurring++;
      max_total = std::max(max_total, total);
    }
    for (int site = 0; site < n_sites; site++) start[site + 1] += start[site];
    species.resize(start[n_sites]);
    value.resize(start[n_sites]);
    std::vector<std::size_t> next(start.begin(), start.end() - 1);
    for (int sp = 0; sp < n_species; sp++) {
      for (int site = 0; site < n_sites; site++) {
        const T v = static_cast<T>(at(site, sp));
        if (v == T(0)) continue;
        species[next[site]] = sp;
        value[next[site]] = v;
        next[site]++;
      }
    }
  }

  std::size_t begin(int site) const { return start[site]; }
  std::size_t end(int site) const { return start[site + 1]; }
};

// The entries of one site of a SiteRows.
template<class T>
struct SiteRow {
  int site;
  const int* species;
  const T* value;
  std::size_t size;
};

template<class T>
SiteRow<T> site_row(const SiteRows<T>& rows, int site) {
  const std::size_t b = rows.begin(site);
  return SiteRow<T>{site, rows.species.data() + b, rows.value.data() + b,
                    rows.end(site) - b};
}

// Add each visited site's row into `cumulative`, then call at_step(step, site).
template<class T, class OrderFn, class C, class StepFn>
void accumulate_along_order(const SiteRows<T>& rows, const OrderFn& order,
                            std::vector<C>& cumulative, const StepFn& at_step) {
  for (int step = 0; step < rows.n_sites; step++) {
    const int site = order(step);
    for (std::size_t e = rows.begin(site); e < rows.end(site); e++) {
      cumulative[rows.species[e]] += static_cast<C>(rows.value[e]);
    }
    at_step(step, site);
  }
}

// Running species richness of the sites taken one by one in `order`:
// curve(step, richness) after each. Once every occurring species has been
// seen the remaining sites add nothing and are not read.
template<class T, class OrderFn, class CurveFn>
void richness_along_order(const SiteRows<T>& rows, const OrderFn& order,
                          const CurveFn& curve) {
  std::vector<char> seen(rows.n_species, 0);
  int richness = 0;
  for (int step = 0; step < rows.n_sites; step++) {
    const int site = order(step);
    if (richness < rows.n_occurring) {
      for (std::size_t e = rows.begin(site); e < rows.end(site); e++) {
        const int sp = rows.species[e];
        if (!seen[sp] && rows.value[e] > T(0)) {
          seen[sp] = 1;
          richness++;
        }
      }
    }
    curve(step, richness);
  }
}

// Species richness and site count within each radius of a seed. `ranked`
// holds every site with its distance from the seed, sorted by distance (see
// rank_by_distance()); a site is within radius r when its distance is not
// greater than r. out(r, richness, sites) is called once per radius index.
template<class T, class OutFn>
void richness_within_radii(const SiteRows<T>& rows,
                           const std::vector<std::pair<double, int>>& ranked,
                           const std::vector<double>& radii, const OutFn& out) {
  std::vector<int> by_radius(radii.size());
  for (std::size_t r = 0; r < radii.size(); r++) by_radius[r] = static_cast<int>(r);
  std::stable_sort(by_radius.begin(), by_radius.end(),
                   [&](int a, int b) { return radii[a] < radii[b]; });
  std::vector<char> seen(rows.n_species, 0);
  int richness = 0;
  std::size_t k = 0;
  for (int r : by_radius) {
    while (k < ranked.size() && !(ranked[k].first > radii[r])) {
      const int site = ranked[k].second;
      for (std::size_t e = rows.begin(site); e < rows.end(site); e++) {
        const int sp = rows.species[e];
        if (!seen[sp] && rows.value[e] > T(0)) {
          seen[sp] = 1;
          richness++;
        }
      }
      k++;
    }
    out(r, richness, static_cast<int>(k));
  }
}

} // namespace spacc

#endif // SPACC_CORE_ACCUMULATION_H

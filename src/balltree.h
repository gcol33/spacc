#ifndef SPACC_BALLTREE_H
#define SPACC_BALLTREE_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include "core/distance_core.h"

// ============================================================================
// Ball tree for nearest-remaining-site queries, in planar (Euclidean) or
// great-circle (haversine) distance.
//
// Points are recursively partitioned into nested bounding balls. Each node
// stores a pivot point, a radius enclosing every point of its subtree, the
// number of its points not yet removed and the bounding box of those points.
// A query prunes subtrees that are empty or whose closest possible point is
// farther than the current best, so the cost of a query does not grow with
// the number of removed points lying between the query and its answer. The
// closest possible point is bounded twice: by the pivot distance minus the
// radius, and by the distance to the box. The box shrinks as points are
// removed, which matters when the query lies in the hole the removed points
// leave (the centroid of a nearest-centroid walk): the balls still reach into
// the hole, the boxes reach only the points that remain.
//
// Under haversine distance the tree is built on the points' unit vectors in
// three dimensions, where distance is the chord: cheap to evaluate, and an
// increasing function of the great-circle distance. The chord-nearest point
// gives a radius that contains every point whose haversine distance could be
// as small, and the haversine formula decides among the few points within it
// (see BallTree::nearest()).
//
// Ties in distance go to the lowest point index, the rule of the brute-force
// scans in core/accumulation_core.h.
// ============================================================================

namespace balltree {

// Planar points; distance as spacc::PointDistance evaluates it.
struct PlaneSpace {
  const std::vector<double>& x;
  const std::vector<double>& y;

  static constexpr int DIM = 2;
  struct Query {
    double x, y;
    double operator[](int k) const { return k == 0 ? x : y; }
  };
  Query point(int i) const { return Query{x[i], y[i]}; }
  double coord(int i, int k) const { return k == 0 ? x[i] : y[i]; }
  double dist(const Query& q, int j) const {
    return spacc::euclidean_distance(q.x, q.y, x[j], y[j]);
  }
  int size() const { return static_cast<int>(x.size()); }
};

// Points of the unit sphere from (longitude, latitude) in degrees; distance
// is the chord.
struct ChordSpace {
  std::vector<double> ux, uy, uz;

  static constexpr int DIM = 3;
  struct Query {
    double x, y, z;
    double operator[](int k) const { return k == 0 ? x : (k == 1 ? y : z); }
  };
  static Query unit(double lon, double lat) {
    const double rlon = spacc::to_radians(lon), rlat = spacc::to_radians(lat);
    return Query{std::cos(rlat) * std::cos(rlon), std::cos(rlat) * std::sin(rlon),
                 std::sin(rlat)};
  }
  ChordSpace(const std::vector<double>& lon, const std::vector<double>& lat)
    : ux(lon.size()), uy(lon.size()), uz(lon.size()) {
    for (std::size_t i = 0; i < lon.size(); i++) {
      const Query u = unit(lon[i], lat[i]);
      ux[i] = u.x; uy[i] = u.y; uz[i] = u.z;
    }
  }
  Query point(int i) const { return Query{ux[i], uy[i], uz[i]}; }
  double coord(int i, int k) const { return k == 0 ? ux[i] : (k == 1 ? uy[i] : uz[i]); }
  double dist(const Query& q, int j) const {
    const double dx = q.x - ux[j], dy = q.y - uy[j], dz = q.z - uz[j];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
  }
  int size() const { return static_cast<int>(ux.size()); }
};

template<class Space>
class Tree {
public:
  typedef typename Space::Query Query;

  struct Node {
    int pivot;          // index of the pivot point
    double radius;      // max distance from pivot to any point in the subtree
    int left;           // left child node (-1 if leaf)
    int right;          // right child node (-1 if leaf)
    int start;          // start index in `indices`
    int end;            // end index in `indices`
    int parent;         // parent node (-1 at the root)
    int remaining;      // points of the subtree not yet removed
  };

  static constexpr int LEAF_SIZE = 16;
  static constexpr int DIM = Space::DIM;

  explicit Tree(const Space& space_)
    : space(space_), n_points(space_.size()),
      indices(n_points), leaf_of(n_points, -1), present(n_points, 1)
  {
    std::iota(indices.begin(), indices.end(), 0);
    nodes.reserve(2 * n_points / LEAF_SIZE + 1);
    if (n_points > 0) build(0, n_points, -1);
    box0 = box;
  }

  int size() const { return n_points; }
  std::size_t n_nodes() const { return nodes.size(); }
  int remaining() const { return nodes.empty() ? 0 : nodes[0].remaining; }
  const Space& points() const { return space; }

  void reset() {
    std::fill(present.begin(), present.end(), 1);
    for (Node& node : nodes) node.remaining = node.end - node.start;
    box = box0;
  }

  void remove(int i) {
    if (!present[i]) return;
    present[i] = 0;
    const int leaf = leaf_of[i];
    for (int node = leaf; node != -1; node = nodes[node].parent) {
      nodes[node].remaining--;
      if (node == leaf) fit_leaf_box(node);
      else fit_union_box(node);
    }
  }

  // Nearest remaining point to q (lowest index among ties) and its distance;
  // index -1 when none remains.
  int nearest(const Query& q, double& best_dist) const {
    best_dist = std::numeric_limits<double>::infinity();
    if (remaining() == 0) return -1;
    int best_idx = -1;
    search(0, space.dist(q, nodes[0].pivot), box_bound(0, q), q, best_dist, best_idx);
    return best_idx;
  }

  // Remaining points within distance r of q, appended to `out`.
  void within(const Query& q, double r, std::vector<int>& out) const {
    if (remaining() == 0) return;
    collect(0, space.dist(q, nodes[0].pivot), q, r, out);
  }

private:
  Space space;
  int n_points;
  std::vector<Node> nodes;
  std::vector<int> indices;   // permuted point indices
  std::vector<int> leaf_of;   // leaf node holding each point
  std::vector<char> present;  // 1 while a point has not been removed
  // Per node, the low then the high corner of the bounding box of its
  // remaining points (2 * DIM values); box0 holds the boxes of all points.
  std::vector<double> box, box0;

  double* lo(int node) { return &box[static_cast<std::size_t>(node) * 2 * DIM]; }
  double* hi(int node) { return lo(node) + DIM; }
  const double* lo(int node) const { return &box[static_cast<std::size_t>(node) * 2 * DIM]; }
  const double* hi(int node) const { return lo(node) + DIM; }

  void fit_leaf_box(int node_idx) {
    const Node& node = nodes[node_idx];
    double* l = lo(node_idx);
    double* h = hi(node_idx);
    for (int k = 0; k < DIM; k++) {
      l[k] = std::numeric_limits<double>::infinity();
      h[k] = -std::numeric_limits<double>::infinity();
    }
    for (int i = node.start; i < node.end; i++) {
      const int idx = indices[i];
      if (!present[idx]) continue;
      for (int k = 0; k < DIM; k++) {
        const double c = space.coord(idx, k);
        if (c < l[k]) l[k] = c;
        if (c > h[k]) h[k] = c;
      }
    }
  }

  void fit_union_box(int node_idx) {
    const Node& node = nodes[node_idx];
    double* l = lo(node_idx);
    double* h = hi(node_idx);
    for (int k = 0; k < DIM; k++) {
      l[k] = std::min(lo(node.left)[k], lo(node.right)[k]);
      h[k] = std::max(hi(node.left)[k], hi(node.right)[k]);
    }
  }

  // Distance from q to the box of a node, computed as Space::dist computes a
  // distance: coordinate differences q - c, squares summed in coordinate
  // order, square root. Every step rounds monotonically, so the result is at
  // most the computed distance of every point in the box, with no slack.
  double box_bound(int node_idx, const Query& q) const {
    const double* l = lo(node_idx);
    const double* h = hi(node_idx);
    double sum = 0.0;
    for (int k = 0; k < DIM; k++) {
      const double c = q[k];
      const double e = c < l[k] ? c - l[k] : (c > h[k] ? c - h[k] : 0.0);
      sum += e * e;
    }
    return std::sqrt(sum);
  }

  // Lower bound on the distance from q to any remaining point of a node.
  double lower_bound(double d_pivot, double box_lb, int node_idx) const {
    return std::max(d_pivot - nodes[node_idx].radius, box_lb);
  }

  double dist(int i, int j) const { return space.dist(space.point(i), j); }

  // Build the subtree over indices[start..end)
  int build(int start, int end, int parent) {
    int node_idx = static_cast<int>(nodes.size());
    nodes.push_back(Node());
    nodes[node_idx].start = start;
    nodes[node_idx].end = end;
    nodes[node_idx].parent = parent;
    nodes[node_idx].remaining = end - start;
    box.resize(nodes.size() * 2 * DIM);

    int count = end - start;

    if (count <= LEAF_SIZE) {
      // Leaf: the medoid (point minimising its max distance to the others) is the pivot
      int best_pivot = indices[start];
      double best_max_d = std::numeric_limits<double>::infinity();
      for (int i = start; i < end; i++) {
        double max_d = 0.0;
        for (int j = start; j < end; j++) {
          double d = dist(indices[i], indices[j]);
          if (d > max_d) max_d = d;
        }
        if (max_d < best_max_d) {
          best_max_d = max_d;
          best_pivot = indices[i];
        }
      }
      nodes[node_idx].pivot = best_pivot;
      nodes[node_idx].radius = best_max_d;
      nodes[node_idx].left = -1;
      nodes[node_idx].right = -1;
      for (int i = start; i < end; i++) leaf_of[indices[i]] = node_idx;
      fit_leaf_box(node_idx);
      return node_idx;
    }

    // Two far-apart points define the split axis
    int p1 = indices[start];
    std::vector<double> d_from_p1(count);
    int far1_local = 0;
    for (int i = 0; i < count; i++) {
      d_from_p1[i] = dist(p1, indices[start + i]);
      if (d_from_p1[i] > d_from_p1[far1_local]) far1_local = i;
    }
    int far1 = indices[start + far1_local];

    std::vector<double> d_far1(count);
    int far2_local = 0;
    for (int i = 0; i < count; i++) {
      d_far1[i] = dist(far1, indices[start + i]);
      if (d_far1[i] > d_far1[far2_local]) far2_local = i;
    }
    int far2 = indices[start + far2_local];

    std::vector<double> d_far2(count);
    for (int i = 0; i < count; i++) {
      d_far2[i] = dist(far2, indices[start + i]);
    }

    // Projection on the far1-far2 axis drives the partition
    std::vector<double> proj(count);
    for (int i = 0; i < count; i++) proj[i] = d_far1[i] - d_far2[i];

    std::vector<int> order(count);
    std::iota(order.begin(), order.end(), 0);
    int mid_local = count / 2;
    std::nth_element(order.begin(), order.begin() + mid_local, order.end(),
      [&](int a, int b) { return proj[a] < proj[b]; }
    );

    std::vector<int> tmp(count);
    for (int i = 0; i < count; i++) tmp[i] = indices[start + order[i]];
    for (int i = 0; i < count; i++) indices[start + i] = tmp[i];

    int mid = start + mid_local;

    // Pivot: the point closest to the midpoint of the axis (proj ~ 0)
    int best_pivot_local = 0;
    double best_abs_proj = std::abs(proj[order[0]]);
    for (int i = 1; i < count; i++) {
      double ap = std::abs(proj[order[i]]);
      if (ap < best_abs_proj) {
        best_abs_proj = ap;
        best_pivot_local = i;
      }
    }
    int pivot_pt = indices[start + best_pivot_local];

    double radius = 0.0;
    for (int i = start; i < end; i++) {
      double d = dist(pivot_pt, indices[i]);
      if (d > radius) radius = d;
    }

    nodes[node_idx].pivot = pivot_pt;
    nodes[node_idx].radius = radius;

    // Index into nodes[] after each recursion: the vector may reallocate
    int left_idx = build(start, mid, node_idx);
    nodes[node_idx].left = left_idx;
    int right_idx = build(mid, end, node_idx);
    nodes[node_idx].right = right_idx;
    fit_union_box(node_idx);

    return node_idx;
  }

  void consider(int idx, double d, double& best_dist, int& best_idx) const {
    if (!present[idx]) return;
    if (d < best_dist || (d == best_dist && idx < best_idx)) {
      best_dist = d;
      best_idx = idx;
    }
  }

  // The slack keeps a subtree holding a point at exactly the bound from being
  // pruned by rounding in the bound.
  static bool beyond(double d_pivot, double radius, double bound) {
    const double slack = 1e-12 * (d_pivot + radius);
    return d_pivot - radius > bound + slack;
  }

  // `d_pivot` is the distance from the query to this node's pivot, `box_lb`
  // the distance to its box.
  void search(int node_idx, double d_pivot, double box_lb, const Query& q,
              double& best_dist, int& best_idx) const {
    const Node& node = nodes[node_idx];
    if (node.remaining == 0) return;
    if (box_lb > best_dist || beyond(d_pivot, node.radius, best_dist)) return;

    consider(node.pivot, d_pivot, best_dist, best_idx);

    if (node.left == -1) {
      for (int i = node.start; i < node.end; i++) {
        int idx = indices[i];
        if (idx == node.pivot || !present[idx]) continue;
        consider(idx, space.dist(q, idx), best_dist, best_idx);
      }
      return;
    }

    // Visit the closer child first for better pruning; a child sharing this
    // node's pivot reuses d_pivot.
    const Node& lnode = nodes[node.left];
    const Node& rnode = nodes[node.right];
    double d_left = (lnode.pivot == node.pivot) ? d_pivot : space.dist(q, lnode.pivot);
    double d_right = (rnode.pivot == node.pivot) ? d_pivot : space.dist(q, rnode.pivot);

    const double b_left = box_bound(node.left, q), b_right = box_bound(node.right, q);
    if (lower_bound(d_right, b_right, node.right) < lower_bound(d_left, b_left, node.left)) {
      search(node.right, d_right, b_right, q, best_dist, best_idx);
      search(node.left, d_left, b_left, q, best_dist, best_idx);
    } else {
      search(node.left, d_left, b_left, q, best_dist, best_idx);
      search(node.right, d_right, b_right, q, best_dist, best_idx);
    }
  }

  void collect(int node_idx, double d_pivot, const Query& q, double r,
               std::vector<int>& out) const {
    const Node& node = nodes[node_idx];
    if (node.remaining == 0 || box_bound(node_idx, q) > r ||
        beyond(d_pivot, node.radius, r)) return;
    if (node.left == -1) {
      for (int i = node.start; i < node.end; i++) {
        const int idx = indices[i];
        if (!present[idx]) continue;
        const double d = idx == node.pivot ? d_pivot : space.dist(q, idx);
        if (d <= r) out.push_back(idx);
      }
      return;
    }
    const Node& lnode = nodes[node.left];
    const Node& rnode = nodes[node.right];
    collect(node.left, lnode.pivot == node.pivot ? d_pivot : space.dist(q, lnode.pivot),
            q, r, out);
    collect(node.right, rnode.pivot == node.pivot ? d_pivot : space.dist(q, rnode.pivot),
            q, r, out);
  }
};

} // namespace balltree


class BallTree {
public:
  static constexpr int LEAF_SIZE = balltree::Tree<balltree::PlaneSpace>::LEAF_SIZE;

  // Coordinates are planar units for Euclidean distance and (x = longitude,
  // y = latitude) in degrees for haversine. The tree keeps references to the
  // coordinate vectors, which must outlive it.
  BallTree(const std::vector<double>& x, const std::vector<double>& y,
           spacc::PointDistance metric_)
    : px(x), py(y), metric(metric_) {
    if (metric.haversine) {
      sphere.reset(new balltree::Tree<balltree::ChordSpace>(balltree::ChordSpace(x, y)));
    } else {
      plane.reset(new balltree::Tree<balltree::PlaneSpace>(balltree::PlaneSpace{x, y}));
    }
  }

  int size() const { return plane ? plane->size() : sphere->size(); }
  std::size_t n_nodes() const { return plane ? plane->n_nodes() : sphere->n_nodes(); }

  // Number of points not yet removed.
  int remaining() const { return plane ? plane->remaining() : sphere->remaining(); }

  // Make every point available again.
  void reset() {
    if (plane) plane->reset();
    else sphere->reset();
  }

  // Take point i out of all later queries.
  void remove(int i) {
    if (plane) plane->remove(i);
    else sphere->remove(i);
  }

  // Nearest remaining point to the query (qx, qy); -1 when none remains.
  //
  // Haversine: let c be the chord to the chord-nearest point p. A point whose
  // computed haversine distance is at most that of p lies, in exact
  // arithmetic, at most twice the haversine rounding error farther along the
  // great circle, and the chord grows by no more than the arc. Every such
  // point therefore lies within chord c + CHORD_SLACK, which covers the
  // rounding of both formulas with a wide margin (the haversine formula loses
  // most near antipodal points, about 1e-8 in units of the radius). The
  // haversine distances of the points in that radius decide.
  int nearest(double qx, double qy) const {
    double best;
    if (plane) return plane->nearest(balltree::PlaneSpace::Query{qx, qy}, best);
    const balltree::ChordSpace::Query q = balltree::ChordSpace::unit(qx, qy);
    const int chord_nearest = sphere->nearest(q, best);
    if (chord_nearest < 0) return -1;
    candidates.clear();
    sphere->within(q, best + CHORD_SLACK, candidates);
    int best_idx = -1;
    double best_dist = std::numeric_limits<double>::infinity();
    for (int idx : candidates) {
      const double d = metric(qx, qy, px[idx], py[idx]);
      if (d < best_dist || (d == best_dist && idx < best_idx)) {
        best_dist = d;
        best_idx = idx;
      }
    }
    return best_idx;
  }

private:
  static constexpr double CHORD_SLACK = 1e-7;

  const std::vector<double>& px;
  const std::vector<double>& py;
  spacc::PointDistance metric;
  std::unique_ptr<balltree::Tree<balltree::PlaneSpace>> plane;
  std::unique_ptr<balltree::Tree<balltree::ChordSpace>> sphere;
  mutable std::vector<int> candidates;
};

#endif // SPACC_BALLTREE_H

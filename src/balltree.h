#ifndef SPACC_BALLTREE_H
#define SPACC_BALLTREE_H

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include "core/distance_core.h"

// ============================================================================
// Ball tree for nearest-remaining-site queries, in planar (Euclidean) or
// great-circle (haversine) distance.
//
// Points are recursively partitioned into nested bounding balls. Each node
// stores a pivot point, a radius enclosing every point of its subtree and the
// number of its points not yet removed. A query prunes subtrees that are
// empty or whose closest possible point (pivot distance minus radius) is
// farther than the current best, so the cost of a query does not grow with
// the number of removed points lying between the query and its answer.
//
// Ties in distance go to the lowest point index, the rule of the brute-force
// scans in core/accumulation_core.h.
// ============================================================================

class BallTree {
public:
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

  // Coordinates are planar units for Euclidean distance and (x = longitude,
  // y = latitude) in degrees for haversine. The tree keeps references to the
  // coordinate vectors, which must outlive it.
  BallTree(const std::vector<double>& x, const std::vector<double>& y,
           spacc::PointDistance metric_)
    : px(x), py(y), metric(metric_), n_points(static_cast<int>(x.size())),
      indices(n_points), leaf_of(n_points, -1), present(n_points, 1)
  {
    std::iota(indices.begin(), indices.end(), 0);
    nodes.reserve(2 * n_points / LEAF_SIZE + 1);
    if (n_points > 0) build(0, n_points, -1);
  }

  int size() const { return n_points; }
  std::size_t n_nodes() const { return nodes.size(); }

  // Number of points not yet removed.
  int remaining() const { return nodes.empty() ? 0 : nodes[0].remaining; }

  // Make every point available again.
  void reset() {
    std::fill(present.begin(), present.end(), 1);
    for (Node& node : nodes) node.remaining = node.end - node.start;
  }

  // Take point i out of all later queries.
  void remove(int i) {
    if (!present[i]) return;
    present[i] = 0;
    for (int node = leaf_of[i]; node != -1; node = nodes[node].parent) {
      nodes[node].remaining--;
    }
  }

  // Nearest remaining point to the query (qx, qy); -1 when none remains.
  int nearest(double qx, double qy) const {
    if (remaining() == 0) return -1;
    double best_dist = std::numeric_limits<double>::infinity();
    int best_idx = -1;
    search(0, dist_to(qx, qy, nodes[0].pivot), qx, qy, best_dist, best_idx);
    return best_idx;
  }

private:
  const std::vector<double>& px;
  const std::vector<double>& py;
  spacc::PointDistance metric;
  int n_points;
  std::vector<Node> nodes;
  std::vector<int> indices;   // permuted point indices
  std::vector<int> leaf_of;   // leaf node holding each point
  std::vector<char> present;  // 1 while a point has not been removed

  double dist(int i, int j) const {
    return metric(px[i], py[i], px[j], py[j]);
  }

  double dist_to(double qx, double qy, int j) const {
    return metric(qx, qy, px[j], py[j]);
  }

  // Build the subtree over indices[start..end)
  int build(int start, int end, int parent) {
    int node_idx = static_cast<int>(nodes.size());
    nodes.push_back(Node());
    nodes[node_idx].start = start;
    nodes[node_idx].end = end;
    nodes[node_idx].parent = parent;
    nodes[node_idx].remaining = end - start;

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

    return node_idx;
  }

  void consider(int idx, double d, double& best_dist, int& best_idx) const {
    if (!present[idx]) return;
    if (d < best_dist || (d == best_dist && idx < best_idx)) {
      best_dist = d;
      best_idx = idx;
    }
  }

  // `d_pivot` is the distance from the query to this node's pivot.
  void search(int node_idx, double d_pivot, double qx, double qy,
              double& best_dist, int& best_idx) const {
    const Node& node = nodes[node_idx];
    if (node.remaining == 0) return;

    // The slack keeps a subtree holding a point at exactly the best distance
    // from being pruned by rounding in the bound, so ties resolve by index.
    const double slack = 1e-12 * (d_pivot + node.radius);
    if (d_pivot - node.radius > best_dist + slack) return;

    consider(node.pivot, d_pivot, best_dist, best_idx);

    if (node.left == -1) {
      for (int i = node.start; i < node.end; i++) {
        int idx = indices[i];
        if (idx == node.pivot || !present[idx]) continue;
        consider(idx, dist_to(qx, qy, idx), best_dist, best_idx);
      }
      return;
    }

    // Visit the closer child first for better pruning; a child sharing this
    // node's pivot reuses d_pivot.
    const Node& lnode = nodes[node.left];
    const Node& rnode = nodes[node.right];
    double d_left = (lnode.pivot == node.pivot) ? d_pivot : dist_to(qx, qy, lnode.pivot);
    double d_right = (rnode.pivot == node.pivot) ? d_pivot : dist_to(qx, qy, rnode.pivot);

    if (d_right - rnode.radius < d_left - lnode.radius) {
      search(node.right, d_right, qx, qy, best_dist, best_idx);
      search(node.left, d_left, qx, qy, best_dist, best_idx);
    } else {
      search(node.left, d_left, qx, qy, best_dist, best_idx);
      search(node.right, d_right, qx, qy, best_dist, best_idx);
    }
  }
};

#endif // SPACC_BALLTREE_H

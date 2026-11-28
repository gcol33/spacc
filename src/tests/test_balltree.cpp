// test_balltree.cpp
// Catch2 tests for BallTree (nearest remaining point, Euclidean and haversine)

#include "catch.hpp"
#include "../balltree.h"
#include "../core/accumulation_core.h"

using spacc::PointDistance;

namespace {

const PointDistance euclid{false};
const PointDistance haversine{true};

// Deterministic pseudo-random coordinates in [lo, hi).
std::vector<double> scattered(int n, unsigned seed, double lo, double hi) {
  std::vector<double> v(n);
  unsigned state = seed;
  for (int i = 0; i < n; i++) {
    state = state * 1664525u + 1013904223u;
    v[i] = lo + (hi - lo) * ((state >> 8) / 16777216.0);
  }
  return v;
}

// Nearest-neighbour walk and nearest-centroid walk through the tree.
std::vector<int> tree_walk(BallTree& tree, const std::vector<double>& x,
                           const std::vector<double>& y, int seed) {
  std::vector<int> order;
  tree.reset();
  tree.remove(seed);
  spacc::nn_walk_order(static_cast<int>(x.size()), seed,
    [&](int current, const spacc::VisitedFlags&) {
      const int next = tree.nearest(x[current], y[current]);
      tree.remove(next);
      return next;
    }, order);
  return order;
}

std::vector<int> tree_kncn(BallTree& tree, const std::vector<double>& x,
                           const std::vector<double>& y, int seed) {
  std::vector<int> order;
  tree.reset();
  tree.remove(seed);
  spacc::kncn_order(x, y, seed,
    [&](double cx, double cy, const spacc::VisitedFlags&) {
      const int next = tree.nearest(cx, cy);
      tree.remove(next);
      return next;
    }, order);
  return order;
}

std::vector<int> brute_walk(const std::vector<double>& x, const std::vector<double>& y,
                            int seed, const PointDistance& metric) {
  std::vector<int> order;
  const int n = static_cast<int>(x.size());
  auto d = [&](int i, int j) { return metric(x[i], y[i], x[j], y[j]); };
  spacc::nn_walk_order(n, seed,
    [&](int current, const spacc::VisitedFlags& visited) {
      return spacc::nearest_unvisited(d, current, n, visited);
    }, order);
  return order;
}

std::vector<int> brute_kncn(const std::vector<double>& x, const std::vector<double>& y,
                            int seed, const PointDistance& metric) {
  std::vector<int> order;
  spacc::kncn_order(x, y, seed,
    [&](double cx, double cy, const spacc::VisitedFlags& visited) {
      return spacc::nearest_unvisited_point(cx, cy, x, y, visited, metric);
    }, order);
  return order;
}

} // namespace

TEST_CASE("BallTree construction", "[balltree]") {
  SECTION("small tree") {
    std::vector<double> x = {0.0, 1.0, 2.0};
    std::vector<double> y = {0.0, 0.0, 0.0};
    BallTree tree(x, y, euclid);
    REQUIRE(tree.size() == 3);
    REQUIRE(tree.remaining() == 3);
    REQUIRE(tree.n_nodes() == 1);
  }

  SECTION("single point") {
    std::vector<double> x = {5.0};
    std::vector<double> y = {10.0};
    BallTree tree(x, y, euclid);
    REQUIRE(tree.nearest(0.0, 0.0) == 0);
    tree.remove(0);
    REQUIRE(tree.nearest(0.0, 0.0) == -1);
  }

  SECTION("a leaf holds LEAF_SIZE points; one more splits it") {
    std::vector<double> x, y;
    for (int i = 0; i < BallTree::LEAF_SIZE; i++) {
      x.push_back(static_cast<double>(i));
      y.push_back(0.0);
    }
    REQUIRE(BallTree(x, y, euclid).n_nodes() == 1);
    x.push_back(static_cast<double>(BallTree::LEAF_SIZE));
    y.push_back(0.0);
    REQUIRE(BallTree(x, y, euclid).n_nodes() == 3);
  }
}

TEST_CASE("BallTree nearest remaining point", "[balltree]") {
  SECTION("removal moves the answer outwards and reset restores it") {
    std::vector<double> x = {0.0, 1.0, 2.0};
    std::vector<double> y = {0.0, 0.0, 0.0};
    BallTree tree(x, y, euclid);

    REQUIRE(tree.nearest(0.0, 0.0) == 0);
    tree.remove(0);
    REQUIRE(tree.nearest(0.0, 0.0) == 1);
    tree.remove(1);
    REQUIRE(tree.nearest(0.0, 0.0) == 2);
    tree.remove(2);
    REQUIRE(tree.nearest(0.0, 0.0) == -1);
    REQUIRE(tree.remaining() == 0);

    tree.reset();
    REQUIRE(tree.remaining() == 3);
    REQUIRE(tree.nearest(0.0, 0.0) == 0);
  }

  SECTION("removing a point twice counts once") {
    std::vector<double> x = {0.0, 1.0, 2.0};
    std::vector<double> y = {0.0, 0.0, 0.0};
    BallTree tree(x, y, euclid);
    tree.remove(1);
    tree.remove(1);
    REQUIRE(tree.remaining() == 2);
  }

  SECTION("off-grid query") {
    std::vector<double> x = {0.0, 10.0, 20.0};
    std::vector<double> y = {0.0, 0.0, 0.0};
    BallTree tree(x, y, euclid);
    REQUIRE(tree.nearest(11.0, 0.0) == 1);
  }

  SECTION("ties go to the lowest index, across leaves") {
    // 10 x 10 unit grid, point index = 10 * i + j at (i, j). The query at the
    // centre of a cell is equidistant from its four corners.
    std::vector<double> x, y;
    for (int i = 0; i < 10; i++) {
      for (int j = 0; j < 10; j++) {
        x.push_back(static_cast<double>(i));
        y.push_back(static_cast<double>(j));
      }
    }
    BallTree tree(x, y, euclid);
    REQUIRE(tree.nearest(4.5, 4.5) == 44);
    tree.remove(44);
    REQUIRE(tree.nearest(4.5, 4.5) == 45);
    tree.remove(45);
    REQUIRE(tree.nearest(4.5, 4.5) == 54);
    tree.remove(54);
    REQUIRE(tree.nearest(4.5, 4.5) == 55);
  }

  SECTION("coincident points are returned in index order") {
    std::vector<double> x(40, 1.0), y(40, 2.0);
    BallTree tree(x, y, euclid);
    for (int i = 0; i < 40; i++) {
      REQUIRE(tree.nearest(0.0, 0.0) == i);
      tree.remove(i);
    }
  }
}

TEST_CASE("BallTree walks equal the brute-force walks", "[balltree]") {
  SECTION("Euclidean, scattered points") {
    const int n = 700;
    std::vector<double> x = scattered(n, 1u, 0.0, 1.0);
    std::vector<double> y = scattered(n, 2u, 0.0, 1.0);
    BallTree tree(x, y, euclid);
    for (int seed : {0, 123, 699}) {
      REQUIRE(tree_walk(tree, x, y, seed) == brute_walk(x, y, seed, euclid));
      REQUIRE(tree_kncn(tree, x, y, seed) == brute_kncn(x, y, seed, euclid));
    }
  }

  SECTION("Euclidean, regular grid with tied distances") {
    std::vector<double> x, y;
    for (int i = 0; i < 20; i++) {
      for (int j = 0; j < 20; j++) {
        x.push_back(static_cast<double>(i));
        y.push_back(static_cast<double>(j));
      }
    }
    BallTree tree(x, y, euclid);
    for (int seed : {0, 210, 399}) {
      REQUIRE(tree_walk(tree, x, y, seed) == brute_walk(x, y, seed, euclid));
      REQUIRE(tree_kncn(tree, x, y, seed) == brute_kncn(x, y, seed, euclid));
    }
  }

  SECTION("haversine, scattered longitude and latitude") {
    const int n = 500;
    std::vector<double> lon = scattered(n, 3u, -10.0, 30.0);
    std::vector<double> lat = scattered(n, 4u, 35.0, 70.0);
    BallTree tree(lon, lat, haversine);
    for (int seed : {0, 250, 499}) {
      REQUIRE(tree_walk(tree, lon, lat, seed) == brute_walk(lon, lat, seed, haversine));
      REQUIRE(tree_kncn(tree, lon, lat, seed) == brute_kncn(lon, lat, seed, haversine));
    }
  }
}

TEST_CASE("BallTree haversine walks equal the brute-force walks across the globe", "[balltree]") {
  // The whole globe, the antimeridian, both poles and repeated points
  const int n = 400;
  std::vector<double> lon = scattered(n, 5u, -180.0, 180.0);
  std::vector<double> lat = scattered(n, 6u, -90.0, 90.0);
  for (int i = 0; i < 40; i++) { lon[i + 40] = lon[i]; lat[i + 40] = lat[i]; }
  lat[100] = 90.0; lat[101] = -90.0; lon[102] = 180.0; lon[103] = -180.0;
  BallTree tree(lon, lat, haversine);
  for (int seed : {0, 41, 100, 399}) {
    REQUIRE(tree_walk(tree, lon, lat, seed) == brute_walk(lon, lat, seed, haversine));
    REQUIRE(tree_kncn(tree, lon, lat, seed) == brute_kncn(lon, lat, seed, haversine));
  }
}

TEST_CASE("BallTree with geographic coordinates", "[balltree]") {
  // (lon, lat): Paris, London, Berlin, Madrid, Rome, Brussels, Amsterdam, Vienna
  std::vector<double> lon = {2.3522, -0.1276, 13.4050, -3.7038, 12.4964, 4.9041, 4.8952, 16.3738};
  std::vector<double> lat = {48.8566, 51.5074, 52.5200, 40.4168, 41.9028, 50.8503, 52.3702, 48.2082};
  BallTree tree(lon, lat, haversine);

  REQUIRE(tree.nearest(2.3522, 48.8566) == 0);
  tree.remove(0);
  // Brussels (about 287 km) is nearer to Paris than London (about 344 km)
  REQUIRE(tree.nearest(2.3522, 48.8566) == 5);
}

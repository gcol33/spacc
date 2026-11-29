// test_accumulation.cpp
// Catch2 tests for the order generators and accumulation kernels

#include "catch.hpp"
#include "../core/accumulation_core.h"
#include "../core/geometry_core.h"

using namespace spacc;

namespace {

// Accessors over std containers
struct Species {
  SiteSpeciesMatrix m;
  int operator()(int site, int sp) const { return m[site][sp]; }
};

struct Dist {
  DistanceMatrix d;
  double operator()(int i, int j) const { return d[i][j]; }
};

struct OrderOf {
  std::vector<int> v;
  int operator()(int step) const { return v[step]; }
};

SiteRows<int> rows_of(const SiteSpeciesMatrix& species) {
  return SiteRows<int>(Species{species}, static_cast<int>(species.size()),
                       static_cast<int>(species[0].size()));
}

std::vector<int> richness_curve(const SiteSpeciesMatrix& species, const std::vector<int>& order) {
  std::vector<int> curve(order.size());
  richness_along_order(rows_of(species), OrderOf{order},
                       [&](int step, int r) { curve[step] = r; });
  return curve;
}

std::vector<int> walk_by_matrix(const DistanceMatrix& d, int seed) {
  const int n = static_cast<int>(d.size());
  Dist dist{d};
  std::vector<int> order;
  nn_walk_order(n, seed,
    [&](int current, const VisitedFlags& visited) {
      return nearest_unvisited(dist, current, n, visited);
    }, order);
  return order;
}

bool is_permutation(const std::vector<int>& order, int n) {
  std::vector<int> sorted(order);
  std::sort(sorted.begin(), sorted.end());
  for (int i = 0; i < n; i++) if (sorted[i] != i) return false;
  return static_cast<int>(order.size()) == n;
}

} // namespace


TEST_CASE("richness_along_order", "[accumulation]") {
  SiteSpeciesMatrix species = {
    {1, 0, 0},  // site 0: species 0
    {1, 1, 0},  // site 1: species 0, 1
    {0, 1, 1}   // site 2: species 1, 2
  };

  SECTION("counts new species along the order") {
    std::vector<int> curve = richness_curve(species, {0, 1, 2});
    REQUIRE(curve == std::vector<int>{1, 2, 3});
  }

  SECTION("order changes the curve, not the endpoint") {
    std::vector<int> curve = richness_curve(species, {2, 0, 1});
    REQUIRE(curve == std::vector<int>{2, 3, 3});
  }

  SECTION("same species everywhere") {
    SiteSpeciesMatrix same = {{1, 1}, {1, 1}, {1, 1}};
    REQUIRE(richness_curve(same, {0, 1, 2}) == std::vector<int>{2, 2, 2});
  }

  SECTION("single site") {
    SiteSpeciesMatrix one = {{1, 1, 0, 1}};
    REQUIRE(richness_curve(one, {0}) == std::vector<int>{3});
  }
}


TEST_CASE("SiteRows", "[accumulation]") {
  SiteSpeciesMatrix species = {{5, 0, 0}, {0, 0, 0}, {1, 2, -1}};
  SiteRows<int> rows = rows_of(species);

  SECTION("nonzero entries by site, species in index order") {
    REQUIRE(rows.n_sites == 3);
    REQUIRE(rows.n_species == 3);
    REQUIRE(rows.start == std::vector<std::size_t>{0, 1, 1, 4});
    REQUIRE(rows.species == std::vector<int>{0, 0, 1, 2});
    REQUIRE(rows.value == std::vector<int>{5, 1, 2, -1});
  }

  SECTION("occurring species and the largest species total count positive values") {
    REQUIRE(rows.n_occurring == 2);
    REQUIRE(rows.max_total == 6.0);
  }

  SECTION("a site row views its entries") {
    SiteRow<int> row = site_row(rows, 2);
    REQUIRE(row.site == 2);
    REQUIRE(row.size == 3);
    REQUIRE(row.species[1] == 1);
    REQUIRE(row.value[2] == -1);
    REQUIRE(site_row(rows, 1).size == 0);
  }
}


TEST_CASE("accumulate_along_order", "[accumulation]") {
  SiteSpeciesMatrix species = {{5, 0}, {1, 2}, {0, 3}};
  std::vector<int> cumulative(2, 0);
  std::vector<std::vector<int>> seen;
  accumulate_along_order(rows_of(species), OrderOf{{2, 0, 1}}, cumulative,
    [&](int, int) { seen.push_back(cumulative); });

  REQUIRE(seen.size() == 3);
  REQUIRE(seen[0] == std::vector<int>{0, 3});
  REQUIRE(seen[1] == std::vector<int>{5, 3});
  REQUIRE(seen[2] == std::vector<int>{6, 5});
}


TEST_CASE("nn_walk_order", "[accumulation]") {
  // Sites on a line: 0 -- 1 -- 2 -- 3
  DistanceMatrix d = {
    {0.0, 1.0, 2.0, 3.0},
    {1.0, 0.0, 1.0, 2.0},
    {2.0, 1.0, 0.0, 1.0},
    {3.0, 2.0, 1.0, 0.0}
  };

  SECTION("walks away from the seed along the line") {
    REQUIRE(walk_by_matrix(d, 0) == std::vector<int>{0, 1, 2, 3});
    REQUIRE(walk_by_matrix(d, 3) == std::vector<int>{3, 2, 1, 0});
  }

  SECTION("from the middle, ties resolve to the lowest index then continue") {
    REQUIRE(walk_by_matrix(d, 1) == std::vector<int>{1, 0, 2, 3});
  }

  SECTION("visits every site once") {
    REQUIRE(is_permutation(walk_by_matrix(d, 2), 4));
  }
}


TEST_CASE("kncn_order", "[accumulation]") {
  // Sites at (0,0), (2,0), (1,2): from (0,0) the centroid is the seed, so
  // (2,0) at distance 2 beats (1,2) at sqrt(5).
  std::vector<double> x = {0, 2, 1};
  std::vector<double> y = {0, 0, 2};
  PointDistance euclid{false};
  std::vector<int> order;
  kncn_order(x, y, 0,
    [&](double cx, double cy, const VisitedFlags& visited) {
      return nearest_unvisited_point(cx, cy, x, y, visited, euclid);
    }, order);

  REQUIRE(order == std::vector<int>{0, 1, 2});
}


TEST_CASE("DriftBoundNearest walks equal the brute-force kncn walks", "[accumulation]") {
  auto check = [](const std::vector<double>& x, const std::vector<double>& y,
                  PointDistance dist, double abs_slack) {
    for (int seed : {0, 17, static_cast<int>(x.size()) - 1}) {
      std::vector<int> brute, bound;
      kncn_order(x, y, seed,
        [&](double cx, double cy, const VisitedFlags& visited) {
          return nearest_unvisited_point(cx, cy, x, y, visited, dist);
        }, brute);
      DriftBoundNearest<PointDistance> nearest(x, y, dist, abs_slack);
      kncn_order(x, y, seed,
        [&](double cx, double cy, const VisitedFlags& visited) {
          return nearest(cx, cy, visited);
        }, bound);
      REQUIRE(bound == brute);
    }
  };
  unsigned state = 11u;
  auto unif = [&]() {
    state = state * 1664525u + 1013904223u;
    return (state >> 8) / 16777216.0;
  };

  SECTION("random planar points") {
    std::vector<double> x(800), y(800);
    for (int i = 0; i < 800; i++) { x[i] = unif(); y[i] = unif(); }
    check(x, y, PointDistance{false}, 0.0);
  }

  SECTION("a grid, where distances tie") {
    std::vector<double> x, y;
    for (int i = 0; i < 25; i++) {
      for (int j = 0; j < 25; j++) { x.push_back(i); y.push_back(j); }
    }
    check(x, y, PointDistance{false}, 0.0);
  }

  SECTION("haversine, across the dateline and towards the poles") {
    std::vector<double> lon(600), lat(600);
    for (int i = 0; i < 600; i++) { lon[i] = -180 + 360 * unif(); lat[i] = -85 + 170 * unif(); }
    check(lon, lat, PointDistance{true}, 1e-3);
  }
}


TEST_CASE("focal_order", "[accumulation]") {
  std::vector<double> x = {0.0, 3.0, 1.0, 1.0};
  std::vector<double> y = {0.0, 0.0, 0.0, 0.0};
  std::vector<int> order;

  SECTION("ranks sites by distance from the focus") {
    double fx = 2.9;
    focal_order(4, [&](int site) { return std::fabs(x[site] - fx); }, order);
    REQUIRE(order == std::vector<int>{1, 2, 3, 0});
  }

  SECTION("ties keep site index order") {
    double fx = 1.0;
    focal_order(4, [&](int site) { return std::fabs(x[site] - fx); }, order);
    REQUIRE(order == std::vector<int>{2, 3, 0, 1});
  }
}


TEST_CASE("gaussian_order", "[accumulation]") {
  DistanceMatrix d = {
    {0.0, 1.0, 10.0},
    {1.0, 0.0, 9.0},
    {10.0, 9.0, 0.0}
  };
  Dist dist{d};
  std::vector<int> order;

  SECTION("a draw of zero always takes the first unvisited candidate") {
    gaussian_order(dist, 3, 0, 1.0, []() { return 0.0; }, order);
    REQUIRE(order == std::vector<int>{0, 1, 2});
  }

  SECTION("a draw just below one takes the last candidate with positive weight") {
    gaussian_order(dist, 3, 0, 5.0, []() { return 0.999999; }, order);
    REQUIRE(order == std::vector<int>{0, 2, 1});
  }

  SECTION("underflowed weights fall back to the nearest unvisited site") {
    gaussian_order(dist, 3, 0, 1e-3, []() { return 0.5; }, order);
    REQUIRE(order == std::vector<int>{0, 1, 2});
  }

  SECTION("always a permutation") {
    double u = 0.37;
    gaussian_order(dist, 3, 2, 2.0, [&]() { u = std::fmod(u * 7.1, 1.0); return u; }, order);
    REQUIRE(is_permutation(order, 3));
  }
}


TEST_CASE("kncn_matrix_order", "[accumulation]") {
  SECTION("three sites: same order as the centroid rule") {
    std::vector<double> x = {0, 2, 1};
    std::vector<double> y = {0, 0, 2};
    PointDistance euclid{false};
    std::vector<int> order;
    kncn_matrix_order([&](int i, int j) { return euclid(x[i], y[i], x[j], y[j]); },
                      3, 0, order);
    REQUIRE(order == std::vector<int>{0, 1, 2});
  }

  SECTION("Euclidean distances reproduce the centroid walk") {
    // Sum of squared distances to the visited sites ranks candidates exactly
    // as their distance to the centroid does.
    const int n = 150;
    std::vector<double> x(n), y(n);
    unsigned state = 7u;
    for (int i = 0; i < n; i++) {
      state = state * 1664525u + 1013904223u;
      x[i] = (state >> 8) / 16777216.0;
      state = state * 1664525u + 1013904223u;
      y[i] = (state >> 8) / 16777216.0;
    }
    PointDistance euclid{false};
    for (int seed : {0, 42, 149}) {
      std::vector<int> by_centroid, by_matrix;
      kncn_order(x, y, seed,
        [&](double cx, double cy, const VisitedFlags& visited) {
          return nearest_unvisited_point(cx, cy, x, y, visited, euclid);
        }, by_centroid);
      kncn_matrix_order([&](int i, int j) { return euclid(x[i], y[i], x[j], y[j]); },
                        n, seed, by_matrix);
      REQUIRE(by_matrix == by_centroid);
    }
  }

  SECTION("a non-Euclidean matrix is followed as given") {
    // Site 2 is far from site 0 but close to site 1; site 3 is the reverse.
    // After {0, 1}: sum of squares is 9 + 1 = 10 for site 2 and 4 + 16 = 20
    // for site 3.
    DistanceMatrix d = {
      {0.0, 1.0, 3.0, 2.0},
      {1.0, 0.0, 1.0, 4.0},
      {3.0, 1.0, 0.0, 1.0},
      {2.0, 4.0, 1.0, 0.0}
    };
    std::vector<int> order;
    kncn_matrix_order(Dist{d}, 4, 0, order);
    REQUIRE(order == std::vector<int>{0, 1, 2, 3});
  }
}


TEST_CASE("cone_order", "[accumulation]") {
  SECTION("planar: sites inside the wedge come first, by distance") {
    // Seed at the origin; sites east (in cone), far east, and north (out of cone)
    std::vector<double> x = {0.0, 1.0, 3.0, 0.0};
    std::vector<double> y = {0.0, 0.0, 0.0, 1.0};
    PointDistance dist{false};
    PointDirection direction{false};
    std::vector<int> order;
    auto run = [&](double angle) {
      cone_order(4, 0, angle, PI / 4,
        [&](int i) { return dist(x[0], y[0], x[i], y[i]); },
        [&](int i) { return direction(x[0], y[0], x[i], y[i]); }, order);
      return order;
    };
    REQUIRE(run(0.0) == std::vector<int>{0, 1, 2, 3});
    // Pointing north, the northern site overtakes both eastern ones
    REQUIRE(run(PI / 2) == std::vector<int>{0, 3, 1, 2});
    // An angle given one full turn further on selects the same wedge
    REQUIRE(run(PI / 2 + 2 * PI) == std::vector<int>{0, 3, 1, 2});
  }

  SECTION("distances from a matrix, directions from coordinates") {
    std::vector<double> x = {0.0, 1.0, 3.0, 0.0};
    std::vector<double> y = {0.0, 0.0, 0.0, 1.0};
    // In the matrix the far eastern site (2) is nearer the seed than site 1.
    DistanceMatrix d = {
      {0.0, 5.0, 2.0, 1.0},
      {5.0, 0.0, 1.0, 1.0},
      {2.0, 1.0, 0.0, 1.0},
      {1.0, 1.0, 1.0, 0.0}
    };
    PointDirection direction{false};
    std::vector<int> order;
    cone_order(4, 0, 0.0, PI / 4,
      [&](int i) { return d[0][i]; },
      [&](int i) { return direction(x[0], y[0], x[i], y[i]); }, order);
    REQUIRE(order == std::vector<int>{0, 2, 1, 3});
  }

  SECTION("haversine: the wedge follows great-circle bearings") {
    // Seed at 60 N. Site 1 lies due east along the great circle (bearing 90
    // degrees) and ends south of the seed's parallel; site 2 sits on the
    // seed's parallel 40 degrees of longitude east, whose initial bearing is
    // 72.5 degrees. A wedge of half-width 10 degrees pointing east (angle 0)
    // holds site 1 only, although site 2 is the nearer one and has planar
    // angle exactly 0.
    std::vector<double> lon = {0.0, 60.0, 40.0};
    std::vector<double> lat = {60.0, 40.8933946491309, 60.0};
    PointDistance dist{true};
    PointDirection sphere{true}, plane{false};
    std::vector<int> order;
    const double width = 10.0 * PI / 180.0;
    auto d0 = [&](int i) { return dist(lon[0], lat[0], lon[i], lat[i]); };
    REQUIRE(d0(2) < d0(1));

    cone_order(3, 0, 0.0, width, d0,
      [&](int i) { return sphere(lon[0], lat[0], lon[i], lat[i]); }, order);
    REQUIRE(order == std::vector<int>{0, 1, 2});

    cone_order(3, 0, 0.0, width, d0,
      [&](int i) { return plane(lon[0], lat[0], lon[i], lat[i]); }, order);
    REQUIRE(order == std::vector<int>{0, 2, 1});
  }
}


TEST_CASE("richness_within_radii", "[accumulation]") {
  SiteSpeciesMatrix species = {{1, 0, 0}, {1, 1, 0}, {0, 1, 1}, {0, 0, 1}};
  DistanceMatrix d = {
    {0.0, 1.0, 2.0, 2.0},
    {1.0, 0.0, 1.0, 1.5},
    {2.0, 1.0, 0.0, 0.5},
    {2.0, 1.5, 0.5, 0.0}
  };
  SiteRows<int> rows = rows_of(species);

  // Brute force: every site within the radius, its species counted once
  auto brute = [&](int seed, double radius) {
    std::vector<bool> seen(3, false);
    int richness = 0, included = 0;
    for (int i = 0; i < 4; i++) {
      if (d[seed][i] > radius) continue;
      included++;
      for (int sp = 0; sp < 3; sp++) {
        if (!seen[sp] && species[i][sp] > 0) { seen[sp] = true; richness++; }
      }
    }
    return std::make_pair(richness, included);
  };

  // Radii in any order, repeated, below zero and beyond every site
  std::vector<double> radii = {1.0, 0.0, 2.0, 1.0, -1.0, 0.5, 5.0, 1.5};
  for (int seed = 0; seed < 4; seed++) {
    std::vector<std::pair<double, int>> ranked;
    rank_by_distance(4, [&](int site) { return d[seed][site]; }, ranked);
    std::vector<std::pair<int, int>> got(radii.size());
    richness_within_radii(rows, ranked, radii, [&](int r, int richness, int included) {
      got[r] = std::make_pair(richness, included);
    });
    for (std::size_t r = 0; r < radii.size(); r++) {
      REQUIRE(got[r] == brute(seed, radii[r]));
    }
  }
}


TEST_CASE("geometry: hull area along an order and Voronoi cells", "[geometry]") {
  // unit square corners plus its centre
  std::vector<double> xs = {0, 1, 1, 0, 0.5};
  std::vector<double> ys = {0, 0, 1, 1, 0.5};
  auto x = [&](int i) { return xs[i]; };
  auto y = [&](int i) { return ys[i]; };

  SECTION("hull area grows only when a site falls outside the hull") {
    std::vector<int> order = {4, 0, 1, 2, 3};
    double area[5];
    spacc::hull_area_along_order(x, y, [&](int k) { return order[k]; }, 5, area);
    REQUIRE(area[0] == Approx(0.0));
    REQUIRE(area[1] == Approx(0.0));
    REQUIRE(area[2] == Approx(0.25));   // centre, (0,0), (1,0)
    REQUIRE(area[3] == Approx(0.5));
    REQUIRE(area[4] == Approx(1.0));
  }

  SECTION("Voronoi cells tile the bounding box") {
    std::vector<double> cells = spacc::voronoi_cell_areas(x, y, 5, 0, 1, 0, 1);
    double total = 0.0;
    for (double c : cells) total += c;
    REQUIRE(total == Approx(1.0));
    REQUIRE(cells[4] == Approx(0.5));   // the centre owns the inner diamond
    REQUIRE(cells[0] == Approx(0.125));
  }
}

// core/beta_core.h
// Pure C++ beta diversity calculations for spacc
// Based on Baselga (2010) partitioning
// No Rcpp dependencies - testable with Catch2

#ifndef SPACC_CORE_BETA_H
#define SPACC_CORE_BETA_H

#include "types.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <vector>

namespace spacc {

// Structure to hold beta diversity components
struct BetaComponents {
  double total;
  double turnover;
  double nestedness;

  BetaComponents() : total(0.0), turnover(0.0), nestedness(0.0) {}
  BetaComponents(double t, double tu, double n) : total(t), turnover(tu), nestedness(n) {}
};

// Calculate Sorensen-based beta diversity and its components
// a = shared species, b = unique to set1, c = unique to set2
inline BetaComponents calc_beta_sorensen(int a, int b, int c) {
  BetaComponents result;

  if (a + b + c == 0) return result;

  // Total beta (Sorensen dissimilarity)
  result.total = static_cast<double>(b + c) / (2.0 * a + b + c);

  // Turnover component (Simpson)
  int min_bc = std::min(b, c);
  if (a + min_bc > 0) {
    result.turnover = static_cast<double>(min_bc) / (a + min_bc);
  }

  // Nestedness component (total - turnover)
  result.nestedness = result.total - result.turnover;

  return result;
}

// Calculate Jaccard-based beta diversity and its components
inline BetaComponents calc_beta_jaccard(int a, int b, int c) {
  BetaComponents result;

  if (a + b + c == 0) return result;

  // Total beta (Jaccard dissimilarity)
  result.total = static_cast<double>(b + c) / (a + b + c);

  // Turnover component
  int min_bc = std::min(b, c);
  if (a + min_bc > 0) {
    result.turnover = 2.0 * static_cast<double>(min_bc) / (a + 2.0 * min_bc);
  }

  // Nestedness component
  result.nestedness = result.total - result.turnover;

  return result;
}

// Count shared and unique species between two sets
// Returns tuple<a, b, c> where:
//   a = shared species
//   b = unique to set1
//   c = unique to set2
inline std::tuple<int, int, int> count_abc(
    const SpeciesSet& set1,
    const SpeciesSet& set2) {

  int a = 0, b = 0, c = 0;

  for (int sp : set1) {
    if (set2.count(sp) > 0) {
      a++;
    } else {
      b++;
    }
  }

  for (int sp : set2) {
    if (set1.count(sp) == 0) {
      c++;
    }
  }

  return std::make_tuple(a, b, c);
}

// Convenience function that takes vectors instead of sets
inline std::tuple<int, int, int> count_abc_vectors(
    const std::vector<int>& vec1,
    const std::vector<int>& vec2) {

  SpeciesSet set1(vec1.begin(), vec1.end());
  SpeciesSet set2(vec2.begin(), vec2.end());
  return count_abc(set1, set2);
}

// Least-squares fit of a two-parameter curve f(x_i; a, b) to y_i within the
// box lo <= (a, b) <= hi, by Levenberg-Marquardt steps (Marquardt's scaling
// of the normal equations by their diagonal) projected onto the box; a
// parameter held at a bound leaves the step to the other one.
// `curve(i, a, b, f, df_da, df_db)` evaluates the curve and its gradient at
// observation i. Each step costs one pass over the observations. Stops when
// the undamped Gauss-Newton step over the free parameters predicts a
// decrease of the residual sum of squares below 1e-12 of it, or when no step
// within the box lowers it.
struct TwoParameterFit { double a, b, rss; int steps; };

template<class Curve>
TwoParameterFit least_squares_2(const std::vector<double>& y, const Curve& curve,
                                double a, double b, const double lo[2], const double hi[2],
                                int max_steps = 500) {
  struct Pass { double rss, h00, h01, h11, g0, g1; };
  const std::size_t n = y.size();
  auto pass = [&](double pa, double pb) {
    Pass p{0, 0, 0, 0, 0, 0};
    for (std::size_t i = 0; i < n; i++) {
      double f, fa, fb;
      curve(i, pa, pb, f, fa, fb);
      const double r = y[i] - f;
      p.rss += r * r;
      p.h00 += fa * fa; p.h01 += fa * fb; p.h11 += fb * fb;
      p.g0 += fa * r; p.g1 += fb * r;
    }
    return p;
  };
  auto clamp = [](double v, double l, double h) { return std::min(std::max(v, l), h); };
  a = clamp(a, lo[0], hi[0]);
  b = clamp(b, lo[1], hi[1]);
  Pass cur = pass(a, b);
  double lambda = 1e-3;
  int step = 0;
  for (; step < max_steps; step++) {
    // Decrease of the sum of squares the undamped Gauss-Newton step predicts,
    // over the parameters free to move (those not pushed against a bound).
    {
      const double det = cur.h00 * cur.h11 - cur.h01 * cur.h01;
      double ga = (cur.g0 * cur.h11 - cur.g1 * cur.h01) / det;
      double gb = (cur.g1 * cur.h00 - cur.g0 * cur.h01) / det;
      const bool out_a = (a <= lo[0] && ga < 0) || (a >= hi[0] && ga > 0);
      const bool out_b = (b <= lo[1] && gb < 0) || (b >= hi[1] && gb > 0);
      double predicted;
      if (out_a && out_b) predicted = 0;
      else if (out_a) predicted = cur.g1 * cur.g1 / cur.h11;
      else if (out_b) predicted = cur.g0 * cur.g0 / cur.h00;
      else predicted = cur.g0 * ga + cur.g1 * gb;
      if (!(predicted > 1e-12 * cur.rss)) break;
    }
    bool improved = false;
    while (lambda < 1e16) {
      const double m00 = cur.h00 * (1 + lambda) + 1e-300, m11 = cur.h11 * (1 + lambda) + 1e-300;
      const double det = m00 * m11 - cur.h01 * cur.h01;
      double da = (cur.g0 * m11 - cur.g1 * cur.h01) / det;
      double db = (cur.g1 * m00 - cur.g0 * cur.h01) / det;
      // A parameter on its bound whose step points out of the box stays
      // there, and the other one takes its step alone.
      const bool hold_a = (a <= lo[0] && da < 0) || (a >= hi[0] && da > 0);
      const bool hold_b = (b <= lo[1] && db < 0) || (b >= hi[1] && db > 0);
      if (hold_a && hold_b) break;
      if (hold_a) { da = 0; db = cur.g1 / m11; }
      if (hold_b) { db = 0; da = cur.g0 / m00; }
      const double na = clamp(a + da, lo[0], hi[0]), nb = clamp(b + db, lo[1], hi[1]);
      if (!(std::isfinite(na) && std::isfinite(nb)) || (na == a && nb == b)) {
        lambda *= 10;
        continue;
      }
      const Pass next = pass(na, nb);
      if (next.rss < cur.rss) {
        a = na; b = nb; cur = next;
        lambda = std::max(lambda / 10, 1e-12);
        improved = true;
        break;
      }
      lambda *= 10;
    }
    if (!improved) break;
  }
  return TwoParameterFit{a, b, cur.rss, step};
}

} // namespace spacc

#endif // SPACC_CORE_BETA_H

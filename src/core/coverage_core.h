// core/coverage_core.h
// Pure C++ coverage calculations for spacc
// Based on Chao & Jost (2012) sample coverage estimator
// No Rcpp dependencies - testable with Catch2

#ifndef SPACC_CORE_COVERAGE_H
#define SPACC_CORE_COVERAGE_H

#include "types.h"
#include "inext_core.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace spacc {

// Count singletons (species with exactly 1 individual)
template<typename T>
int count_singletons(const std::vector<T>& abundances) {
  int f1 = 0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (static_cast<int>(abundances[i]) == 1) f1++;
  }
  return f1;
}

// Count doubletons (species with exactly 2 individuals)
template<typename T>
int count_doubletons(const std::vector<T>& abundances) {
  int f2 = 0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (static_cast<int>(abundances[i]) == 2) f2++;
  }
  return f2;
}

// Count total individuals
template<typename T>
int count_total_individuals(const std::vector<T>& abundances) {
  int n = 0;
  for (size_t i = 0; i < abundances.size(); i++) {
    n += static_cast<int>(abundances[i]);
  }
  return n;
}

// Calculate Chao-Jost sample coverage estimator, C = 1 - f1/n A with
//   A = (n-1) f1 / ((n-1) f1 + 2 f2)            with doubletons,
//   A = (n-1)(f1-1) / ((n-1)(f1-1) + 2)         with singletons only,
// the ratio AbundanceSample::deficit_ratio() that the rarefaction and
// extrapolation of the same sample use. One individual says nothing about
// what it left undetected and gives 0.
// Returns value in [0, 1] where 1 = complete coverage
// The estimate from the sample size n and the singleton and doubleton counts.
inline double chao_coverage_from_counts(const AbundanceSample& counts) {
  if (counts.n <= 1) return 0.0;

  const double C = 1.0 - counts.f1 / counts.n * counts.deficit_ratio();

  // Clamp to [0, 1]
  return std::max(0.0, std::min(1.0, C));
}

template<typename T>
double calc_chao_coverage(const std::vector<T>& abundances) {
  AbundanceSample counts;
  for (size_t i = 0; i < abundances.size(); i++) {
    int a = static_cast<int>(abundances[i]);
    counts.n += a;
    if (a == 1) counts.f1++;
    if (a == 2) counts.f2++;
  }
  return chao_coverage_from_counts(counts);
}

// The counts calc_chao_coverage() reads, kept up to date while the
// abundances change one species at a time.
struct ChaoCounts {
  AbundanceSample counts;

  void change(int old_a, int new_a) {
    counts.n += new_a - old_a;
    counts.f1 += (new_a == 1) - (old_a == 1);
    counts.f2 += (new_a == 2) - (old_a == 2);
  }
  double coverage() const { return chao_coverage_from_counts(counts); }
};

// Undetected richness of the MoRE estimator (Chiu 2023, MEE, Eq. 5) for t
// units drawn without replacement, sampling fraction w = t / T:
//   Q2 > 0:  (t-1)/t (1-w) Q1^2 / (Q2 + w (Q1 - Q2)^+)
//   Q2 = 0:  (t-1)/t (1-w)/w (Q1 - 1)
// with (A)^+ = A for A > 0 and 1 otherwise.
inline double more_undetected(int Q1, int Q2, int t, double w) {
  if (Q1 == 0 || w >= 1.0) return 0.0;
  const double m = static_cast<double>(t - 1) / t;
  if (Q2 > 0) {
    const double excess = Q1 > Q2 ? Q1 - Q2 : 1.0;
    return m * (1.0 - w) * Q1 * Q1 / (Q2 + w * excess);
  }
  return m * (1.0 - w) / w * (Q1 - 1);
}

// Totals of the sample-based coverage: individuals n_plus over the detected
// species, species detected in exactly one (Q1) and two (Q2) units, and the
// individuals G1 of the species detected in one unit.
struct ChiuCounts {
  int n_plus = 0, Q1 = 0, Q2 = 0, G1 = 0;

  // Add (sign = 1) or remove (sign = -1) the contribution of one species with
  // abundance a and incidence q.
  void contribute(int a, int q, int sign) {
    if (a == 0) return;
    n_plus += sign * a;
    if (q == 1) {
      Q1 += sign;
      G1 += sign * a;
    }
    if (q == 2) Q2 += sign;
  }
  void change(int old_a, int old_q, int new_a, int new_q) {
    contribute(old_a, old_q, -1);
    contribute(new_a, new_q, 1);
  }
};

inline double chiu_coverage_from_counts(const ChiuCounts& c, int T_sites, double n_units) {
  if (T_sites >= n_units) return 1.0;
  if (T_sites <= 1) return 0.0;

  if (c.n_plus == 0) return 0.0;

  // C = n+ / (n+ + a0_hat), a0_hat = f0 * G1 / Q1
  // When Q1 == 0 (no uniques), coverage is 1.0
  if (c.Q1 == 0) return 1.0;

  // Cap Q2 at minimum 1 to avoid division by zero
  const int Q2_safe = std::max(1, c.Q2);
  const double f0 = std::isinf(n_units)
    ? static_cast<double>(T_sites - 1) / T_sites * c.Q1 * c.Q1 / (2.0 * Q2_safe)
    : more_undetected(c.Q1, c.Q2, T_sites, T_sites / n_units);
  double a0_hat = f0 * c.G1 / c.Q1;

  double C = static_cast<double>(c.n_plus) / (c.n_plus + a0_hat);

  return std::max(0.0, std::min(1.0, C));
}

// Calculate Chiu (2023) sample-based coverage estimator
// Uses incidence frequency counts (Q1, Q2) and abundance of uniques (G1)
// instead of individual-based singletons/doubletons.
// Near-unbiased for plot-based (spatially aggregated) data.
//
// The undetected abundance is the number of undetected species times the mean
// abundance of a unique, a0 = f0 * G1 / Q1. With replacement f0 is the Chao2
// term (T-1)/T Q1^2 / (2 Q2). When the T units are drawn without replacement
// from n_units, f0 is the MoRE term (more_undetected()), which vanishes at
// T = n_units (a census).
//
// Parameters:
//   abundances  - cumulative abundance per species (length = n_species)
//   incidences  - number of sampling units each species occurs in (length = n_species)
//   T           - number of accumulated sampling units (sites)
//   n_units     - total number of units in the finite population (infinity
//                 for sampling with replacement)
//
// Returns value in [0, 1] where 1 = complete coverage
template<typename T>
double calc_chiu_coverage(const std::vector<T>& abundances,
                          const std::vector<int>& incidences,
                          int T_sites,
                          double n_units = std::numeric_limits<double>::infinity()) {
  ChiuCounts c;
  for (size_t i = 0; i < abundances.size(); i++) {
    c.contribute(static_cast<int>(abundances[i]), incidences[i], 1);
  }
  return chiu_coverage_from_counts(c, T_sites, n_units);
}

// Calculate coverage deficit (1 - coverage)
// Represents the proportion of species not yet observed
template<typename T>
double calc_coverage_deficit(const std::vector<T>& abundances) {
  return 1.0 - calc_chao_coverage(abundances);
}

// Interpolate richness at target coverage level
// Given vectors of richness and coverage at each step, find the richness at
// a target coverage: linear in coverage between the two consecutive steps
// that first enclose the target. NaN where the curve holds no such pair: a
// target above the final coverage, or below the coverage of the first step
// (reached inside the first sampling unit, which the curve does not resolve).
inline double interpolate_richness_at_coverage(
    const std::vector<double>& richness,
    const std::vector<double>& coverage,
    double target) {

  size_t n = richness.size();
  if (n == 0) return 0.0;

  if (target > coverage[n-1] || target < coverage[0]) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  // Find bracketing indices
  for (size_t i = 1; i < n; i++) {
    if (coverage[i] >= target) {
      // Linear interpolation
      double c0 = coverage[i-1];
      double c1 = coverage[i];
      double r0 = richness[i-1];
      double r1 = richness[i];

      if (c1 == c0) {
        return r1;
      } else {
        return r0 + (target - c0) * (r1 - r0) / (c1 - c0);
      }
    }
  }

  return richness[n-1];
}

} // namespace spacc

#endif // SPACC_CORE_COVERAGE_H

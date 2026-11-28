// core/hill_core.h
// Pure C++ Hill number calculations for spacc
// No Rcpp dependencies - testable with Catch2

#ifndef SPACC_CORE_HILL_H
#define SPACC_CORE_HILL_H

#include "types.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace spacc {

// Calculate Hill number of order q
// q = 0: Species richness
// q = 1: Exponential of Shannon entropy (limit as q -> 1)
// q = 2: Inverse Simpson concentration
template<typename T>
double calc_hill_number(const std::vector<T>& abundances, double q) {
  double N = 0.0;
  int S = 0;

  for (size_t i = 0; i < abundances.size(); i++) {
    if (abundances[i] > 0) {
      N += static_cast<double>(abundances[i]);
      S++;
    }
  }

  if (N == 0 || S == 0) return 0.0;

  if (q == 0) {
    // Species richness
    return static_cast<double>(S);
  } else if (std::abs(q - 1.0) < 1e-10) {
    // Shannon diversity (limit as q -> 1): exp(H)
    double H = 0.0;
    for (size_t i = 0; i < abundances.size(); i++) {
      if (abundances[i] > 0) {
        double p = static_cast<double>(abundances[i]) / N;
        H -= p * std::log(p);
      }
    }
    return std::exp(H);
  } else {
    // General Hill number: (sum(p_i^q))^(1/(1-q))
    double sum_pq = 0.0;
    for (size_t i = 0; i < abundances.size(); i++) {
      if (abundances[i] > 0) {
        double p = static_cast<double>(abundances[i]) / N;
        sum_pq += std::pow(p, q);
      }
    }
    return std::pow(sum_pq, 1.0 / (1.0 - q));
  }
}

// Compensated (Neumaier) running sum: the rounding error of each addition is
// carried separately, so a long sequence of additions and removals keeps the
// accuracy of a single rounding.
struct CompensatedSum {
  double sum = 0.0, carry = 0.0;
  void add(double v) {
    const double t = sum + v;
    carry += std::abs(sum) >= std::abs(v) ? (sum - t) + v : (v - t) + sum;
    sum = t;
  }
  double value() const { return sum + carry; }
};

// Hill numbers of a community whose abundances change one species at a time.
// The total N, the count S of present species and, per order q, the sum of
// n^q (or of n log n at q = 1) over the present species are updated per
// change, so a Hill number costs O(1) after each change instead of a pass over
// all species. It evaluates
//   q = 0: S,   q = 1: exp(log N - sum n log n / N),   else (sum n^q / N^q)^(1/(1-q)),
// the quantities of calc_hill_number() with the sums in another order, so the
// two agree to rounding. An order whose sum could overflow, S * max_n^q beyond
// 1e300 for the largest abundance max_n any species can reach, is evaluated by
// calc_hill_number() on the stored abundances instead.
class HillAccumulator {
public:
  HillAccumulator(const double* q, std::size_t n_q, int n_species, double max_n)
    : q_(q, q + n_q), tracked_(n_q), abundance_(n_species, 0.0),
      term_(n_q * static_cast<std::size_t>(n_species), 0.0), sum_(n_q),
      n_species_(n_species) {
    const double log_limit = std::log(1e300) - std::log(std::max(n_species, 1));
    for (std::size_t qi = 0; qi < n_q; qi++) {
      tracked_[qi] = q_[qi] <= 1.0 || q_[qi] * std::log(std::max(max_n, 1.0)) < log_limit;
    }
  }

  // Species sp now has abundance new_n.
  void set(int sp, double new_n) {
    const double old_n = abundance_[sp];
    abundance_[sp] = new_n;
    if (old_n > 0) { total_.add(-old_n); present_--; }
    if (new_n > 0) { total_.add(new_n); present_++; }
    for (std::size_t qi = 0; qi < q_.size(); qi++) {
      if (!tracked_[qi]) continue;
      double& term = term_[qi * n_species_ + sp];
      const double next = new_n > 0 ? contribution(new_n, q_[qi]) : 0.0;
      sum_[qi].add(-term);
      sum_[qi].add(next);
      term = next;
    }
  }

  double hill(std::size_t qi) const {
    if (!tracked_[qi]) return calc_hill_number(abundance_, q_[qi]);
    const double total = total_.value();
    if (total == 0 || present_ == 0) return 0.0;
    const double q = q_[qi];
    if (q == 0) return static_cast<double>(present_);
    if (std::abs(q - 1.0) < 1e-10) {
      return std::exp(std::log(total) - sum_[qi].value() / total);
    }
    return std::pow(sum_[qi].value() / std::pow(total, q), 1.0 / (1.0 - q));
  }

private:
  static double contribution(double n, double q) {
    if (q == 0) return 0.0;
    if (std::abs(q - 1.0) < 1e-10) return n * std::log(n);
    return std::pow(n, q);
  }

  std::vector<double> q_;
  std::vector<char> tracked_;     // order kept as a running sum
  std::vector<double> abundance_;
  std::vector<double> term_;      // current contribution of each species, per q
  std::vector<CompensatedSum> sum_;
  int n_species_;
  CompensatedSum total_;
  int present_ = 0;
};

// Calculate Shannon entropy (H)
template<typename T>
double calc_shannon_entropy(const std::vector<T>& abundances) {
  double N = 0.0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (abundances[i] > 0) {
      N += static_cast<double>(abundances[i]);
    }
  }

  if (N == 0) return 0.0;

  double H = 0.0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (abundances[i] > 0) {
      double p = static_cast<double>(abundances[i]) / N;
      H -= p * std::log(p);
    }
  }

  return H;
}

// Calculate Simpson index (D = sum(p_i^2))
template<typename T>
double calc_simpson_index(const std::vector<T>& abundances) {
  double N = 0.0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (abundances[i] > 0) {
      N += static_cast<double>(abundances[i]);
    }
  }

  if (N == 0) return 0.0;

  double D = 0.0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (abundances[i] > 0) {
      double p = static_cast<double>(abundances[i]) / N;
      D += p * p;
    }
  }

  return D;
}

// Calculate inverse Simpson (1/D) = Hill number q=2
template<typename T>
double calc_inverse_simpson(const std::vector<T>& abundances) {
  double D = calc_simpson_index(abundances);
  return (D > 0) ? 1.0 / D : 0.0;
}

// Similarity-sensitive Hill number of order q (Leinster & Cobbold 2012): with
// relative abundances p and a species similarity matrix Z (Z(i, i) = 1),
//   qD^Z = (sum_i p_i (Zp)_i^(q-1))^(1/(1-q)),  exp(-sum_i p_i log (Zp)_i) at q = 1.
// Equals the Hill number for Z = identity, and 1 when all species are
// identical (Z = 1). similarity(i, j) and abundance(i) over 0..n_species-1.
template<class SimilarityFn, class AbundanceFn>
double similarity_hill(const SimilarityFn& similarity, const AbundanceFn& abundance,
                       int n_species, double q) {
  std::vector<int> present;
  double total = 0.0;
  for (int i = 0; i < n_species; i++) {
    if (abundance(i) > 0) { present.push_back(i); total += abundance(i); }
  }
  if (total <= 0.0) return 0.0;
  const bool shannon = std::abs(q - 1.0) < 1e-10;
  double sum = 0.0;
  for (int i : present) {
    double zp = 0.0;
    for (int j : present) zp += similarity(i, j) * abundance(j) / total;
    const double p = abundance(i) / total;
    sum += shannon ? -p * std::log(zp) : p * std::pow(zp, q - 1.0);
  }
  return shannon ? std::exp(sum) : std::pow(sum, 1.0 / (1.0 - q));
}

// Count species richness (number of species with abundance > 0)
template<typename T>
int count_species_richness(const std::vector<T>& abundances) {
  int S = 0;
  for (size_t i = 0; i < abundances.size(); i++) {
    if (abundances[i] > 0) S++;
  }
  return S;
}

} // namespace spacc

#endif // SPACC_CORE_HILL_H

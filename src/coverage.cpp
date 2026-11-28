// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
#include <cmath>
#include <vector>
#include "core/coverage_core.h"
#include "parallel_utils.h"
using namespace Rcpp;
using namespace RcppParallel;


// Chao & Jost (2012) individual-based sample coverage.
// [[Rcpp::export]]
double calc_coverage(NumericVector abundances) {
  std::vector<int> v(abundances.size());
  for (int i = 0; i < abundances.size(); i++) v[i] = static_cast<int>(abundances[i]);
  return spacc::calc_chao_coverage(v);
}


// Undetected richness of the MoRE estimator (Chiu 2023, MEE).
// [[Rcpp::export]]
double cpp_more_undetected(int Q1, int Q2, int t, double w) {
  return spacc::more_undetected(Q1, Q2, t, w);
}


// Chiu (2023) sample-based coverage from incidence frequencies; finite
// n_units gives the form for units drawn without replacement.
// [[Rcpp::export]]
double calc_chiu_coverage(NumericVector abundances, IntegerVector incidences, int T_sites,
                          double n_units) {
  std::vector<int> abund(abundances.size());
  for (int i = 0; i < abundances.size(); i++) abund[i] = static_cast<int>(abundances[i]);
  std::vector<int> incid(incidences.begin(), incidences.end());
  return spacc::calc_chiu_coverage(abund, incid, T_sites, n_units);
}


// Richness, individuals and coverage of the pooled community along each order.
// coverage_type: 0 = Chao-Jost (individual-based), 1 = Chiu (sample-based);
// n_units is the finite population of units for the Chiu form.
struct CoverageMetric {
  RMatrix<int> richness;
  RMatrix<int> individuals;
  RMatrix<double> coverage;
  int coverage_type;
  double n_units;

  CoverageMetric(IntegerMatrix& richness_, IntegerMatrix& individuals_,
                 NumericMatrix& coverage_, int type, double n_units_)
    : richness(richness_), individuals(individuals_),
      coverage(coverage_), coverage_type(type), n_units(n_units_) {}

  struct Scratch {
    std::vector<int> incidence;   // sites per species so far
    int total_individuals;
    int n_present;                // species with a positive cumulative abundance
    spacc::ChaoCounts chao;
    spacc::ChiuCounts chiu;
  };
  Scratch scratch(int n_species) const {
    Scratch sc;
    sc.incidence.assign(n_species, 0);
    sc.total_individuals = 0;
    sc.n_present = 0;
    return sc;
  }

  void at_step(std::size_t s, int step, const spacc::SiteRow<int>& row,
               const std::vector<int>& cumulative, Scratch& sc) {
    for (std::size_t k = 0; k < row.size; k++) {
      const int sp = row.species[k];
      const int a = row.value[k];
      const int now = cumulative[sp], before = now - a;
      const int q_before = sc.incidence[sp];
      sc.total_individuals += a;
      if (a > 0) sc.incidence[sp]++;
      sc.n_present += (now > 0) - (before > 0);
      sc.chao.change(before, now);
      sc.chiu.change(before, q_before, now, sc.incidence[sp]);
    }
    richness(s, step) = sc.n_present;
    individuals(s, step) = sc.total_individuals;
    coverage(s, step) = coverage_type == 1
      ? spacc::chiu_coverage_from_counts(sc.chiu, step + 1, n_units)
      : sc.chao.coverage();
  }
};

// [[Rcpp::export]]
List cpp_order_coverage_parallel(IntegerMatrix species_mat, IntegerMatrix orders,
                                 int coverage_type, double n_units,
                                 int n_cores = 1) {
  const int n_seeds = orders.nrow(), n_sites = species_mat.nrow();
  IntegerMatrix richness(n_seeds, n_sites);
  IntegerMatrix individuals(n_seeds, n_sites);
  NumericMatrix coverage(n_seeds, n_sites);
  CoverageMetric metric(richness, individuals, coverage, coverage_type, n_units);
  run_order_metric<int>(site_rows<int>(species_mat), orders, metric, n_cores);
  return List::create(
    Named("richness") = richness,
    Named("individuals") = individuals,
    Named("coverage") = coverage
  );
}


// Linear interpolation of a richness curve at target coverage values; NA
// where the target exceeds the final coverage or lies below the coverage of
// the first site.
// [[Rcpp::export]]
NumericVector interpolate_at_coverage(NumericVector richness, NumericVector coverage,
                                      NumericVector targets) {
  std::vector<double> r(richness.begin(), richness.end());
  std::vector<double> c(coverage.begin(), coverage.end());
  NumericVector result(targets.size());
  for (int t = 0; t < targets.size(); t++) {
    double value = spacc::interpolate_richness_at_coverage(r, c, targets[t]);
    result[t] = std::isnan(value) ? NA_REAL : value;
  }
  return result;
}

// parallel_utils.h
// Shared RcppParallel driver for the accumulation workers.
//
// Every per-seed computation in spacc is a Worker whose operator()(begin, end)
// handles a range of seeds (or orders). run_workers() runs it on at most
// n_cores threads and serially for n_cores = 1, so a single implementation
// serves both paths.

#ifndef SPACC_PARALLEL_UTILS_H
#define SPACC_PARALLEL_UTILS_H

#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cfenv>
#include <cstdio>
#include <cstring>
#include <vector>
#include "core/accumulation_core.h"
#include "core/hill_core.h"

// Presents [0, n) as n_blocks contiguous blocks of near-equal size: block b
// covers [b * n / n_blocks, (b + 1) * n / n_blocks).
//
// Each block runs in the floating-point environment of the calling thread and
// restores the worker thread's own afterwards. Worker threads can start with
// another x87 precision than R's main thread (53 against 64 bits on Windows),
// and a libm that evaluates log or exp on the x87 unit then rounds them
// differently, so results would depend on the thread count.
template<typename W>
struct BlockWorker : public RcppParallel::Worker {
  W& worker;
  const std::size_t n, n_blocks;
  const std::fenv_t& env;

  BlockWorker(W& worker_, std::size_t n_, std::size_t n_blocks_, const std::fenv_t& env_)
    : worker(worker_), n(n_), n_blocks(n_blocks_), env(env_) {}

  void operator()(std::size_t begin, std::size_t end) {
    std::fenv_t own;
    std::fegetenv(&own);
    std::fesetenv(&env);
    worker(begin * n / n_blocks, end * n / n_blocks);
    std::fesetenv(&own);
  }
};

// The range is cut into min(n, n_cores) blocks and each block is one task.
// The thread count then equals the block count on every RcppParallel backend:
// TinyThread starts one thread per task and takes no thread limit, and TBB
// is given the same limit explicitly.
template<typename W>
inline void run_workers(std::size_t n, int n_cores, W& worker) {
  const std::size_t n_blocks =
    std::min(n, static_cast<std::size_t>(std::max(n_cores, 1)));
  if (n_blocks > 1) {
    std::fenv_t env;
    std::fegetenv(&env);
    BlockWorker<W> blocks(worker, n, n_blocks, env);
    RcppParallel::parallelFor(0, n_blocks, blocks, 1, static_cast<int>(n_blocks));
  } else {
    worker(0, n);
  }
}

// Split a flat (n_seeds * k) x n_sites matrix, row s * k + i holding seed s
// and component i, into a named list of k matrices (n_seeds x n_sites).
inline Rcpp::List split_components(const Rcpp::NumericMatrix& flat,
                                   int n_seeds, int k,
                                   const Rcpp::CharacterVector& names) {
  const int n_sites = flat.ncol();
  Rcpp::List out(k);
  for (int i = 0; i < k; i++) {
    Rcpp::NumericMatrix mat(n_seeds, n_sites);
    for (int s = 0; s < n_seeds; s++) {
      for (int st = 0; st < n_sites; st++) mat(s, st) = flat(s * k + i, st);
    }
    out[i] = mat;
  }
  out.attr("names") = names;
  return out;
}

// Unpack a flat (n_seeds * n_comp * k) x n_sites matrix, laid out per seed as
// [component][k], into a named list over components of named lists over k of
// n_seeds x n_sites matrices.
inline Rcpp::List split_component_blocks(const Rcpp::NumericMatrix& flat, int n_seeds,
                                         const Rcpp::CharacterVector& comp_names,
                                         const Rcpp::CharacterVector& names) {
  const int n_comp = comp_names.size(), k = names.size(), n_sites = flat.ncol();
  Rcpp::List out(n_comp);
  for (int comp = 0; comp < n_comp; comp++) {
    Rcpp::NumericMatrix comp_flat(n_seeds * k, n_sites);
    for (int s = 0; s < n_seeds; s++) {
      for (int i = 0; i < k; i++) {
        for (int st = 0; st < n_sites; st++) {
          comp_flat(s * k + i, st) = flat(s * n_comp * k + comp * k + i, st);
        }
      }
    }
    out[comp] = split_components(comp_flat, n_seeds, k, names);
  }
  out.attr("names") = comp_names;
  return out;
}

// Names "q0.0", "q1.0", ... for a vector of Hill orders.
inline Rcpp::CharacterVector q_names(const Rcpp::NumericVector& q_values) {
  Rcpp::CharacterVector names(q_values.size());
  for (int qi = 0; qi < q_values.size(); qi++) {
    char name[16];
    snprintf(name, sizeof(name), "q%.1f", q_values[qi]);
    names[qi] = name;
  }
  return names;
}

// Copy R coordinate vectors into std::vector (the spatial indices and the
// pure core routines read plain vectors).
inline std::vector<double> to_std(const Rcpp::NumericVector& v) {
  return std::vector<double>(v.begin(), v.end());
}

// A site distance matrix read one row at a time, d(i, j) with j running.
// R stores matrices by column, so row i of a symmetric matrix is read from
// column i, contiguous in memory; an asymmetric matrix is copied transposed
// once. Symmetry is bitwise equality of d(i, j) and d(j, i).
class DistanceRows {
public:
  explicit DistanceRows(const Rcpp::NumericMatrix& m)
    : n_(static_cast<std::size_t>(m.nrow())) {
    const double* col = m.begin();
    bool symmetric = m.nrow() == m.ncol();
    for (std::size_t j = 0; symmetric && j < n_; j++) {
      for (std::size_t i = j + 1; i < n_; i++) {
        const double a = col[i + j * n_], b = col[j + i * n_];
        if (std::memcmp(&a, &b, sizeof(double)) != 0) { symmetric = false; break; }
      }
    }
    if (symmetric) {
      data_ = col;
      stride_ = n_;
    } else {
      const std::size_t n_col = static_cast<std::size_t>(m.ncol());
      transposed_.resize(n_ * n_col);
      for (std::size_t j = 0; j < n_col; j++) {
        for (std::size_t i = 0; i < n_; i++) transposed_[j + i * n_col] = col[i + j * n_];
      }
      data_ = transposed_.data();
      stride_ = n_col;
    }
  }

  DistanceRows(const DistanceRows&) = delete;
  DistanceRows& operator=(const DistanceRows&) = delete;

  std::size_t nrow() const { return n_; }
  double operator()(int i, int j) const {
    return data_[static_cast<std::size_t>(i) * stride_ + static_cast<std::size_t>(j)];
  }

private:
  std::size_t n_, stride_ = 0;
  const double* data_ = nullptr;
  std::vector<double> transposed_;
};

// Nonzero entries of an R site-by-species matrix (sites in rows), by site.
template<typename V, typename Mat>
spacc::SiteRows<V> site_rows(const Mat& species) {
  const RcppParallel::RMatrix<typename Mat::stored_type> view(species);
  return spacc::SiteRows<V>([&](int site, int sp) { return view(site, sp); },
                            static_cast<int>(view.nrow()), static_cast<int>(view.ncol()));
}

// ---------------------------------------------------------------------------
// Generic "metric along an order" worker.
//
// Metric must provide
//   struct Scratch;  Scratch scratch(int n_species) const;   per-order state
//   void at_step(std::size_t s, int step, const spacc::SiteRow<V>& row,
//                const std::vector<T>& cumulative, Scratch& scratch);
// and own (as RMatrix/RVector views) the output matrices it writes into; the
// only mutation in at_step is through those views, each order writing its own
// rows, so the shared metric object is safe across threads.
// The worker walks each order, adding the entries of each site (`row`, the
// site and its nonzero species) into `cumulative` (type T) and calling
// at_step after each site.
// ---------------------------------------------------------------------------

template<typename T, typename V, typename Metric>
struct OrderMetricWorker : public RcppParallel::Worker {
  const spacc::SiteRows<V>& rows;
  const RcppParallel::RMatrix<int> orders;
  Metric metric;

  OrderMetricWorker(const spacc::SiteRows<V>& rows_, const Rcpp::IntegerMatrix& orders_,
                    const Metric& metric_)
    : rows(rows_), orders(orders_), metric(metric_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t s = begin; s < end; s++) {
      typename Metric::Scratch scratch = metric.scratch(rows.n_species);
      std::vector<T> cumulative(rows.n_species, T(0));
      spacc::accumulate_along_order(
        rows, [&](int step) { return orders(s, step); }, cumulative,
        [&](int step, int site) {
          metric.at_step(s, step, spacc::site_row(rows, site), cumulative, scratch);
        });
    }
  }
};

template<typename T, typename V, typename Metric>
void run_order_metric(const spacc::SiteRows<V>& rows, const Rcpp::IntegerMatrix& orders,
                      const Metric& metric, int n_cores) {
  OrderMetricWorker<T, V, Metric> worker(rows, orders, metric);
  run_workers(static_cast<std::size_t>(orders.nrow()), n_cores, worker);
}

// Bring the Hill accumulator up to date with the species of the site just
// added to `cumulative`.
template<typename V, typename T>
void update_hill(spacc::HillAccumulator& hill, const spacc::SiteRow<V>& row,
                 const std::vector<T>& cumulative) {
  for (std::size_t k = 0; k < row.size; k++) {
    const int sp = row.species[k];
    hill.set(sp, static_cast<double>(cumulative[sp]));
  }
}

#endif // SPACC_PARALLEL_UTILS_H

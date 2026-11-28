// core/arc_core.h
// Accumulation rate curve (ARC) estimator of total richness (Shestopaloff
// 2025, Environmental and Ecological Statistics 32: 311-345).
// Pure C++ - testable with Catch2.
//
// Data are frequency counts y = (y_1, ..., y_K, y_K+): y_k species seen k
// times, y_K+ species seen more than K times. Only species seen at most K
// times enter the rate curve.

#ifndef SPACC_CORE_ARC_H
#define SPACC_CORE_ARC_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace spacc {
namespace arc {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = 3.14159265358979323846;

// ---- special functions --------------------------------------------------

// exp(x). The argument is reduced to |r| <= log(2) / 2 with log(2) split in
// two parts, and exp(r) = 1 + 2 r P(r^2) / (Q(r^2) - r P(r^2)) with the
// coefficients of the Cephes library (Moshier 1989); the relative error is
// about 3e-16. The fits call it for every point of every pass, and it is
// several times faster than the C library's on some platforms.
inline double expd(double x) {
  if (!(x > -708.0)) return x != x ? x : 0.0;
  if (x > 709.78) return kInf;
  const double scaled = 1.4426950408889634074 * x;
  const int ki = static_cast<int>(scaled < 0.0 ? scaled - 0.5 : scaled + 0.5);
  const double k = ki;
  double r = x - k * 6.93145751953125e-1;
  r -= k * 1.42860682030941723212e-6;
  const double rr = r * r;
  const double p = r * ((1.26177193074810590878e-4 * rr + 3.02994407707441961300e-2) * rr +
                        9.99999999999999999910e-1);
  const double q = ((3.00198505138664455042e-6 * rr + 2.52448340349684104192e-3) * rr +
                    2.27265548208155028766e-1) * rr + 2.00000000000000000009e0;
  const double e = 1.0 + 2.0 * p / (q - p);
  // 2^k from its bit pattern, in two factors where k = 1024
  const int half = ki > 1023 ? 1 : 0;
  std::uint64_t bits = static_cast<std::uint64_t>(ki - half + 1023) << 52;
  double scale;
  std::memcpy(&scale, &bits, sizeof scale);
  return half ? e * scale * 2.0 : e * scale;
}

// exp(x) - 1 without cancellation near 0 (Kahan): with u = exp(x) rounded,
// (u - 1) x / log(u) carries the rounding of u in both factors.
inline double expm1d(double x) {
  const double u = expd(x);
  if (x < -0.5 || x > 0.5) return u - 1.0;
  if (u == 1.0) return x;
  const double um1 = u - 1.0;
  if (um1 == -1.0 || std::isinf(u)) return um1;
  return um1 * x / std::log(u);
}

// Upper tail 1 - Phi(z) of the standard normal distribution, and its density
// in *dens when dens != nullptr, by the rational Chebyshev approximations of
// Cody (1969, Mathematics of Computation 23: 631-637).
inline double norm_upper(double z, double* dens) {
  static const double a[5] = {2.2352520354606839287, 161.02823106855587881,
                              1067.6894854603709582, 18154.981253343561249,
                              0.065682337918207449113};
  static const double b[4] = {47.20258190468824187, 976.09855173777669322,
                              10260.932208618978205, 45507.789335026729956};
  static const double c[9] = {0.39894151208813466764, 8.8831497943883759412,
                              93.506656132177855979, 597.27027639480026226,
                              2494.5375852903726711, 6848.1904505362823326,
                              11602.651437647350124, 9842.7148383839780218,
                              1.0765576773720192317e-8};
  static const double d[8] = {22.266688044328115691, 235.38790178262499861,
                              1519.377599407554805, 6485.558298266760755,
                              18615.571640885098091, 34900.952721145977266,
                              38912.003286093271411, 19685.429676859990727};
  static const double p[6] = {0.21589853405795699, 0.1274011611602473639,
                              0.022235277870649807, 0.001421619193227893466,
                              2.9112874951168792e-5, 0.02307344176494017303};
  static const double q[5] = {1.28426009614491121, 0.468238212480865118,
                              0.0659881378689285515, 0.00378239633202758244,
                              7.29751555083966205e-5};
  const double inv_sqrt_2pi = 0.39894228040143267794;
  if (z != z) { if (dens) *dens = z; return z; }
  const double y = std::fabs(z);

  if (y <= 0.67448975) {
    const double zz = z * z;
    double num = a[4] * zz, den = zz;
    for (int i = 0; i < 3; i++) { num = (num + a[i]) * zz; den = (den + b[i]) * zz; }
    if (dens) *dens = inv_sqrt_2pi * expd(-0.5 * zz);
    return 0.5 - z * (num + a[3]) / (den + b[3]);
  }
  if (y >= 38.5) {
    if (dens) *dens = 0.0;
    return z > 0.0 ? 0.0 : 1.0;
  }
  const double gauss = expd(-0.5 * y * y);
  if (dens) *dens = inv_sqrt_2pi * gauss;
  double ratio;
  if (y <= 5.656854249492381) {
    double num = c[8] * y, den = y;
    for (int i = 0; i < 7; i++) { num = (num + c[i]) * y; den = (den + d[i]) * y; }
    ratio = (num + c[7]) / (den + d[7]);
  } else {
    const double u = 1.0 / (y * y);
    double num = p[5] * u, den = u;
    for (int i = 0; i < 4; i++) { num = (num + p[i]) * u; den = (den + q[i]) * u; }
    ratio = (inv_sqrt_2pi - u * (num + p[4]) / (den + q[4])) / y;
  }
  const double tail = gauss * ratio;
  return z > 0.0 ? tail : 1.0 - tail;
}

inline double norm_cdf(double z) { return norm_upper(-z, nullptr); }

inline double norm_pdf(double z) { return expd(-0.5 * z * z) / std::sqrt(2.0 * kPi); }

// Inverse of norm_cdf by bisection; only used for starting values.
inline double norm_quantile(double p) {
  double lo = -40.0, hi = 40.0;
  for (int i = 0; i < 60; i++) {
    const double mid = 0.5 * (lo + hi);
    if (norm_cdf(mid) < p) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

// Modified Lentz evaluation of the continued fraction of the regularised
// incomplete beta function (Press et al., Numerical Recipes, 6.4).
inline double beta_cf(double a, double b, double x) {
  const double tiny = 1e-300, eps = 1e-15;
  double c = 1.0, d = 1.0 - (a + b) * x / (a + 1.0);
  if (std::fabs(d) < tiny) d = tiny;
  d = 1.0 / d;
  double h = d;
  for (int m = 1; m <= 10000; m++) {
    const int m2 = 2 * m;
    double aa = m * (b - m) * x / ((a + m2 - 1.0) * (a + m2));
    d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
    c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d; h *= d * c;
    aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1.0));
    d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
    c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::fabs(del - 1.0) < eps) break;
  }
  return h;
}

// Regularised incomplete beta function I_x(a, b).
inline double incomplete_beta(double x, double a, double b) {
  if (x <= 0.0) return 0.0;
  if (x >= 1.0) return 1.0;
  const double log_front = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                           a * std::log(x) + b * std::log1p(-x);
  if (x < (a + 1.0) / (a + b + 2.0)) return std::exp(log_front) * beta_cf(a, b, x) / a;
  return 1.0 - std::exp(log_front) * beta_cf(b, a, 1.0 - x) / b;
}

// log of the upper incomplete gamma function Gamma(a, x) = int_x^inf t^(a-1) e^-t dt.
inline double log_upper_gamma(double a, double x) {
  if (x <= 0.0) return std::lgamma(a);
  if (x < a + 1.0) {
    // series for the lower function, Gamma(a, x) = Gamma(a) (1 - P(a, x))
    double ap = a, sum = 1.0 / a, del = sum;
    for (int n = 0; n < 100000; n++) {
      ap += 1.0; del *= x / ap; sum += del;
      if (std::fabs(del) < std::fabs(sum) * 1e-16) break;
    }
    const double P = std::exp(-x + a * std::log(x) - std::lgamma(a)) * sum;
    return std::lgamma(a) + std::log1p(-std::min(P, 1.0));
  }
  // continued fraction (Lentz) for Gamma(a, x) e^x x^-a
  const double tiny = 1e-300;
  double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
  for (int i = 1; i < 100000; i++) {
    const double an = -i * (i - a);
    b += 2.0;
    d = an * d + b; if (std::fabs(d) < tiny) d = tiny;
    c = b + an / c; if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::fabs(del - 1.0) < 1e-16) break;
  }
  return -x + a * std::log(x) + std::log(h);
}

// ---- the three decay curves (Eq. 4) --------------------------------------
// Parameters are kept on an unconstrained scale:
//   log-normal    f = 1 - Phi((log n - mu) / sigma),  th = (mu, log sigma)
//   log-logistic  f = 1 / (1 + alpha n^gamma),        th = (log alpha, log gamma)
//   Weibull       f = exp(-lambda n^gamma),           th = (log lambda, log gamma)

enum Curve { LOGNORMAL = 0, LOGLOGISTIC = 1, WEIBULL = 2 };

// Each kernel holds one curve's parameters and returns, at log n = ln, the
// curve on the scale it is fitted on, with its gradient in th when grad !=
// nullptr and its second derivatives (th0 th0, th0 th1, th1 th1) when hess
// != nullptr.

struct LognormalKernel {
  double mu, inv_sigma;
  explicit LognormalKernel(const double* th) : mu(th[0]), inv_sigma(std::exp(-th[1])) {}
  double operator()(double ln, double* grad, double* hess) const {
    const double z = (ln - mu) * inv_sigma;
    double dens;
    const double f = norm_upper(z, grad ? &dens : nullptr);
    if (grad) {
      grad[0] = dens * inv_sigma;
      grad[1] = dens * z;
      if (hess) {
        const double curv = z * z - 1.0;
        hess[0] = dens * z * inv_sigma * inv_sigma;
        hess[1] = dens * curv * inv_sigma;
        hess[2] = dens * z * curv;
      }
    }
    return f;
  }
};

// g = exp(th0) n^gamma, gamma = exp(th1), shared by the log-logistic and the
// Weibull; slope receives dlog g / dth1 = gamma log n.
struct PowerTerm {
  double log_scale, gamma;
  explicit PowerTerm(const double* th) : log_scale(th[0]), gamma(std::exp(th[1])) {}
  double operator()(double ln, double& slope) const {
    slope = gamma * ln;
    return expd(std::min(log_scale + slope, 700.0));
  }
};

struct LoglogisticKernel {
  PowerTerm power;
  explicit LoglogisticKernel(const double* th) : power(th) {}
  double operator()(double ln, double* grad, double* hess) const {
    double v;
    const double g = power(ln, v);
    const double f = 1.0 / (1.0 + g);
    if (grad) {
      const double d1 = -g * f * f;
      grad[0] = d1;
      grad[1] = d1 * v;
      if (hess) {
        const double d2 = d1 * (1.0 - 2.0 * g * f);
        hess[0] = d2;
        hess[1] = d2 * v;
        hess[2] = d2 * v * v + d1 * v;
      }
    }
    return f;
  }
};

// The Weibull on the log scale, log f = -lambda n^gamma, where it is linear
// in lambda.
struct WeibullLogKernel {
  PowerTerm power;
  explicit WeibullLogKernel(const double* th) : power(th) {}
  double operator()(double ln, double* grad, double* hess) const {
    double v;
    const double g = power(ln, v);
    if (grad) {
      grad[0] = -g;
      grad[1] = -g * v;
      if (hess) {
        hess[0] = -g;
        hess[1] = -g * v;
        hess[2] = -g * v * (v + 1.0);
      }
    }
    return -g;
  }
};

// Value of curve c at n = exp(ln), and its gradient in th when grad != nullptr.
inline double curve_eval(int c, double ln, const double* th, double* grad) {
  if (c == LOGNORMAL) return LognormalKernel(th)(ln, grad, nullptr);
  if (c == LOGLOGISTIC) return LoglogisticKernel(th)(ln, grad, nullptr);
  const double f = expd(WeibullLogKernel(th)(ln, grad, nullptr));
  if (grad) { grad[0] *= f; grad[1] *= f; }
  return f;
}

// Integral of curve c from n0 to infinity: the undetected species it implies.
// The log-logistic integral is finite only for gamma > 1.
inline double curve_tail(int c, const double* th, double n0) {
  const double ln0 = std::log(n0);
  if (c == LOGNORMAL) {
    // E[(X - n0)^+] for X log-normal(mu, sigma)
    const double mu = th[0], sigma = std::exp(th[1]);
    return std::exp(mu + 0.5 * sigma * sigma) * norm_cdf((mu + sigma * sigma - ln0) / sigma) -
           n0 * norm_cdf((mu - ln0) / sigma);
  }
  const double gamma = std::exp(th[1]), a = 1.0 / gamma;
  if (c == WEIBULL) {
    // (1/gamma) lambda^(-1/gamma) Gamma(1/gamma, lambda n0^gamma)
    const double x = std::exp(th[0] + gamma * ln0);
    return std::exp(-std::log(gamma) - a * th[0] + log_upper_gamma(a, x));
  }
  if (gamma <= 1.0) return kInf;
  // alpha^(-1/gamma) / gamma * B(1 - a, a) * I_t0(1 - a, a), t0 = 1 / (1 + alpha n0^gamma)
  const double log_g = th[0] + gamma * ln0;
  const double t0 = 1.0 / (1.0 + std::exp(std::min(log_g, 700.0)));
  return std::exp(-a * th[0] - std::log(gamma)) * kPi / std::sin(kPi * a) *
         incomplete_beta(t0, 1.0 - a, a);
}

// ---- rate curve (Eq. 2-3) ------------------------------------------------

// x >= 0 rounded to the nearest integer, halves to the even one.
inline long round_half_even(double x) {
  double r = std::floor(x + 0.5);
  if (r - x == 0.5 && std::fmod(r, 2.0) != 0.0) r -= 1.0;
  return static_cast<long>(r);
}

struct RateCurve {
  std::vector<double> n;      // number of tags drawn
  std::vector<double> s;      // expected new species per tag, S(n) - S(n - 1)
  std::vector<double> log_n;
  std::vector<double> log_s;
};

// Expected species after n of the N tags of species seen at most K times,
// S(n) = sum_k y_k (1 - (1 - n / N)^k), differenced at n = 2, ..., N and
// thinned to at most max_points evenly spaced points. yk holds y_1..y_K.
//
// With a = 1 - (n - 1) / N and b = 1 - n / N the difference is
// S(n) - S(n - 1) = sum_k y_k (a^k - b^k) = (1 / N) sum_k y_k D_k, where
// D_k = sum_{j < k} a^j b^(k - 1 - j) follows D_1 = 1, D_(k+1) = a D_k + b^k.
// Every term is non-negative, so nothing cancels.
inline RateCurve rate_curve(const std::vector<double>& yk, int max_points) {
  double tags = 0.0;
  std::size_t k_max = 0;
  for (std::size_t k = 0; k < yk.size(); k++) {
    tags += (k + 1) * yk[k];
    if (yk[k] != 0.0) k_max = k + 1;
  }
  const double N = std::round(tags);
  RateCurve rc;
  if (N < 3.0) return rc;

  auto rate = [&](double n) {
    const double a = 1.0 - (n - 1.0) / N, b = 1.0 - n / N;
    double D = 1.0, b_pow = b, total = yk[0];
    for (std::size_t k = 1; k < k_max; k++) {
      D = a * D + b_pow;
      b_pow *= b;
      total += yk[k] * D;
    }
    return total / N;
  };

  const long L = static_cast<long>(N) - 1;  // points n = 2..N
  const long m = std::min<long>(L, max_points);
  rc.n.reserve(m); rc.s.reserve(m); rc.log_n.reserve(m); rc.log_s.reserve(m);
  long last = -1;
  for (long j = 0; j < m; j++) {
    const long i = m == 1 ? 0 : round_half_even(static_cast<double>(L - 1) * j / (m - 1));
    if (i == last) continue;
    last = i;
    const double n = 2.0 + i, s = rate(n);
    rc.n.push_back(n);
    rc.s.push_back(s);
    rc.log_n.push_back(std::log(n));
    rc.log_s.push_back(std::log(s));
  }
  return rc;
}

// ---- weighted least-squares fit of one curve (Eq. 5) ----------------------

struct CurveFit {
  double th[2];
  double sse;
  bool ok;
};

// Loss sum_i w_i r_i^2 with r_i = t_i - k(ln_i), and the sums its Newton step
// needs: g = sum w r grad k, JtJ = sum w grad k grad k', R = sum w r hess k
// (the Hessian of half the loss is JtJ - R), with sum w and sum w t^2.
struct NormalEquations {
  double sse, sum_w, sum_wtt;
  double g[2], JtJ[3], R[3];
};

// The curve and its gradient at every point, on the fit scale.
struct CurveValues {
  std::vector<double> value, d0, d1;
  void resize(int m) { value.resize(m); d0.resize(m); d1.resize(m); }
  void swap(CurveValues& other) {
    value.swap(other.value); d0.swap(other.d0); d1.swap(other.d1);
  }
};

template <typename Kernel>
inline NormalEquations accumulate_normal(const Kernel& kernel, const double* ln, const double* t,
                                         const double* w, int m, CurveValues& out) {
  NormalEquations q = {0.0, 0.0, 0.0, {0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  for (int i = 0; i < m; i++) {
    double grad[2], hess[3];
    const double f = kernel(ln[i], grad, hess);
    const double r = t[i] - f, wr = w[i] * r;
    out.value[i] = f;
    out.d0[i] = grad[0];
    out.d1[i] = grad[1];
    q.sse += wr * r;
    q.sum_w += w[i];
    q.sum_wtt += w[i] * t[i] * t[i];
    q.g[0] += wr * grad[0];
    q.g[1] += wr * grad[1];
    q.JtJ[0] += w[i] * grad[0] * grad[0];
    q.JtJ[1] += w[i] * grad[0] * grad[1];
    q.JtJ[2] += w[i] * grad[1] * grad[1];
    q.R[0] += wr * hess[0];
    q.R[1] += wr * hess[1];
    q.R[2] += wr * hess[2];
  }
  if (!std::isfinite(q.sse)) q.sse = kInf;
  return q;
}

// Normal equations of curve c at th, with t = s, or log s for the Weibull;
// out receives the curve on that scale and must hold m points.
inline NormalEquations normal_equations(int c, const double* ln, const double* t, const double* w,
                                        int m, const double* th, CurveValues& out) {
  if (c == LOGNORMAL) return accumulate_normal(LognormalKernel(th), ln, t, w, m, out);
  if (c == LOGLOGISTIC) return accumulate_normal(LoglogisticKernel(th), ln, t, w, m, out);
  return accumulate_normal(WeibullLogKernel(th), ln, t, w, m, out);
}

// A Newton step is measured by the change it makes to the fitted values,
// sqrt(step' JtJ step / sum w), relative to the root mean square of s, or in
// units of log s for the Weibull. Below kFitTol the fit has converged. Below
// kLastStepTol, with a parameter change below kLastStepSize (1 + |th|), the
// step is the last: the Newton iteration squares the error at each step, so
// what remains after it is of the order of kLastStepTol^2.
constexpr double kFitTol = 1e-11;
constexpr double kLastStepTol = 1e-7;
constexpr double kLastStepSize = 1e-5;

// Minimise the loss of curve c from th0. A step is the Newton step of the
// exact Hessian where that is positive definite, and a Levenberg-Marquardt
// step otherwise or after a Newton step that raised the loss; damped steps
// that stop lowering the loss end the fit unless a Newton step still does.
// The last Newton step is applied without another pass over the points,
// moving the fitted values to first order and the loss to second. values
// receives the curve at the returned parameters.
inline CurveFit refine_fit(int c, const double* ln, const double* t, const double* w, int m,
                           const double* th0, std::vector<double>& values) {
  CurveFit fit;
  fit.th[0] = th0[0]; fit.th[1] = th0[1];
  fit.ok = false; fit.sse = kInf;
  CurveValues at, trial_at;
  at.resize(m); trial_at.resize(m);

  NormalEquations cur = normal_equations(c, ln, t, w, m, fit.th, at);
  if (!std::isfinite(cur.sse)) return fit;

  double damping = 0.0;
  bool stalled = false;
  for (int pass = 0; pass < 300; pass++) {
    const double H[3] = {cur.JtJ[0] - cur.R[0], cur.JtJ[1] - cur.R[1], cur.JtJ[2] - cur.R[2]};
    const double det_H = H[0] * H[2] - H[1] * H[1];
    const bool newton = damping == 0.0 && H[0] > 0.0 && det_H > 0.0;
    double step[2];
    if (newton) {
      step[0] = (H[2] * cur.g[0] - H[1] * cur.g[1]) / det_H;
      step[1] = (H[0] * cur.g[1] - H[1] * cur.g[0]) / det_H;
      const double moved = cur.JtJ[0] * step[0] * step[0] + 2.0 * cur.JtJ[1] * step[0] * step[1] +
                           cur.JtJ[2] * step[1] * step[1];
      const double unit = c == WEIBULL ? cur.sum_w : cur.sum_wtt;
      if (moved <= kFitTol * kFitTol * unit) break;
      if (moved <= kLastStepTol * kLastStepTol * unit &&
          std::fabs(step[0]) <= kLastStepSize * (1.0 + std::fabs(fit.th[0])) &&
          std::fabs(step[1]) <= kLastStepSize * (1.0 + std::fabs(fit.th[1]))) {
        fit.th[0] += step[0]; fit.th[1] += step[1];
        for (int i = 0; i < m; i++) at.value[i] += at.d0[i] * step[0] + at.d1[i] * step[1];
        cur.sse -= cur.g[0] * step[0] + cur.g[1] * step[1];
        break;
      }
    } else {
      if (stalled) break;
      if (damping == 0.0) damping = 1e-3;
      double det = 0.0, a = 0.0, d = 0.0;
      const double b = cur.JtJ[1];
      for (; damping < 1e12; damping *= 10.0) {
        a = cur.JtJ[0] * (1.0 + damping);
        d = cur.JtJ[2] * (1.0 + damping);
        det = a * d - b * b;
        if (det > 0.0) break;
      }
      if (!(det > 0.0)) break;
      step[0] = (d * cur.g[0] - b * cur.g[1]) / det;
      step[1] = (a * cur.g[1] - b * cur.g[0]) / det;
    }

    const double trial[2] = {fit.th[0] + step[0], fit.th[1] + step[1]};
    const NormalEquations next = normal_equations(c, ln, t, w, m, trial, trial_at);
    // near the minimum a Newton step changes the loss by less than its
    // rounding error
    const bool lower = next.sse < cur.sse ||
                       (newton && next.sse <= cur.sse * (1.0 + 1e-12));
    if (lower) {
      const double drop = (cur.sse - next.sse) / cur.sse;
      fit.th[0] = trial[0]; fit.th[1] = trial[1];
      cur = next;
      at.swap(trial_at);
      if (!newton) {
        damping /= 10.0;
        if (drop < 1e-10) { stalled = true; damping = 0.0; }
        else if (damping < 1e-7) damping = 0.0;
      }
    } else {
      if (stalled) break;
      damping = newton ? 1e-3 : damping * 10.0;
      if (!(damping < 1e12)) break;
    }
  }
  values.swap(at.value);
  fit.sse = cur.sse;
  fit.ok = true;
  return fit;
}

// Points a first fit is run on before all m are used.
constexpr int kStartPoints = 100;

// Fit from several starts, each placing the curve through the point
// (n_mid, s_mid) of the fitted range, on at most kStartPoints evenly spaced
// points: the two starts with the lowest loss are refined and the better one
// is returned. ln holds log n; t is s, or log s for the Weibull.
inline CurveFit start_fit(int c, const double* ln, const double* s, const double* t,
                          const double* w, int m) {
  const int mid = m / 2;
  const double s_mid = std::min(std::max(s[mid], 1e-12), 1.0 - 1e-12);
  const double ln_mid = ln[mid];

  std::vector<double> ln_k, t_k, w_k;
  if (m > kStartPoints) {
    ln_k.resize(kStartPoints); t_k.resize(kStartPoints); w_k.resize(kStartPoints);
    for (int j = 0; j < kStartPoints; j++) {
      const int i = static_cast<int>(static_cast<long long>(m - 1) * j / (kStartPoints - 1));
      ln_k[j] = ln[i]; t_k[j] = t[i]; w_k[j] = w[i];
    }
    ln = ln_k.data(); t = t_k.data(); w = w_k.data();
    m = kStartPoints;
  }

  static const double shapes_ln[] = {0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
  static const double shapes_ll[] = {0.5, 1.0, 1.5, 2.0, 3.0, 5.0};
  static const double shapes_wb[] = {0.1, 0.25, 0.5, 1.0, 2.0};
  const double* shapes = c == LOGNORMAL ? shapes_ln : c == LOGLOGISTIC ? shapes_ll : shapes_wb;
  const int n_shapes = c == WEIBULL ? 5 : 6;
  const double level = c == LOGNORMAL ? norm_quantile(1.0 - s_mid)
                     : c == LOGLOGISTIC ? std::log(1.0 / s_mid - 1.0)
                     : std::log(-std::log(s_mid));

  // starting values, ranked by their loss
  std::vector<double> values;
  CurveValues at;
  at.resize(m);
  CurveFit starts[6];
  for (int k = 0; k < n_shapes; k++) {
    CurveFit& start = starts[k];
    start.th[0] = c == LOGNORMAL ? ln_mid - shapes[k] * level : level - shapes[k] * ln_mid;
    start.th[1] = std::log(shapes[k]);
    start.sse = normal_equations(c, ln, t, w, m, start.th, at).sse;
  }
  std::sort(starts, starts + n_shapes,
            [](const CurveFit& a, const CurveFit& b) { return a.sse < b.sse; });

  CurveFit best;
  best.ok = false; best.sse = kInf; best.th[0] = best.th[1] = kNaN;
  for (int k = 0; k < 2; k++) {
    const CurveFit f = refine_fit(c, ln, t, w, m, starts[k].th, values);
    if (f.ok && f.sse < best.sse) best = f;
  }
  return best;
}

// Fit of curve c to m points. `warm` is the fit to an overlapping set of
// points, or a fit with ok == false; the fit starts there when it can and
// from start_fit otherwise. values receives the fitted curve on its fit
// scale.
inline CurveFit fit_curve(int c, const double* ln, const double* s, const double* t,
                          const double* w, int m, const CurveFit& warm,
                          std::vector<double>& values) {
  if (warm.ok) {
    const CurveFit fit = refine_fit(c, ln, t, w, m, warm.th, values);
    if (fit.ok) return fit;
  }
  const CurveFit start = start_fit(c, ln, s, t, w, m);
  if (!start.ok) return start;
  return refine_fit(c, ln, t, w, m, start.th, values);
}

// ---- weighted estimator (Eq. 6-8) ----------------------------------------

struct Combination {
  double unobs;  // weighted undetected species
  double S[3];   // undetected species per curve
  double w[3];   // weights
  bool ok;
};

// Upper bounds on the weights from the three curve estimates and S_obs (Eq. 7).
inline void weight_bounds(const double* S, double s_obs, double* cap) {
  const double S_ln = S[LOGNORMAL], S_ll = S[LOGLOGISTIC], S_wb = S[WEIBULL];
  auto ratios = [&](double s_new, double& r_wb, double& r_ll) {
    if (std::isinf(s_new)) { r_wb = 1.0; r_ll = 0.0; return; }
    r_wb = s_new / (s_obs + s_new);
    r_ll = s_obs / (s_obs + s_new);
  };
  double r_wb, r_ll;
  ratios(S_ln, r_wb, r_ll);
  const bool have_ll = std::isfinite(S_ll) || std::isinf(S_ll);
  const bool have_wb = std::isfinite(S_wb);

  // midpoint with the log-logistic when sparse, with the Weibull otherwise
  double S_star = S_ln;
  if (r_wb > r_ll) { if (have_ll) S_star = 0.5 * (S_ln + S_ll); }
  else if (have_wb) S_star = 0.5 * (S_ln + S_wb);
  double r_wb_star, r_ll_star;
  ratios(S_star, r_wb_star, r_ll_star);

  const double c_wb = have_wb ? S_wb / S_ln * r_wb : 0.0;
  const double c_ll = (have_ll && std::isfinite(S_ll)) ? std::min(S_ln / S_ll * r_ll, c_wb) : 0.0;
  double c_ln = std::max(0.5 * (r_wb + r_wb_star), 0.5 * (r_ll + r_ll_star));
  c_ln = std::max(c_ln, 1.0 - c_ll - c_wb + 1e-6);

  cap[LOGNORMAL] = c_ln; cap[LOGLOGISTIC] = c_ll; cap[WEIBULL] = c_wb;
  for (int i = 0; i < 3; i++) cap[i] = std::min(std::max(cap[i], 0.0), 1.0);
}

// The weight loss sum_n w_n [(s_n - sum_c w_c f_c(n))^2 + w_ll w_wb / s_n] as
// the quadratic 1/2 v'Hv - 2 b'v + const, H = 2G + P (e_ll e_wb' + e_wb e_ll').
struct WeightLoss {
  double H[3][3];
  double b[3];
};

inline WeightLoss weight_loss(const std::vector<std::vector<double>>& f, const double* s,
                              const double* omega, int m) {
  WeightLoss q = {{{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, {0, 0, 0}};
  double P = 0.0;
  for (int i = 0; i < m; i++) {
    for (int a = 0; a < 3; a++) {
      q.b[a] += omega[i] * f[a][i] * s[i];
      for (int c = 0; c < 3; c++) q.H[a][c] += 2.0 * omega[i] * f[a][i] * f[c][i];
    }
    P += omega[i] / s[i];
  }
  q.H[LOGLOGISTIC][WEIBULL] += P;
  q.H[WEIBULL][LOGLOGISTIC] += P;
  return q;
}

inline void weight_gradient(const WeightLoss& q, const double* v, double* g) {
  for (int a = 0; a < 3; a++) {
    g[a] = -2.0 * q.b[a];
    for (int c = 0; c < 3; c++) g[a] += q.H[a][c] * v[c];
  }
}

// Eigendecomposition A = U diag(lam) U' of the leading n x n block (n <= 3)
// of a symmetric matrix by cyclic Jacobi rotations. A is overwritten.
inline void symmetric_eigen(double A[3][3], int n, double* lam, double U[3][3]) {
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) U[i][j] = i == j ? 1.0 : 0.0;
  for (int sweep = 0; sweep < 50; sweep++) {
    double off = 0.0, total = 0.0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        total += A[i][j] * A[i][j];
        if (i != j) off += A[i][j] * A[i][j];
      }
    if (off <= 1e-32 * total) break;
    for (int p = 0; p < n; p++) {
      for (int r = p + 1; r < n; r++) {
        if (A[p][r] == 0.0) continue;
        const double theta = (A[r][r] - A[p][p]) / (2.0 * A[p][r]);
        const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
        for (int k = 0; k < n; k++) {
          const double akp = A[k][p], akr = A[k][r];
          A[k][p] = c * akp - s * akr;
          A[k][r] = s * akp + c * akr;
        }
        for (int k = 0; k < n; k++) {
          const double apk = A[p][k], ark = A[r][k];
          A[p][k] = c * apk - s * ark;
          A[r][k] = s * apk + c * ark;
        }
        for (int k = 0; k < n; k++) {
          const double ukp = U[k][p], ukr = U[k][r];
          U[k][p] = c * ukp - s * ukr;
          U[k][r] = s * ukp + c * ukr;
        }
      }
    }
  }
  for (int i = 0; i < n; i++) lam[i] = A[i][i];
}

enum Bound { AT_ZERO, AT_CAP, FREE };

// (1 - exp(-lam t)) / lam, the integral of exp(-lam u) over [0, t].
inline double flow_gain(double lam, double t) {
  return lam == 0.0 ? t : -expm1d(-lam * t) / lam;
}

// Smallest t in (lo, hi] with f(t) < 0, for f non-negative at lo, negative
// at hi and monotone between. f(t, slope) returns the value and sets the
// derivative. Newton steps are lengthened slightly so that they cross the
// root and close the bracket from both sides; a step that leaves the bracket
// or is longer than half the previous one is replaced by a bisection.
template <typename F>
inline double first_negative(F f, double lo, double hi) {
  const double rel = 1e-15;
  double t = lo, previous = hi - lo;
  for (int it = 0; it < 300 && hi - lo > rel * hi; it++) {
    double slope;
    const double v = f(t, slope);
    if (v >= 0.0) lo = t; else hi = t;
    double step = -1.001 * v / slope;
    if (std::fabs(step) < rel * hi) step = step < 0.0 ? -rel * hi : rel * hi;
    double next = t + step;
    if (!(next > lo && next < hi) || std::fabs(step) > 0.5 * std::fabs(previous)) {
      next = (lo > 0.0 && hi > 4.0 * lo) ? std::sqrt(lo * hi) : 0.5 * (lo + hi);
      step = next - t;
    }
    previous = step;
    t = next;
  }
  return hi;
}

// Root in t > 0 of a1 exp(-l1 t) + a2 exp(-l2 t); negative when there is none.
inline double two_term_root(double a1, double l1, double a2, double l2) {
  if (a1 == 0.0 || a2 == 0.0 || l1 == l2) return -1.0;
  const double ratio = -a2 / a1;
  if (!(ratio > 0.0)) return -1.0;
  const double t = std::log(ratio) / (l2 - l1);
  return (t > 0.0 && std::isfinite(t)) ? t : -1.0;
}

// One constraint along the flow on a face: h(t) = h0 + sum_k c_k gain(lam_k, t),
// satisfied while h >= 0. Terms with c_k = 0 are left out.
struct FlowConstraint {
  int n;
  double h0, c[3], lam[3];

  FlowConstraint(double h0_, int n_modes, const double* c_, const double* lam_) : n(0), h0(h0_) {
    for (int k = 0; k < n_modes; k++) {
      if (c_[k] != 0.0) { c[n] = c_[k]; lam[n] = lam_[k]; n++; }
    }
  }

  double value(double t, double& slope) const {
    double h = h0;
    slope = 0.0;
    for (int k = 0; k < n; k++) {
      const double em1 = expm1d(-lam[k] * t);
      h += c[k] * (lam[k] == 0.0 ? t : -em1 / lam[k]);
      slope += c[k] * (1.0 + em1);
    }
    return h;
  }

  // Times in (0, T) where h' = sum_k c_k exp(-lam_k t) changes sign, in
  // increasing order; h is monotone between them. At most n - 1.
  int turning_points(double T, double* out) const {
    if (n < 2) return 0;
    if (n == 2) {
      const double t = two_term_root(c[0], lam[0], c[1], lam[1]);
      if (t > 0.0 && t < T) { out[0] = t; return 1; }
      return 0;
    }
    // h' exp(lam_0 t) = p(t) = a0 + a1 exp(-m1 t) + a2 exp(-m2 t) with lam_0
    // the smallest rate, so 0 <= m1 <= m2; p is monotone on either side of
    // the root of p'
    int o[3] = {0, 1, 2};
    std::sort(o, o + 3, [&](int i, int j) { return lam[i] < lam[j]; });
    const double a0 = c[o[0]], a1 = c[o[1]], a2 = c[o[2]];
    const double m1 = lam[o[1]] - lam[o[0]], m2 = lam[o[2]] - lam[o[0]];
    auto p = [&](double t, double& slope) {
      const double e1 = expd(-m1 * t), e2 = expd(-m2 * t);
      slope = -(m1 * a1 * e1 + m2 * a2 * e2);
      return a0 + a1 * e1 + a2 * e2;
    };
    double knots[3] = {0.0, T, T};
    int n_knots = 2;
    const double t_mid = two_term_root(m1 * a1, m1, m2 * a2, m2);
    if (t_mid > 0.0 && t_mid < T) { knots[1] = t_mid; n_knots = 3; }

    int count = 0;
    double unused;
    double p_lo = p(0.0, unused);
    for (int i = 1; i < n_knots; i++) {
      const double p_hi = p(knots[i], unused);
      if ((p_lo > 0.0 && p_hi < 0.0) || (p_lo < 0.0 && p_hi > 0.0)) {
        const double sign = p_lo > 0.0 ? 1.0 : -1.0;
        const double root = first_negative([&](double t, double& slope) {
          const double v = sign * p(t, slope);
          slope *= sign;
          return v;
        }, knots[i - 1], knots[i]);
        if (root > 0.0 && root < T) out[count++] = root;
      }
      p_lo = p_hi;
    }
    return count;
  }

  // First time in [0, T] at which h is negative; negative when h >= 0
  // throughout.
  double first_violation(double T) const {
    if (!(h0 >= 0.0)) return 0.0;
    double least = h0, slope;
    for (int k = 0; k < n; k++) if (c[k] < 0.0) least += c[k] * flow_gain(lam[k], T);
    if (least >= 0.0) return -1.0;

    double knots[3];
    int n_knots = turning_points(T, knots);
    knots[n_knots++] = T;
    double lo = 0.0;
    for (int i = 0; i < n_knots; i++) {
      if (!(value(knots[i], slope) >= 0.0)) {
        return first_negative([&](double t, double& d) { return value(t, d); }, lo, knots[i]);
      }
      lo = knots[i];
    }
    return -1.0;
  }
};

// Weights within [0, cap] (Eq. 7-8). The product penalty makes the loss
// indefinite, with one local minimum favouring the log-logistic and one the
// Weibull; the weights are the end point of the projected gradient flow
// dv/dt = -grad L(v) started at v = 0. On a face of the box (each weight at
// 0, at its cap, or free) the flow is linear, v_F' = -(H_FF v_F - r), and is
// solved in closed form in the eigenbasis of H_FF: with d the velocity at
// the start of the face in that basis, v_F(t) = v_F(0) + U (d * gain(lam, t)).
// A free weight reaching a bound is fixed there; a fixed weight whose
// gradient turns into the box is freed. Both conditions are sums of
// exponentials in t, whose first sign change is located on the intervals
// between their turning points. The flow ends where no event follows.
inline void optimise_weights(const std::vector<std::vector<double>>& f, const double* s,
                             const double* omega, int m, const double* cap, double* w) {
  const WeightLoss q = weight_loss(f, s, omega, m);
  double b_scale = 0.0;
  for (int a = 0; a < 3; a++) b_scale = std::max(b_scale, std::fabs(q.b[a]));
  w[0] = w[1] = w[2] = 0.0;
  if (!(b_scale > 0.0)) return;

  double v[3] = {0.0, 0.0, 0.0};
  int state[3];
  for (int a = 0; a < 3; a++) state[a] = (cap[a] > 0.0 && q.b[a] > 0.0) ? FREE : AT_ZERO;
  const double tol = 1e-12;

  for (int face = 0; face < 100; face++) {
    int F[3], n = 0;
    for (int a = 0; a < 3; a++) if (state[a] == FREE) F[n++] = a;
    if (n == 0) break;

    double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, U[3][3], lam[3], d[3];
    double g[3];
    weight_gradient(q, v, g);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) A[i][j] = q.H[F[i]][F[j]];
    symmetric_eigen(A, n, lam, U);
    double lam_max = 0.0;
    for (int k = 0; k < n; k++) {
      d[k] = 0.0;
      for (int i = 0; i < n; i++) d[k] -= U[i][k] * g[F[i]];
      lam_max = std::max(lam_max, std::fabs(lam[k]));
    }
    if (!(lam_max > 0.0)) break;

    // the flow has stopped moving, or has left the box, by the horizon
    double horizon = 1e40 / lam_max, lam_low = kInf;
    for (int k = 0; k < n; k++) if (d[k] != 0.0) lam_low = std::min(lam_low, lam[k]);
    if (lam_low > 0.0) horizon = std::min(horizon, 45.0 / lam_low);
    else if (lam_low < 0.0) horizon = std::min(horizon, 600.0 / -lam_low);

    // position at time t on this face
    auto flow = [&](double t, double* out) {
      for (int a = 0; a < 3; a++) out[a] = v[a];
      for (int k = 0; k < n; k++) {
        if (d[k] == 0.0) continue;
        const double z = d[k] * flow_gain(lam[k], t);
        for (int i = 0; i < n; i++) out[F[i]] += U[i][k] * z;
      }
    };

    // first event: a free weight leaving [0, cap], or the gradient of a
    // fixed one turning into the box
    double t_event = horizon;
    int which = -1;
    auto consider = [&](int a, double h0, const double* coef) {
      const double t = FlowConstraint(h0 + tol, n, coef, lam).first_violation(t_event);
      if (t >= 0.0) { t_event = t; which = a; }
    };
    for (int a = 0; a < 3; a++) {
      double coef[3];
      if (state[a] == FREE) {
        int i = 0;
        while (F[i] != a) i++;
        const double width = cap[a] > 0.0 ? cap[a] : 1.0;
        for (int k = 0; k < n; k++) coef[k] = U[i][k] * d[k] / width;
        consider(a, v[a] / width, coef);
        for (int k = 0; k < n; k++) coef[k] = -coef[k];
        consider(a, (cap[a] - v[a]) / width, coef);
      } else if (cap[a] > 0.0) {
        const double sign = (state[a] == AT_ZERO ? 1.0 : -1.0) / b_scale;
        for (int k = 0; k < n; k++) {
          coef[k] = 0.0;
          for (int i = 0; i < n; i++) coef[k] += q.H[a][F[i]] * U[i][k];
          coef[k] *= sign * d[k];
        }
        consider(a, sign * g[a], coef);
      }
    }

    flow(t_event, v);
    if (which < 0) break;
    for (int a = 0; a < 3; a++) v[a] = std::min(std::max(v[a], 0.0), cap[a]);
    if (state[which] == FREE) {
      state[which] = v[which] < 0.5 * cap[which] ? AT_ZERO : AT_CAP;
      v[which] = state[which] == AT_CAP ? cap[which] : 0.0;
    } else {
      state[which] = FREE;
    }
  }
  for (int a = 0; a < 3; a++) w[a] = std::min(std::max(v[a], 0.0), cap[a]);
}

// Fits of the three curves to the two portions before the current one;
// ok == false where there is none.
struct FitHistory {
  CurveFit last[3], before[3];
  FitHistory() {
    for (int c = 0; c < 3; c++) last[c].ok = before[c].ok = false;
  }
};

// Fit the three curves to the part of the rate curve at or beyond quantile
// `portion` of n and combine them. Each fit starts from the fit to the
// previous portion, extrapolated linearly from the two previous ones when
// both exist (the portions are evenly spaced); history receives the new fits.
inline Combination fit_portion(const RateCurve& rc, double portion, double s_obs,
                               FitHistory& history) {
  Combination out;
  out.ok = false; out.unobs = kNaN;
  for (int i = 0; i < 3; i++) { out.S[i] = kNaN; out.w[i] = 0.0; }

  // type-7 quantile of n
  const std::size_t L = rc.n.size();
  const double h = (L - 1) * portion;
  const std::size_t lo = static_cast<std::size_t>(std::floor(h));
  const double cut = lo + 1 < L ? rc.n[lo] + (h - lo) * (rc.n[lo + 1] - rc.n[lo]) : rc.n[lo];
  std::size_t first = 0;
  while (first < L && rc.n[first] < cut) first++;
  const int m = static_cast<int>(L - first);
  if (m < 3) return out;

  const double* s = rc.s.data() + first;
  const double* ln = rc.log_n.data() + first;
  const double* log_s = rc.log_s.data() + first;
  std::vector<double> omega(m);
  double total = 0.0;
  for (int i = 0; i < m; i++) { omega[i] = static_cast<double>(i + 1) * (i + 1); total += omega[i]; }
  for (int i = 0; i < m; i++) omega[i] *= m / total;

  const double n_end = rc.n.back();
  std::vector<std::vector<double>> f(3);
  bool fitted[3];
  for (int c = 0; c < 3; c++) {
    CurveFit warm = history.last[c];
    if (warm.ok && history.before[c].ok) {
      for (int k = 0; k < 2; k++) warm.th[k] += warm.th[k] - history.before[c].th[k];
    }
    const CurveFit fit = fit_curve(c, ln, s, c == WEIBULL ? log_s : s, omega.data(), m, warm, f[c]);
    history.before[c] = history.last[c];
    history.last[c] = fit;
    fitted[c] = fit.ok;
    if (fitted[c]) {
      out.S[c] = curve_tail(c, fit.th, n_end);
      if (std::isnan(out.S[c])) fitted[c] = false;
    }
    if (!fitted[c]) { f[c].assign(m, 0.0); continue; }
    if (c == WEIBULL) for (double& value : f[c]) value = expd(value);
  }
  if (!fitted[LOGNORMAL] || !(out.S[LOGNORMAL] > 0.0) || std::isinf(out.S[LOGNORMAL])) return out;

  double cap[3];
  weight_bounds(out.S, s_obs, cap);
  for (int c = 0; c < 3; c++) if (!fitted[c]) cap[c] = 0.0;
  optimise_weights(f, s, omega.data(), m, cap, out.w);

  out.unobs = 0.0;
  for (int c = 0; c < 3; c++) if (out.w[c] > 0.0) out.unobs += out.w[c] * out.S[c];
  out.ok = std::isfinite(out.unobs);
  return out;
}

// ---- smoothing of the counts (Eq. 10) ------------------------------------

// Number of tags represented by y_full; the y_K+ slot counts K + 1 each.
inline double count_tags(const std::vector<double>& y) {
  double t = 0.0;
  for (std::size_t k = 0; k < y.size(); k++) t += (k + 1) * y[k];
  return t;
}

// Mix the first contiguous positive counts y_1..y_k1 (k1 <= K) with a
// log-linear fit log y_k = b0 + b1 k (weights y_k) in proportion p, keeping
// the number of tags. Returns false when fewer than two counts are positive.
inline bool smooth_counts(const std::vector<double>& y_full, double p, std::vector<double>& out) {
  const std::size_t K = y_full.size() - 1;
  std::size_t k1 = 0;
  while (k1 < K && y_full[k1] > 0.0) k1++;
  out = y_full;
  if (k1 < 2) return false;

  double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (std::size_t i = 0; i < k1; i++) {
    const double x = i + 1.0, yv = std::log(y_full[i]), wt = y_full[i];
    sw += wt; sx += wt * x; sy += wt * yv; sxx += wt * x * x; sxy += wt * x * yv;
  }
  const double b1 = (sw * sxy - sx * sy) / (sw * sxx - sx * sx);
  const double b0 = (sy - b1 * sx) / sw;

  std::vector<double> fitted(k1), head(y_full.begin(), y_full.begin() + k1);
  for (std::size_t i = 0; i < k1; i++) fitted[i] = std::exp(b0 + b1 * (i + 1.0));
  const double scale = p * count_tags(head) / count_tags(fitted);
  for (std::size_t i = 0; i < k1; i++) out[i] = y_full[i] * (1.0 - p) + fitted[i] * scale;
  const double rescale = count_tags(y_full) / count_tags(out);
  for (double& v : out) v *= rescale;
  return true;
}

// ---- point estimate ------------------------------------------------------

struct Estimate {
  double estimate;  // S_obs + undetected species
  double S[3];      // undetected species per curve, averaged over portions
  double w[3];      // weights, averaged over portions
  int n_portions;   // portions that produced an estimate
};

// Undetected species averaged over the curve portions; y_full = (y_1..y_K, y_K+).
inline Estimate estimate_counts(const std::vector<double>& y_full, double s_obs, int max_points) {
  Estimate e;
  e.estimate = kNaN; e.n_portions = 0;
  for (int c = 0; c < 3; c++) { e.S[c] = 0.0; e.w[c] = 0.0; }

  const std::vector<double> yk(y_full.begin(), y_full.end() - 1);
  const RateCurve rc = rate_curve(yk, max_points);
  if (rc.n.size() < 3) return e;

  static const double portions[] = {0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30};
  FitHistory history;
  double unobs = 0.0;
  for (double q : portions) {
    const Combination comb = fit_portion(rc, q, s_obs, history);
    if (!comb.ok) continue;
    unobs += comb.unobs;
    for (int c = 0; c < 3; c++) { e.S[c] += comb.S[c]; e.w[c] += comb.w[c]; }
    e.n_portions++;
  }
  if (e.n_portions == 0) return e;
  for (int c = 0; c < 3; c++) { e.S[c] /= e.n_portions; e.w[c] /= e.n_portions; }
  e.estimate = s_obs + unobs / e.n_portions;
  return e;
}

// Point estimate, optionally with the smoothing adjustment of Eq. 11,
// S_adj = (S_p - S_1) / (1 - p) + S_1, from the counts smoothed in
// proportion p and fully.
inline Estimate estimate(const std::vector<double>& y_full, double s_obs, bool adjust,
                         double p, int max_points) {
  if (!adjust) return estimate_counts(y_full, s_obs, max_points);
  std::vector<double> y_p, y_1;
  if (!smooth_counts(y_full, p, y_p) || !smooth_counts(y_full, 1.0, y_1)) {
    return estimate_counts(y_full, s_obs, max_points);
  }
  Estimate e_p = estimate_counts(y_p, s_obs, max_points);
  const Estimate e_1 = estimate_counts(y_1, s_obs, max_points);
  e_p.estimate = (e_p.estimate - e_1.estimate) / (1.0 - p) + e_1.estimate;
  return e_p;
}

// ---- Poisson mixture for the count covariances (Eq. 12-15) ----------------

// Solve M z = r for the symmetric system on the index set idx (Gaussian
// elimination with partial pivoting). Returns false when singular.
inline bool solve_subsystem(const std::vector<double>& H, const std::vector<double>& g, int J,
                            double u, const std::vector<int>& idx, std::vector<double>& z) {
  const int p = static_cast<int>(idx.size());
  std::vector<double> M(static_cast<std::size_t>(p) * (p + 1));
  for (int i = 0; i < p; i++) {
    for (int j = 0; j < p; j++) M[i * (p + 1) + j] = H[idx[i] * J + idx[j]] + (i == j ? u : 0.0);
    M[i * (p + 1) + p] = g[idx[i]];
  }
  for (int col = 0; col < p; col++) {
    int piv = col;
    for (int r = col + 1; r < p; r++)
      if (std::fabs(M[r * (p + 1) + col]) > std::fabs(M[piv * (p + 1) + col])) piv = r;
    if (std::fabs(M[piv * (p + 1) + col]) < 1e-300) return false;
    if (piv != col)
      for (int j = 0; j <= p; j++) std::swap(M[col * (p + 1) + j], M[piv * (p + 1) + j]);
    for (int r = col + 1; r < p; r++) {
      const double factor = M[r * (p + 1) + col] / M[col * (p + 1) + col];
      for (int j = col; j <= p; j++) M[r * (p + 1) + j] -= factor * M[col * (p + 1) + j];
    }
  }
  z.assign(p, 0.0);
  for (int i = p - 1; i >= 0; i--) {
    double acc = M[i * (p + 1) + p];
    for (int j = i + 1; j < p; j++) acc -= M[i * (p + 1) + j] * z[j];
    z[i] = acc / M[i * (p + 1) + i];
  }
  return true;
}

// v >= 0 minimising ||y - A v||^2 + u ||v||^2, from H = A'A and g = A'y, by
// the active-set method of Lawson and Hanson in the normal-equation form of
// Bro and de Jong (1997).
inline void ridge_nnls(const std::vector<double>& H, const std::vector<double>& g, int J,
                       double u, std::vector<double>& v) {
  v.assign(J, 0.0);
  std::vector<char> active(J, 0);
  std::vector<double> grad(g), z, s(J);
  std::vector<int> idx;
  double tol = 0.0;
  for (int j = 0; j < J; j++) tol = std::max(tol, std::fabs(g[j]));
  tol = 1e-12 * std::max(tol, 1.0);

  for (int outer = 0; outer < 3 * J; outer++) {
    int enter = -1;
    double best = tol;
    for (int j = 0; j < J; j++) if (!active[j] && grad[j] > best) { best = grad[j]; enter = j; }
    if (enter < 0) break;
    active[enter] = 1;

    for (int inner = 0; inner < 3 * J; inner++) {
      idx.clear();
      for (int j = 0; j < J; j++) if (active[j]) idx.push_back(j);
      if (!solve_subsystem(H, g, J, u, idx, z)) { active[enter] = 0; break; }
      std::fill(s.begin(), s.end(), 0.0);
      bool positive = true;
      for (std::size_t i = 0; i < idx.size(); i++) {
        s[idx[i]] = z[i];
        if (z[i] <= 0.0) positive = false;
      }
      if (positive) { v = s; break; }
      // step towards s until the first active coefficient reaches zero
      double alpha = 1.0;
      for (int j : idx) if (s[j] <= 0.0) alpha = std::min(alpha, v[j] / (v[j] - s[j]));
      for (int j = 0; j < J; j++) {
        v[j] += alpha * (s[j] - v[j]);
        if (active[j] && v[j] <= 1e-14) { v[j] = 0.0; active[j] = 0; }
      }
    }
    for (int j = 0; j < J; j++) {
      double hv = u * v[j];
      for (int l = 0; l < J; l++) hv += H[j * J + l] * v[l];
      grad[j] = g[j] - hv;
    }
  }
}

}  // namespace arc
}  // namespace spacc

#endif  // SPACC_CORE_ARC_H

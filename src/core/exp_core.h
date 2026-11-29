// core/exp_core.h
// exp(x) for the inner loops (Gaussian walk weights, ARC fits). Pure C++.

#ifndef SPACC_CORE_EXP_H
#define SPACC_CORE_EXP_H

#include <cstdint>
#include <cstring>
#include <limits>

namespace spacc {

// exp(x). The argument is reduced to |r| <= log(2) / 2 with log(2) split in
// two parts, and exp(r) = 1 + 2 r P(r^2) / (Q(r^2) - r P(r^2)) with the
// coefficients of the Cephes library (Moshier 1989); the relative error is
// about 3e-16. It is several times faster than the C library's exp on some
// platforms (about 6 against 60 ns with the mingw-w64 runtime).
//
// Results below the smallest normal double (x <= -708) are computed as
// exp(x + 64 log 2) 2^-64, a single rounding into the subnormal range, and
// are zero below -745.2, where the C library's exp underflows too.
inline double expd(double x) {
  if (x != x) return x;
  if (x > 709.78) return std::numeric_limits<double>::infinity();
  if (x < -745.2) return 0.0;
  const bool subnormal = x <= -708.0;
  if (subnormal) x += 44.361419555836499802703;  // 64 log 2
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
  const double value = half ? e * scale * 2.0 : e * scale;
  return subnormal ? value * 5.421010862427522170037e-20 : value;  // 2^-64
}

} // namespace spacc

#endif // SPACC_CORE_EXP_H

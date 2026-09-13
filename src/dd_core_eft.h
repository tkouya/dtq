/*
 * dd_core_eft.h -- error-free transformations shared by the dd_core_* kernels.
 * Compile with -ffp-contract=off; every FMA is explicit.
 */
#ifndef DD_CORE_EFT_H
#define DD_CORE_EFT_H

#include <cmath>
#include <cstdint>
#include <cstring>

namespace ddc {

/* s + e = a + b exactly; requires exponent(a) >= exponent(b) or a == 0. */
inline double fast_two_sum(double a, double b, double &e) {
  double s = a + b;
  e = b - (s - a);
  return s;
}

/* s + e = a + b exactly, no precondition. */
inline double two_sum(double a, double b, double &e) {
  double s = a + b;
  double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
  return s;
}

/* p + e = a * b exactly. */
inline double two_prod(double a, double b, double &e) {
  double p = a * b;
  e = std::fma(a, b, -p);
  return p;
}

/* 2^m for -1022 <= m <= 1023 */
inline double pow2i(int64_t m) {
  uint64_t bits = static_cast<uint64_t>(m + 1023) << 52;
  double d;
  std::memcpy(&d, &bits, sizeof d);
  return d;
}

/* (h, l) ~ a * b for double-double a, b (unnormalised, |l| <~ 2 ulp(h));
   the dropped al*bl term is ~u^2 |ab|.                                    */
inline double dd_mul(double ah, double al, double bh, double bl, double &l) {
  double h = ah * bh;
  l = std::fma(ah, bh, -h);
  l += std::fma(ah, bl, al * bh);
  return h;
}

/* Sesqui-safe double-double FMA  (h, l) = c + a * b  under the static
   dominance condition |c| >= 2 |a b| (or c == 0 is NOT allowed):
   FastTwoSum on the leading words, no final renormalisation (10 flops). */
inline double sfma(double ah, double al, double bh, double bl,
                   double ch, double cl, double &l) {
  double p = ah * bh;
  double pe = std::fma(ah, bh, -p);
  double pc = std::fma(ah, bl, al * bh);
  double t;
  double h = fast_two_sum(ch, p, t);
  l = t + (cl + (pe + pc));
  return h;
}

} // namespace ddc

#endif

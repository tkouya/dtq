/*
 * dd_core_sincos.cpp -- CORE-dtq double-double sin / cos prototype.
 *
 *   x = k P + r,  P = pi/256,  |r| <= P/2 ~ 6.1e-3,  k = 512 n + 128 q + j
 *   sin(x) = A cos r + B sin r
 *          = A + B r + (A (cos r - 1) + B r w),   sin r = r (1 + w)
 *   (A, B) = (SIN[j], COS[j]) rotated by the quadrant q;  cos(x) uses k + 128.
 *
 * |A| >= 2 |B r| whenever A != 0, so the reconstruction never cancels
 * catastrophically; near the zeros of sin/cos, j = 0 and A = 0 exactly, so
 * the relative accuracy of sin r is carried to the result.
 */
#include <cmath>
#include <cstdint>


#include "dd_core.h"
#include "dd_core_eft.h"
#include "dd_core_rot.h"
#include "dd_core_sincos_tables.h"

using namespace ddc;

namespace {

/* fast-path reduction domain: |k| < 2^27 keeps k P0 exact */
const double SC_FAST_MAX = 1048576.0;   /* 2^20 */

/* Cody-Waite reduction with a 4-part P; every k P_i is formed exactly
   (TwoProd) and accumulated with TwoSum, so the absolute error of r is
   ~2^-106 |r| + 2^-160.                                                 */
template <bool X3>
inline void sc_reduce_t(double xh, double xl, double x2, double &rh, double &rl, int64_t &k) {
  const double kd = std::rint(xh * SC_INV_P);
  k = static_cast<int64_t>(kd);
  const double t = std::fma(-kd, SC_P0, xh);          /* exact */
  double e1, e2;
  const double p1 = two_prod(kd, SC_P1, e1);
  const double p2 = two_prod(kd, SC_P2, e2);
  const double p3 = kd * SC_P3;
  double a1, a2, a3, a4, a5 = 0.0;
  double s = two_sum(t, -p1, a1);
  s = two_sum(s, xl, a2);
  if (X3) s = two_sum(s, x2, a5);                     /* third input word */
  s = two_sum(s, -e1, a3);
  s = two_sum(s, -p2, a4);
  const double lo = ((a1 + a2) + (a3 + a4)) - (e2 + p3) + a5;
  rh = two_sum(s, lo, rl);
}
inline void sc_reduce(const dd_real &a, double &rh, double &rl, int64_t &k) {
  sc_reduce_t<false>(a.x[0], a.x[1], 0.0, rh, rl, k);
}

/* ---- Payne-Hanek reduction for |x| >= 2^20 ------------------------------ */
/* Exact triple accumulator for sums of doubles. */
struct Acc3 {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0;
  void add(double v) {
    double e, e2;
    s0 = two_sum(s0, v, e);
    s1 = two_sum(s1, e, e2);
    s2 += e2;
  }
};

/* v * 256/pi  (v > 0 finite)  =  K + F  (mod 512),  K integer-valued.
   v = M 2^E (M < 2^53 integer), 2/pi = sum T_i 2^-24i, and
   v 256/pi = sum_i M T_i 2^(E + 7 - 24 i).  Terms whose lsb exponent is
   >= 9 are multiples of 512 and are skipped; the others are split exactly
   (TwoProd) into nearest-integer parts (reduced mod 512, exact) and
   fractions in [-1/2, 1/2] (accumulated exactly); terms below 2^-173 are
   dropped.                                                                */
void ph_mod(double v, double &K, Acc3 &F) {
  int ex;
  const double M = std::ldexp(std::frexp(v, &ex), 53);
  const int E = ex - 53;
  int i0 = (E - 1 + 23) / 24;                /* ceil((E - 1) / 24) for E >= 1 */
  if (E - 1 <= 0) i0 = 1;
  if (i0 < 1) i0 = 1;
  for (int i = i0; i <= SC_NCHUNK; i++) {
    const int sh = E + 7 - 24 * i;
    if (sh < -250) break;
    const double sc = pow2i(sh);
    double e;
    const double p = two_prod(M, SC_TWO_OVER_PI[i - 1], e);
    const double d[2] = {p * sc, e * sc};
    for (double di : d) {
      /* nearest integer, so that di - fl in [-1/2, 1/2] is exact even for a
         tiny negative di (floor would give 1 - |di|, rounding |di| away) */
      const double fl = std::rint(di);
      K += std::fmod(fl, 512.0);
      F.add(di - fl);
    }
  }
}

void sc_reduce_slow(const double *xs, int nx, double &rh, double &rl, int64_t &k) {
  double K = 0.0;
  Acc3 F;
  for (int c = 0; c < nx; c++) {
    const double v = xs[c];
    if (v == 0.0) continue;
    double Kc = 0.0;
    Acc3 Fc;
    ph_mod(std::abs(v), Kc, Fc);
    const double sg = (v < 0.0) ? -1.0 : 1.0;
    K += sg * std::fmod(Kc, 512.0);
    F.add(sg * Fc.s0); F.add(sg * Fc.s1); F.add(sg * Fc.s2);
  }
  /* y = K + F:  k = K + round(F),  f = F - round(F) in [-1/2, 1/2] */
  const double n = std::rint(F.s0 + F.s1);
  K += n;
  F.s0 -= n;                                   /* exact */
  double g1, g2, t;
  const double g0 = two_sum(F.s0, F.s1, t);
  g1 = two_sum(t, F.s2, g2);
  k = static_cast<int64_t>(std::fmod(K, 512.0)) & 511;
  /* r = f pi/256 */
  double pe;
  const double p = two_prod(g0, SC_PT[0], pe);
  const double lo = pe + (std::fma(g0, SC_PT[1], g1 * SC_PT[0])
                          + ((g0 * SC_PT[2] + g1 * SC_PT[1]) + g2 * SC_PT[0]));
  rh = fast_two_sum(p, lo, rl);
}

const RotCoef SC_K = {
  {SC_S3[0], SC_S3[1]}, {SC_S5[0], SC_S5[1]}, {SC_S7[0], SC_S7[1]}, SC_S9, SC_S11,
  -0.5, {SC_C4[0], SC_C4[1]}, {SC_C6[0], SC_C6[1]}, SC_C8, SC_C10
};

/* sin(k P + r) from the polynomial parts:  (A, B) = (SIN[j], COS[j]) rotated
   by the quadrant q.  |A| >= |B r| whenever A != 0 (|A| >= sin(P)).       */
inline dd_real sc_recon(const RotPoly &o, int64_t k) {
  const int64_t q = (k >> 7) & 3;
  const int64_t j = k & 127;
  const double *T = SC_TAB[j];
  const double *A = (q & 1) ? T + 3 : T;
  const double *B = (q & 1) ? T : T + 3;
  const double sa = (q & 2) ? -1.0 : 1.0;
  const double sb = ((q + 1) & 2) ? -1.0 : 1.0;
  return rot_recon(sa * A[0], sa * A[1], sa * A[2], sb * B[0], sb * B[1], o);
}

inline bool sc_prepare3(double x0, double x1, double x2, RotPoly &o, int64_t &k) {
  double rh, rl;
  const double ax = std::abs(x0);
  if (ax < SC_FAST_MAX) {
    if (x2 == 0.0) sc_reduce_t<false>(x0, x1, 0.0, rh, rl, k);
    else sc_reduce_t<true>(x0, x1, x2, rh, rl, k);
  } else if (ax <= 1.7976931348623157e308) {
    const double xs[3] = {x0, x1, x2};
    sc_reduce_slow(xs, 3, rh, rl, k);
  } else {
    return false;                       /* inf / nan */
  }
  rot_poly(rh, rl, SC_K, o);
  return true;
}
inline bool sc_prepare(const dd_real &a, RotPoly &o, int64_t &k) {
  double rh, rl;
  const double ax = std::abs(a.x[0]);
  if (ax < SC_FAST_MAX) {
    sc_reduce(a, rh, rl, k);
  } else if (ax <= 1.7976931348623157e308) {
    sc_reduce_slow(a.x, 2, rh, rl, k);
  } else {
    return false;                       /* inf / nan */
  }
  rot_poly(rh, rl, SC_K, o);
  return true;
}

} // namespace

dd_real dd_core_sin(const dd_real &a) {
  RotPoly o;
  int64_t k;
  if (!sc_prepare(a, o, k)) return dd_real::_nan;
  return sc_recon(o, k);
}

dd_real dd_core_cos(const dd_real &a) {
  RotPoly o;
  int64_t k;
  if (!sc_prepare(a, o, k)) return dd_real::_nan;
  return sc_recon(o, k + 128);
}

void dd_core_sincos(const dd_real &a, dd_real &s, dd_real &c) {
  RotPoly o;
  int64_t k;
  if (!sc_prepare(a, o, k)) { s = c = dd_real::_nan; return; }
  s = sc_recon(o, k);
  c = sc_recon(o, k + 128);
}

dd_real dd_core_tan(const dd_real &a) {
  RotPoly o;
  int64_t k;
  if (!sc_prepare(a, o, k)) return dd_real::_nan;
  const dd_real s = sc_recon(o, k);
  const dd_real c = sc_recon(o, k + 128);
  return dd_div(s, c);
}

/* three-word inputs (used for the float-based classes on CPUs) */
dd_real ddc_sin3(double x0, double x1, double x2) {
  RotPoly o; int64_t k;
  if (!sc_prepare3(x0, x1, x2, o, k)) return dd_real::_nan;
  return sc_recon(o, k);
}
dd_real ddc_cos3(double x0, double x1, double x2) {
  RotPoly o; int64_t k;
  if (!sc_prepare3(x0, x1, x2, o, k)) return dd_real::_nan;
  return sc_recon(o, k + 128);
}
dd_real ddc_tan3(double x0, double x1, double x2) {
  RotPoly o; int64_t k;
  if (!sc_prepare3(x0, x1, x2, o, k)) return dd_real::_nan;
  return dd_div(sc_recon(o, k), sc_recon(o, k + 128));
}

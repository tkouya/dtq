/*
 * dd_core_log.cpp -- CORE-dtq double-double log, log10, log1p, pow,
 *                    asinh, acosh, atanh prototypes.
 *
 * log kernel (input: exact unevaluated triple a0 + a1 + a2, a0 leading):
 *   a = 2^E m,  m in [1/sqrt2, sqrt2)
 *   z1 = m c1 - 1   (c1: 8-bit approximation of 1/m, 128 entries; exact FMA)
 *   z2 = (1 + z1) c2 - 1   (c2 = RN(1/(1 + i2 2^-14)), 259 entries)
 *   log a = E log2 - log c1 - log c2 + log1p(z2),  |z2| <= 2^-15
 * The terms are summed with a TwoSum cascade; the kernel can return a
 * triple-word result (~2^-120 relative) for pow() and log10().
 */
#include <cmath>
#include <cstdint>
#include <cstring>

#include "dd_core.h"
#include "dd_core_eft.h"
#include "dd_core_rot.h"
#include "dd_core_log_tables.h"
#include "dd_core_tiny_tables.h"

using namespace ddc;

namespace {

struct T3 { double h, m, l; };

/* log(2^eadd (a0 + a1 + a2)); a0 > 0 must be a normal double with
   2^-1021 <= a0 < 2^1022 (callers pre-scale), |a1|,|a2| <~ ulp(a0). */
inline T3 log_kernel(double a0, double a1, double a2, int eadd) {
  uint64_t bits;
  std::memcpy(&bits, &a0, sizeof bits);
  const int e = static_cast<int>(bits >> 52) - 1023;
  const int i1 = static_cast<int>((bits >> 45) & 127);
  const int up = (i1 >= 53);
  const double E = static_cast<double>(e + up + eadd);
  /* m0 = a0 2^-(e+up) exactly: replace the exponent field */
  const uint64_t mbits = (bits & 0x000FFFFFFFFFFFFFull) | (static_cast<uint64_t>(1023 - up) << 52);
  double m0;
  std::memcpy(&m0, &mbits, sizeof m0);
  const double sc = pow2i(-(e + up));
  const double m1 = a1 * sc, m2 = a2 * sc;

  /* level 1: z1 = m c1 - 1 (the FMA is exact: |z1| < 2^-7, lsb >= 2^-60) */
  const double *t1 = LG_T1[i1];
  const double c1 = t1[0];
  double q1e, z1l0;
  const double q1 = two_prod(m1, c1, q1e);
  const double z1 = two_sum(std::fma(m0, c1, -1.0), q1, z1l0);
  const double z1l = z1l0 + (q1e + m2 * c1);

  /* level 2: z2 = z1 c2 + (c2 - 1) */
  const int i2 = static_cast<int>(std::rint(z1 * 16384.0));
  const double *t2 = LG_T2[i2 + LG_N2];
  const double c2 = t2[0];
  double pe, se, zl;
  const double p = two_prod(z1, c2, pe);
  const double s = two_sum(c2 - 1.0, p, se);        /* c2 - 1 exact */
  const double zh = two_sum(s, se + (pe + z1l * c2), zl);

  /* log1p(z) = z + z (z Y),  Y = -1/2 + z Q,  Q = 1/3 + z G,  G = -1/4 + z G2
     (|z| <= 2^-15; G2 double, G 1.5-word, Q and Y sesqui-safe DD) */
  const double G2 = std::fma(std::fma(std::fma(LG_C8, zh, LG_C7), zh, LG_C6), zh, LG_C5);
  double Gl, Ql, Yl, zYl, zzl, Pt;
  const double Gh = fast_two_sum(-0.25, zh * G2, Gl);
  const double Qh = sfma(zh, zl, Gh, Gl, LG_C13[0], LG_C13[1], Ql);
  const double Yh = sfma(zh, zl, Qh, Ql, -0.5, 0.0, Yl);
  const double zYh = dd_mul(zh, zl, Yh, Yl, zYl);
  const double zzh = dd_mul(zh, zl, zYh, zYl, zzl);
  const double Ph = fast_two_sum(zh, zzh, Pt);
  const double Pl = Pt + (zl + zzl);

  /* E log2 + T1 + T2 + P.  |E log2| >= 2|T1| (E != 0), |T1| > |T2| (i1 != 0),
     |T2| >= 2|P| (i2 != 0); zero terms are exact. */
  double A0e, A1e, r1, r2, r3;
  const double A0 = two_prod(E, LG_LN2[0], A0e);
  const double A1 = two_prod(E, LG_LN2[1], A1e);
  const double h1 = fast_two_sum(A0, t1[1], r1);
  const double h2 = two_sum(h1, t2[1], r2);
  const double h3 = fast_two_sum(h2, Ph, r3);

  /* O(u) terms: TwoSum cascade; O(u^2) terms: plain sum */
  double s1, s2, s3, s4, s5, s6, s7;
  double m = two_sum(r1, r2, s1);
  m = two_sum(m, r3, s2);
  m = two_sum(m, A0e, s3);
  m = two_sum(m, A1, s4);
  m = two_sum(m, t1[2], s5);
  m = two_sum(m, t2[2], s6);
  m = two_sum(m, Pl, s7);
  const double lo = ((s1 + s2) + (s3 + s4)) + ((s5 + s6) + s7)
                  + ((A1e + E * LG_LN2[2]) + (t1[3] + t2[3]));
  T3 r;
  r.h = fast_two_sum(h3, m, r.m);
  r.m = two_sum(r.m, lo, r.l);
  return r;
}

/* input checks and pre-scaling; returns false for special values (y set) */
inline bool log_prepare(double &a0, double &a1, double &a2, int &eadd, dd_real &y) {
  eadd = 0;
  if (!(a0 > 0.0)) {
    y = (a0 == 0.0) ? -dd_real::_inf : dd_real::_nan;
    return false;
  }
  if (a0 >= 0x1p1021) {
    if (std::isinf(a0)) { y = dd_real::_inf; return false; }
    a0 *= 0x1p-64; a1 *= 0x1p-64; a2 *= 0x1p-64; eadd = 64;
  } else if (a0 < 0x1p-1021) {
    a0 *= 0x1p108; a1 *= 0x1p108; a2 *= 0x1p108; eadd = -108;
  }
  return true;
}

inline dd_real to_dd(const T3 &r) {
  double l;
  const double h = fast_two_sum(r.h, r.m + r.l, l);
  return dd_real(h, l);
}

/* 1 + (y0 + y1 + y2) as an exact-enough triple, leading word first */
inline void one_plus(double y0, double y1, double y2, double &a0, double &a1, double &a2) {
  double e0, e1, t;
  const double s0 = two_sum(1.0, y0, e0);
  const double s1 = two_sum(e0, y1, e1);
  a0 = two_sum(s0, s1, t);
  a1 = two_sum(t, e1 + y2, a2);
}

/* log1p(y0 + y1 + y2), y an unevaluated triple with |y1|, |y2| <~ ulp(y0) */
inline dd_real log1p_t(double y0, double y1, double y2) {
  if (y0 <= -1.0) {
    if (y0 < -1.0) return dd_real::_nan;
    const double l = y1 + y2;
    if (l <= 0.0) return (l == 0.0) ? -dd_real::_inf : dd_real::_nan;
  }
  if (std::isinf(y0)) return dd_real::_inf;
  double a0, a1, a2;
  int eadd;
  dd_real sp;
  if (std::abs(y0) < 0x1p1000) {
    one_plus(y0, y1, y2, a0, a1, a2);
  } else {
    a0 = y0; a1 = y1; a2 = y2;
  }
  if (!log_prepare(a0, a1, a2, eadd, sp)) return sp;
  return to_dd(log_kernel(a0, a1, a2, eadd));
}
inline dd_real log1p_dd(const dd_real &y) { return log1p_t(y.x[0], y.x[1], 0.0); }

/* log1p(a + b) without rounding a + b to a double-double */
inline dd_real log1p_sum(const dd_real &a, const dd_real &b) {
  double e;
  const double s = two_sum(a.x[0], b.x[0], e);
  double e2;
  const double m = two_sum(e, a.x[1] + b.x[1], e2);
  double l;
  const double h = two_sum(s, m, l);
  return log1p_t(h, l, e2);
}

/* accurate double-double square root (~1 u^2) */
inline dd_real dd_sqrt(double ah, double al) {
  if (ah <= 0.0) return (ah == 0.0) ? dd_real(0.0) : dd_real::_nan;
  const double s = std::sqrt(ah);
  double pe;
  const double p = two_prod(s, s, pe);
  const double r = ((ah - p) - pe) + al;
  const double t = r / (2.0 * s);
  double l;
  const double h = fast_two_sum(s, t, l);
  return dd_real(h, l);
}

inline dd_real dd_add(const dd_real &a, const dd_real &b) {
  double e;
  const double s = two_sum(a.x[0], b.x[0], e);
  double l = e + (a.x[1] + b.x[1]);
  const double h = fast_two_sum(s, l, l);
  return dd_real(h, l);
}

inline dd_real dd_sqr(const dd_real &a) {
  double l;
  const double h = dd_mul(a.x[0], a.x[1], a.x[0], a.x[1], l);
  double ll;
  const double hh = fast_two_sum(h, l, ll);
  return dd_real(hh, ll);
}

inline dd_real neg_if(const dd_real &y, bool neg) {
  return neg ? dd_real(-y.x[0], -y.x[1]) : y;
}

} // namespace

/* ======================================================================= */

dd_real dd_core_log(const dd_real &a) {
  double a0 = a.x[0], a1 = a.x[1], a2 = 0.0;
  int eadd;
  dd_real sp;
  if (!log_prepare(a0, a1, a2, eadd, sp)) return sp;
  return to_dd(log_kernel(a0, a1, a2, eadd));
}

dd_real dd_core_log10(const dd_real &a) {
  double a0 = a.x[0], a1 = a.x[1], a2 = 0.0;
  int eadd;
  dd_real sp;
  if (!log_prepare(a0, a1, a2, eadd, sp)) return sp;
  const T3 L = log_kernel(a0, a1, a2, eadd);
  /* (h + m + l) (c0 + c1 + c2) */
  double pe, l;
  const double p = two_prod(L.h, LG_INV_LN10[0], pe);
  const double lo = pe + (std::fma(L.h, LG_INV_LN10[1], L.m * LG_INV_LN10[0])
                          + (L.l * LG_INV_LN10[0] + (L.m * LG_INV_LN10[1] + L.h * LG_INV_LN10[2])));
  const double h = fast_two_sum(p, lo, l);
  return dd_real(h, l);
}

dd_real dd_core_log1p(const dd_real &a) { return log1p_dd(a); }

/* pow(a, b) = exp(b log a) with a triple-word log and a triple-word product,
   so that the absolute error of b log a stays ~2^-110 even when |b log a|
   is close to 709. */
dd_real dd_core_pow(const dd_real &a, const dd_real &b) {
  /* C99 / MPFR special cases */
  const double ah = a.x[0], bh = b.x[0];
  if (bh == 0.0) return 1.0;
  if (ah == 1.0 && a.x[1] == 0.0) return 1.0;
  if (std::isnan(ah) || std::isnan(bh)) return dd_real::_nan;
  const bool b_int = std::isfinite(bh) && std::floor(bh) == bh && std::floor(b.x[1]) == b.x[1];
  const bool b_odd = b_int && ((std::abs(bh) < 0x1p53) ? std::fmod(bh, 2.0) != 0.0
                                                        : std::fmod(b.x[1], 2.0) != 0.0);
  if (std::isinf(bh)) {
    const double m = std::abs(ah) - 1.0 + std::abs(a.x[1]) * ((ah < 0) ? -1.0 : 1.0);
    if (m == 0.0) return 1.0;                          /* |a| = 1 */
    return ((m > 0.0) == (bh > 0.0)) ? dd_real::_inf : dd_real(0.0);
  }
  if (ah == 0.0 || std::isinf(ah)) {
    const bool big = std::isinf(ah);
    const bool pos = (bh > 0.0) == big;                /* result +-inf if pos */
    const double r = pos ? qd::_d_inf : 0.0;
    return dd_real((std::signbit(ah) && b_odd) ? -r : r);
  }
  bool neg = false;
  dd_real aa = a;
  if (ah < 0.0) {
    if (!b_int) return dd_real::_nan;                  /* negative base, non-integer b */
    neg = b_odd;
    aa = -a;
  }
  if (aa.x[0] == 1.0 && aa.x[1] == 0.0) return neg_if(dd_real(1.0), neg);
  double a0 = aa.x[0], a1 = aa.x[1], a2 = 0.0;
  int eadd;
  dd_real sp;
  if (!log_prepare(a0, a1, a2, eadd, sp)) return dd_real::_nan;
  const T3 L = log_kernel(a0, a1, a2, eadd);

  /* Y = b L (triple) */
  double y0e, p1e, p2e, s1e, s2e;
  const double y0 = two_prod(b.x[0], L.h, y0e);
  const double p1 = two_prod(b.x[0], L.m, p1e);
  const double p2 = two_prod(b.x[1], L.h, p2e);
  double s = two_sum(y0e, p1, s1e);
  s = two_sum(s, p2, s2e);
  const double lo = (s1e + s2e) + ((p1e + p2e) + std::fma(b.x[0], L.l, b.x[1] * L.m));
  double y1, y2;
  const double yh = fast_two_sum(y0, s, y1);
  y1 = two_sum(y1, lo, y2);
  if (!std::isfinite(yh)) return neg_if(yh > 0 ? dd_real::_inf : dd_real(0.0), neg);
  return neg_if(ddc_exp3(yh, y1, y2), neg);
}

/* asinh x = sign(x) log1p(|x| + x^2 / (1 + sqrt(1 + x^2)))   (|x| <= 1)
           = sign(x) log(|x| + sqrt(x^2 + 1))                 (1 < |x| < 2^500)
           = sign(x) (log|x| + log 2)                          (|x| >= 2^500) */
dd_real dd_core_asinh(const dd_real &a) {
  if (std::abs(a.x[0]) < 0x1p-8)           /* odd series */
    return odd_series<4>(a.x[0], a.x[1], TY_ASINH_DD, TY_ASINH_TAIL);
  const bool neg = a.x[0] < 0.0;
  const dd_real x = neg ? -a : a;
  if (x.x[0] == 0.0) return a;
  if (!(x.x[0] < 0x1p500)) {
    if (std::isnan(x.x[0])) return dd_real::_nan;
    if (std::isinf(x.x[0])) return a;
    double a0 = x.x[0], a1 = x.x[1], a2 = 0.0;
    int eadd;
    dd_real sp;
    log_prepare(a0, a1, a2, eadd, sp);
    return neg_if(to_dd(log_kernel(a0, a1, a2, eadd + 1)), neg);
  }
  const dd_real x2 = dd_sqr(x);
  double e;
  const double sh = fast_two_sum((x2.x[0] > 1.0) ? x2.x[0] : 1.0, (x2.x[0] > 1.0) ? 1.0 : x2.x[0], e);
  const dd_real q = dd_sqrt(sh, e + x2.x[1]);            /* sqrt(1 + x^2) */
  if (x.x[0] <= 1.0) {
    double de;
    const double dh = fast_two_sum(q.x[0], 1.0, de);                    /* q + 1, q >= 1 */
    const dd_real t = dd_div(x2.x[0], x2.x[1], dh, de + q.x[1]);
    return neg_if(log1p_sum(x, t), neg);
  }
  return neg_if(dd_core_log(dd_add(x, q)), neg);
}

/* acosh x = log1p(t + sqrt(t (t + 2))), t = x - 1   (1 <= x < 2)
           = log(x + sqrt(x^2 - 1))                  (2 <= x < 2^500)
           = log x + log 2                           (x >= 2^500) */
dd_real dd_core_acosh(const dd_real &a) {
  if (!(a.x[0] >= 1.0)) return dd_real::_nan;
  if (a.x[0] == 1.0 && a.x[1] <= 0.0) return (a.x[1] == 0.0) ? dd_real(0.0) : dd_real::_nan;
  if (!(a.x[0] < 0x1p500)) {
    if (std::isinf(a.x[0])) return a;
    double a0 = a.x[0], a1 = a.x[1], a2 = 0.0;
    int eadd;
    dd_real sp;
    log_prepare(a0, a1, a2, eadd, sp);
    return to_dd(log_kernel(a0, a1, a2, eadd + 1));
  }
  if (a.x[0] < 2.0) {
    double tl;
    const double th = fast_two_sum(a.x[0] - 1.0, a.x[1], tl);   /* a0 - 1 exact */
    const dd_real t(th, tl);
    /* t (t + 2) = 2t + t^2, formed without rounding t + 2 */
    double sqe, e;
    const double sq = two_prod(th, th, sqe);
    const double ph = fast_two_sum(2.0 * th, sq, e);            /* 2 th >= th^2 */
    const double pl = e + (2.0 * tl + std::fma(2.0 * th, tl, sqe));
    const dd_real q = dd_sqrt(ph, pl);
    return log1p_sum(t, q);
  }
  const dd_real x2 = dd_sqr(a);
  double e;
  const double sh = fast_two_sum(x2.x[0], -1.0, e);
  const dd_real q = dd_sqrt(sh, e + x2.x[1]);                     /* sqrt(x^2 - 1) */
  return dd_core_log(dd_add(a, q));
}

/* atanh x = sign(x) log1p(2|x| / (1 - |x|)) / 2 */
dd_real dd_core_atanh(const dd_real &a) {
  if (std::abs(a.x[0]) < 0x1p-8)           /* odd series */
    return odd_series<4>(a.x[0], a.x[1], TY_ATANH_DD, TY_ATANH_TAIL);
  const bool neg = a.x[0] < 0.0;
  const dd_real x = neg ? -a : a;
  if (x.x[0] == 0.0) return a;
  if (!(x.x[0] <= 1.0)) return dd_real::_nan;
  if (x.x[0] == 1.0 && x.x[1] >= 0.0) return (x.x[1] == 0.0) ? neg_if(dd_real::_inf, neg) : dd_real::_nan;
  double e;
  const double dh = two_sum(1.0, -x.x[0], e);                  /* 1 - |x| */
  double dl = e - x.x[1];
  const double d0 = fast_two_sum(dh, dl, dl);
  const dd_real y = dd_div(2.0 * x.x[0], 2.0 * x.x[1], d0, dl);
  const dd_real r = log1p_dd(y);
  return neg_if(dd_real(0.5 * r.x[0], 0.5 * r.x[1]), neg);
}

dd_real dd_core_sqrt(const dd_real &a) {
  if (!(a.x[0] > 0.0)) return (a.x[0] == 0.0) ? a : dd_real::_nan;
  if (std::isinf(a.x[0])) return a;
  /* keep the residual a - s^2 out of the subnormal / overflow range */
  if (a.x[0] < 0x1p-900 || a.x[0] > 0x1p900) {
    const int e = (std::ilogb(a.x[0]) / 2) * 2;
    const dd_real y = dd_sqrt(std::ldexp(a.x[0], -e), std::ldexp(a.x[1], -e));
    return dd_real(std::ldexp(y.x[0], e / 2), std::ldexp(y.x[1], e / 2));
  }
  return dd_sqrt(a.x[0], a.x[1]);
}

/* three-word inputs (used for the float-based classes on CPUs) */
dd_real ddc_log3(double a0, double a1, double a2) {
  int eadd;
  dd_real sp;
  if (!log_prepare(a0, a1, a2, eadd, sp)) return sp;
  return to_dd(log_kernel(a0, a1, a2, eadd));
}
dd_real ddc_log10_3(double a0, double a1, double a2) {
  int eadd;
  dd_real sp;
  if (!log_prepare(a0, a1, a2, eadd, sp)) return sp;
  const T3 L = log_kernel(a0, a1, a2, eadd);
  double pe, lo2;
  const double p = two_prod(L.h, LG_INV_LN10[0], pe);
  const double lo = pe + (std::fma(L.h, LG_INV_LN10[1], L.m * LG_INV_LN10[0])
                          + (L.l * LG_INV_LN10[0] + (L.m * LG_INV_LN10[1] + L.h * LG_INV_LN10[2])));
  const double h = fast_two_sum(p, lo, lo2);
  return dd_real(h, lo2);
}
/* a > 0 finite, generic b (the float-class wrappers handle special values
   through the double-double pow below when a <= 0) */
dd_real ddc_pow3(double a0, double a1, double a2, double b0, double b1, double b2) {
  if (!(a0 > 0.0) || !std::isfinite(a0) || !std::isfinite(b0) || b0 == 0.0 || (a0 == 1.0 && a1 == 0.0 && a2 == 0.0)) {
    double e;
    const double h = two_sum(a0, a1, e);
    const double hb = two_sum(b0, b1, e);
    return dd_core_pow(dd_real(h, (a1 - (h - a0)) + a2), dd_real(hb, (b1 - (hb - b0)) + b2));
  }
  int eadd;
  dd_real sp;
  log_prepare(a0, a1, a2, eadd, sp);
  const T3 L = log_kernel(a0, a1, a2, eadd);
  double y0e, p1e, p2e, s1e, s2e;
  const double y0 = two_prod(b0, L.h, y0e);
  const double p1 = two_prod(b0, L.m, p1e);
  const double p2 = two_prod(b1, L.h, p2e);
  double s = two_sum(y0e, p1, s1e);
  s = two_sum(s, p2, s2e);
  const double lo = (s1e + s2e) + ((p1e + p2e) + (std::fma(b0, L.l, b1 * L.m) + b2 * L.h));
  double y1, y2;
  const double yh = fast_two_sum(y0, s, y1);
  y1 = two_sum(y1, lo, y2);
  if (!std::isfinite(yh)) return yh > 0 ? dd_real::_inf : dd_real(0.0);
  return ddc_exp3(yh, y1, y2);
}

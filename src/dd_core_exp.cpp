/*
 * dd_core_exp.cpp -- CORE-dtq double-double exp prototype.
 *
 *   x = k * L + r,   L = log(2)/4096,   k = 4096 m + 64 j + i  (0 <= i,j < 64)
 *   exp(x) = 2^m * T1[j] * T0[i] * exp(r),   |r| <= R ~ 8.46e-5
 *
 * Build with -ffp-contract=off (the error-free transformations rely on it);
 * all FMAs below are explicit.
 */
#include <cmath>
#include <cstdint>
#include <cstring>

#include "dd_core.h"
#include "dd_core_rot.h"
#include "dd_core_exp_tables.h"
#include "dd_core_hyp_tables.h"
#include "dd_core_tiny_tables.h"

namespace {

inline double fast_two_sum(double a, double b, double &e) {
  /* requires exponent(a) >= exponent(b) (or a == 0) */
  double s = a + b;
  e = b - (s - a);
  return s;
}

inline double two_sum(double a, double b, double &e) {
  double s = a + b;
  double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
  return s;
}

inline double pow2i(int64_t m) {
  /* 2^m for -1022 <= m <= 1023 */
  uint64_t bits = static_cast<uint64_t>(m + 1023) << 52;
  double d;
  std::memcpy(&d, &bits, sizeof d);
  return d;
}

/* Fast-path domain: every 2^m is a normal double and exp(x) is finite. */
const double EXP_FAST_MAX = 708.0;

/* Cody-Waite reduction with a 3-part L (strong, cancellation-critical step).
   On return rh + rl = x - k L with an absolute error of about 2^-120:
     t  = xh - k L0              exact (k L0 exact, Sterbenz / k = 0)
     p1 + e1 = k L1              exact (TwoProd)
     r  = t - p1 + xl - e1 - k L2, the first two additions by TwoSum.       */
inline void exp_reduce3(double xh, double xl, double x2, double &rh, double &rl, int64_t &k) {
  const double kd = std::rint(xh * EXP_INV_L);
  k = static_cast<int64_t>(kd);
  const double t  = std::fma(-kd, EXP_L0, xh);
  const double p1 = kd * EXP_L1;
  const double e1 = std::fma(kd, EXP_L1, -p1);
  double es, es2;
  const double s  = two_sum(t, -p1, es);
  const double s2 = two_sum(s, xl, es2);
  const double lo = (es + es2) - (std::fma(kd, EXP_L2, e1) - x2);
  rh = two_sum(s2, lo, rl);
}

inline void exp_reduce(const dd_real &a, double &rh, double &rl, int64_t &k) {
  exp_reduce3(a.x[0], a.x[1], 0.0, rh, rl, k);
}

/* Slow path: huge / tiny / non-finite arguments and subnormal results.
   The kernel itself is valid for |x| < 745.2 (|k| < 2^23); only the final
   scaling by 2^m needs ldexp here.                                       */
typedef dd_real (*exp_kernel_t)(const dd_real &, int64_t &);

dd_real exp_special(const dd_real &a, exp_kernel_t kernel) {
  const double xh = a.x[0];
  if (std::isnan(xh)) return dd_real::_nan;
  if (xh >= 709.782712893384) return dd_real::_inf;
  if (xh <= -745.2) return 0.0;
  int64_t m;
  dd_real y = kernel(a, m);
  const int e = static_cast<int>(m);
  return dd_real(std::ldexp(y.x[0], e), std::ldexp(y.x[1], e));
}

/* ---------------------------------------------------------------------- */
/* exp(r) - 1 = q = r + r^2 (1/2 + r H(r)): mixed-precision Horner        */
/* ---------------------------------------------------------------------- */
template <int DEG>
inline void expm1_poly_mixed(double rh, double rl, double &qh, double &ql) {
  /* G = c4 + r (c5 + r (c6 [+ r c7])): plain double Horner.  Its absolute
     error ~2^-58 enters exp(r) multiplied by r^4 ~ 2^-54.                */
  /* The error budget is relative to r (not to exp(r) ~ 1), so that the same
     kernel serves expm1:  |q - expm1(r)| <~ 2^-120 max(|r|, 2^-13).
     G2 = c5 + r (c6 [+ r c7]) : plain double
     G  = c4 + r G2            : 1.5-word (c4 double-double, FastTwoSum)
     H  = c3 + r G             : double-double, sesqui-safe (|r G| <= 2^-18 |c3|) */
  const double (*CD)[2] = (DEG == 7) ? EXP_P7_DD : EXP_P6_DD;
  const double G2 = (DEG == 7)
      ? std::fma(std::fma(EXP_P7_C7, rh, EXP_P7_C6), rh, EXP_P7_C5)
      : std::fma(EXP_P6_C6, rh, EXP_P6_C5);
  double Gl;
  const double Gh = fast_two_sum(CD[1][0], rh * G2, Gl);
  Gl += CD[1][1];

  const double sG  = rh * Gh;
  const double sGe = std::fma(rh, Gh, -sG);
  double Hl;
  const double Hh = fast_two_sum(CD[0][0], sG, Hl);
  Hl += (sGe + std::fma(rh, Gl, rl * Gh)) + CD[0][1];

  /* P2 = 1/2 + r H.  Again |r H| <= 2^-16 * 1/2: FastTwoSum. */
  const double p   = rh * Hh;
  const double pe  = std::fma(rh, Hh, -p);
  const double pcr = std::fma(rh, Hl, rl * Hh);
  double P2l;
  const double P2h = fast_two_sum(0.5, p, P2l);
  P2l += pe + pcr;

  /* q = r + r^2 P2.  |r^2 P2| <= |r|/2 * |r|, so r dominates: FastTwoSum. */
  const double r2h = rh * rh;
  double r2l = std::fma(rh, rh, -r2h);
  r2l = std::fma(2.0 * rh, rl, r2l);
  const double b   = r2h * P2h;
  const double be  = std::fma(r2h, P2h, -b);
  const double bcr = std::fma(r2h, P2l, r2l * P2h);
  qh = fast_two_sum(rh, b, ql);
  ql += rl + (be + bcr);
}

/* ---------------------------------------------------------------------- */
/* Variant B kernel: mixed-precision Horner, E = T + T q, T = T1 T0       */
/* ---------------------------------------------------------------------- */
template <int DEG>
inline dd_real exp_kernel_mixed(const dd_real &a, int64_t &m) {
  double rh, rl;
  int64_t k;
  exp_reduce(a, rh, rl, k);
  double qh, ql;
  expm1_poly_mixed<DEG>(rh, rl, qh, ql);

  /* ---- reconstruction: T = T1[j] T0[i],  E = T + T q ------------------ */
  const int64_t i = k & 63;
  const int64_t j = (k >> 6) & 63;
  m = k >> 12;
  const double *t0 = EXP_T0[i];
  const double *t1 = EXP_T1[j];
  const double Th = t1[0] * t0[0];
  double Tl = std::fma(t1[0], t0[0], -Th);
  Tl = std::fma(t1[0], t0[1], std::fma(t1[1], t0[0], Tl + t1[1] * t0[1]));

  /* |T q| <= 2^-13 |T|: T dominates, FastTwoSum. */
  const double M   = Th * qh;
  const double Me  = std::fma(Th, qh, -M);
  const double Mcr = std::fma(Th, ql, Tl * qh);
  double El;
  double Eh = fast_two_sum(Th, M, El);
  El += Tl + (Me + Mcr);
  Eh = fast_two_sum(Eh, El, El);
  return dd_real(Eh, El);
}

/* ---------------------------------------------------------------------- */
/* Variant C kernel: as B, with an accurate reconstruction                */
/*   exp(x) = 2^m T1[j] (1 + d_i) (1 + q) = 2^m (T1 + T1 w),              */
/*   w = d_i + q (1 + d_i),  d_i = 2^(i/4096) - 1,  |w| < 0.011.          */
/* Errors made in w are scaled by |w| relative to the result; T1 is a     */
/* triple-double and the low word is formed with a single final rounding. */
/* ---------------------------------------------------------------------- */
template <int DEG>
inline dd_real exp_kernel_acc_r(double rh, double rl, int64_t k, int64_t &m) {
  double qh, ql;
  expm1_poly_mixed<DEG>(rh, rl, qh, ql);

  const int64_t i = k & 63;
  const int64_t j = (k >> 6) & 63;
  m = k >> 12;
  const double *d  = EXP_T0D[i];
  const double *t1 = EXP_T1X[j];

  /* w = d + q (1 + d) = (d + q) + q d.  |q d| <= 2^-20: plain two_prod. */
  const double qd  = qh * d[0];
  const double qde = std::fma(qh, d[0], -qd);
  double e1, e2;
  const double s1 = two_sum(d[0], qh, e1);     /* either may dominate */
  const double wh = fast_two_sum(s1, qd, e2);  /* |qd| <= 2^-6.5 |s1| unless s1 tiny */
  const double wl = (e1 + e2) + (d[1] + (ql + (qde + std::fma(ql, d[0], qh * d[1]))));

  /* E = T1 + T1 w,  |T1 w| < 0.011 |T1|: FastTwoSum. */
  const double N   = t1[0] * wh;
  const double Ne  = std::fma(t1[0], wh, -N);
  const double Ncr = std::fma(t1[0], wl, t1[1] * wh);
  double t;
  const double Eh0 = fast_two_sum(t1[0], N, t);
  double ue;
  const double u = two_sum(t, t1[1], ue);      /* low word: one final rounding */
  double El = u + (ue + ((Ne + Ncr) + t1[2]));
  const double Eh = fast_two_sum(Eh0, El, El);
  return dd_real(Eh, El);
}

template <int DEG>
inline dd_real exp_kernel_acc(const dd_real &a, int64_t &m) {
  double rh, rl;
  int64_t k;
  exp_reduce(a, rh, rl, k);
  return exp_kernel_acc_r<DEG>(rh, rl, k, m);
}

/* ---------------------------------------------------------------------- */
/* Variant A kernel: all-double-double Horner with dw_fma (report 11.2)   */
/* ---------------------------------------------------------------------- */
inline dd_real exp_kernel_horner(const dd_real &a, int64_t &m) {
  double rh, rl;
  int64_t k;
  exp_reduce(a, rh, rl, k);
  const dd_real r(rh, rl);

  /* p = 1 + r (1 + r (1/2 + r (c3 + r (c4 + r (c5 + r c6))))) */
  dd_real p(EXP_P6_DD[3][0], EXP_P6_DD[3][1]);
  p = dw_fma(r, p, dd_real(EXP_P6_DD[2][0], EXP_P6_DD[2][1]));
  p = dw_fma(r, p, dd_real(EXP_P6_DD[1][0], EXP_P6_DD[1][1]));
  p = dw_fma(r, p, dd_real(EXP_P6_DD[0][0], EXP_P6_DD[0][1]));
  p = dw_fma(r, p, dd_real(0.5));
  p = dw_fma(r, p, dd_real(1.0));
  p = dw_fma(r, p, dd_real(1.0));

  const int64_t i = k & 63;
  const int64_t j = (k >> 6) & 63;
  m = k >> 12;
  p *= dd_real(EXP_T0[i][0], EXP_T0[i][1]);
  p *= dd_real(EXP_T1[j][0], EXP_T1[j][1]);
  return p;
}

dd_real kernel_mixed7(const dd_real &a, int64_t &m) { return exp_kernel_mixed<7>(a, m); }
dd_real kernel_mixed6(const dd_real &a, int64_t &m) { return exp_kernel_mixed<6>(a, m); }
dd_real kernel_horner(const dd_real &a, int64_t &m) { return exp_kernel_horner(a, m); }
dd_real kernel_acc7(const dd_real &a, int64_t &m) { return exp_kernel_acc<7>(a, m); }

inline dd_real scale(const dd_real &y, int64_t m) {
  const double sc = pow2i(m);
  return dd_real(y.x[0] * sc, y.x[1] * sc);
}

} // namespace

dd_real dd_core_exp(const dd_real &a) {
  if (!(std::abs(a.x[0]) < EXP_FAST_MAX))
    return exp_special(a, kernel_mixed7);
  int64_t m;
  dd_real y = exp_kernel_mixed<7>(a, m);
  return scale(y, m);
}

dd_real dd_core_exp6(const dd_real &a) {
  if (!(std::abs(a.x[0]) < EXP_FAST_MAX))
    return exp_special(a, kernel_mixed6);
  int64_t m;
  dd_real y = exp_kernel_mixed<6>(a, m);
  return scale(y, m);
}

dd_real dd_core_exp_horner(const dd_real &a) {
  if (!(std::abs(a.x[0]) < EXP_FAST_MAX))
    return exp_special(a, kernel_horner);
  int64_t m;
  dd_real y = exp_kernel_horner(a, m);
  return scale(y, m);
}

dd_real dd_core_exp_acc(const dd_real &a) {
  if (!(std::abs(a.x[0]) < EXP_FAST_MAX))
    return exp_special(a, kernel_acc7);
  int64_t m;
  dd_real y = exp_kernel_acc<7>(a, m);
  return scale(y, m);
}

/* ======================================================================= */
/* triple-input exp for pow():  exp(x0 + x1 + x2),  |x2| <= ulp(x1)       */
/* ======================================================================= */
dd_real ddc_exp3(double x0, double x1, double x2) {
  if (!(std::abs(x0) < EXP_FAST_MAX)) {
    if (std::isnan(x0)) return dd_real::_nan;
    if (x0 >= 709.782712893384) return dd_real::_inf;
    if (x0 <= -745.2) return 0.0;
  }
  double rh, rl;
  int64_t k, m;
  exp_reduce3(x0, x1, x2, rh, rl, k);
  dd_real y = exp_kernel_acc_r<7>(rh, rl, k, m);
  if (m >= -1022 && m <= 1023) return scale(y, m);
  const int e = static_cast<int>(m);
  return dd_real(std::ldexp(y.x[0], e), std::ldexp(y.x[1], e));
}

/* ======================================================================= */
/* expm1                                                                   */
/* ======================================================================= */
dd_real dd_core_expm1(const dd_real &a) {
  const double xh = a.x[0];
  if (!(std::abs(xh) < 1.0)) {                          /* |x| >= 1 */
    if (std::isnan(xh)) return dd_real::_nan;
    if (xh < -38.0) {                                   /* e^x < 2^-54 */
      const double e = std::exp(xh);
      return dd_real(-1.0, std::fma(e, a.x[1], e));     /* e^xh (1 + xl) */
    }
    const dd_real E = dd_core_exp_acc(a);
    if (!std::isfinite(E.x[0])) return E;
    double e;
    const double s = two_sum(E.x[0], -1.0, e);
    double l = e + E.x[1];
    const double h = fast_two_sum(s, l, l);
    return dd_real(h, l);
  }

  /* |x| < 1:  k = 64 j + i, i in [-32, 31], j in [-93, 93], no 2^m.
     expm1(x) = D1_j + T1_j w,  w = d_i + q (1 + d_i),  q = expm1(r),
     D1_j = 2^(j/64) - 1 and T1_j = 2^(j/64) tabulated in triple-double.
     |d_i| >= 2|q| (i != 0) and |D1_j| > |T1_j w| (j != 0): no cancellation,
     unlike exp(x) - 1 whose error is amplified by e^x/(e^x - 1) <= 3.4.   */
  double rh, rl;
  int64_t k;
  exp_reduce(a, rh, rl, k);
  double qh, ql;
  expm1_poly_mixed<7>(rh, rl, qh, ql);
  const int64_t i = ((k + 32) & 63) - 32;
  const int64_t j = (k - i) >> 6;
  const double *d = EM_D0[i + 32];
  const double *T = EM_T1[j + 96];          /* T[0..2] = 2^(j/64), T[3..5] = 2^(j/64) - 1 */

  double qde, e1, e2;
  const double qd = ddc::two_prod(qh, d[0], qde);
  const double s1 = two_sum(d[0], qh, e1);
  const double wh = fast_two_sum(s1, qd, e2);
  const double wl = ((e1 + e2) + d[1]) + ((ql + (qde + std::fma(ql, d[0], qh * d[1]))) + d[2]);

  double Ne, t, ue;
  const double N  = ddc::two_prod(T[0], wh, Ne);
  const double Nc = std::fma(T[0], wl, T[1] * wh);
  const double h  = fast_two_sum(T[3], N, t);
  const double u  = two_sum(t, T[4], ue);
  double El = u + ((Ne + Nc) + (ue + (T[5] + T[2] * wh)));
  const double Eh = fast_two_sum(h, El, El);
  return dd_real(Eh, El);
}

/* ======================================================================= */
/* sinh / cosh / tanh / sincosh                                            */
/* ======================================================================= */
namespace {

const ddc::RotCoef HY_K = {
  {HY_S3_H, HY_S3_L}, {HY_S5_H, HY_S5_L}, {HY_S7_H, HY_S7_L}, HY_S9, HY_S11,
  0.5, {HY_C4_H, HY_C4_L}, {HY_C6_H, HY_C6_L}, HY_C8, HY_C10
};

/* 0 <= x <= 1:  x = k/128 + r,  |r| <= 1/256 */
inline void hy_small(double xh, double xl, ddc::RotPoly &o, const double *&T) {
  const double kd = std::rint(xh * 128.0);
  const double t = xh - kd * (1.0 / 128.0);            /* exact */
  double rl;
  const double rh = two_sum(t, xl, rl);
  ddc::rot_poly(rh, rl, HY_K, o);
  T = HY_TAB[static_cast<int>(kd)];
}
/* sinh = SH cosh r + CH sinh r;  cosh = CH cosh r + SH sinh r */
inline dd_real hy_sinh_small(const ddc::RotPoly &o, const double *T) {
  return ddc::rot_recon(T[0], T[1], T[2], T[3], T[4], o);
}
inline dd_real hy_cosh_small(const ddc::RotPoly &o, const double *T) {
  return ddc::rot_recon(T[3], T[4], T[5], T[0], T[1], o);
}

inline dd_real neg_if(const dd_real &y, bool neg) {
  return neg ? dd_real(-y.x[0], -y.x[1]) : y;
}

/* e^|x| 2^s for |x| >= 1 (s = 0 or -1), correct overflow handling */
inline dd_real exp_scaled(const dd_real &ax, int s) {
  int64_t m;
  dd_real y = exp_kernel_acc<7>(ax, m);
  m += s;
  if (m <= 1023) return scale(y, m);
  const int e = static_cast<int>(m);
  return dd_real(std::ldexp(y.x[0], e), std::ldexp(y.x[1], e));
}

/* (E +- 1/E) / 2 for 1 < |x| <= 40 */
inline void hy_pair(const dd_real &ax, dd_real *sh, dd_real *ch) {
  const dd_real E = dd_core_exp_acc(ax);
  const dd_real iE = ddc::dd_div(1.0, 0.0, E.x[0], E.x[1]);
  double e, l;
  if (sh) {
    const double s = two_sum(E.x[0], -iE.x[0], e);
    l = e + (E.x[1] - iE.x[1]);
    const double h = fast_two_sum(s, l, l);
    *sh = dd_real(0.5 * h, 0.5 * l);
  }
  if (ch) {
    const double s = fast_two_sum(E.x[0], iE.x[0], e);
    l = e + (E.x[1] + iE.x[1]);
    const double h = fast_two_sum(s, l, l);
    *ch = dd_real(0.5 * h, 0.5 * l);
  }
}

} // namespace

dd_real dd_core_sinh(const dd_real &a) {
  if (std::abs(a.x[0]) < 0x1p-8)           /* odd series, no table */
    return ddc::odd_series<4>(a.x[0], a.x[1], TY_SINH_DD, TY_SINH_TAIL);
  const bool neg = a.x[0] < 0.0;
  const dd_real ax = neg ? -a : a;
  if (ax.x[0] <= 1.0) {
    ddc::RotPoly o;
    const double *T;
    hy_small(ax.x[0], ax.x[1], o, T);
    return neg_if(hy_sinh_small(o, T), neg);
  }
  if (!(ax.x[0] <= 40.0)) {
    if (std::isnan(ax.x[0])) return dd_real::_nan;
    if (ax.x[0] > 711.0) return neg_if(dd_real::_inf, neg);
    return neg_if(exp_scaled(ax, -1), neg);
  }
  dd_real s;
  hy_pair(ax, &s, nullptr);
  return neg_if(s, neg);
}

dd_real dd_core_cosh(const dd_real &a) {
  const dd_real ax = (a.x[0] < 0.0) ? -a : a;
  if (ax.x[0] <= 1.0) {
    ddc::RotPoly o;
    const double *T;
    hy_small(ax.x[0], ax.x[1], o, T);
    return hy_cosh_small(o, T);
  }
  if (!(ax.x[0] <= 40.0)) {
    if (std::isnan(ax.x[0])) return dd_real::_nan;
    if (ax.x[0] > 711.0) return dd_real::_inf;
    return exp_scaled(ax, -1);
  }
  dd_real c;
  hy_pair(ax, nullptr, &c);
  return c;
}

dd_real dd_core_tanh(const dd_real &a) {
  if (std::abs(a.x[0]) < 0x1p-8)           /* odd series, no division */
    return ddc::odd_series<4>(a.x[0], a.x[1], TY_TANH_DD, TY_TANH_TAIL);
  const bool neg = a.x[0] < 0.0;
  const dd_real ax = neg ? -a : a;
  if (ax.x[0] <= 1.0) {
    ddc::RotPoly o;
    const double *T;
    hy_small(ax.x[0], ax.x[1], o, T);
    return neg_if(ddc::dd_div(hy_sinh_small(o, T), hy_cosh_small(o, T)), neg);
  }
  if (!(ax.x[0] <= 40.0)) {
    if (std::isnan(ax.x[0])) return dd_real::_nan;
    return neg_if(dd_real(1.0), neg);                   /* 1 - tanh < 2^-114 */
  }
  /* tanh = 1 - 2 / (e^{2x} + 1),  2/(e^{2x}+1) <= 0.24 */
  const dd_real E2 = dd_core_exp_acc(dd_real(2.0 * ax.x[0], 2.0 * ax.x[1]));
  double e;
  const double dh0 = fast_two_sum(E2.x[0], 1.0, e);
  double dl = e + E2.x[1];
  const double dh = fast_two_sum(dh0, dl, dl);
  const dd_real t = ddc::dd_div(2.0, 0.0, dh, dl);
  const double s = fast_two_sum(1.0, -t.x[0], e);
  double l = e - t.x[1];
  const double h = fast_two_sum(s, l, l);
  return neg_if(dd_real(h, l), neg);
}

void dd_core_sincosh(const dd_real &a, dd_real &s, dd_real &c) {
  const bool neg = a.x[0] < 0.0;
  const dd_real ax = neg ? -a : a;
  if (ax.x[0] <= 1.0) {
    ddc::RotPoly o;
    const double *T;
    hy_small(ax.x[0], ax.x[1], o, T);
    s = neg_if(hy_sinh_small(o, T), neg);
    c = hy_cosh_small(o, T);
    return;
  }
  if (!(ax.x[0] <= 40.0)) {
    s = neg_if(dd_core_sinh(ax), neg);
    c = dd_core_cosh(ax);
    return;
  }
  hy_pair(ax, &s, &c);
  s = neg_if(s, neg);
}

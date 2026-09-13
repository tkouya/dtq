/*
 * dd_core_rot.h -- polynomial kernel and "rotation" reconstruction shared by
 *                  sin/cos (circular) and sinh/cosh (hyperbolic).
 *
 *   f(a + r) = A g(r) + B h(r),  g = cos / cosh,  h = sin / sinh
 *            = A + B r + (A (g(r) - 1) + B r w),   h(r) = r (1 + w)
 *
 * Preconditions of the reconstruction: A == 0 or |A| >= |B r|, and
 * |A + B r| >> |A (g - 1) + B r w|.
 */
#ifndef DD_CORE_ROT_H
#define DD_CORE_ROT_H

#include "dd_core_eft.h"
#include <qd/dd_real.h>

namespace ddc {

/* odd part:  h(r) = r + r z (s3 + z (s5 + z (s7 + z (s9 + z s11))))
   even part: g(r) = 1 + z (c2 + z (c4 + z (c6 + z (c8 + z c10))))
   s3, s5, s7, c4, c6 double-double; the rest double; c2 = +-1/2 exact. */
struct RotCoef {
  double s3[2], s5[2], s7[2], s9, s11;
  double c2, c4[2], c6[2], c8, c10;
};

/* h(r) = r + rw,  g(r) = 1 + c */
struct RotPoly { double rh, rl, rwh, rwl, ch, cl; };

/* Precision layout (|r| <= 2^-7.3, z = r^2 <= 2^-14.6):
     s9 + z s11, c8 + z c10          : plain double
     s7 + z (.), c6 + z (.)          : 1.5-word (FastTwoSum of the leading words)
     s5, s3, c4, c2 stages            : sesqui-safe double-double FMA (sfma)
   The addend of every FastTwoSum dominates the product by >= 2^14.      */
inline void rot_poly(double rh, double rl, const RotCoef &K, RotPoly &o) {
  double zl;
  const double zh = two_prod(rh, rh, zl);
  zl = std::fma(2.0 * rh, rl, zl);

  const double G2 = std::fma(K.s11, zh, K.s9);
  double Gl;
  const double Gh = fast_two_sum(K.s7[0], zh * G2, Gl);
  Gl += K.s7[1];
  double Ul;
  const double Uh = sfma(zh, zl, Gh, Gl, K.s5[0], K.s5[1], Ul);
  double Sl;
  const double Sh = sfma(zh, zl, Uh, Ul, K.s3[0], K.s3[1], Sl);
  double wl;
  const double wh = dd_mul(zh, zl, Sh, Sl, wl);
  o.rwh = dd_mul(rh, rl, wh, wl, o.rwl);

  const double V2 = std::fma(K.c10, zh, K.c8);
  double Vl;
  const double Vh = fast_two_sum(K.c6[0], zh * V2, Vl);
  Vl += K.c6[1];
  double Wl;
  const double Wh = sfma(zh, zl, Vh, Vl, K.c4[0], K.c4[1], Wl);
  double Yl;
  const double Yh = sfma(zh, zl, Wh, Wl, K.c2, 0.0, Yl);
  o.ch = dd_mul(zh, zl, Yh, Yl, o.cl);
  o.rh = rh;
  o.rl = rl;
}

/* R = A g(r) + B h(r) with A = (Ah, Al, All), B = (Bh, Bl). */
inline dd_real rot_recon(double Ah, double Al, double All, double Bh, double Bl,
                         const RotPoly &o) {
  /* P = B r */
  double Pe;
  const double Ph = two_prod(Bh, o.rh, Pe);
  const double Pc = std::fma(Bh, o.rl, Bl * o.rh);
  /* Q = A (g - 1) + B r w */
  double q1e, q2e, Qe;
  const double q1 = two_prod(Ah, o.ch, q1e);
  const double q1c = std::fma(Ah, o.cl, Al * o.ch);
  const double q2 = two_prod(Bh, o.rwh, q2e);
  const double q2c = std::fma(Bh, o.rwl, Bl * o.rwh);
  const double Qh = two_sum(q1, q2, Qe);

  /* A + P + Q; the O(u)-relative low parts (t1, Al, t2, Pl) are combined
     with TwoSum so that the low word sees essentially one final rounding. */
  const double Pl = Pe + Pc;
  double t1, t2, ue, ve, we;
  const double h1 = fast_two_sum(Ah, Ph, t1);
  const double h2 = fast_two_sum(h1, Qh, t2);
  const double small = ((Qe + q1e) + (q1c + q2e)) + (q2c + All);
  const double u = two_sum(t1, Al, ue);
  const double v = two_sum(t2, Pl, ve);
  const double w = two_sum(u, v, we);
  double El = w + (((ue + ve) + we) + small);
  const double Eh = fast_two_sum(h2, El, El);
  return dd_real(Eh, El);
}

/* Odd power series  f(x) = x + x z P(z),  z = x^2 <= 2^-16  (|x| <= 2^-8):
   P = p1 + z (p2 + z (p3 + z (t0 + z (t1 + ... ))))
   p1, p2 sesqui-safe double-double stages, p3 1.5-word, the tail t_i double.
   pdd = {p1h, p1l, p2h, p2l, p3h, p3l}.                                   */
template <int NT>
inline dd_real odd_series(double xh, double xl, const double *pdd, const double *tail) {
  double zl;
  const double zh = two_prod(xh, xh, zl);
  zl = std::fma(2.0 * xh, xl, zl);
  double G2 = tail[NT - 1];
  for (int i = NT - 2; i >= 0; i--) G2 = std::fma(G2, zh, tail[i]);
  double Gl, Ul, Pl, wl, xwl, l;
  const double Gh = fast_two_sum(pdd[4], zh * G2, Gl);
  Gl += pdd[5];
  const double Uh = sfma(zh, zl, Gh, Gl, pdd[2], pdd[3], Ul);
  const double Ph = sfma(zh, zl, Uh, Ul, pdd[0], pdd[1], Pl);
  const double wh = dd_mul(zh, zl, Ph, Pl, wl);
  const double xwh = dd_mul(xh, xl, wh, wl, xwl);
  const double h = fast_two_sum(xh, xwh, l);
  l += xl + xwl;
  const double hh = fast_two_sum(h, l, l);
  return dd_real(hh, l);
}

/* Accurate double-double division a / b (~0.5 u^2): the first remainder is
   kept exactly as a double-double, a third quotient digit is added, and a
   single hardware division is used (later digits use the reciprocal).    */
inline dd_real dd_div(double ah, double al, double bh, double bl) {
  const double inv = 1.0 / bh;
  const double q1 = ah * inv;
  double pe, e1, e2, e3, ple;
  const double p  = two_prod(q1, bh, pe);
  const double pl = two_prod(q1, bl, ple);
  double r = two_sum(ah - p, -pe, e1);         /* ah - p is exact */
  r = two_sum(r, al, e2);
  r = two_sum(r, -pl, e3);
  const double rl = ((e1 + e2) + e3) - ple;    /* r + rl = a - q1 b (+ O(u^3 a)) */
  const double q2 = r * inv;
  double p2e;
  const double p2 = two_prod(q2, bh, p2e);
  const double r2 = ((r - p2) - p2e) + std::fma(-q2, bl, rl);
  const double q3 = r2 * inv;
  double l;
  const double h = fast_two_sum(q1, q2, l);
  l += q3;
  const double hh = fast_two_sum(h, l, l);
  return dd_real(hh, l);
}
inline dd_real dd_div(const dd_real &a, const dd_real &b) {
  return dd_div(a.x[0], a.x[1], b.x[0], b.x[1]);
}

} // namespace ddc

#endif

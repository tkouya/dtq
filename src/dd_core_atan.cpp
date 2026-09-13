/*
 * dd_core_atan.cpp -- CORE-dtq double-double atan, atan2, asin, acos.
 *
 *   0 <= b <= a:  c = j/256, j = round(256 b/a),  t = (b - c a)/(a + c b)
 *                 atan(b/a) = atan(c) + atan(t),  |t| <= 2^-9
 *   atan2(y, x) = +-(H + s (atan(c) + atan t)),  H in {0, pi/2, pi}, s = +-1
 * The numerator b - c a is formed exactly (TwoProd + Sterbenz), so only one
 * double-double division is needed and there is no cancellation anywhere:
 * H >= 2 atan(c) when H != 0, and atan(c) >= 2|t| when c != 0.
 */
#include <cmath>
#include <cstdint>

#include "dd_core.h"
#include "dd_core_eft.h"
#include "dd_core_rot.h"
#include "dd_core_atan_tables.h"

using namespace ddc;

namespace {

/* atan(b / a) = atan(c_j) + t + tw  for 0 <= b <= a, a > 0 */
struct AtanParts { int j; double th, tl, twh, twl; };

inline AtanParts atan_core(double bh, double bl, double ah, double al) {
  AtanParts o;
  o.j = static_cast<int>(std::rint(256.0 * (bh / ah)));
  const double c = o.j * (1.0 / 256.0);
  /* num = b - c a (bh - c ah is exact: Sterbenz, or c = 0) */
  double pe, ne;
  const double p = two_prod(c, ah, pe);
  const double nh = two_sum(bh - p, (bl - pe) - c * al, ne);
  /* den = a + c b,  a >= c b */
  double qe, de;
  const double q = two_prod(c, bh, qe);
  const double dh = fast_two_sum(ah, q, de);
  const double dl = de + (al + (qe + c * bl));
  const dd_real t = dd_div(nh, ne, dh, dl);
  o.th = t.x[0];
  o.tl = t.x[1];

  /* atan t = t + t w,  w = z P(z),  z = t^2 <= 2^-18
     P = c3 + z (c5 + z (c7 + z (c9 + z (c11 + z c13)))) */
  double zl;
  const double zh = two_prod(o.th, o.th, zl);
  zl = std::fma(2.0 * o.th, o.tl, zl);
  const double G2 = std::fma(std::fma(AT_C13, zh, AT_C11), zh, AT_C9);
  double Gl, Ul, Pl, wl;
  const double Gh = fast_two_sum(AT_C7[0], zh * G2, Gl);
  Gl += AT_C7[1];
  const double Uh = sfma(zh, zl, Gh, Gl, AT_C5[0], AT_C5[1], Ul);
  const double Ph = sfma(zh, zl, Uh, Ul, AT_C3[0], AT_C3[1], Pl);
  const double wh = dd_mul(zh, zl, Ph, Pl, wl);
  o.twh = dd_mul(o.th, o.tl, wh, wl, o.twl);
  return o;
}

/* H + s (atan(c_j) + t + tw), H = hsel * pi/2 (hsel = 0, 1, 2) */
inline dd_real assemble(const AtanParts &o, int hsel, double s) {
  const double *A = AT_TAB[o.j];
  const double H0 = (hsel == 0) ? 0.0 : (hsel == 1) ? AT_PI2[0] : AT_PI[0];
  const double H1 = (hsel == 0) ? 0.0 : (hsel == 1) ? AT_PI2[1] : AT_PI[1];
  const double H2 = (hsel == 0) ? 0.0 : (hsel == 1) ? AT_PI2[2] : AT_PI[2];
  double r1, r2, r3, s1, s2, s3, s4, s5, s6;
  const double h1 = fast_two_sum(H0, s * A[0], r1);
  const double h2 = fast_two_sum(h1, s * o.th, r2);
  const double h3 = fast_two_sum(h2, s * o.twh, r3);
  double m = two_sum(r1, r2, s1);
  m = two_sum(m, r3, s2);
  m = two_sum(m, H1, s3);
  m = two_sum(m, s * A[1], s4);
  m = two_sum(m, s * o.tl, s5);
  m = two_sum(m, s * o.twl, s6);
  const double lo = ((s1 + s2) + (s3 + s4)) + ((s5 + s6) + (H2 + s * A[2]));
  double l;
  const double h = fast_two_sum(h3, m, l);
  l += lo;
  const double hh = fast_two_sum(h, l, l);
  return dd_real(hh, l);
}

inline dd_real neg_if(const dd_real &y, bool neg) {
  return neg ? dd_real(-y.x[0], -y.x[1]) : y;
}

/* atan2 for finite (y, x) not both zero */
inline dd_real atan2_finite(const dd_real &y, const dd_real &x) {
  const bool yneg = std::signbit(y.x[0]);
  const bool xneg = std::signbit(x.x[0]);
  const dd_real ay = yneg ? -y : y;
  const dd_real ax = xneg ? -x : x;
  const bool swap = (ay.x[0] > ax.x[0]) || (ay.x[0] == ax.x[0] && ay.x[1] > ax.x[1]);
  AtanParts o = swap ? atan_core(ax.x[0], ax.x[1], ay.x[0], ay.x[1])
                     : atan_core(ay.x[0], ay.x[1], ax.x[0], ax.x[1]);
  /* no swap, x >= 0:  a0 | swap, x >= 0: pi/2 - a0 | no swap, x < 0: pi - a0
     | swap, x < 0: pi/2 + a0 */
  const int hsel = swap ? 1 : (xneg ? 2 : 0);
  const double s = (swap != xneg) ? -1.0 : 1.0;
  return neg_if(assemble(o, hsel, s), yneg);
}

/* sqrt((1 - |x|)(1 + |x|)) for |x| <= 1, accurate near |x| = 1 */
inline dd_real sqrt_one_minus_sq(const dd_real &ax) {
  /* both factors and the product are renormalised: when |x| -> 1 the
     leading word of 1 - |x| can be 0 (or tiny w.r.t. the low word), and
     the square-root correction below is first order only.             */
  double e1, e2, d1l, pl;
  const double d10 = two_sum(1.0, -ax.x[0], e1);
  const double d1 = fast_two_sum(d10, e1 - ax.x[1], d1l);
  const double d2 = fast_two_sum(1.0, ax.x[0], e2);
  const double d2l = e2 + ax.x[1];
  const double ph0 = dd_mul(d1, d1l, d2, d2l, pl);
  const double ph = fast_two_sum(ph0, pl, pl);
  if (ph <= 0.0) return dd_real(0.0);
  const double s = std::sqrt(ph);
  double qe;
  const double q = two_prod(s, s, qe);
  const double r = ((ph - q) - qe) + pl;
  double l;
  const double h = fast_two_sum(s, r / (2.0 * s), l);
  return dd_real(h, l);
}

} // namespace

dd_real dd_core_atan2(const dd_real &y, const dd_real &x) {
  if (std::isnan(x.x[0]) || std::isnan(y.x[0])) return dd_real::_nan;
  if (x.x[0] == 0.0 && y.x[0] == 0.0) {
    /* MPFR / C99 semantics */
    const double r = std::signbit(x.x[0]) ? AT_PI[0] : 0.0;
    const double rl = std::signbit(x.x[0]) ? AT_PI[1] : 0.0;
    return std::signbit(y.x[0]) ? dd_real(-r, -rl) : dd_real(r, rl);
  }
  if (std::isinf(x.x[0]) || std::isinf(y.x[0])) {
    /* scale infinities down to +-1 / 0 and reuse the finite path */
    const double xs = std::isinf(x.x[0]) ? std::copysign(1.0, x.x[0]) : std::copysign(0.0, x.x[0]);
    const double ys = std::isinf(y.x[0]) ? std::copysign(1.0, y.x[0]) : std::copysign(0.0, y.x[0]);
    if (ys == 0.0) return std::signbit(ys) ? dd_real(-(xs < 0 ? AT_PI[0] : 0.0), -(xs < 0 ? AT_PI[1] : 0.0))
                                           : dd_real(xs < 0 ? AT_PI[0] : 0.0, xs < 0 ? AT_PI[1] : 0.0);
    return atan2_finite(dd_real(ys), dd_real(xs));
  }
  /* avoid overflow / underflow of the ratio and of c*a: scale both */
  const double mx = std::max(std::abs(x.x[0]), std::abs(y.x[0]));
  if (mx > 0x1p1000 || mx < 0x1p-900) {
    const int e = std::ilogb(mx);
    return atan2_finite(dd_real(std::ldexp(y.x[0], -e), std::ldexp(y.x[1], -e)),
                        dd_real(std::ldexp(x.x[0], -e), std::ldexp(x.x[1], -e)));
  }
  return atan2_finite(y, x);
}

dd_real dd_core_atan(const dd_real &a) {
  if (std::isnan(a.x[0])) return dd_real::_nan;
  const bool neg = std::signbit(a.x[0]);
  const dd_real ax = neg ? -a : a;
  if (ax.x[0] <= 1.0) {
    if (ax.x[0] == 0.0) return a;
    /* atan x = atan(c) + atan t,  t = (x - c)/(1 + c x) */
    const AtanParts o = atan_core(ax.x[0], ax.x[1], 1.0, 0.0);
    return neg_if(assemble(o, 0, 1.0), neg);
  }
  if (std::isinf(ax.x[0])) return neg_if(dd_real(AT_PI2[0], AT_PI2[1]), neg);
  if (ax.x[0] > 0x1p1000) {
    /* atan x = pi/2 - 1/x (+ O(x^-3)) */
    const dd_real ix = dd_div(1.0, 0.0, ax.x[0], ax.x[1]);
    double e;
    const double h = fast_two_sum(AT_PI2[0], -ix.x[0], e);
    return neg_if(dd_real(h, e + (AT_PI2[1] - ix.x[1])), neg);
  }
  /* atan x = pi/2 - atan(c) - atan t,  c ~ 1/x,  t = (1 - c x)/(x + c) */
  const AtanParts o = atan_core(1.0, 0.0, ax.x[0], ax.x[1]);
  return neg_if(assemble(o, 1, -1.0), neg);
}

dd_real dd_core_asin(const dd_real &a) {
  const bool neg = std::signbit(a.x[0]);
  const dd_real ax = neg ? -a : a;
  if (!(ax.x[0] <= 1.0)) return dd_real::_nan;
  if (ax.x[0] == 1.0 && ax.x[1] >= 0.0)
    return (ax.x[1] == 0.0) ? neg_if(dd_real(AT_PI2[0], AT_PI2[1]), neg) : dd_real::_nan;
  if (ax.x[0] == 0.0) return a;
  const dd_real c = sqrt_one_minus_sq(ax);            /* cos(asin x) > 0 */
  return neg_if(atan2_finite(ax, c), neg);
}

dd_real dd_core_acos(const dd_real &a) {
  const bool neg = std::signbit(a.x[0]);
  const dd_real ax = neg ? -a : a;
  if (!(ax.x[0] <= 1.0)) return dd_real::_nan;
  if (ax.x[0] == 1.0 && ax.x[1] >= 0.0)
    return (ax.x[1] == 0.0) ? (neg ? dd_real(AT_PI[0], AT_PI[1]) : dd_real(0.0)) : dd_real::_nan;
  const dd_real s = sqrt_one_minus_sq(ax);            /* sin(acos x) >= 0 */
  return atan2_finite(s, a);
}

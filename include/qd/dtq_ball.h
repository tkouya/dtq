/*
 * dtq_ball.h -- ball (midpoint-radius) types over the six dtq classes
 *               (0.0.5-dev, TEST USE ONLY; see dtq_ball_core.h for the guarantee status).
 *
 *   dtq::ball<qd_real> x(qd_real(1) / 3);     // radius 0
 *   dtq::ball<qd_real> y(m, r);               // |y - m| <= r
 *   z = x * y + x;  z.mid(), z.rad()           // the true result lies in [mid - rad, mid + rad]
 *
 * +, -, *, / and sqrt (and the unary minus) are provided; they use the machine-proved
 * addition (Accurate variant) and multiplication of dtq_proved.h and the proved division
 * and square root of dtq_divsqrt.h.
 */
#ifndef DTQ_BALL_H
#define DTQ_BALL_H

#include <qd/dd_real.h>
#include <qd/td_real.h>
#include <qd/qd_real.h>
#include <qd/ds_real.h>
#include <qd/ts_real.h>
#include <qd/qs_real.h>
#include <qd/dtq_ball_core.h>

namespace dtq {

template <class R> struct ball_traits;
template <> struct ball_traits<dd_real> { typedef double T; static const int K = 2; };
template <> struct ball_traits<td_real> { typedef double T; static const int K = 3; };
template <> struct ball_traits<qd_real> { typedef double T; static const int K = 4; };
template <> struct ball_traits<ds_real> { typedef float T; static const int K = 2; };
template <> struct ball_traits<ts_real> { typedef float T; static const int K = 3; };
template <> struct ball_traits<qs_real> { typedef float T; static const int K = 4; };

template <class R> class ball {
public:
  typedef typename ball_traits<R>::T T;
  static const int K = ball_traits<R>::K;
  R m; T r;
  ball() : m(0.0), r(0) {}
  ball(const R &mid, T rad = 0) : m(mid), r(rad) {}
  const R &mid() const { return m; }
  T rad() const { return r; }
  ball operator-() const { ball z(*this); for (int i = 0; i < K; i++) z.m.x[i] = -z.m.x[i]; return z; }
};

template <class R> ball<R> operator+(const ball<R> &x, const ball<R> &y) {
  ball<R> z; dtq_ball::ball_add<typename ball<R>::T, ball<R>::K>(x.m.x, x.r, y.m.x, y.r, z.m.x, z.r); return z; }
template <class R> ball<R> operator-(const ball<R> &x, const ball<R> &y) {
  ball<R> z; dtq_ball::ball_sub<typename ball<R>::T, ball<R>::K>(x.m.x, x.r, y.m.x, y.r, z.m.x, z.r); return z; }
template <class R> ball<R> operator*(const ball<R> &x, const ball<R> &y) {
  ball<R> z; dtq_ball::ball_mul<typename ball<R>::T, ball<R>::K>(x.m.x, x.r, y.m.x, y.r, z.m.x, z.r); return z; }
/* division and square root: the radius is +Inf if the divisor ball may contain 0, the sqrt
   ball may contain negative numbers, or a no-underflow hypothesis of the proofs may fail */
template <class R> ball<R> operator/(const ball<R> &x, const ball<R> &y) {
  ball<R> z; dtq_ball::ball_div<typename ball<R>::T, ball<R>::K>(x.m.x, x.r, y.m.x, y.r, z.m.x, z.r); return z; }
template <class R> ball<R> sqrt(const ball<R> &x) {
  ball<R> z; dtq_ball::ball_sqrt<typename ball<R>::T, ball<R>::K>(x.m.x, x.r, z.m.x, z.r); return z; }

} /* namespace dtq */

#endif /* DTQ_BALL_H */

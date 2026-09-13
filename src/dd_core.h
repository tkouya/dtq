/*
 * dd_core.h -- CORE-MATH-style double-double elementary function prototypes
 *              built on top of dtq-0.0.3 (dd_real).
 */
#ifndef DD_CORE_H
#define DD_CORE_H

#include <qd/dd_real.h>

/* Variant A: 2-level table reduction (2^(j/64) * 2^(i/4096)),
   degree-6 minimax polynomial evaluated by an all-double-double Horner
   scheme (6 x dw_fma), reconstruction by two dd_real multiplications. */
dd_real dd_core_exp_horner(const dd_real &a);

/* Variant B: same reduction, mixed-precision Horner (high-order stages in
   double, only the leading stages in double-double, sesqui-safe FastTwoSum
   where the addend statically dominates) and reconstruction T + T*q. */
dd_real dd_core_exp(const dd_real &a);
dd_real dd_core_exp6(const dd_real &a);   /* variant B with degree 6 */

/* Variant C: variant B (degree 7) with an accurate reconstruction
   2^m (T1 + T1 w), w = d_i + q (1 + d_i), T1 triple-double. */
dd_real dd_core_exp_acc(const dd_real &a);

/* sin / cos: 128-entry triple-double table of sin/cos(j pi/256) (4 quadrants
   by symmetry), 4-part Cody-Waite reduction with exact k*P_i, Taylor kernels
   with sesqui-safe double-double stages, accurate reconstruction. */
dd_real dd_core_sin(const dd_real &a);
dd_real dd_core_cos(const dd_real &a);
void dd_core_sincos(const dd_real &a, dd_real &s, dd_real &c);
dd_real dd_core_tan(const dd_real &a);

/* expm1: signed 2-level table decomposition for |x| < log2/2 (no cancellation),
   exp(x) - 1 otherwise. */
dd_real dd_core_expm1(const dd_real &a);

/* sinh / cosh / tanh: sinh/cosh(k/128) table + addition formula for |x| <= 1
   (same rotation kernel as sin/cos), exp and reciprocal for |x| > 1. */
dd_real dd_core_sinh(const dd_real &a);
dd_real dd_core_cosh(const dd_real &a);
dd_real dd_core_tanh(const dd_real &a);
void dd_core_sincosh(const dd_real &a, dd_real &s, dd_real &c);

/* log family: 2-level reciprocal table reduction (128 + 259 entries, exact
   FMA residuals), degree-8 log1p kernel, TwoSum-cascade reconstruction;
   pow uses a triple-word log and product feeding a triple-input exp. */
dd_real dd_core_log(const dd_real &a);
dd_real dd_core_log10(const dd_real &a);
dd_real dd_core_log1p(const dd_real &a);
dd_real dd_core_pow(const dd_real &a, const dd_real &b);
dd_real dd_core_asinh(const dd_real &a);
dd_real dd_core_acosh(const dd_real &a);
dd_real dd_core_atanh(const dd_real &a);
dd_real dd_core_sqrt(const dd_real &a);   /* s + (a - s^2)/(2s), for reference */

/* inverse trigonometric: atan(j/256) table (257 entries, triple-double),
   t = (b - c a)/(a + c b) with an exact numerator and one accurate DD
   division, degree-13 odd kernel, quadrant folding H + s (atan c + atan t). */
dd_real dd_core_atan(const dd_real &a);
dd_real dd_core_atan2(const dd_real &y, const dd_real &x);
dd_real dd_core_asin(const dd_real &a);
dd_real dd_core_acos(const dd_real &a);

/* three-word inputs x0 + x1 + x2 (float-based classes on CPUs) */
dd_real ddc_sin3(double x0, double x1, double x2);
dd_real ddc_cos3(double x0, double x1, double x2);
dd_real ddc_tan3(double x0, double x1, double x2);
dd_real ddc_log3(double a0, double a1, double a2);
dd_real ddc_log10_3(double a0, double a1, double a2);
dd_real ddc_pow3(double a0, double a1, double a2, double b0, double b1, double b2);

/* internal: exp(x0 + x1 + x2) for a triple-word argument (used by pow) */
dd_real ddc_exp3(double x0, double x1, double x2);

#endif

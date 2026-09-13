/*
 * src/elem_dd.cpp
 *
 * dd_real elementary functions (dtq 0.0.4): table-based argument
 * reduction, triple-double tables, mixed-precision Horner with statically
 * sized double-double steps, and accurate reconstruction (the dd_core_*
 * kernels in dd_core_*.cpp).  Maximum errors measured against MPFR are
 * below 5 u^2 (u^2 = 2^-106) on all tested domains, and the functions are
 * 1.8-12.8x faster than the 0.0.3 ones (see docs/ and the NEWS file).
 *
 * The 0.0.3 implementations are kept in dd_real.cpp and are used instead
 * when the library is configured with --enable-legacy-elementary
 * (DTQ_LEGACY_ELEMENTARY).  log1p is new in 0.0.4 and always provided.
 *
 * Created for the dtq package extension (2026).
 */
#include "config.h"
#include <qd/dd_real.h>
#include "dd_core.h"

#ifndef DTQ_LEGACY_ELEMENTARY

dd_real exp(const dd_real &a)   { return dd_core_exp_acc(a); }
dd_real expm1(const dd_real &a) { return dd_core_expm1(a); }
dd_real log(const dd_real &a)   { return dd_core_log(a); }
dd_real log10(const dd_real &a) { return dd_core_log10(a); }

dd_real sin(const dd_real &a) { return dd_core_sin(a); }
dd_real cos(const dd_real &a) { return dd_core_cos(a); }
dd_real tan(const dd_real &a) { return dd_core_tan(a); }
void sincos(const dd_real &a, dd_real &sin_a, dd_real &cos_a) { dd_core_sincos(a, sin_a, cos_a); }

dd_real asin(const dd_real &a) { return dd_core_asin(a); }
dd_real acos(const dd_real &a) { return dd_core_acos(a); }
dd_real atan(const dd_real &a) { return dd_core_atan(a); }
dd_real atan2(const dd_real &y, const dd_real &x) { return dd_core_atan2(y, x); }

dd_real sinh(const dd_real &a) { return dd_core_sinh(a); }
dd_real cosh(const dd_real &a) { return dd_core_cosh(a); }
dd_real tanh(const dd_real &a) { return dd_core_tanh(a); }
void sincosh(const dd_real &a, dd_real &sinh_a, dd_real &cosh_a) { dd_core_sincosh(a, sinh_a, cosh_a); }

dd_real asinh(const dd_real &a) { return dd_core_asinh(a); }
dd_real acosh(const dd_real &a) { return dd_core_acosh(a); }
dd_real atanh(const dd_real &a) { return dd_core_atanh(a); }

dd_real pow(const dd_real &a, const dd_real &b) { return dd_core_pow(a, b); }

#endif /* DTQ_LEGACY_ELEMENTARY */

/* new in 0.0.4 (the kernels are portable C++, so also in legacy builds) */
dd_real log1p(const dd_real &a) { return dd_core_log1p(a); }

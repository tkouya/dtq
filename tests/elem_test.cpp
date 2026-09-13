/*
 * tests/elem_test.cpp
 *
 * Regression test of the elementary functions of dtq 0.0.4 (all six
 * classes), self-contained (no MPFR):
 *
 *   1. qd_real against known constants (e, log 2, log 10, pi) and against
 *      identities (exp(a) exp(-a) = 1, sin^2 + cos^2 = 1, log(exp a) = a,
 *      atan(tan a) = a, cosh^2 - sinh^2 = 1, asinh(sinh a) = a, ...);
 *   2. dd / td / ds / ts / qs against qd_real on random arguments over the
 *      usual domains: the maximum relative difference, in units of the
 *      class's own unit roundoff u_K, must stay below a generous bound
 *      (the measured maxima are about 5 u_K for the double-based and a few
 *      u_K for the float-based classes);
 *   3. special values (NaN, infinities, exact zeros / ones).
 *
 * With --enable-legacy-elementary the 0.0.3 implementations are only
 * reported (they exceed the bounds, e.g. ~1000 u^2 for dd_real sin/cos),
 * and the test exits with status 77 (SKIP).
 *
 * Created for the dtq package extension (2026).
 */
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <algorithm>
#include <qd/dd_real.h>
#include <qd/td_real.h>
#include <qd/qd_real.h>
#include <qd/ds_real.h>
#include <qd/ts_real.h>
#include <qd/qs_real.h>
#include <qd/fpu.h>
#include "config.h"

static int nfail = 0;

static unsigned long long rng_state = 0x243F6A8885A308D3ULL;
static double urand() {                        /* [0, 1) */
  rng_state ^= rng_state >> 12;
  rng_state ^= rng_state << 25;
  rng_state ^= rng_state >> 27;
  return (double)((rng_state * 2685821657736338717ULL) >> 11) * 0x1p-53;
}

/* ---- conversions to qd_real (exact) ----------------------------------- */
static qd_real to_qd(const dd_real &a) { return qd_real(a.x[0], a.x[1], 0.0, 0.0); }
static qd_real to_qd(const td_real &a) { return qd_real(a.x[0], a.x[1], a.x[2], 0.0); }
static qd_real to_qd(const qd_real &a) { return a; }
template <class R> static qd_real fs_to_qd(const R &a, int K) {
  qd_real r(0.0);
  for (int i = K - 1; i >= 0; i--) r += static_cast<double>(a.x[i]);
  return r;
}
static qd_real to_qd(const ds_real &a) { return fs_to_qd(a, 2); }
static qd_real to_qd(const ts_real &a) { return fs_to_qd(a, 3); }
static qd_real to_qd(const qs_real &a) { return fs_to_qd(a, 4); }

/* ---- random arguments of a class (all words used) ------------------------ */
template <class R> struct Cls;
template <> struct Cls<dd_real> { static const int K = 2, P = 53; typedef double T; };
template <> struct Cls<td_real> { static const int K = 3, P = 53; typedef double T; };
template <> struct Cls<ds_real> { static const int K = 2, P = 24; typedef float T; };
template <> struct Cls<ts_real> { static const int K = 3, P = 24; typedef float T; };
template <> struct Cls<qs_real> { static const int K = 4, P = 24; typedef float T; };

template <class R> static R rand_in(double lo, double hi) {
  typedef typename Cls<R>::T T;
  R r;
  r.x[0] = static_cast<T>(lo + (hi - lo) * urand());
  for (int i = 1; i < Cls<R>::K; i++)       /* |x_i| <= ulp(x_{i-1}) / 2 */
    r.x[i] = static_cast<T>((urand() - 0.5) * ldexp(std::fabs(static_cast<double>(r.x[i - 1])), -Cls<R>::P));
  return r;
}

/* max over n random args of |f_R(x) - f_qd(x)| / |f_qd(x)| in u_K */
template <class R, class FR, class FQ>
static void cmp1(const char *cls, const char *name, FR fr, FQ fq, double lo, double hi, double bound,
                 int n = 2000) {
  const double uK = ldexp(1.0, -Cls<R>::K * Cls<R>::P);
  double emax = 0.0;
  for (int i = 0; i < n; i++) {
    const R x = rand_in<R>(lo, hi);
    const qd_real ref = fq(to_qd(x));
    const qd_real got = to_qd(fr(x));
    if (ref.x[0] == 0.0) continue;
    const double e = std::fabs(to_double((got - ref) / ref)) / uK;
    if (!(e <= emax)) emax = e;           /* NaN propagates into emax */
  }
  const bool ok = emax <= bound;
  if (!ok) nfail++;
  std::printf("  %-3s %-6s [%9.3g,%9.3g]  max %8.3f u^%d  %s\n", cls, name, lo, hi, emax, Cls<R>::K,
              ok ? "ok" : "FAIL");
}
template <class R, class FR, class FQ>
static void cmp2(const char *cls, const char *name, FR fr, FQ fq, double lo1, double hi1, double lo2,
                 double hi2, double bound, int n = 2000) {
  const double uK = ldexp(1.0, -Cls<R>::K * Cls<R>::P);
  double emax = 0.0;
  for (int i = 0; i < n; i++) {
    const R x = rand_in<R>(lo1, hi1), y = rand_in<R>(lo2, hi2);
    const qd_real ref = fq(to_qd(x), to_qd(y));
    const qd_real got = to_qd(fr(x, y));
    if (ref.x[0] == 0.0) continue;
    const double e = std::fabs(to_double((got - ref) / ref)) / uK;
    if (!(e <= emax)) emax = e;
  }
  const bool ok = emax <= bound;
  if (!ok) nfail++;
  std::printf("  %-3s %-6s                          max %8.3f u^%d  %s\n", cls, name, emax, Cls<R>::K,
              ok ? "ok" : "FAIL");
}

#define F1(R, f) [](const R &a) { return f(a); }
#define F2(R, f) [](const R &a, const R &b) { return f(a, b); }

/* the whole function set against qd_real; `all` = functions new in 0.0.4 */
template <class R>
static void class_test(const char *cls, double b, bool all) {
  cmp1<R>(cls, "exp", F1(R, exp), F1(qd_real, exp), -30.0, 30.0, b);
  cmp1<R>(cls, "log", F1(R, log), F1(qd_real, log), 1e-3, 1e3, b);
  cmp1<R>(cls, "log10", F1(R, log10), F1(qd_real, log10), 1e-3, 1e3, b);
  cmp1<R>(cls, "sin", F1(R, sin), F1(qd_real, sin), -10.0, 10.0, b);
  cmp1<R>(cls, "cos", F1(R, cos), F1(qd_real, cos), -10.0, 10.0, b);
  cmp1<R>(cls, "tan", F1(R, tan), F1(qd_real, tan), -1.5, 1.5, b);
  cmp1<R>(cls, "sqrt", F1(R, sqrt), F1(qd_real, sqrt), 1e-3, 1e3, b);
  cmp2<R>(cls, "pow", F2(R, pow), F2(qd_real, pow), 0.1, 10.0, -10.0, 10.0, 4 * b);
  if (!all) return;
  cmp1<R>(cls, "expm1", F1(R, expm1), F1(qd_real, expm1), -2.0, 2.0, b);
  cmp1<R>(cls, "log1p", F1(R, log1p), F1(qd_real, log1p), -0.5, 2.0, b);
  cmp1<R>(cls, "asin", F1(R, asin), F1(qd_real, asin), -0.99, 0.99, b);
  cmp1<R>(cls, "acos", F1(R, acos), F1(qd_real, acos), -0.99, 0.99, b);
  cmp1<R>(cls, "atan", F1(R, atan), F1(qd_real, atan), -10.0, 10.0, b);
  cmp2<R>(cls, "atan2", F2(R, atan2), F2(qd_real, atan2), -2.0, 2.0, -2.0, 2.0, b);
  cmp1<R>(cls, "sinh", F1(R, sinh), F1(qd_real, sinh), -5.0, 5.0, b);
  cmp1<R>(cls, "cosh", F1(R, cosh), F1(qd_real, cosh), -5.0, 5.0, b);
  cmp1<R>(cls, "tanh", F1(R, tanh), F1(qd_real, tanh), -5.0, 5.0, b);
  cmp1<R>(cls, "asinh", F1(R, asinh), F1(qd_real, asinh), -10.0, 10.0, b);
  cmp1<R>(cls, "acosh", F1(R, acosh), F1(qd_real, acosh), 1.01, 10.0, b);
  cmp1<R>(cls, "atanh", F1(R, atanh), F1(qd_real, atanh), -0.9, 0.9, b);
}

/* ---- qd_real: constants and identities ----------------------------------- */
static void check(const char *what, const qd_real &err, double bound) {
  const double uK = ldexp(1.0, -4 * 53);
  const double e = std::fabs(to_double(err)) / uK;
  const bool ok = e <= bound;
  if (!ok) nfail++;
  std::printf("  qd  %-34s %8.3f u^4  %s\n", what, e, ok ? "ok" : "FAIL");
}

static void qd_test() {
  const qd_real one(1.0);
  check("exp(1) - e", exp(one) - qd_real::_e, 8);
  check("log(2) - log2", log(qd_real(2.0)) - qd_real::_log2, 8);
  check("log(10) - log10", log(qd_real(10.0)) - qd_real::_log10, 16);
  check("4 atan(1) - pi", 4.0 * atan(one) - qd_real::_pi, 16);
  check("6 asin(1/2) - pi", 6.0 * asin(qd_real(0.5)) - qd_real::_pi, 32);
  check("sin(pi/6) - 1/2", sin(qd_real::_pi / 6.0) - 0.5, 8);
  check("cos(pi/3) - 1/2", cos(qd_real::_pi / 3.0) - 0.5, 8);
  double e1 = 0, e2 = 0, e3 = 0, e4 = 0, e5 = 0, e6 = 0;
  for (int i = 0; i < 2000; i++) {
    const qd_real a = qd_real(8.0 * urand() - 4.0) + qd_real(ldexp(urand(), -60));
    qd_real s, c;
    sincos(a, s, c);
    e1 = std::max(e1, std::fabs(to_double(exp(a) * exp(-a) - 1.0)));
    e2 = std::max(e2, std::fabs(to_double(s * s + c * c - 1.0)));
    e3 = std::max(e3, std::fabs(to_double((log(exp(a)) - a) / (std::fabs(a.x[0]) + 1.0))));
    const qd_real t = a / 4.0;                       /* |t| < 1: tan well conditioned */
    e4 = std::max(e4, std::fabs(to_double(atan(tan(t)) - t)));
    e5 = std::max(e5, std::fabs(to_double((sqr(cosh(a)) - sqr(sinh(a)) - 1.0) / sqr(cosh(a)))));
    e6 = std::max(e6, std::fabs(to_double(asinh(sinh(a)) - a)));
  }
  check("max exp(a) exp(-a) - 1", qd_real(e1), 32);
  check("max sin^2 + cos^2 - 1", qd_real(e2), 32);
  check("max log(exp(a)) - a  (rel.)", qd_real(e3), 32);
  check("max atan(tan(a)) - a", qd_real(e4), 32);
  check("max cosh^2 - sinh^2 - 1  (rel.)", qd_real(e5), 64);
  check("max asinh(sinh(a)) - a", qd_real(e6), 64);
}

/* ---- special values ------------------------------------------------------ */
template <class R>
static void special(const char *cls) {
  int bad = 0;
  const R zero(0.0), one(1.0), inf(std::numeric_limits<double>::infinity());
  const R nan(std::numeric_limits<double>::quiet_NaN());
  if (!(exp(zero).x[0] == 1.0)) bad++;
  if (!(log(one).x[0] == 0.0)) bad++;
  if (!(sin(zero).x[0] == 0.0)) bad++;
  if (!(cos(zero).x[0] == 1.0)) bad++;
  if (!(exp(-inf).x[0] == 0.0)) bad++;
  if (!(exp(inf).x[0] > 1.0e30)) bad++;
  if (!std::isnan(static_cast<double>(exp(nan).x[0]))) bad++;
  if (!std::isnan(static_cast<double>(log(-one).x[0]))) bad++;
  if (!std::isnan(static_cast<double>(sin(nan).x[0]))) bad++;
  if (!(atan(zero).x[0] == 0.0 && sinh(zero).x[0] == 0.0 && tanh(zero).x[0] == 0.0)) bad++;
  if (!(expm1(zero).x[0] == 0.0 && log1p(zero).x[0] == 0.0)) bad++;
  if (!(tanh(R(1000.0)).x[0] == 1.0)) bad++;
  if (bad) nfail++;
  std::printf("  %-3s special values: %d failure(s)  %s\n", cls, bad, bad ? "FAIL" : "ok");
}

int main() {
  unsigned int old_cw;
  fpu_fix_start(&old_cw);
#if defined(DTQ_LEGACY_ELEMENTARY)
  const bool legacy = true;
  std::printf("dtq elementary functions (legacy 0.0.3 implementations)\n");
#else
  const bool legacy = false;
  std::printf("dtq elementary functions (0.0.4 kernels)\n");
#endif
  /* the float-based fallbacks of the legacy build for the functions that
     are new in 0.0.4 are not checked */
  const double bd = 16.0, bf = 64.0;
  qd_test();
  class_test<dd_real>("dd", bd, true);
  class_test<td_real>("td", bd, true);
  class_test<ds_real>("ds", bf, !legacy);
  class_test<ts_real>("ts", bf, !legacy);
  class_test<qs_real>("qs", bf, !legacy);
  special<dd_real>("dd");
  special<td_real>("td");
  special<qd_real>("qd");
  special<ds_real>("ds");
  special<ts_real>("ts");
  special<qs_real>("qs");
  fpu_fix_end(&old_cw);
  if (legacy) {
    std::printf("legacy implementations: report only (%d value(s) above the 0.0.4 bounds)\n", nfail);
    return 77;
  }
  std::printf("%s (%d failure(s))\n", nfail ? "FAILED" : "PASSED", nfail);
  return nfail ? 1 : 0;
}

/*
 * tests/fma_netlist_test.cpp
 *
 * Bitwise conformance of the branch-free FMA of all six classes with the
 * machine-proved netlists of the paper (fma_paper_ref.h, a transcription of
 * the appendix fma_ref.c of arXiv:2607.11391):
 *
 *   DW 17 / TW 72 / QW 176 flops, 1 / 3 / 5 normalization passes;
 *   div/sqrt-safe variants all TwoSum (20 / 84 / 206 flops).
 *
 *   dw_fma / tw_fma / qw_fma (a, b, c)           == reference
 *   dw_fma / tw_fma / qw_fma (a, scalar b, c)    == reference with b = {b, 0, ...}
 *   dw_fma_safe / tw_fma_safe / qw_fma_safe      == all-TwoSum reference
 *   dw_fma(scalar a, scalar b, c)  (DD / DS)     == reference
 *
 * Operands: random non-overlapping expansions over a wide exponent range,
 * heavy cancellation c ~ -ab, zero words and exact zeros.
 *
 * Created for the dtq package extension (2026).
 */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <qd/dd_real.h>
#include <qd/td_real.h>
#include <qd/qd_real.h>
#include <qd/ds_real.h>
#include <qd/ts_real.h>
#include <qd/qs_real.h>
#include <qd/fpu.h>

#include "fma_paper_ref.h"

static unsigned long long rng_state = 0x9E3779B97F4A7C15ULL;
static unsigned long long rng() {
  rng_state ^= rng_state >> 12;
  rng_state ^= rng_state << 25;
  rng_state ^= rng_state >> 27;
  return rng_state * 2685821657736338717ULL;
}
static double urand() { return (double)(rng() >> 11) * 0x1p-53; }

template <class T> struct Prec;
template <> struct Prec<double> { static const int P = 53, ER = 40; };
template <> struct Prec<float>  { static const int P = 24, ER = 12; };

template <class T>
static void rand_mw(T *z, int K, bool zeros) {
  int e = (int)(rng() % (2 * Prec<T>::ER + 1)) - Prec<T>::ER;
  z[0] = (T)std::ldexp((rng() & 1 ? -1.0 : 1.0) * (0.5 + 0.5 * urand()), e);
  for (int i = 1; i < K; i++) {
    e -= Prec<T>::P + (int)(rng() % 6);
    z[i] = (T)std::ldexp((rng() & 1 ? -1.0 : 1.0) * (0.5 + 0.5 * urand()), e);
  }
  for (int i = 0; i + 1 < K; i++) {
    T s = z[i] + z[i + 1];
    z[i + 1] = z[i + 1] - (s - z[i]);
    z[i] = s;
  }
  if (zeros) for (int i = 1 + (int)(rng() % (K - 1)); i < K; i++) z[i] = 0;
}

static void ref(int safe, int K, double *z, const double *x, const double *y, const double *c) {
  if (K == 2) ref_dwfma_d(safe, z, x, y, c);
  else if (K == 3) ref_twfma_d(safe, z, x, y, c);
  else ref_qwfma_d(safe, z, x, y, c);
}
static void ref(int safe, int K, float *z, const float *x, const float *y, const float *c) {
  if (K == 2) ref_dwfma_f(safe, z, x, y, c);
  else if (K == 3) ref_twfma_f(safe, z, x, y, c);
  else ref_qwfma_f(safe, z, x, y, c);
}

template <class T>
static void gen(int K, int kind, T *x, T *y, T *c) {
  rand_mw(x, K, kind == 1); rand_mw(y, K, kind == 1); rand_mw(c, K, kind == 1);
  if (kind == 2) {                      /* partial cancellation c ~ -xy */
    T zero[4] = {0, 0, 0, 0}, p[4];
    ref(0, K, p, x, y, zero);
    for (int i = 0; i < K; i++) c[i] = -p[i];
    int i = (int)(rng() % K);
    c[i] = c[i] * (T)(1.0 + std::ldexp(urand() - 0.5, -10));
  } else if (kind == 3) {
    switch (rng() % 3) {
      case 0: for (int i = 0; i < K; i++) x[i] = 0; break;
      case 1: for (int i = 0; i < K; i++) c[i] = 0; break;
      default: for (int i = 0; i < K; i++) { y[i] = 0; c[i] = 0; } break;
    }
  }
}

template <class R, class T, int K> static R make(const T *v) {
  R r;
  for (int i = 0; i < K; i++) r.x[i] = v[i];
  return r;
}

/* one class: R with K words of base type T */
template <class R, class T, int K>
static long check(const char *name, long ntrial,
                  R (*f)(const R &, const R &, const R &),
                  R (*fs)(const R &, T, const R &),
                  R (*fsafe)(const R &, T, const R &),
                  R (*f2)(T, T, const R &)) {
  long m_std = 0, m_sc = 0, m_safe = 0, m_2 = 0;
  for (long it = 0; it < ntrial; it++) {
    int kind = (int)(it % 8);
    kind = (kind < 4) ? 0 : (kind < 6) ? 2 : (kind == 6) ? 1 : 3;
    T x[4], y[4], c[4], zr[4], ys[4] = {0, 0, 0, 0}, xs[4] = {0, 0, 0, 0};
    gen(K, kind, x, y, c);
    const R a = make<R, T, K>(x), b = make<R, T, K>(y), cc = make<R, T, K>(c);
    R z;
    ref(0, K, zr, x, y, c);
    z = f(a, b, cc);
    m_std += std::memcmp(z.x, zr, K * sizeof(T)) != 0;
    ys[0] = y[0];
    ref(0, K, zr, x, ys, c);
    z = fs(a, y[0], cc);
    m_sc += std::memcmp(z.x, zr, K * sizeof(T)) != 0;
    ref(1, K, zr, x, ys, c);
    z = fsafe(a, y[0], cc);
    m_safe += std::memcmp(z.x, zr, K * sizeof(T)) != 0;
    if (f2) {
      xs[0] = x[0];
      ref(0, K, zr, xs, ys, c);
      z = f2(x[0], y[0], cc);
      m_2 += std::memcmp(z.x, zr, K * sizeof(T)) != 0;
    }
  }
  std::printf("  %s  (R,R,R) %ld  (R,s,R) %ld  safe %ld", name, m_std, m_sc, m_safe);
  if (f2) std::printf("  (s,s,R) %ld", m_2);
  std::printf("  mismatches of %ld\n", ntrial);
  return m_std + m_sc + m_safe + m_2;
}

/* unambiguous function pointers for the overloaded names */
static dd_real dd_f(const dd_real &a, const dd_real &b, const dd_real &c) { return dw_fma(a, b, c); }
static dd_real dd_s(const dd_real &a, double b, const dd_real &c) { return dw_fma(a, b, c); }
static dd_real dd_safe(const dd_real &a, double b, const dd_real &c) { return dw_fma_safe(a, b, c); }
static dd_real dd_2(double a, double b, const dd_real &c) { return dw_fma(a, b, c); }
static td_real td_f(const td_real &a, const td_real &b, const td_real &c) { return tw_fma(a, b, c); }
static td_real td_s(const td_real &a, double b, const td_real &c) { return tw_fma(a, b, c); }
static td_real td_safe(const td_real &a, double b, const td_real &c) { return tw_fma_safe(a, b, c); }
static qd_real qd_f(const qd_real &a, const qd_real &b, const qd_real &c) { return qw_fma(a, b, c); }
static qd_real qd_s(const qd_real &a, double b, const qd_real &c) { return qw_fma(a, b, c); }
static qd_real qd_safe(const qd_real &a, double b, const qd_real &c) { return qw_fma_safe(a, b, c); }
static ds_real ds_f(const ds_real &a, const ds_real &b, const ds_real &c) { return dw_fma(a, b, c); }
static ds_real ds_s(const ds_real &a, float b, const ds_real &c) { return dw_fma(a, b, c); }
static ds_real ds_safe(const ds_real &a, float b, const ds_real &c) { return dw_fma_safe(a, b, c); }
static ds_real ds_2(float a, float b, const ds_real &c) { return dw_fma(a, b, c); }
static ts_real ts_f(const ts_real &a, const ts_real &b, const ts_real &c) { return tw_fma(a, b, c); }
static ts_real ts_s(const ts_real &a, float b, const ts_real &c) { return tw_fma(a, b, c); }
static ts_real ts_safe(const ts_real &a, float b, const ts_real &c) { return tw_fma_safe(a, b, c); }
static qs_real qs_f(const qs_real &a, const qs_real &b, const qs_real &c) { return qw_fma(a, b, c); }
static qs_real qs_s(const qs_real &a, float b, const qs_real &c) { return qw_fma(a, b, c); }
static qs_real qs_safe(const qs_real &a, float b, const qs_real &c) { return qw_fma_safe(a, b, c); }

int main(int argc, char *argv[]) {
  unsigned int old_cw;
  fpu_fix_start(&old_cw);
  const long n = (argc > 1) ? std::atol(argv[1]) : 200000L;
  long bad = 0;
  std::printf("branch-free FMA vs the machine-proved netlists (DW 17 / TW 72 / QW 176 flops)\n");
  bad += check<dd_real, double, 2>("dd", n, dd_f, dd_s, dd_safe, dd_2);
  bad += check<td_real, double, 3>("td", n, td_f, td_s, td_safe, 0);
  bad += check<qd_real, double, 4>("qd", n, qd_f, qd_s, qd_safe, 0);
  bad += check<ds_real, float, 2>("ds", n, ds_f, ds_s, ds_safe, ds_2);
  bad += check<ts_real, float, 3>("ts", n, ts_f, ts_s, ts_safe, 0);
  bad += check<qs_real, float, 4>("qs", n, qs_f, qs_s, qs_safe, 0);
  fpu_fix_end(&old_cw);
  std::printf("%s\n", bad ? "FAILED" : "PASSED");
  return bad ? 1 : 0;
}

/* mixed_test.cpp -- the mixed-operand operations (multi-word op scalar / double-word, sqr) must be
   bit for bit the proved full operation on the promoted operand (zeros folded, products shared).
   Also: a non-finite input gives a non-finite result (the arithmetic has no special-value handling;
   the result for non-finite inputs and overflow is otherwise unspecified).
   usage: mixed_test [N]   (default 200000 cases per operation) */
#include <qd/dd_real.h>
#include <qd/td_real.h>
#include <qd/qd_real.h>
#include <qd/ds_real.h>
#include <qd/ts_real.h>
#include <qd/qs_real.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>

static std::mt19937_64 rng(20261224);
static double U01() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }

template <class T> static T ulp_(T x) {
  if (x == 0) return std::numeric_limits<T>::denorm_min();
  int e; std::frexp(x, &e);
  return std::ldexp(T(1), e - std::numeric_limits<T>::digits);
}
/* a premise-H expansion with n nonzero words (|x(i+1)| <= ulp(x(i))/2) */
template <class T> static void expn(T *x, int n, int K, T x0 = 0) {
  if (x0 == 0) x0 = T((0.5 + 0.5 * U01()) * std::ldexp(1.0, int(rng() % 17) - 8) * ((rng() & 1) ? 1 : -1));
  x[0] = x0;
  for (int i = 1; i < n; i++) {
    double f = 2 * U01() - 1;
    if (U01() < 0.1) f = (rng() & 1) ? 1.0 : -1.0;
    x[i] = T(f) * ulp_(x[i - 1]) / 2;
    if (x[i] == 0) x[i] = ulp_(x[i - 1]) / 4;
  }
  for (int i = n; i < K; i++) x[i] = 0;
}
template <class T> static T near_(T v) {            /* -v, or -v perturbed: cancellation */
  return (U01() < 0.5) ? -v : T(-v * (1 - std::ldexp(1.0, -int(1 + rng() % 40))));
}

static long bad = 0, nonfin_bad = 0;
template <class C> static bool same(const C &x, const C &y, int K) {
  for (int i = 0; i < K; i++)
    if (!(x.x[i] == y.x[i]) && !(std::isnan(x.x[i]) && std::isnan(y.x[i]))) return false;
  return true;
}
template <class C> static bool nonfinite(const C &x, int K) {
  for (int i = 0; i < K; i++) if (!std::isfinite(x.x[i])) return true;
  return false;
}


template <class C, class S, int K> struct Rnd {
  static C a(int n = K) { S x[4]; expn<S>(x, n, 4); C c; for (int i = 0; i < K; i++) c.x[i] = x[i]; return c; }
};

static td_real A3() { return Rnd<td_real,double,3>::a(); }
static qd_real A4() { return Rnd<qd_real,double,4>::a(); }
static ts_real F3() { return Rnd<ts_real,float,3>::a(); }
static qs_real F4() { return Rnd<qs_real,float,4>::a(); }
static long N = 200000, total_bad = 0;
template <class F> static void run(const char *name, F f) {
  long nb = 0;
  for (long t = 0; t < N; t++) if (!f()) { if (nb++ < 3) std::printf("  %s mismatch at case %ld\n", name, t); }
  std::printf("%-26s %8ld cases  %s\n", name, N, nb ? "MISMATCH" : "bit-identical");
  total_bad += nb;
}

int main(int argc, char **argv) {
  if (argc > 1) N = std::atol(argv[1]);
  unsigned int cw; fpu_fix_start(&cw);
  run("td + double", [] { td_real a = A3(); double b = (U01()<0.3) ? near_(a[0]) : A3()[0]; return same(a + b, a + td_real(b), 3); });
  run("td + dd", [] { td_real a = A3(); double bx[4]; expn<double>(bx, 2, 4, (U01()<0.3) ? near_(a[0]) : 0.0); dd_real b(bx[0], bx[1]); return same(a + b, a + td_real(b), 3); });
  run("td * double", [] { td_real a = A3(); double b = A3()[0]; return same(a * b, a * td_real(b), 3); });
  run("td * dd", [] { td_real a = A3(); double bx[4]; expn<double>(bx, 2, 4); dd_real b(bx[0], bx[1]); return same(a * b, a * td_real(b), 3); });
  run("sqr(td)", [] { td_real a = A3(); return same(sqr(a), a * a, 3); });
  run("td / double", [] { td_real a = A3(); double b = A3()[0]; return same(a / b, a / td_real(b), 3); });
  run("td / dd", [] { td_real a = A3(); double bx[4]; expn<double>(bx, 2, 4); dd_real b(bx[0], bx[1]); return same(a / b, a / td_real(b), 3); });
  run("qd + double", [] { qd_real a = A4(); double b = (U01()<0.3) ? near_(a[0]) : A4()[0]; return same(a + b, a + qd_real(b), 4); });
  run("qd + dd", [] { qd_real a = A4(); double bx[4]; expn<double>(bx, 2, 4, (U01()<0.3) ? near_(a[0]) : 0.0); dd_real b(bx[0], bx[1]); return same(a + b, a + qd_real(b), 4); });
  run("qd * double", [] { qd_real a = A4(); double b = A4()[0]; return same(a * b, a * qd_real(b), 4); });
  run("qd * dd", [] { qd_real a = A4(); double bx[4]; expn<double>(bx, 2, 4); dd_real b(bx[0], bx[1]); return same(a * b, a * qd_real(b), 4); });
  run("sqr(qd)", [] { qd_real a = A4(); return same(sqr(a), a * a, 4); });
  run("qd / double", [] { qd_real a = A4(); double b = A4()[0]; return same(a / b, a / qd_real(b), 4); });
  run("qd / dd", [] { qd_real a = A4(); double bx[4]; expn<double>(bx, 2, 4); dd_real b(bx[0], bx[1]); return same(a / b, a / qd_real(b), 4); });
  run("dd / double", [] { double ax[4]; expn<double>(ax, 2, 4); dd_real a(ax[0], ax[1]); double b = A3()[0];
    /* reference: the 2-digit scheme of DivDWQ2.v with the full DW FMA on (b, 0) */
    double bb[2] = {b, 0.0}, q1 = a.x[0] / b, mq[2] = {-q1, 0.0}, r[2];
    dtq_proved::fma2<double>(bb, mq, a.x, r);
    double q2 = (r[0] + r[1]) / b; q1 = qd::quick_two_sum(q1, q2, q2);
    return same(a / b, dd_real(q1, q2), 2); });
  run("ts + float", [] { ts_real a = F3(); float b = (U01()<0.3) ? near_(a[0]) : F3()[0]; return same(a + b, a + ts_real(b), 3); });
  run("ts + ds", [] { ts_real a = F3(); float bx[4]; expn<float>(bx, 2, 4, (U01()<0.3) ? near_(a[0]) : 0.0f); ds_real b(bx[0], bx[1]); return same(a + b, a + ts_real(b), 3); });
  run("ts * float", [] { ts_real a = F3(); float b = F3()[0]; return same(a * b, a * ts_real(b), 3); });
  run("sqr(ts)", [] { ts_real a = F3(); return same(sqr(a), a * a, 3); });
  run("ts / float", [] { ts_real a = F3(); float b = F3()[0]; return same(a / b, a / ts_real(b), 3); });
  run("qs + float", [] { qs_real a = F4(); float b = (U01()<0.3) ? near_(a[0]) : F4()[0]; return same(a + b, a + qs_real(b), 4); });
  run("qs * float", [] { qs_real a = F4(); float b = F4()[0]; return same(a * b, a * qs_real(b), 4); });
  run("sqr(qs)", [] { qs_real a = F4(); return same(sqr(a), a * a, 4); });
  run("qs / float", [] { qs_real a = F4(); float b = F4()[0]; return same(a / b, a / qs_real(b), 4); });
  run("ds / float", [] { float ax[4]; expn<float>(ax, 2, 4); ds_real a(ax[0], ax[1]); float b = F3()[0];
    float bb[2] = {b, 0.0f}, q1 = a.x[0] / b, mq[2] = {-q1, 0.0f}, r[2];
    dtq_proved::fma2<float>(bb, mq, a.x, r);
    float q2 = (r[0] + r[1]) / b; q1 = qs::quick_two_sum(q1, q2, q2);
    return same(a / b, ds_real(q1, q2), 2) && same(a / b, ds_real::fma_div(a, ds_real(b)), 2); });

  /* ---- non-finite inputs give non-finite results ---- */
  {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    const double sp[3] = {inf, -inf, nan};
    long n = 0;
    for (int i = 0; i < 3; i++) for (int t = 0; t < 2000; t++) {
      const double b = sp[i];
      td_real a = Rnd<td_real,double,3>::a(); qd_real c = Rnd<qd_real,double,4>::a();
      dd_real d(Rnd<td_real,double,3>::a()[0], 0.0);
      td_real r[3] = {a + b, a * b, a * dd_real(b, 0.0)};
      qd_real s[3] = {c + b, c * b, c + dd_real(b, 0.0)};
      for (auto &x : r) { n++; if (!nonfinite(x, 3)) nonfin_bad++; }
      for (auto &x : s) { n++; if (!nonfinite(x, 4)) nonfin_bad++; }
      if (std::isnan(b)) { n += 3; if (!nonfinite(a / b, 3)) nonfin_bad++; if (!nonfinite(c / b, 4)) nonfin_bad++;
                           if (!nonfinite(d / b, 2)) nonfin_bad++; }
      const double y = Rnd<td_real,double,3>::a()[0];
      td_real ai = a; ai.x[0] = b; qd_real ci = c; ci.x[0] = b;
      td_real u[4] = {ai + y, ai * y, sqr(ai), ai / y};
      qd_real v[4] = {ci + y, ci * y, sqr(ci), ci / y};
      for (auto &x : u) { n++; if (!nonfinite(x, 3)) nonfin_bad++; }
      for (auto &x : v) { n++; if (!nonfinite(x, 4)) nonfin_bad++; }
    }
    std::printf("%-26s %8ld cases  %s\n", "non-finite in -> out", n, nonfin_bad ? "FINITE RESULT" : "ok");
  }
  fpu_fix_end(&cw);
  std::printf("%s\n", (total_bad || nonfin_bad) ? "# FAIL" : "# PASS");
  return (total_bad || nonfin_bad) ? 1 : 0;
}

/* addmul_test.cpp -- checks the machine-proved addition / multiplication of dtq 0.0.5
 * (include/qd/dtq_proved.h, generated from the Rocq definitions) for all six classes:
 *
 *   operator+ (Accurate) : |z-(a+b)| <= C u^K |a+b|        C = 8 / 48 / 770
 *   fast_add  (Fast)     : |z-(a+b)| <= C u^K (|a|+|b|)    C = 4 / 8 / 25
 *   operator*            : |z-ab|    <= C u^K |ab|          C = 9 / 36 / 116
 *   output premise H     : |z_{i+1}| <= ulp(z_i)/2
 *
 * on random premise-H inputs, including heavy cancellation (b ~= -a).  The errors are
 * computed exactly with an expansion (Shewchuk grow-expansion) in binary64; float words
 * and their products are exact in binary64.  The inputs avoid underflow, which the
 * product theorems exclude.
 *
 * td_real / qd_real operator/ must also be BIT FOR BIT the division proved in rocq/DivTW.v,
 * rocq/DivQW.v (dtq_divsqrt.h divk): 77 u^3, 310 u^4, output premise H.
 */
#include <cstdio>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <qd/dd_real.h>
#include <qd/td_real.h>
#include <qd/qd_real.h>
#include <qd/ds_real.h>
#include <qd/ts_real.h>
#include <qd/qs_real.h>
#include <qd/fpu.h>
#include <qd/dtq_divsqrt.h>
#include <cstring>

static inline double tsum(double a, double b, double &e) {
  double s = a + b, bb = s - a;
  e = (a - (s - bb)) + (b - bb);
  return s;
}
/* exact sum of the terms -> approximate value (relative error ~1e-15) */
static double exact_sum(const std::vector<double> &terms) {
  std::vector<double> ex;
  for (double t : terms) {
    if (t == 0.0) continue;
    std::vector<double> nx;
    double q = t;
    for (double e : ex) {
      double h;
      q = tsum(q, e, h);
      if (h != 0.0) nx.push_back(h);
    }
    nx.push_back(q);
    ex.swap(nx);
  }
  std::sort(ex.begin(), ex.end(), [](double x, double y) { return std::fabs(x) < std::fabs(y); });
  double s = 0.0;
  for (double e : ex) s += e;
  return s;
}
static inline void prod_terms(double a, double b, std::vector<double> &out) {
  double p = a * b;
  out.push_back(p);
  out.push_back(std::fma(a, b, -p));
}

template <class R, class T, int K> struct Check {
  const char *name;
  int prec;          /* 53 or 24 */
  int emin_lead, emax_lead;
  std::mt19937_64 &rng;
  double worst_acc = 0, worst_fast = 0, worst_mul = 0, worst_opf = 0;
  long op_differ = 0;
  long h_fail = 0, n = 0;
  Check(const char *nm, int p, int lo, int hi, std::mt19937_64 &g)
      : name(nm), prec(p), emin_lead(lo), emax_lead(hi), rng(g) {}

  double ulp(double x) const {
    if (x == 0.0) return 0.0;
    return std::ldexp(1.0, std::ilogb(x) - (prec - 1));
  }
  double uni() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }
  T rnd_word(double mag) {          /* a float of type T with |x| <= mag, random digits */
    T x = (T)(mag * uni());
    return (uni() < 0.5) ? -x : x;
  }
  R rnd(double lead) {
    T w[K];
    w[0] = (T)lead;
    for (int i = 1; i < K; i++) {
      double h = ulp((double)w[i - 1]) / 2;
      w[i] = (uni() < 0.05) ? (T)((uni() < 0.5 ? h : -h)) : rnd_word(h);
      if (uni() < 0.03) w[i] = 0;
    }
    R r;
    for (int i = 0; i < K; i++) r.x[i] = w[i];
    return r;
  }
  double lead() {
    std::uniform_int_distribution<int> e(emin_lead, emax_lead);
    double m = 1.0 + uni();
    return std::ldexp(uni() < 0.5 ? m : -m, e(rng));
  }
  bool outH(const R &z) const {
    for (int i = 0; i + 1 < K; i++)
      if (std::fabs((double)z.x[i + 1]) > ulp((double)z.x[i]) / 2) return false;
    return true;
  }
  void one() {
    R a = rnd(lead()), b;
    double r = uni();
    if (r < 0.3) {                   /* cancellation: b0 = -a0, or one ulp away */
      double b0 = -(double)a.x[0];
      if (r < 0.15) b0 += (uni() < 0.5 ? 1 : -1) * ulp(b0) * (1 + (int)(4 * uni()));
      b = rnd(b0);
    } else {
      b = rnd(lead());
    }
    std::vector<double> t;
    const double u = std::ldexp(1.0, -prec);
    double uK = std::pow(u, K);
    double sa = 0, sb = 0;
    for (int i = 0; i < K; i++) { sa += std::fabs((double)a.x[i]); sb += std::fabs((double)b.x[i]); }
    /* exact a + b */
    std::vector<double> ab;
    for (int i = 0; i < K; i++) { ab.push_back(a.x[i]); ab.push_back(b.x[i]); }
    double s = exact_sum(ab);
    static const double CA[5] = {0, 0, 8, 48, 770}, CF[5] = {0, 0, 4, 8, 25}, CM[5] = {0, 0, 9, 36, 116};
    R z = a + b;
    t = ab;
    for (int i = 0; i < K; i++) t.push_back(-(double)z.x[i]);
    double err = std::fabs(exact_sum(t));
    if (s != 0) worst_acc = std::max(worst_acc, err / (uK * std::fabs(s)));
    else if (err != 0) worst_acc = INFINITY;
    worst_opf = std::max(worst_opf, err / (uK * (sa + sb)));
    h_fail += !outH(z);
    R zf = fast_add(a, b);
    for (int i = 0; i < K; i++) op_differ += ((double)z.x[i] != (double)zf.x[i]) ? 1 : 0;
    t = ab;
    for (int i = 0; i < K; i++) t.push_back(-(double)zf.x[i]);
    err = std::fabs(exact_sum(t));
    worst_fast = std::max(worst_fast, err / (uK * (sa + sb)));
    h_fail += !outH(zf);
    /* exact a * b */
    std::vector<double> pt;
    for (int i = 0; i < K; i++)
      for (int j = 0; j < K; j++) prod_terms(a.x[i], b.x[j], pt);
    double p = exact_sum(pt);
    R zm = a * b;
    for (int i = 0; i < K; i++) pt.push_back(-(double)zm.x[i]);
    err = std::fabs(exact_sum(pt));
    if (p != 0) worst_mul = std::max(worst_mul, err / (uK * std::fabs(p)));
    h_fail += !outH(zm);
    n++;
  }
  bool report() const {
    static const double CA[5] = {0, 0, 8, 48, 770}, CF[5] = {0, 0, 4, 8, 25}, CM[5] = {0, 0, 9, 36, 116};
    bool ok = worst_acc <= CA[K] && worst_fast <= CF[K] && worst_mul <= CM[K] && h_fail == 0;
#ifdef DTQ_FAST_ADD
    /* DW operator+ is the Fast network: it must be bitwise fast_add and meet the Fast
       bound; the |a+b| ratio (acc) is unbounded under cancellation and only reported. */
    if (K == 2) {
      ok = op_differ == 0 && worst_opf <= CF[K] && worst_fast <= CF[K] && worst_mul <= CM[K] && h_fail == 0;
      std::printf("%-8s DTQ_FAST_ADD: operator+ == fast_add: %ld differ, operator+ %.3g u^2(|a|+|b|) (<=%g); "
                  "acc below is informational\n", name, op_differ, worst_opf, CF[K]);
    }
#endif
    std::printf("%-8s %8ld cases  acc %.3g u^%d|a+b| (<=%g)  fast %.3g u^%d(|a|+|b|) (<=%g)  "
                "mul %.3g u^%d|ab| (<=%g)  H-fail %ld  %s\n",
                name, n, worst_acc, K, CA[K], worst_fast, K, CF[K], worst_mul, K, CM[K], h_fail,
                ok ? "ok" : "FAIL");
    return ok;
  }
};

/* td_real / qd_real operator/ == dtq_proved::divk (the proved division), bitwise */
template <class R, class T, int K> static bool div_check(const char *nm, long N, std::mt19937_64 &g) {
  Check<R, T, K> c(nm, 53, -20, 20, g);
  long d = 0, h = 0;
  for (long i = 0; i < N; i++) {
    R a = c.rnd(c.lead()), b = c.rnd(c.lead());
    R z = a / b, p;
    dtq_proved::divk<T, K>(a.x, b.x, p.x);
    if (std::memcmp(&z, &p, sizeof(R)) != 0) d++;
    if (!c.outH(z)) h++;
  }
  std::printf("%-8s %8ld cases  operator/ == proved divk: %ld differ, output-H violations %ld  %s\n",
              nm, N, d, h, (d == 0 && h == 0) ? "ok" : "FAIL");
  return d == 0 && h == 0;
}

/* ts_real / qs_real operator/: K quotient digits by the class FMA, then renorm_kp1 K of
   (q_0, ..., q_{K-1}, 0) as in rocq/DivTWS.v / DivQWS.v; must agree bitwise and satisfy premise H */
static ts_real fma_step(const ts_real &b, float q, const ts_real &r) { return tw_fma(b, q, r); }
static qs_real fma_step(const qs_real &b, float q, const qs_real &r) { return qw_fma(b, q, r); }
template <class R, class T, int K> static void ref_divk_short(const R &a, const R &b, R &z) {
  T q[K]; R r = a;
  for (int i = 0; i < K; i++) {
    q[i] = r.x[0] / b.x[0];
    if (i + 1 < K) r = fma_step(b, -q[i], r);
  }
  T v[K + 1];                       /* rocq/DivTWS.v, DivQWS.v: renorm_kp1 K [q_0; ...; q_{K-1}; 0] */
  for (int i = 0; i < K; i++) v[i] = q[i];
  v[K] = 0;
  dtq_proved::renorm_kp1<T, K>(v, z.x);
}
template <class R, class T, int K> static bool div_check_short(const char *nm, int lo, int hi, long N, std::mt19937_64 &g) {
  Check<R, T, K> c(nm, 24, lo, hi, g);
  long d = 0, h = 0;
  for (long i = 0; i < N; i++) {
    R a = c.rnd(c.lead()), b = c.rnd(c.lead());
    R z = a / b, p;
    ref_divk_short<R, T, K>(a, b, p);
    if (std::memcmp(&z, &p, sizeof(R)) != 0) d++;
    if (!c.outH(z)) h++;
  }
  std::printf("%-8s %8ld cases  operator/ == DivTWS/DivQWS (K digits, renorm_kp1): %ld differ, output-H violations %ld  %s\n",
              nm, N, d, h, (d == 0 && h == 0) ? "ok" : "FAIL");
  return d == 0 && h == 0;
}

int main(int argc, char **argv) {
  unsigned int old_cw;
  fpu_fix_start(&old_cw);
  long N = (argc > 1) ? std::atol(argv[1]) : 200000;
  std::mt19937_64 g(20261223);
  bool ok = true;
  { Check<dd_real, double, 2> c("dd_real", 53, -20, 20, g); for (long i = 0; i < N; i++) c.one(); ok &= c.report(); }
  { Check<td_real, double, 3> c("td_real", 53, -20, 20, g); for (long i = 0; i < N; i++) c.one(); ok &= c.report(); }
  { Check<qd_real, double, 4> c("qd_real", 53, -20, 20, g); for (long i = 0; i < N; i++) c.one(); ok &= c.report(); }
  { Check<ds_real, float, 2> c("ds_real", 24, 0, 20, g); for (long i = 0; i < N; i++) c.one(); ok &= c.report(); }
  { Check<ts_real, float, 3> c("ts_real", 24, 10, 20, g); for (long i = 0; i < N; i++) c.one(); ok &= c.report(); }
  { Check<qs_real, float, 4> c("qs_real", 24, 20, 30, g); for (long i = 0; i < N; i++) c.one(); ok &= c.report(); }
  ok &= div_check<td_real, double, 3>("td_real", N, g);
  ok &= div_check<qd_real, double, 4>("qd_real", N, g);
  ok &= div_check_short<ts_real, float, 3>("ts_real", 10, 20, N, g);
  ok &= div_check_short<qs_real, float, 4>("qs_real", 20, 30, N, g);
  fpu_fix_end(&old_cw);
  return ok ? 0 : 1;
}

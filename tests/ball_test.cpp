/*
 * ball_test.cpp -- containment test of dtq::ball (dtq_ball.h, 0.0.5-dev, test use):
 * random chains of +, -, * on balls with exact (radius 0) inputs; at every step the
 * exact value (MPFR, 4000 bits, exact for these chains) must lie in the ball.
 * Also reports how the relative radius grows with the number of operations.
 *   ./ball_test [chains] [length]
 */
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>
#include <mpfr.h>
#include <qd/dtq_ball.h>

static std::mt19937_64 rng(20261223);
static double ud() { return std::uniform_real_distribution<double>(-1.0, 1.0)(rng); }

template <class T> static void mset(mpfr_t r, T v);
template <> void mset<double>(mpfr_t r, double v) { mpfr_set_d(r, v, MPFR_RNDN); }
template <> void mset<float>(mpfr_t r, float v) { mpfr_set_flt(r, v, MPFR_RNDN); }

template <class R> static R rnd_val() {      /* premise-H value near 1 built with the proved add */
  typedef typename dtq::ball<R>::T T;
  R a = R((T)(1.0 + 0.5 * ud()));
  double sc = 1.0;
  for (int i = 1; i < dtq::ball<R>::K + 1; i++) {
    sc = std::ldexp(sc, -(int)(std::numeric_limits<T>::digits) - (int)(rng() % 4));
    a = a + R((T)(ud() * sc));
  }
  return a;
}

template <class R> static void to_mpfr(mpfr_t out, const R &m) {
  typedef typename dtq::ball<R>::T T;
  mpfr_t w; mpfr_init2(w, 4000); mpfr_set_d(out, 0.0, MPFR_RNDN);
  for (int i = 0; i < dtq::ball<R>::K; i++) { mset<T>(w, m.x[i]); mpfr_add(out, out, w, MPFR_RNDN); }
  mpfr_clear(w);
}

template <class R> static int run(const char *name, int chains, int len) {
  typedef typename dtq::ball<R>::T T;
  const int K = dtq::ball<R>::K, p = std::numeric_limits<T>::digits;
  mpfr_t ex, ey, em, d, t; mpfr_inits2(4000, ex, ey, em, d, t, (mpfr_ptr)0);
  long fails = 0, checks = 0;
  std::vector<double> lg(len, -1e9);           /* max log2(rad / |mid|) after n ops */
  double worst_ratio = 0;                      /* max |err| / rad */
  for (int c = 0; c < chains; c++) {
    R x0 = rnd_val<R>();
    dtq::ball<R> x(x0); to_mpfr(ex, x0);
    for (int n = 0; n < len; n++) {
      R y0 = rnd_val<R>(); dtq::ball<R> y(y0); to_mpfr(ey, y0);
      int op = rng() % 3;
      if (op == 0) { x = x + y; mpfr_add(ex, ex, ey, MPFR_RNDN); }
      else if (op == 1) { x = x - y * dtq::ball<R>(R((T)0.5)); mpfr_mul_d(t, ey, 0.5, MPFR_RNDN); mpfr_sub(ex, ex, t, MPFR_RNDN); }
      else { x = x * y; mpfr_mul(ex, ex, ey, MPFR_RNDN); }
      /* keep magnitudes near 1 without leaving the exact track: rescale by a power of 2 */
      int e = (int)std::ilogb(x.m.x[0]);
      if (e > 4 || e < -4) {
        for (int i = 0; i < K; i++) x.m.x[i] = std::ldexp(x.m.x[i], -e);
        x.r = std::ldexp(x.r, -e);
        mpfr_mul_2si(ex, ex, -e, MPFR_RNDN);
      }
      to_mpfr(em, x.m);
      mpfr_sub(d, ex, em, MPFR_RNDN); mpfr_abs(d, d, MPFR_RNDN);
      checks++;
      mset<T>(t, x.r);
      if (mpfr_cmp(d, t) > 0) {
        if (fails < 5) mpfr_printf("%s FAIL chain %d step %d: |err| = %.6Re > rad = %.6Re\n", name, c, n, d, t);
        fails++;
      }
      if (x.r > 0 && x.m.x[0] != 0) {
        double l = std::log2((double)x.r / std::fabs((double)x.m.x[0]));
        if (l > lg[n]) lg[n] = l;
        double rr = mpfr_get_d(d, MPFR_RNDN) / (double)x.r;
        if (rr > worst_ratio) worst_ratio = rr;
      }
    }
  }
  std::printf("%-8s K=%d p=%d: %ld checks, %ld failures; max |err|/rad = %.3g; correct bits (min over chains):",
              name, K, p, checks, fails, worst_ratio);
  for (int n : {0, 9, 99, len - 1}) if (n < len) std::printf("  n=%d: %.1f", n + 1, -lg[n]);
  std::printf("  (Kp = %d)\n", K * p);
  mpfr_clears(ex, ey, em, d, t, (mpfr_ptr)0);
  return fails ? 1 : 0;
}

int main(int argc, char **argv) {
  int chains = argc > 1 ? std::atoi(argv[1]) : 200, len = argc > 2 ? std::atoi(argv[2]) : 1000;
  int bad = 0;
  bad += run<dd_real>("dd_real", chains, len); bad += run<td_real>("td_real", chains, len);
  bad += run<qd_real>("qd_real", chains, len); bad += run<ds_real>("ds_real", chains, len);
  bad += run<ts_real>("ts_real", chains, len); bad += run<qs_real>("qs_real", chains, len);
  std::printf(bad ? "ball_test FAILED\n" : "ball_test passed\n");
  return bad;
}

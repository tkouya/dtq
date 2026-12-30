# dtq: Double-double, Triple-double, and Quadruple-double precision arithmetic on CPU
================================================
DTQ Version 0.0.5
Copyright (C) 2026 Tomonori Kouya
based on QD library Version 2.13
================================================

dtq is an extension of the QD library (Yozo Hida, Xiaoye S. Li, David H.
Bailey; LBNL) that provides multi-precision floating-point types implemented
as unevaluated sums of IEEE-754 values.

Double-based types (each limb is an IEEE-754 double):

  * dd_real - double-double  (~32 decimal digits, ~106-bit significand)
  * td_real - triple-double  (~47 decimal digits, ~156-bit significand)
  * qd_real - quad-double    (~63 decimal digits, ~212-bit significand)

Float-based types (each limb is an IEEE-754 single, added in 0.0.2):

  * ds_real - double-single  (~14 decimal digits)
  * ts_real - triple-single  (~21 decimal digits)
  * qs_real - quad-single    (~28 decimal digits)

The td_real / ts_real / ds_real / qs_real types are new in this package;
dd_real and qd_real follow the original QD interface so existing QD-based
code should compile unchanged.

A short usage guide is shipped under [docs/](docs/):

  * [docs/DTQ_QUICKREF.en.md](docs/DTQ_QUICKREF.en.md) - English
  * [docs/DTQ_QUICKREF.ja.md](docs/DTQ_QUICKREF.ja.md) - Japanese

For the GPU (CUDA) counterpart, see the separate `gdtq` package.

**New in 0.0.5:** addition and multiplication of all six classes
are now branch-free networks whose error bounds and output non-overlap
are machine-proved in Rocq/Flocq.  `operator+` has an error bound relative to |a+b|
(DW/TW: the Accurate version; QW: the current MultiFloats.jl add444), `fast_add(a, b)`
the Fast version (FMA-type network), and `operator*` the current
MultiFloats.jl multiplication.  The kernels in `include/qd/dtq_proved.h`
are generated from the Rocq definitions.  `-DDTQ_LEGACY_ADDMUL` restores
the 0.0.4 routines.  Division, square root and the mixed operations with
double/float/dd_real are proved as well.  See NEWS.
The proofs and the scripts to re-check them are published separately at
https://github.com/tkouya/dtq-proofs (release dtq-0.0.5).

**Fast or Accurate:** for speed, use `fma(a, b, c)` wherever a product
is added (its error is never worse in order than `a*b + c`), and `fast_add`
where no cancellation can occur.  The
default `+`/`-` stay Accurate, so that differences of nearly equal values keep
their relative accuracy.  `-DDTQ_FAST_ADD` (off by default; define it for
the whole build) makes the DW (dd_real / ds_real) `+`/`-` Fast; then a - b has no error
bound relative to |a-b| under cancellation.  See NEWS.

**Special values:** like QD and MultiFloats.jl, the arithmetic has no
special-value handling (it is branch-free by design).  For inf/NaN inputs
and on overflow the result is unspecified (usually NaN); a non-finite input
always gives a non-finite result.  The error bounds assume finite values
without overflow (and, for the products and quotients, no underflow).

**New in 0.0.4:** new table-driven elementary functions for all
six classes (dd_real max. error < 5 u^2, td/qd 6.3 u^3 / 5.6 u^4, 1.6-24x
faster than 0.0.3) and the new functions log1p (all classes) and
expm1 / log1p / asin / acos / atan / atan2 / sinh / cosh / tanh / sincosh /
asinh / acosh / atanh for the float-based classes.  See NEWS.


-----------------------------------------------------------------------
Requirements
-----------------------------------------------------------------------
  * A C++ compiler with IEEE-754 double precision (GCC, Clang, ICC, ...).
    The 0.0.4 elementary functions need a GCC-compatible C++17 compiler
    (GCC >= 7, Clang >= 5, Intel icx); otherwise configure selects the
    0.0.3 implementations.
  * GNU make.
  * (Optional) autoconf / automake / libtool, only if you want to
    regenerate ./configure from configure.ac.


-----------------------------------------------------------------------
Build and install
-----------------------------------------------------------------------
Standard autotools flow:

    ./configure
    make
    make check       # run the test suite
    sudo make install

Useful configure options:

    --prefix=DIR          install under DIR (default /usr/local)
    --enable-fma=auto     use fused multiply-add when available  (default)
    --enable-fma=no       do not use FMA
    --enable-debug        compile with -g and debug checks
    --disable-shared      build a static library only
    --enable-legacy-elementary
                          build the 0.0.3 elementary functions instead of
                          the 0.0.4 table-driven ones

Notes on floating-point flags:

  * -ffp-contract=off is added automatically for GCC/Clang.  This is
    REQUIRED: the error-free transformations used by dd_real / td_real /
    qd_real (TwoSum, TwoProd, ...) lose precision if the compiler is
    allowed to silently fuse a*b+c into an FMA.
  * On x86_64, -mfma is added automatically when supported so that the
    explicit FMA used inside the library compiles to a hardware FMA3
    instruction.  AArch64 / IA-64 / PowerPC have FMA in the base ISA.

`make dist` produces a single `.tar.xz` tarball (gzip output is disabled
by default; use `make dist-gzip` if you need a `.tar.gz`).

If ./configure does not exist (e.g. fresh checkout) or you modified
configure.ac, regenerate it with:

    autoreconf -fi


-----------------------------------------------------------------------
Using the library from C++
-----------------------------------------------------------------------
Minimal example (example.cpp):

    #include <iostream>
    #include <iomanip>
    #include <qd/dd_real.h>
    #include <qd/td_real.h>
    #include <qd/qd_real.h>
    #include <qd/fpu.h>

    int main() {
      unsigned int old_cw;
      fpu_fix_start(&old_cw);              // x86 FPU fix (no-op elsewhere)

      dd_real a = dd_real::_pi;
      td_real b = sqrt(td_real(2.0));
      qd_real c = exp(qd_real(1.0));

      std::cout << std::setprecision(dd_real::_ndigits) << "pi      = " << a << "\n";
      std::cout << std::setprecision(td_real::_ndigits) << "sqrt(2) = " << b << "\n";
      std::cout << std::setprecision(qd_real::_ndigits) << "e       = " << c << "\n";

      fpu_fix_end(&old_cw);
      return 0;
    }

Compile and link using qd-config:

    g++ `qd-config --cxxflags` example.cpp `qd-config --libs` -o example

Or by hand, after `make install`:

    g++ -O2 -ffp-contract=off example.cpp -lqd -lm -o example

The float-based types (ds_real / ts_real / qs_real) follow the same shape;
include `<qd/ds_real.h>` etc. and use `ds_real::_ndigits` for the matching
output precision. See [docs/DTQ_QUICKREF.en.md](docs/DTQ_QUICKREF.en.md) for
the full operator / function / constant list.

Effective range of the float-based types: a ds/ts/qs value carries its full
precision only while its *lowest* limb stays inside the normal range of
IEEE-754 single precision (>= 2^-126).  Since the limbs of a value x sit at
about |x|, |x|*2^-24, |x|*2^-48, |x|*2^-72, precision degrades gracefully
(about one bit per halving) once

    |x| < 2^-102  (~2.0e-31)  for ds_real,
    |x| < 2^-78   (~3.3e-24)  for ts_real,
    |x| < 2^-54   (~5.5e-17)  for qs_real,

independently of the algorithm that produced x -- this is a representation
limit of the format itself, observable e.g. as division results with errors
of tens of eps or more when the quotient falls below the threshold.  The
double-based types are unaffected in practice (the corresponding thresholds
are 2^-970 / 2^-918 / 2^-866).

When building C++ code that uses this library, always pass
-ffp-contract=off (or build through qd-config, which already does).



-----------------------------------------------------------------------
Fused multiply-add (new in 0.0.3)
-----------------------------------------------------------------------
Every precision class provides a branch-free multi-word fused
multiply-add that computes  a * b + c  as a single operation:

    dd_real / ds_real   dw_fma(a, b, c)     (double-word)
    td_real / ts_real   tw_fma(a, b, c)     (triple-word)
    qd_real / qs_real   qw_fma(a, b, c)     (quad-word)

`fma(a, b, c)` is accepted as a generic spelling for all six types, and
an overload taking the multiplier as a plain double / float is provided
as well.  The C API adds `c_dd_fma`, `c_td_fma`, `c_qd_fma` (plus the
`_dd_d` / `_td_d` / `_qd_d` variants).

The terms of the exact product a*b and the words of c are dropped into a
single straight-line accumulation network -- no branch, and no
renormalization of a*b on its own -- following the branch-free algorithms
already used by td_real::bf_add / bf_mul and qd_real::bf_add / bf_mul.

Division and square root are built on these routines:

  * `operator/` now calls `T::fma_div`, which runs the same correction
    sequence as the 0.0.2 long division but forms each residual
    r <- r - q*b with one fused operation.  The previous routines
    (`sloppy_div`, `accurate_div`) are still available, and
    -DQD_NO_FMA_DIV restores them as the default.
  * `sqrt` refines 1/sqrt(a) with Newton steps written as pairs of fused
    multiply-adds, and runs each step at the cheapest precision that can
    hold its result (double -> dd -> td -> qd).  `sqrt_legacy` keeps the
    0.0.2 implementation for comparison.

`make bench` in tests/ (or ./fma_bench) reports old-vs-new timings.  On a
Cortex-X925 with GCC 13 at -O2 the fused paths are, per operation:

    z = a*b + c    dd x1.2   td x1.2   qd x2.3   ds x1.2  ts x2.5  qs x4.1
    a / b          dd x2.0   td x2.7   qd x3.2   ds x1.0  ts x3.3  qs x3.8
    sqrt(a)        dd x1.4   td x3.2   qd x2.7   ds x1.3  ts x1.9  qs x1.5

Accuracy is unchanged: tests/fma_test.cpp checks every routine against an
exact expansion-arithmetic reference and all of them stay within a few
units in the last place.


-----------------------------------------------------------------------
Using the library from C
-----------------------------------------------------------------------
A C API is provided through <qd/c_dd.h>, <qd/c_td.h>, <qd/c_qd.h>.
Each precision is represented as a plain double array of length 2 / 3 / 4
respectively.  See tests/c_test.c for a worked example.

    #include <qd/c_qd.h>

    double a[4], b[4];
    c_qd_copy_d(2.0, a);
    c_qd_sqrt(a, b);                  /* b = sqrt(2) in quad-double */
    c_qd_write(b);

Link with -lqd (the C wrappers live in the same library).  Because the
wrappers are implemented in C++, the final link needs libstdc++; pass
`-lstdc++ -lm` after `-lqd` when driving the link with `gcc`, or simply
link with `g++`.

The float-based ds/ts/qs types do **not** have a C API; use them from C++
only.


-----------------------------------------------------------------------
Programs in tests/
-----------------------------------------------------------------------
  * qd_test    - sanity checks for dd_real, td_real, qd_real
  * pslq_test  - PSLQ integer-relation search at all four precisions
  * c_test     - exercises the C API for all three precisions
  * fma_test   - accuracy tests for dw_fma / tw_fma / qw_fma and for the
                 division and square root built on them
  * fma_bench  - old-vs-new timings for the same ("make bench")
  * qd_timer   - micro-benchmark (built via "make demo")
  * quadt_test - tanh-sinh quadrature demo (built via "make demo")
  * huge       - large-number formatting demo (built via "make demo")

Run individual programs after `make check` (or `make demo`) from the
tests/ directory, e.g.:

    ./qd_test -v          # verbose output for every precision
    ./qd_test -td         # only triple-double tests
    ./pslq_test -all -v


-----------------------------------------------------------------------
Reporting issues
-----------------------------------------------------------------------
Please send bug reports and patches to <tkouya@gmail.com>.

The original QD library is described in:

  Y. Hida, X. S. Li, D. H. Bailey, "Algorithms for Quad-Double
  Precision Floating Point Arithmetic", Proc. 15th IEEE Symposium on
  Computer Arithmetic (ARITH-15), 2001.

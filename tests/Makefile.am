LDADD = $(top_builddir)/src/libqd.la
AM_CPPFLAGS = -I$(top_builddir) -I$(top_builddir)/include -I$(top_srcdir)/include

TESTS = qd_test pslq_test c_test fma_test fma_netlist_test elem_test addmul_test mixed_test
check_PROGRAMS = qd_test pslq_test c_test fma_test fma_netlist_test elem_test addmul_test mixed_test
EXTRA_PROGRAMS = qd_timer quadt_test huge fma_bench

dist_noinst_DATA = coeff.dat

# Standalone elementary-function benchmark (built via Makefile.elem_bench).
EXTRA_DIST = elem_bench.cpp Makefile.elem_bench elem_bench_result.txt ball_test.cpp

CLEANFILES=qd_timer quadt_test huge fma_bench

qd_test_SOURCES = qd_test.cpp
pslq_test_SOURCES = pslq.h pslq_test.cpp tictoc.cpp tictoc.h
qd_timer_SOURCES = qd_timer.cpp tictoc.cpp tictoc.h
quadt_test_SOURCES = quadt_test.cpp tictoc.cpp quadt.h tictoc.h
huge_SOURCES = huge.cpp
fma_test_SOURCES = fma_test.cpp
fma_netlist_test_SOURCES = fma_netlist_test.cpp fma_paper_ref.h
elem_test_SOURCES = elem_test.cpp
addmul_test_SOURCES = addmul_test.cpp
mixed_test_SOURCES = mixed_test.cpp
fma_bench_SOURCES = fma_bench.cpp tictoc.cpp tictoc.h

c_test_SOURCES = c_test.c
c_test_LINK = $(CXXLINK)

time: qd_timer$(EXEEXT)
	./qd_timer$(EXEEXT)

bench: fma_bench$(EXEEXT)
	./fma_bench$(EXEEXT)

demo: $(check_PROGRAMS) $(EXTRA_PROGRAMS)

.PHONY: time bench demo

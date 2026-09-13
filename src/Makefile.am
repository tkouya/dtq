SRC = c_dd.cpp c_qd.cpp c_td.cpp dd_real.cpp dd_const.cpp \
      fpu.cpp qd_real.cpp qd_const.cpp td_real.cpp td_const.cpp \
      ds_real.cpp ts_real.cpp qs_real.cpp \
      util.cpp bits.cpp util.h \
      $(ELEM_SRC)

# elementary functions (dtq 0.0.4): double-double kernels, generic
# multi-word kernels, and the public wrappers
ELEM_SRC = elem_dd.cpp elem_mw.cpp \
      dd_core_exp.cpp dd_core_sincos.cpp dd_core_log.cpp dd_core_atan.cpp \
      dd_core.h dd_core_eft.h dd_core_rot.h \
      dd_core_exp_tables.h dd_core_sincos_tables.h dd_core_hyp_tables.h \
      dd_core_log_tables.h dd_core_atan_tables.h dd_core_tiny_tables.h \
      mw/mw_arith.h mw/mw_elem.h mw/mw_tables.h

lib_LTLIBRARIES = libqd.la

libqd_la_SOURCES = $(SRC)

AM_CPPFLAGS = -I$(top_builddir) -I$(top_builddir)/include -I$(top_srcdir)/include


/********************************************************************************/
/* tests/fma_paper_ref.h :                                                      */
/*   Machine-proved reference netlists of the branch-free DW/TW/QW FMA          */
/*   (T. Kouya, arXiv:2607.11391, Algorithms 1-3; appendix fma_ref.c), as a     */
/*   type-generic transcription used by the bitwise conformance test            */
/*   fma_netlist_test.cpp.  Operation order is exactly that of fma_ref.c, which */
/*   matches dwfma.fpan / twsym.fpan / qwsym.fpan:                              */
/*                                                                              */
/*     DW  17 flops  1 normalization FastTwoSum                                 */
/*     TW  72 flops  3 normalization passes (3 FastTwoSum + 1 TwoSum ... )      */
/*     QW 176 flops  5 normalization passes (10 FastTwoSum + 5 TwoSum)          */
/*                                                                              */
/*   With SAFE = 1 every FastTwoSum becomes a TwoSum (div/sqrt-safe variant,    */
/*   20 / 84 / 206 flops); the zero-folded scalar-multiplier versions must      */
/*   agree bitwise with the SAFE / standard netlist fed y = {q, 0, ...}.        */
/*                                                                              */
/* Copyright (C) 2026 Tomonori Kouya, GNU LGPL v3                               */
/********************************************************************************/
#ifndef __FMA_PAPER_REF_H
#define __FMA_PAPER_REF_H

#include <math.h>

#define FMA_PAPER_REF_DEFINE(T, SUF, FMAF)                                           \
static inline void ref_two_sum##SUF(T a, T b, T *s, T *e) {                         \
	T t; *s = a + b; t = *s - a; *e = (a - (*s - t)) + (b - t);                     \
}                                                                                   \
static inline void ref_fast_two_sum##SUF(T a, T b, T *s, T *e) {                    \
	*s = a + b; *e = b - (*s - a);                                                  \
}                                                                                   \
static inline void ref_gate##SUF(int safe, T a, T b, T *s, T *e) {                  \
	if (safe) ref_two_sum##SUF(a, b, s, e); else ref_fast_two_sum##SUF(a, b, s, e); \
}                                                                                   \
static inline void ref_two_prod##SUF(T a, T b, T *p, T *e) {                        \
	*p = a * b; *e = FMAF(a, b, -*p);                                               \
}                                                                                   \
static void ref_dwfma##SUF(int safe, T z[2], const T x[2], const T y[2], const T c[2]) { \
	T P00, E00, P01, P10, l, v, w, s, t, tp;                                        \
	ref_two_prod##SUF(x[0], y[0], &P00, &E00);                                      \
	P01 = x[0] * y[1];                                                              \
	P10 = x[1] * y[0];                                                              \
	l   = P01 + P10;                                                                \
	v   = E00 + c[1];                                                               \
	w   = v + l;                                                                    \
	ref_two_sum##SUF(P00, c[0], &s, &t);                                            \
	tp  = t + w;                                                                    \
	ref_gate##SUF(safe, s, tp, &z[0], &z[1]);                                       \
}                                                                                   \
static void ref_twfma##SUF(int safe, T z[3], const T x[3], const T y[3], const T c[3]) { \
	T P00,E00,P01,E01,P10,E10,P02,P11,P20,sg,G,A,q1,q2,q3,B,r,m1,m2,w0,w1,w2;       \
	ref_two_prod##SUF(x[0], y[0], &P00, &E00);                                      \
	ref_two_prod##SUF(x[0], y[1], &P01, &E01);                                      \
	ref_two_prod##SUF(x[1], y[0], &P10, &E10);                                      \
	P02 = x[0] * y[2];                                                              \
	P11 = x[1] * y[1];                                                              \
	P20 = x[2] * y[0];                                                              \
	sg  = (P02 + P20) + P11;                                                        \
	G   = ((E01 + E10) + sg) + c[2];                                                \
	ref_two_sum##SUF(P01, P10, &A, &q1);                                            \
	ref_two_sum##SUF(A,   E00, &A, &q2);                                            \
	ref_two_sum##SUF(A,   c[1], &A, &q3);                                           \
	G   = G + ((q1 + q2) + q3);                                                     \
	ref_two_sum##SUF(P00, c[0], &B, &r);                                            \
	ref_two_sum##SUF(r, A, &m1, &m2);                                               \
	m2  = m2 + G;                                                                   \
	ref_gate##SUF(safe, B, m1, &w0, &w1);          /* pass 1 */                     \
	ref_two_sum##SUF(w1, m2, &w1, &w2);                                             \
	ref_two_sum##SUF(w0, w1, &w0, &w1);            /* pass 2 */                     \
	ref_gate##SUF(safe, w1, w2, &w1, &w2);                                          \
	ref_gate##SUF(safe, w0, w1, &z[0], &w1);       /* pass 3 */                     \
	ref_gate##SUF(safe, w1, w2, &z[1], &z[2]);                                      \
}                                                                                   \
static void ref_qwfma##SUF(int safe, T z[4], const T x[4], const T y[4], const T c[4]) { \
	T P00,E00,P01,E01,P10,E10,P02,E02,P11,E11,P20,E20,P03,P12,P21,P30,D,B,r;        \
	T A1,f1,f2,f3,f4,A2,g1,g2,g3,g4,g5,g6,g7,g8,g9,A3,t1,t2,t3,t4,w0,w1,w2,w3;      \
	ref_two_prod##SUF(x[0], y[0], &P00, &E00);                                      \
	ref_two_prod##SUF(x[0], y[1], &P01, &E01);                                      \
	ref_two_prod##SUF(x[1], y[0], &P10, &E10);                                      \
	ref_two_prod##SUF(x[0], y[2], &P02, &E02);                                      \
	ref_two_prod##SUF(x[1], y[1], &P11, &E11);                                      \
	ref_two_prod##SUF(x[2], y[0], &P20, &E20);                                      \
	P03 = x[0] * y[3];                                                              \
	P12 = x[1] * y[2];                                                              \
	P21 = x[2] * y[1];                                                              \
	P30 = x[3] * y[0];                                                              \
	D   = (P03 + P30) + (P12 + P21);                                                \
	ref_two_sum##SUF(P00, c[0], &B, &r);                                            \
	ref_two_sum##SUF(P01, P10,  &A1, &f1);                                          \
	ref_two_sum##SUF(A1,  E00,  &A1, &f2);                                          \
	ref_two_sum##SUF(A1,  c[1], &A1, &f3);                                          \
	ref_two_sum##SUF(A1,  r,    &A1, &f4);                                          \
	ref_two_sum##SUF(P02, P20,  &A2, &g1);                                          \
	ref_two_sum##SUF(A2,  P11,  &A2, &g2);                                          \
	ref_two_sum##SUF(E01, E10,  &E01, &g4);                                         \
	ref_two_sum##SUF(A2,  E01,  &A2, &g3);                                          \
	ref_two_sum##SUF(A2,  c[2], &A2, &g5);                                          \
	ref_two_sum##SUF(A2,  f1,   &A2, &g6);                                          \
	ref_two_sum##SUF(A2,  f2,   &A2, &g7);                                          \
	ref_two_sum##SUF(A2,  f3,   &A2, &g8);                                          \
	ref_two_sum##SUF(A2,  f4,   &A2, &g9);                                          \
	t1 = E02 + E20;                                                                 \
	t2 = E11 + D;                                                                   \
	t3 = (t1 + t2) + c[3];                                                          \
	t1 = g1 + g2;                                                                   \
	t2 = g3 + g4;                                                                   \
	t1 = t1 + t2;                                                                   \
	t2 = g6 + g7;                                                                   \
	t4 = g8 + g9;                                                                   \
	t2 = t2 + t4;                                                                   \
	t1 = t1 + t2;                                                                   \
	t1 = t1 + g5;                                                                   \
	A3 = t3 + t1;                                                                   \
	ref_gate##SUF(safe, B, A1, &w0, &w1);          /* pass 1 */                     \
	ref_two_sum##SUF(w1, A2, &w1, &w2);                                             \
	ref_two_sum##SUF(w2, A3, &w2, &w3);                                             \
	ref_two_sum##SUF(w0, w1, &w0, &w1);            /* pass 2 */                     \
	ref_two_sum##SUF(w1, w2, &w1, &w2);                                             \
	ref_gate##SUF(safe, w2, w3, &w2, &w3);                                          \
	ref_two_sum##SUF(w0, w1, &w0, &w1);            /* pass 3 */                     \
	ref_gate##SUF(safe, w1, w2, &w1, &w2);                                          \
	ref_gate##SUF(safe, w2, w3, &w2, &w3);                                          \
	ref_gate##SUF(safe, w0, w1, &w0, &w1);         /* pass 4 */                     \
	ref_gate##SUF(safe, w1, w2, &w1, &w2);                                          \
	ref_gate##SUF(safe, w2, w3, &w2, &w3);                                          \
	ref_gate##SUF(safe, w0, w1, &z[0], &w1);       /* pass 5 */                     \
	ref_gate##SUF(safe, w1, w2, &z[1], &w2);                                        \
	ref_gate##SUF(safe, w2, w3, &z[2], &z[3]);                                      \
}

FMA_PAPER_REF_DEFINE(double, _d, fma)
FMA_PAPER_REF_DEFINE(float,  _f, fmaf)

#endif /* __FMA_PAPER_REF_H */

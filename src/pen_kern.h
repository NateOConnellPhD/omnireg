// Vector kernels for the penalized-regression engine: inner products and updates over the
// observations. On x86-64 with GCC or Clang an AVX2/FMA version is chosen at run time when the
// processor supports it; on 64-bit ARM (Apple silicon) NEON versions are used; otherwise plain
// loops (vectorized by the compiler at its own level).
// Four accumulators per sum shorten the dependency chain.
#ifndef OMNIREG_PEN_KERN_H
#define OMNIREG_PEN_KERN_H

#include <cstddef>
#include <cmath>
#include <algorithm>
#include <vector>

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(PENK_NO_SIMD)
#define PENK_X86 1
#include <immintrin.h>
#elif (defined(__aarch64__) || defined(_M_ARM64)) && !defined(PENK_NO_SIMD)
// 64-bit ARM (Apple silicon, Graviton, ...): NEON is part of the architecture, so no run-time check
#define PENK_NEON 1
#include <arm_neon.h>
#endif

namespace penk {

#ifdef PENK_X86
inline bool have_avx2() {
  static const bool v = [] { __builtin_cpu_init(); return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"); }();
  return v;
}
#define PENK_T __attribute__((target("avx2,fma")))
PENK_T inline double hs(__m256d s) {
  __m128d h = _mm_add_pd(_mm256_castpd256_pd128(s), _mm256_extractf128_pd(s, 1));
  return _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h)));
}
// sum a b
PENK_T inline double dot_v(const double* a, const double* b, int n) {
  __m256d s0 = _mm256_setzero_pd(), s1 = s0, s2 = s0, s3 = s0;
  int i = 0;
  for (; i + 16 <= n; i += 16) {
    s0 = _mm256_fmadd_pd(_mm256_loadu_pd(a + i), _mm256_loadu_pd(b + i), s0);
    s1 = _mm256_fmadd_pd(_mm256_loadu_pd(a + i + 4), _mm256_loadu_pd(b + i + 4), s1);
    s2 = _mm256_fmadd_pd(_mm256_loadu_pd(a + i + 8), _mm256_loadu_pd(b + i + 8), s2);
    s3 = _mm256_fmadd_pd(_mm256_loadu_pd(a + i + 12), _mm256_loadu_pd(b + i + 12), s3);
  }
  for (; i + 4 <= n; i += 4) s0 = _mm256_fmadd_pd(_mm256_loadu_pd(a + i), _mm256_loadu_pd(b + i), s0);
  double s = hs(_mm256_add_pd(_mm256_add_pd(s0, s1), _mm256_add_pd(s2, s3)));
  for (; i < n; ++i) s += a[i] * b[i];
  return s;
}
// sum w a b
PENK_T inline double dot3_v(const double* w, const double* a, const double* b, int n) {
  __m256d s0 = _mm256_setzero_pd(), s1 = s0;
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    s0 = _mm256_fmadd_pd(_mm256_mul_pd(_mm256_loadu_pd(w + i), _mm256_loadu_pd(a + i)), _mm256_loadu_pd(b + i), s0);
    s1 = _mm256_fmadd_pd(_mm256_mul_pd(_mm256_loadu_pd(w + i + 4), _mm256_loadu_pd(a + i + 4)), _mm256_loadu_pd(b + i + 4), s1);
  }
  double s = hs(_mm256_add_pd(s0, s1));
  for (; i < n; ++i) s += w[i] * a[i] * b[i];
  return s;
}
PENK_T inline double sum_v(const double* a, int n) {
  __m256d s0 = _mm256_setzero_pd(), s1 = s0;
  int i = 0;
  for (; i + 8 <= n; i += 8) { s0 = _mm256_add_pd(s0, _mm256_loadu_pd(a + i)); s1 = _mm256_add_pd(s1, _mm256_loadu_pd(a + i + 4)); }
  double s = hs(_mm256_add_pd(s0, s1));
  for (; i < n; ++i) s += a[i];
  return s;
}
// y += c x
PENK_T inline void axpy_v(double* y, double c, const double* x, int n) {
  const __m256d cv = _mm256_set1_pd(c);
  int i = 0;
  for (; i + 16 <= n; i += 16) {
    _mm256_storeu_pd(y + i, _mm256_fmadd_pd(cv, _mm256_loadu_pd(x + i), _mm256_loadu_pd(y + i)));
    _mm256_storeu_pd(y + i + 4, _mm256_fmadd_pd(cv, _mm256_loadu_pd(x + i + 4), _mm256_loadu_pd(y + i + 4)));
    _mm256_storeu_pd(y + i + 8, _mm256_fmadd_pd(cv, _mm256_loadu_pd(x + i + 8), _mm256_loadu_pd(y + i + 8)));
    _mm256_storeu_pd(y + i + 12, _mm256_fmadd_pd(cv, _mm256_loadu_pd(x + i + 12), _mm256_loadu_pd(y + i + 12)));
  }
  for (; i + 4 <= n; i += 4) _mm256_storeu_pd(y + i, _mm256_fmadd_pd(cv, _mm256_loadu_pd(x + i), _mm256_loadu_pd(y + i)));
  for (; i < n; ++i) y[i] += c * x[i];
}
// y += c0 x0 + c1 x1 + c2 x2 + c3 x3 (one read and write of y for four columns)
PENK_T inline void axpy4_v(double* y, const double* c, const double* x0, const double* x1, const double* x2, const double* x3, int n) {
  const __m256d c0 = _mm256_set1_pd(c[0]), c1 = _mm256_set1_pd(c[1]), c2 = _mm256_set1_pd(c[2]), c3 = _mm256_set1_pd(c[3]);
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    __m256d a = _mm256_loadu_pd(y + i);
    a = _mm256_fmadd_pd(c0, _mm256_loadu_pd(x0 + i), a);
    a = _mm256_fmadd_pd(c1, _mm256_loadu_pd(x1 + i), a);
    a = _mm256_fmadd_pd(c2, _mm256_loadu_pd(x2 + i), a);
    a = _mm256_fmadd_pd(c3, _mm256_loadu_pd(x3 + i), a);
    _mm256_storeu_pd(y + i, a);
  }
  for (; i < n; ++i) y[i] += c[0] * x0[i] + c[1] * x1[i] + c[2] * x2[i] + c[3] * x3[i];
}
// y += c w x
PENK_T inline void axpy3_v(double* y, double c, const double* w, const double* x, int n) {
  const __m256d cv = _mm256_set1_pd(c);
  int i = 0;
  for (; i + 16 <= n; i += 16) {
    const __m256d a0 = _mm256_mul_pd(cv, _mm256_loadu_pd(w + i)), a1 = _mm256_mul_pd(cv, _mm256_loadu_pd(w + i + 4));
    const __m256d a2 = _mm256_mul_pd(cv, _mm256_loadu_pd(w + i + 8)), a3 = _mm256_mul_pd(cv, _mm256_loadu_pd(w + i + 12));
    _mm256_storeu_pd(y + i, _mm256_fmadd_pd(a0, _mm256_loadu_pd(x + i), _mm256_loadu_pd(y + i)));
    _mm256_storeu_pd(y + i + 4, _mm256_fmadd_pd(a1, _mm256_loadu_pd(x + i + 4), _mm256_loadu_pd(y + i + 4)));
    _mm256_storeu_pd(y + i + 8, _mm256_fmadd_pd(a2, _mm256_loadu_pd(x + i + 8), _mm256_loadu_pd(y + i + 8)));
    _mm256_storeu_pd(y + i + 12, _mm256_fmadd_pd(a3, _mm256_loadu_pd(x + i + 12), _mm256_loadu_pd(y + i + 12)));
  }
  for (; i + 4 <= n; i += 4)
    _mm256_storeu_pd(y + i, _mm256_fmadd_pd(_mm256_mul_pd(cv, _mm256_loadu_pd(w + i)), _mm256_loadu_pd(x + i), _mm256_loadu_pd(y + i)));
  for (; i < n; ++i) y[i] += c * w[i] * x[i];
}
// sum w a and sum w a a in one pass
PENK_T inline void wsums_v(const double* w, const double* a, int n, double& s1, double& s2) {
  __m256d p0 = _mm256_setzero_pd(), p1 = p0, q0 = p0, q1 = p0;
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    const __m256d t0 = _mm256_mul_pd(_mm256_loadu_pd(w + i), _mm256_loadu_pd(a + i));
    const __m256d t1 = _mm256_mul_pd(_mm256_loadu_pd(w + i + 4), _mm256_loadu_pd(a + i + 4));
    p0 = _mm256_add_pd(p0, t0); p1 = _mm256_add_pd(p1, t1);
    q0 = _mm256_fmadd_pd(t0, _mm256_loadu_pd(a + i), q0); q1 = _mm256_fmadd_pd(t1, _mm256_loadu_pd(a + i + 4), q1);
  }
  double a1 = hs(_mm256_add_pd(p0, p1)), a2 = hs(_mm256_add_pd(q0, q1));
  for (; i < n; ++i) { const double t = w[i] * a[i]; a1 += t; a2 += t * a[i]; }
  s1 = a1; s2 = a2;
}
// exp over an array (|relative error| within a few units in the last place; arguments below
// -708 give 0, above 709 are clamped): round(x / ln 2) splits off a power of two, exp of the
// remainder (|r| <= ln(2) / 2) is its Taylor polynomial to degree 13, and the power of two is put
// into the exponent bits.
PENK_T inline __m256d exp4(__m256d x) {
  const __m256d hi = _mm256_set1_pd(709.0), lo = _mm256_set1_pd(-708.0);
  const __m256d under = _mm256_cmp_pd(x, lo, _CMP_LT_OQ);
  x = _mm256_min_pd(_mm256_max_pd(x, lo), hi);
  const __m256d log2e = _mm256_set1_pd(1.4426950408889634074);
  const __m256d k = _mm256_round_pd(_mm256_mul_pd(x, log2e), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
  const __m256d ln2hi = _mm256_set1_pd(6.93147180369123816490e-01), ln2lo = _mm256_set1_pd(1.90821492927058770002e-10);
  __m256d r = _mm256_fnmadd_pd(k, ln2hi, x);
  r = _mm256_fnmadd_pd(k, ln2lo, r);
  // Taylor coefficients 1/13!, ..., 1/2!, 1, 1
  __m256d p = _mm256_set1_pd(1.0 / 6227020800.0);
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 479001600.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 39916800.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 3628800.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 362880.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 40320.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 5040.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 720.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 120.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 24.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0 / 6.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(0.5));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0));
  p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(1.0));
  // 2^k: k in [-1022, 1023] after the clamp, written into the exponent field (two halves, so that
  // k = 1024 cannot arise: the clamp keeps x * log2e below 1023.9)
  const __m128i ki = _mm256_cvtpd_epi32(k);
  const __m256i k64 = _mm256_cvtepi32_epi64(ki);
  const __m256i bits = _mm256_slli_epi64(_mm256_add_epi64(k64, _mm256_set1_epi64x(1023)), 52);
  const __m256d res = _mm256_mul_pd(p, _mm256_castsi256_pd(bits));
  return _mm256_blendv_pd(res, _mm256_setzero_pd(), under);
}
// log(u) for u >= 1 (u = 1 + x of log1p): u = 2^m f with f in [sqrt(1/2), sqrt(2)), log f =
// 2 atanh(s), s = (f - 1) / (f + 1), |s| <= 0.1716, by its series to s^21
PENK_T inline __m256d log_ge1(__m256d u) {
  const __m256i ub = _mm256_castpd_si256(u);
  __m256i e = _mm256_sub_epi64(_mm256_srli_epi64(ub, 52), _mm256_set1_epi64x(1023));
  __m256d f = _mm256_castsi256_pd(_mm256_or_si256(_mm256_and_si256(ub, _mm256_set1_epi64x(0x000FFFFFFFFFFFFFLL)),
                                                  _mm256_set1_epi64x(0x3FF0000000000000LL)));     // [1, 2)
  const __m256d big = _mm256_cmp_pd(f, _mm256_set1_pd(1.4142135623730951), _CMP_GT_OQ);
  f = _mm256_blendv_pd(f, _mm256_mul_pd(f, _mm256_set1_pd(0.5)), big);
  e = _mm256_add_epi64(e, _mm256_and_si256(_mm256_castpd_si256(big), _mm256_set1_epi64x(1)));
  // e as double (values are small): via the int32 conversion of the low halves
  const __m256i perm = _mm256_permutevar8x32_epi32(e, _mm256_setr_epi32(0, 2, 4, 6, 0, 2, 4, 6));
  const __m256d ed = _mm256_cvtepi32_pd(_mm256_castsi256_si128(perm));
  const __m256d one = _mm256_set1_pd(1.0);
  const __m256d s = _mm256_div_pd(_mm256_sub_pd(f, one), _mm256_add_pd(f, one));
  const __m256d s2 = _mm256_mul_pd(s, s);
  __m256d p = _mm256_set1_pd(1.0 / 21.0);
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 19.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 17.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 15.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 13.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 11.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 9.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 7.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 5.0));
  p = _mm256_fmadd_pd(p, s2, _mm256_set1_pd(1.0 / 3.0));
  p = _mm256_fmadd_pd(p, s2, one);
  const __m256d lf = _mm256_mul_pd(_mm256_add_pd(s, s), p);
  const __m256d ln2hi = _mm256_set1_pd(6.93147180369123816490e-01), ln2lo = _mm256_set1_pd(1.90821492927058770002e-10);
  return _mm256_add_pd(_mm256_fmadd_pd(ed, ln2hi, lf), _mm256_mul_pd(ed, ln2lo));
}
// log1p(x) for x >= 0 by log(u) x / (u - 1), u = 1 + x (exact as x when u rounds to 1)
PENK_T inline __m256d log1p4(__m256d x) {
  const __m256d one = _mm256_set1_pd(1.0);
  const __m256d u = _mm256_add_pd(one, x);
  const __m256d d = _mm256_sub_pd(u, one);
  const __m256d same = _mm256_cmp_pd(d, _mm256_setzero_pd(), _CMP_EQ_OQ);
  const __m256d l = log_ge1(u);
  const __m256d r = _mm256_div_pd(_mm256_mul_pd(l, x), _mm256_blendv_pd(d, one, same));
  return _mm256_blendv_pd(r, x, same);
}
PENK_T inline void exp_v(const double* x, double* out, int n) {
  int i = 0;
  for (; i + 4 <= n; i += 4) _mm256_storeu_pd(out + i, exp4(_mm256_loadu_pd(x + i)));
  for (; i < n; ++i) out[i] = x[i] < -708.0 ? 0.0 : std::exp(std::min(x[i], 709.0));
}
PENK_T inline void log1p_v(const double* x, double* out, int n) {
  int i = 0;
  for (; i + 4 <= n; i += 4) _mm256_storeu_pd(out + i, log1p4(_mm256_loadu_pd(x + i)));
  for (; i < n; ++i) out[i] = std::log1p(x[i]);
}
// H = C' C for C n x m (column-major), H m x m (column-major, both triangles): blocks of 4 x 2
// columns with eight accumulators, so that each value loaded serves several products
PENK_T inline void syrk_v(const double* const* C, int n, int m, double* H) {
  auto col = [&](int j) { return C[j]; };
  int a = 0;
  for (; a + 4 <= m; a += 4) {
    const double *a0 = col(a), *a1 = col(a + 1), *a2 = col(a + 2), *a3 = col(a + 3);
    for (int c = a; c < m; c += 2) {
      const bool two = c + 1 < m;
      const double* c0 = col(c);
      const double* c1 = two ? col(c + 1) : c0;
      __m256d s00 = _mm256_setzero_pd(), s10 = s00, s20 = s00, s30 = s00, s01 = s00, s11 = s00, s21 = s00, s31 = s00;
      int i = 0;
      for (; i + 4 <= n; i += 4) {
        const __m256d x0 = _mm256_loadu_pd(a0 + i), x1 = _mm256_loadu_pd(a1 + i), x2 = _mm256_loadu_pd(a2 + i), x3 = _mm256_loadu_pd(a3 + i);
        const __m256d y0 = _mm256_loadu_pd(c0 + i), y1 = _mm256_loadu_pd(c1 + i);
        s00 = _mm256_fmadd_pd(x0, y0, s00); s10 = _mm256_fmadd_pd(x1, y0, s10); s20 = _mm256_fmadd_pd(x2, y0, s20); s30 = _mm256_fmadd_pd(x3, y0, s30);
        s01 = _mm256_fmadd_pd(x0, y1, s01); s11 = _mm256_fmadd_pd(x1, y1, s11); s21 = _mm256_fmadd_pd(x2, y1, s21); s31 = _mm256_fmadd_pd(x3, y1, s31);
      }
      double r[8] = {hs(s00), hs(s10), hs(s20), hs(s30), hs(s01), hs(s11), hs(s21), hs(s31)};
      for (; i < n; ++i) {
        r[0] += a0[i] * c0[i]; r[1] += a1[i] * c0[i]; r[2] += a2[i] * c0[i]; r[3] += a3[i] * c0[i];
        r[4] += a0[i] * c1[i]; r[5] += a1[i] * c1[i]; r[6] += a2[i] * c1[i]; r[7] += a3[i] * c1[i];
      }
      for (int q = 0; q < 4; ++q) {
        H[static_cast<size_t>(c) * m + a + q] = H[static_cast<size_t>(a + q) * m + c] = r[q];
        if (two) H[static_cast<size_t>(c + 1) * m + a + q] = H[static_cast<size_t>(a + q) * m + c + 1] = r[4 + q];
      }
    }
  }
  for (; a < m; ++a)
    for (int c = a; c < m; ++c) H[static_cast<size_t>(c) * m + a] = H[static_cast<size_t>(a) * m + c] = dot_v(col(a), col(c), n);
}
// out[c * ldo + r] = <A[r], B[c]> for r < na, c < nb (A, B: lists of columns of length n). The
// rows are cut into chunks so that the columns of B stay in cache while A streams; blocks of 4 x 2
// columns with eight accumulators. na must be a multiple of 4 and nb of 2 (callers pad the lists).
PENK_T inline void cross_v(const double* const* A, int na, const double* const* B, int nb, int n, double* out, int ldo) {
  const int CH = 1024;
  for (int c = 0; c < nb; ++c) std::fill(out + static_cast<size_t>(c) * ldo, out + static_cast<size_t>(c) * ldo + na, 0.0);
  for (int i0 = 0; i0 < n; i0 += CH) {
    const int i1 = std::min(n, i0 + CH);
    for (int r = 0; r < na; r += 4) {
      const double *a0 = A[r], *a1 = A[r + 1], *a2 = A[r + 2], *a3 = A[r + 3];
      for (int c = 0; c < nb; c += 2) {
        const double *c0 = B[c], *c1 = B[c + 1];
        __m256d s00 = _mm256_setzero_pd(), s10 = s00, s20 = s00, s30 = s00, s01 = s00, s11 = s00, s21 = s00, s31 = s00;
        int i = i0;
        for (; i + 4 <= i1; i += 4) {
          const __m256d x0 = _mm256_loadu_pd(a0 + i), x1 = _mm256_loadu_pd(a1 + i), x2 = _mm256_loadu_pd(a2 + i), x3 = _mm256_loadu_pd(a3 + i);
          const __m256d y0 = _mm256_loadu_pd(c0 + i), y1 = _mm256_loadu_pd(c1 + i);
          s00 = _mm256_fmadd_pd(x0, y0, s00); s10 = _mm256_fmadd_pd(x1, y0, s10); s20 = _mm256_fmadd_pd(x2, y0, s20); s30 = _mm256_fmadd_pd(x3, y0, s30);
          s01 = _mm256_fmadd_pd(x0, y1, s01); s11 = _mm256_fmadd_pd(x1, y1, s11); s21 = _mm256_fmadd_pd(x2, y1, s21); s31 = _mm256_fmadd_pd(x3, y1, s31);
        }
        double rr[8] = {hs(s00), hs(s10), hs(s20), hs(s30), hs(s01), hs(s11), hs(s21), hs(s31)};
        for (; i < i1; ++i) {
          rr[0] += a0[i] * c0[i]; rr[1] += a1[i] * c0[i]; rr[2] += a2[i] * c0[i]; rr[3] += a3[i] * c0[i];
          rr[4] += a0[i] * c1[i]; rr[5] += a1[i] * c1[i]; rr[6] += a2[i] * c1[i]; rr[7] += a3[i] * c1[i];
        }
        double* o0 = out + static_cast<size_t>(c) * ldo + r;
        double* o1 = out + static_cast<size_t>(c + 1) * ldo + r;
        for (int q = 0; q < 4; ++q) { o0[q] += rr[q]; o1[q] += rr[4 + q]; }
      }
    }
  }
}
// four inner products of a with b0..b3
PENK_T inline void dot4_v(const double* a, const double* b0, const double* b1, const double* b2, const double* b3, int n, double* o) {
  __m256d s0 = _mm256_setzero_pd(), s1 = s0, s2 = s0, s3 = s0;
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    const __m256d av = _mm256_loadu_pd(a + i);
    s0 = _mm256_fmadd_pd(av, _mm256_loadu_pd(b0 + i), s0);
    s1 = _mm256_fmadd_pd(av, _mm256_loadu_pd(b1 + i), s1);
    s2 = _mm256_fmadd_pd(av, _mm256_loadu_pd(b2 + i), s2);
    s3 = _mm256_fmadd_pd(av, _mm256_loadu_pd(b3 + i), s3);
  }
  double t0 = hs(s0), t1 = hs(s1), t2 = hs(s2), t3 = hs(s3);
  for (; i < n; ++i) { t0 += a[i] * b0[i]; t1 += a[i] * b1[i]; t2 += a[i] * b2[i]; t3 += a[i] * b3[i]; }
  o[0] = t0; o[1] = t1; o[2] = t2; o[3] = t3;
}
#endif

#ifdef PENK_NEON
// The same kernels on two-lane NEON registers. Eight independent accumulators (sixteen values)
// cover the latency of the multiply-adds on wide cores.
typedef float64x2_t v2d;
inline v2d ld(const double* p) { return vld1q_f64(p); }
inline v2d bc(double v) { return vdupq_n_f64(v); }
inline double hsum(v2d s) { return vaddvq_f64(s); }
inline double dot_n(const double* a, const double* b, int n) {
  v2d s0 = bc(0.0), s1 = s0, s2 = s0, s3 = s0, s4 = s0, s5 = s0, s6 = s0, s7 = s0;
  int i = 0;
  for (; i + 16 <= n; i += 16) {
    s0 = vfmaq_f64(s0, ld(a + i), ld(b + i));           s1 = vfmaq_f64(s1, ld(a + i + 2), ld(b + i + 2));
    s2 = vfmaq_f64(s2, ld(a + i + 4), ld(b + i + 4));   s3 = vfmaq_f64(s3, ld(a + i + 6), ld(b + i + 6));
    s4 = vfmaq_f64(s4, ld(a + i + 8), ld(b + i + 8));   s5 = vfmaq_f64(s5, ld(a + i + 10), ld(b + i + 10));
    s6 = vfmaq_f64(s6, ld(a + i + 12), ld(b + i + 12)); s7 = vfmaq_f64(s7, ld(a + i + 14), ld(b + i + 14));
  }
  for (; i + 2 <= n; i += 2) s0 = vfmaq_f64(s0, ld(a + i), ld(b + i));
  double s = hsum(vaddq_f64(vaddq_f64(vaddq_f64(s0, s1), vaddq_f64(s2, s3)), vaddq_f64(vaddq_f64(s4, s5), vaddq_f64(s6, s7))));
  for (; i < n; ++i) s += a[i] * b[i];
  return s;
}
inline double dot3_n(const double* w, const double* a, const double* b, int n) {
  v2d s0 = bc(0.0), s1 = s0, s2 = s0, s3 = s0;
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    s0 = vfmaq_f64(s0, vmulq_f64(ld(w + i), ld(a + i)), ld(b + i));
    s1 = vfmaq_f64(s1, vmulq_f64(ld(w + i + 2), ld(a + i + 2)), ld(b + i + 2));
    s2 = vfmaq_f64(s2, vmulq_f64(ld(w + i + 4), ld(a + i + 4)), ld(b + i + 4));
    s3 = vfmaq_f64(s3, vmulq_f64(ld(w + i + 6), ld(a + i + 6)), ld(b + i + 6));
  }
  double s = hsum(vaddq_f64(vaddq_f64(s0, s1), vaddq_f64(s2, s3)));
  for (; i < n; ++i) s += w[i] * a[i] * b[i];
  return s;
}
inline double sum_n(const double* a, int n) {
  v2d s0 = bc(0.0), s1 = s0, s2 = s0, s3 = s0;
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    s0 = vaddq_f64(s0, ld(a + i)); s1 = vaddq_f64(s1, ld(a + i + 2));
    s2 = vaddq_f64(s2, ld(a + i + 4)); s3 = vaddq_f64(s3, ld(a + i + 6));
  }
  double s = hsum(vaddq_f64(vaddq_f64(s0, s1), vaddq_f64(s2, s3)));
  for (; i < n; ++i) s += a[i];
  return s;
}
inline void axpy_n(double* y, double c, const double* x, int n) {
  const v2d cv = bc(c);
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    vst1q_f64(y + i, vfmaq_f64(ld(y + i), cv, ld(x + i)));
    vst1q_f64(y + i + 2, vfmaq_f64(ld(y + i + 2), cv, ld(x + i + 2)));
    vst1q_f64(y + i + 4, vfmaq_f64(ld(y + i + 4), cv, ld(x + i + 4)));
    vst1q_f64(y + i + 6, vfmaq_f64(ld(y + i + 6), cv, ld(x + i + 6)));
  }
  for (; i + 2 <= n; i += 2) vst1q_f64(y + i, vfmaq_f64(ld(y + i), cv, ld(x + i)));
  for (; i < n; ++i) y[i] += c * x[i];
}
inline void axpy4_n(double* y, const double* c, const double* x0, const double* x1, const double* x2, const double* x3, int n) {
  const v2d c0 = bc(c[0]), c1 = bc(c[1]), c2 = bc(c[2]), c3 = bc(c[3]);
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    v2d a = ld(y + i), b = ld(y + i + 2);
    a = vfmaq_f64(a, c0, ld(x0 + i)); b = vfmaq_f64(b, c0, ld(x0 + i + 2));
    a = vfmaq_f64(a, c1, ld(x1 + i)); b = vfmaq_f64(b, c1, ld(x1 + i + 2));
    a = vfmaq_f64(a, c2, ld(x2 + i)); b = vfmaq_f64(b, c2, ld(x2 + i + 2));
    a = vfmaq_f64(a, c3, ld(x3 + i)); b = vfmaq_f64(b, c3, ld(x3 + i + 2));
    vst1q_f64(y + i, a); vst1q_f64(y + i + 2, b);
  }
  for (; i < n; ++i) y[i] += c[0] * x0[i] + c[1] * x1[i] + c[2] * x2[i] + c[3] * x3[i];
}
inline void axpy3_n(double* y, double c, const double* w, const double* x, int n) {
  const v2d cv = bc(c);
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    vst1q_f64(y + i, vfmaq_f64(ld(y + i), vmulq_f64(cv, ld(w + i)), ld(x + i)));
    vst1q_f64(y + i + 2, vfmaq_f64(ld(y + i + 2), vmulq_f64(cv, ld(w + i + 2)), ld(x + i + 2)));
    vst1q_f64(y + i + 4, vfmaq_f64(ld(y + i + 4), vmulq_f64(cv, ld(w + i + 4)), ld(x + i + 4)));
    vst1q_f64(y + i + 6, vfmaq_f64(ld(y + i + 6), vmulq_f64(cv, ld(w + i + 6)), ld(x + i + 6)));
  }
  for (; i + 2 <= n; i += 2) vst1q_f64(y + i, vfmaq_f64(ld(y + i), vmulq_f64(cv, ld(w + i)), ld(x + i)));
  for (; i < n; ++i) y[i] += c * w[i] * x[i];
}
inline void wsums_n(const double* w, const double* a, int n, double& s1, double& s2) {
  v2d p0 = bc(0.0), p1 = p0, q0 = p0, q1 = p0;
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    const v2d a0 = ld(a + i), a1 = ld(a + i + 2);
    const v2d t0 = vmulq_f64(ld(w + i), a0), t1 = vmulq_f64(ld(w + i + 2), a1);
    p0 = vaddq_f64(p0, t0); p1 = vaddq_f64(p1, t1);
    q0 = vfmaq_f64(q0, t0, a0); q1 = vfmaq_f64(q1, t1, a1);
  }
  double c1 = hsum(vaddq_f64(p0, p1)), c2 = hsum(vaddq_f64(q0, q1));
  for (; i < n; ++i) { const double t = w[i] * a[i]; c1 += t; c2 += t * a[i]; }
  s1 = c1; s2 = c2;
}
// exp and log1p as the AVX2 versions (same reductions and polynomials)
inline v2d exp2d(v2d x) {
  const v2d hi = bc(709.0), lo = bc(-708.0);
  const uint64x2_t under = vcltq_f64(x, lo);
  x = vminq_f64(vmaxq_f64(x, lo), hi);
  const v2d k = vrndnq_f64(vmulq_f64(x, bc(1.4426950408889634074)));
  v2d r = vfmsq_f64(x, k, bc(6.93147180369123816490e-01));
  r = vfmsq_f64(r, k, bc(1.90821492927058770002e-10));
  v2d p = bc(1.0 / 6227020800.0);
  p = vfmaq_f64(bc(1.0 / 479001600.0), p, r);
  p = vfmaq_f64(bc(1.0 / 39916800.0), p, r);
  p = vfmaq_f64(bc(1.0 / 3628800.0), p, r);
  p = vfmaq_f64(bc(1.0 / 362880.0), p, r);
  p = vfmaq_f64(bc(1.0 / 40320.0), p, r);
  p = vfmaq_f64(bc(1.0 / 5040.0), p, r);
  p = vfmaq_f64(bc(1.0 / 720.0), p, r);
  p = vfmaq_f64(bc(1.0 / 120.0), p, r);
  p = vfmaq_f64(bc(1.0 / 24.0), p, r);
  p = vfmaq_f64(bc(1.0 / 6.0), p, r);
  p = vfmaq_f64(bc(0.5), p, r);
  p = vfmaq_f64(bc(1.0), p, r);
  p = vfmaq_f64(bc(1.0), p, r);
  const int64x2_t bits = vshlq_n_s64(vaddq_s64(vcvtq_s64_f64(k), vdupq_n_s64(1023)), 52);
  const v2d res = vmulq_f64(p, vreinterpretq_f64_s64(bits));
  return vbslq_f64(under, bc(0.0), res);
}
inline v2d log_ge1_2d(v2d u) {
  const uint64x2_t ub = vreinterpretq_u64_f64(u);
  int64x2_t e = vsubq_s64(vreinterpretq_s64_u64(vshrq_n_u64(ub, 52)), vdupq_n_s64(1023));
  v2d f = vreinterpretq_f64_u64(vorrq_u64(vandq_u64(ub, vdupq_n_u64(0x000FFFFFFFFFFFFFULL)), vdupq_n_u64(0x3FF0000000000000ULL)));
  const uint64x2_t big = vcgtq_f64(f, bc(1.4142135623730951));
  f = vbslq_f64(big, vmulq_f64(f, bc(0.5)), f);
  e = vaddq_s64(e, vreinterpretq_s64_u64(vandq_u64(big, vdupq_n_u64(1))));
  const v2d ed = vcvtq_f64_s64(e);
  const v2d one = bc(1.0);
  const v2d s = vdivq_f64(vsubq_f64(f, one), vaddq_f64(f, one));
  const v2d s2 = vmulq_f64(s, s);
  v2d p = bc(1.0 / 21.0);
  p = vfmaq_f64(bc(1.0 / 19.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 17.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 15.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 13.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 11.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 9.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 7.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 5.0), p, s2);
  p = vfmaq_f64(bc(1.0 / 3.0), p, s2);
  p = vfmaq_f64(one, p, s2);
  const v2d lf = vmulq_f64(vaddq_f64(s, s), p);
  return vaddq_f64(vfmaq_f64(lf, ed, bc(6.93147180369123816490e-01)), vmulq_f64(ed, bc(1.90821492927058770002e-10)));
}
inline v2d log1p2d(v2d x) {
  const v2d one = bc(1.0);
  const v2d u = vaddq_f64(one, x);
  const v2d d = vsubq_f64(u, one);
  const uint64x2_t same = vceqq_f64(d, bc(0.0));
  const v2d l = log_ge1_2d(u);
  const v2d r = vdivq_f64(vmulq_f64(l, x), vbslq_f64(same, one, d));
  return vbslq_f64(same, x, r);
}
inline void exp_n(const double* x, double* out, int n) {
  int i = 0;
  for (; i + 2 <= n; i += 2) vst1q_f64(out + i, exp2d(ld(x + i)));
  for (; i < n; ++i) out[i] = x[i] < -708.0 ? 0.0 : std::exp(std::min(x[i], 709.0));
}
inline void log1p_n(const double* x, double* out, int n) {
  int i = 0;
  for (; i + 2 <= n; i += 2) vst1q_f64(out + i, log1p2d(ld(x + i)));
  for (; i < n; ++i) out[i] = std::log1p(x[i]);
}
// blocks of 4 x 2 columns, two lanes of rows: eight accumulators
inline void block42_n(const double* a0, const double* a1, const double* a2, const double* a3, const double* c0, const double* c1,
                      int i0, int i1, double* r) {
  v2d s00 = bc(0.0), s10 = s00, s20 = s00, s30 = s00, s01 = s00, s11 = s00, s21 = s00, s31 = s00;
  int i = i0;
  for (; i + 2 <= i1; i += 2) {
    const v2d x0 = ld(a0 + i), x1 = ld(a1 + i), x2 = ld(a2 + i), x3 = ld(a3 + i);
    const v2d y0 = ld(c0 + i), y1 = ld(c1 + i);
    s00 = vfmaq_f64(s00, x0, y0); s10 = vfmaq_f64(s10, x1, y0); s20 = vfmaq_f64(s20, x2, y0); s30 = vfmaq_f64(s30, x3, y0);
    s01 = vfmaq_f64(s01, x0, y1); s11 = vfmaq_f64(s11, x1, y1); s21 = vfmaq_f64(s21, x2, y1); s31 = vfmaq_f64(s31, x3, y1);
  }
  r[0] = hsum(s00); r[1] = hsum(s10); r[2] = hsum(s20); r[3] = hsum(s30);
  r[4] = hsum(s01); r[5] = hsum(s11); r[6] = hsum(s21); r[7] = hsum(s31);
  for (; i < i1; ++i) {
    r[0] += a0[i] * c0[i]; r[1] += a1[i] * c0[i]; r[2] += a2[i] * c0[i]; r[3] += a3[i] * c0[i];
    r[4] += a0[i] * c1[i]; r[5] += a1[i] * c1[i]; r[6] += a2[i] * c1[i]; r[7] += a3[i] * c1[i];
  }
}
inline void syrk_n(const double* const* C, int n, int m, double* H) {
  auto col = [&](int j) { return C[j]; };
  int a = 0;
  double r[8];
  for (; a + 4 <= m; a += 4) {
    for (int c = a; c < m; c += 2) {
      const bool two = c + 1 < m;
      block42_n(col(a), col(a + 1), col(a + 2), col(a + 3), col(c), two ? col(c + 1) : col(c), 0, n, r);
      for (int q = 0; q < 4; ++q) {
        H[static_cast<size_t>(c) * m + a + q] = H[static_cast<size_t>(a + q) * m + c] = r[q];
        if (two) H[static_cast<size_t>(c + 1) * m + a + q] = H[static_cast<size_t>(a + q) * m + c + 1] = r[4 + q];
      }
    }
  }
  for (; a < m; ++a)
    for (int c = a; c < m; ++c) H[static_cast<size_t>(c) * m + a] = H[static_cast<size_t>(a) * m + c] = dot_n(col(a), col(c), n);
}
inline void cross_n(const double* const* A, int na, const double* const* B, int nb, int n, double* out, int ldo) {
  const int CH = 1024;
  double rr[8];
  for (int c = 0; c < nb; ++c) std::fill(out + static_cast<size_t>(c) * ldo, out + static_cast<size_t>(c) * ldo + na, 0.0);
  for (int i0 = 0; i0 < n; i0 += CH) {
    const int i1 = std::min(n, i0 + CH);
    for (int r = 0; r < na; r += 4)
      for (int c = 0; c < nb; c += 2) {
        block42_n(A[r], A[r + 1], A[r + 2], A[r + 3], B[c], B[c + 1], i0, i1, rr);
        double* o0 = out + static_cast<size_t>(c) * ldo + r;
        double* o1 = out + static_cast<size_t>(c + 1) * ldo + r;
        for (int q = 0; q < 4; ++q) { o0[q] += rr[q]; o1[q] += rr[4 + q]; }
      }
  }
}
inline void dot4_n(const double* a, const double* b0, const double* b1, const double* b2, const double* b3, int n, double* o) {
  v2d s0 = bc(0.0), s1 = s0, s2 = s0, s3 = s0, t0 = s0, t1 = s0, t2 = s0, t3 = s0;
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    const v2d av = ld(a + i), aw = ld(a + i + 2);
    s0 = vfmaq_f64(s0, av, ld(b0 + i)); t0 = vfmaq_f64(t0, aw, ld(b0 + i + 2));
    s1 = vfmaq_f64(s1, av, ld(b1 + i)); t1 = vfmaq_f64(t1, aw, ld(b1 + i + 2));
    s2 = vfmaq_f64(s2, av, ld(b2 + i)); t2 = vfmaq_f64(t2, aw, ld(b2 + i + 2));
    s3 = vfmaq_f64(s3, av, ld(b3 + i)); t3 = vfmaq_f64(t3, aw, ld(b3 + i + 2));
  }
  double u0 = hsum(vaddq_f64(s0, t0)), u1 = hsum(vaddq_f64(s1, t1)), u2 = hsum(vaddq_f64(s2, t2)), u3 = hsum(vaddq_f64(s3, t3));
  for (; i < n; ++i) { u0 += a[i] * b0[i]; u1 += a[i] * b1[i]; u2 += a[i] * b2[i]; u3 += a[i] * b3[i]; }
  o[0] = u0; o[1] = u1; o[2] = u2; o[3] = u3;
}
#endif

inline double dot_s(const double* a, const double* b, int n) {
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0; int i = 0;
  for (; i + 4 <= n; i += 4) { s0 += a[i] * b[i]; s1 += a[i + 1] * b[i + 1]; s2 += a[i + 2] * b[i + 2]; s3 += a[i + 3] * b[i + 3]; }
  for (; i < n; ++i) s0 += a[i] * b[i];
  return (s0 + s1) + (s2 + s3);
}
inline double dot3_s(const double* w, const double* a, const double* b, int n) {
  double s0 = 0, s1 = 0; int i = 0;
  for (; i + 2 <= n; i += 2) { s0 += w[i] * a[i] * b[i]; s1 += w[i + 1] * a[i + 1] * b[i + 1]; }
  for (; i < n; ++i) s0 += w[i] * a[i] * b[i];
  return s0 + s1;
}
inline double sum_s(const double* a, int n) {
  double s0 = 0, s1 = 0; int i = 0;
  for (; i + 2 <= n; i += 2) { s0 += a[i]; s1 += a[i + 1]; }
  for (; i < n; ++i) s0 += a[i];
  return s0 + s1;
}

// sum_e a[e] * r[idx[e]] over e in [e0, e1): sparse inner product with four accumulators (a single
// running sum would serialize on the latency of each multiply-add)
inline double sdot(const double* a, const int* idx, const double* r, int e0, int e1) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int e = e0;
  for (; e + 4 <= e1; e += 4) {
    s0 += a[e] * r[idx[e]]; s1 += a[e + 1] * r[idx[e + 1]];
    s2 += a[e + 2] * r[idx[e + 2]]; s3 += a[e + 3] * r[idx[e + 3]];
  }
  for (; e < e1; ++e) s0 += a[e] * r[idx[e]];
  return (s0 + s1) + (s2 + s3);
}
// sums of a[e] and a[e]^2
inline void ssums(const double* a, int e0, int e1, double& s1, double& s2) {
  double a0 = 0.0, a1 = 0.0, c0 = 0.0, c1 = 0.0;
  int e = e0;
  for (; e + 2 <= e1; e += 2) { a0 += a[e]; a1 += a[e + 1]; c0 += a[e] * a[e]; c1 += a[e + 1] * a[e + 1]; }
  for (; e < e1; ++e) { a0 += a[e]; c0 += a[e] * a[e]; }
  s1 = a0 + a1; s2 = c0 + c1;
}

inline double dot(const double* a, const double* b, int n) {
#ifdef PENK_X86
  if (have_avx2()) return dot_v(a, b, n);
#elif defined(PENK_NEON)
  return dot_n(a, b, n);
#endif
  return dot_s(a, b, n);
}
inline double dot3(const double* w, const double* a, const double* b, int n) {
#ifdef PENK_X86
  if (have_avx2()) return dot3_v(w, a, b, n);
#elif defined(PENK_NEON)
  return dot3_n(w, a, b, n);
#endif
  return dot3_s(w, a, b, n);
}
inline double sum(const double* a, int n) {
#ifdef PENK_X86
  if (have_avx2()) return sum_v(a, n);
#elif defined(PENK_NEON)
  return sum_n(a, n);
#endif
  return sum_s(a, n);
}
inline void axpy(double* y, double c, const double* x, int n) {
#ifdef PENK_X86
  if (have_avx2()) { axpy_v(y, c, x, n); return; }
#elif defined(PENK_NEON)
  axpy_n(y, c, x, n); return;
#endif
  for (int i = 0; i < n; ++i) y[i] += c * x[i];
}
inline void axpy4(double* y, const double* c, const double* x0, const double* x1, const double* x2, const double* x3, int n) {
#ifdef PENK_X86
  if (have_avx2()) { axpy4_v(y, c, x0, x1, x2, x3, n); return; }
#elif defined(PENK_NEON)
  axpy4_n(y, c, x0, x1, x2, x3, n); return;
#endif
  for (int i = 0; i < n; ++i) y[i] += c[0] * x0[i] + c[1] * x1[i] + c[2] * x2[i] + c[3] * x3[i];
}
inline void axpy3(double* y, double c, const double* w, const double* x, int n) {
#ifdef PENK_X86
  if (have_avx2()) { axpy3_v(y, c, w, x, n); return; }
#elif defined(PENK_NEON)
  axpy3_n(y, c, w, x, n); return;
#endif
  for (int i = 0; i < n; ++i) y[i] += c * w[i] * x[i];
}
inline void wsums(const double* w, const double* a, int n, double& s1, double& s2) {
#ifdef PENK_X86
  if (have_avx2()) { wsums_v(w, a, n, s1, s2); return; }
#elif defined(PENK_NEON)
  wsums_n(w, a, n, s1, s2); return;
#endif
  double a1 = 0.0, a2 = 0.0;
  for (int i = 0; i < n; ++i) { const double t = w[i] * a[i]; a1 += t; a2 += t * a[i]; }
  s1 = a1; s2 = a2;
}
// exp of an array (arguments below -708 give 0, above 709 are clamped) and log1p of an array of
// nonnegative values
inline void vexp(const double* x, double* out, int n) {
#ifdef PENK_X86
  if (have_avx2()) { exp_v(x, out, n); return; }
#elif defined(PENK_NEON)
  exp_n(x, out, n); return;
#endif
  for (int i = 0; i < n; ++i) out[i] = x[i] < -708.0 ? 0.0 : std::exp(std::min(x[i], 709.0));
}
inline void vlog1p(const double* x, double* out, int n) {
#ifdef PENK_X86
  if (have_avx2()) { log1p_v(x, out, n); return; }
#elif defined(PENK_NEON)
  log1p_n(x, out, n); return;
#endif
  for (int i = 0; i < n; ++i) out[i] = std::log1p(x[i]);
}
// H = C'C (m x m) for the columns C[0..m-1] of length n, wherever they are stored
inline void syrk_cols(const double* const* C, int n, int m, double* H) {
#ifdef PENK_X86
  if (have_avx2()) { syrk_v(C, n, m, H); return; }
#elif defined(PENK_NEON)
  syrk_n(C, n, m, H); return;
#endif
  for (int a = 0; a < m; ++a)
    for (int c = a; c < m; ++c) H[static_cast<size_t>(c) * m + a] = H[static_cast<size_t>(a) * m + c] = dot_s(C[a], C[c], n);
}
// the same for an n x m column-major matrix
inline void syrk(const double* C, int n, int m, double* H) {
  std::vector<const double*> cp(m);
  for (int j = 0; j < m; ++j) cp[j] = C + static_cast<size_t>(j) * n;
  syrk_cols(cp.data(), n, m, H);
}
// all inner products of the columns in A with those in B (see cross_v; any na, nb)
inline void cross(const double* const* A, int na, const double* const* B, int nb, int n, double* out, int ldo) {
  if (na == 0 || nb == 0) return;
#if defined(PENK_X86) || defined(PENK_NEON)
#ifdef PENK_X86
  const bool vec = have_avx2();
  auto kern = cross_v;
#else
  const bool vec = true;
  auto kern = cross_n;
#endif
  if (vec) {
    const int na4 = (na + 3) / 4 * 4, nb2 = (nb + 1) / 2 * 2;
    if (na4 == na && nb2 == nb) { kern(A, na, B, nb, n, out, ldo); return; }
    std::vector<const double*> AA(A, A + na), BB(B, B + nb);
    AA.resize(na4, A[na - 1]); BB.resize(nb2, B[nb - 1]);
    std::vector<double> o(static_cast<size_t>(na4) * nb2);
    kern(AA.data(), na4, BB.data(), nb2, n, o.data(), na4);
    for (int c = 0; c < nb; ++c) std::copy(o.data() + static_cast<size_t>(c) * na4, o.data() + static_cast<size_t>(c) * na4 + na, out + static_cast<size_t>(c) * ldo);
    return;
  }
#endif
  for (int c = 0; c < nb; ++c) for (int r = 0; r < na; ++r) out[static_cast<size_t>(c) * ldo + r] = dot_s(A[r], B[c], n);
}
inline void dot4(const double* a, const double* b0, const double* b1, const double* b2, const double* b3, int n, double* o) {
#ifdef PENK_X86
  if (have_avx2()) { dot4_v(a, b0, b1, b2, b3, n, o); return; }
#elif defined(PENK_NEON)
  dot4_n(a, b0, b1, b2, b3, n, o); return;
#endif
  o[0] = dot_s(a, b0, n); o[1] = dot_s(a, b1, n); o[2] = dot_s(a, b2, n); o[3] = dot_s(a, b3, n);
}

}  // namespace penk
#endif

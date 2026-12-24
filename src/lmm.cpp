// omnireg engine: mixed and fixed-effects models by profiled (RE)ML (Gaussian) and Laplace / adaptive quadrature (other families),
// with analytic gradients. GLMM families: binomial (logit, probit, cloglog), Poisson (log),
// negative binomial NB2 (log), Gamma (log), beta (logit), ordinal cumulative (logit, probit, cloglog).
// Extra family parameters (dispersion, thresholds) are optimized jointly with exact gradients.
//
// Shared machinery for M = Lambda' Z'WZ Lambda + I (W = I for LMMs):
//  * Z'WZ is kept as dense k x k' blocks between random-effect units ("units" = level of a term),
//    built from integer codes; cross-term blocks are found by bucketing rows on one factor.
//  * Two factorizations: a sparse Cholesky with a fixed pattern (AMD once), or a block path for
//    crossed designs (block-diagonal elimination of the factor with most levels, dense Schur
//    complement for the rest).
//  * The selected inverse (entries of M^{-1} on the block pattern) gives every trace term needed
//    by the gradients.
// LMM: profiled (RE)ML deviance and gradient. GLMM: Laplace deviance after PIRLS for the
// conditional modes, gradient over (theta, beta) by the envelope theorem plus one adjoint solve.

// [[Rcpp::depends(RcppEigen)]]
#define USE_FC_LEN_T
#include <RcppEigen.h>
#include <R_ext/Lapack.h>
#include <R_ext/BLAS.h>
#include "omni_la.h"
#include "pen_kern.h"
#ifndef FCONE
#define FCONE
#endif
#include <R_ext/Applic.h>
#include <algorithm>
#include <functional>
#include <thread>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
// threads for the per-observation loops (set from R: options(omnireg.threads)); loops only parallelize work whose
// results do not depend on the order of the threads (sums are formed after the parallel part, in row order)
static int g_omni_threads = 1;
static const int OMNI_PAR_MIN = 20000;
int omni_threads_get() { return g_omni_threads; }
// lgamma without the global sign variable (std::lgamma writes signgam, which serializes threads).
// macOS's libm has lgamma_r but its headers declare it only under some feature settings.
#if defined(__APPLE__)
extern "C" double lgamma_r(double, int *);
#endif
static inline double lgam_ts(double x) {
#if defined(_WIN32)
  return std::lgamma(x);
#else
  int sg; return lgamma_r(x, &sg);
#endif
}

typedef Eigen::SparseMatrix<double, Eigen::ColMajor, int> SpMat;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;
static const double INF = std::numeric_limits<double>::infinity();

// ---- truncated Taylor ("jet") arithmetic for families written once as a log-likelihood ----------
// Jet<K, ND> holds the coefficients of eta^a (a = 0..K) and, when ND = 4, of eta^a * u for u in
// (ell, s1, s2): ell is the log dispersion and s1, s2 are family parameters. Evaluating a family's
// log-likelihood on jets gives its eta-derivatives to order K and the mixed derivatives in ell, s1 and
// s2, exactly. Each caller asks for the lowest order it needs: the penalized deviance uses K = 0 (plain
// values), PIRLS K = 2, the Laplace gradient K = 3, and the gradient in the family parameters K = 2
// with the three directions; the special-function derivatives are computed only to that order.
namespace jetns {
template <int K_, int ND_> struct Jet {
  static const int K = K_, ND = ND_, NDER = K_ + (ND_ > 1 ? 1 : 0);
  double c[K_ + 1][ND_];
};
template <class JT> inline JT cst(double v) { JT r; for (int a = 0; a <= JT::K; ++a) for (int b = 0; b < JT::ND; ++b) r.c[a][b] = 0; r.c[0][0] = v; return r; }
template <class JT> inline JT var(double v, int dir) { JT r = cst<JT>(v); if (dir == 0) { if (JT::K >= 1) r.c[JT::K >= 1 ? 1 : 0][0] = 1; } else if (dir < JT::ND) r.c[0][dir] = 1; return r; }
template <class JT> inline double val(const JT& x) { return x.c[0][0]; }
#define JFOR for (int a = 0; a <= JT::K; ++a) for (int b = 0; b < JT::ND; ++b)
template <class JT> inline JT operator+(const JT& x, const JT& y) { JT r; JFOR r.c[a][b] = x.c[a][b] + y.c[a][b]; return r; }
template <class JT> inline JT operator-(const JT& x, const JT& y) { JT r; JFOR r.c[a][b] = x.c[a][b] - y.c[a][b]; return r; }
template <class JT> inline JT operator-(const JT& x) { JT r; JFOR r.c[a][b] = -x.c[a][b]; return r; }
template <class JT> inline JT operator*(double k, const JT& x) { JT r; JFOR r.c[a][b] = k * x.c[a][b]; return r; }
template <class JT> inline JT operator*(const JT& x, double k) { return k * x; }
template <class JT> inline JT operator/(const JT& x, double k) { return (1.0 / k) * x; }
template <class JT> inline JT operator+(const JT& x, double k) { JT r = x; r.c[0][0] += k; return r; }
template <class JT> inline JT operator+(double k, const JT& x) { return x + k; }
template <class JT> inline JT operator-(const JT& x, double k) { JT r = x; r.c[0][0] -= k; return r; }
template <class JT> inline JT operator-(double k, const JT& x) { return -x + k; }
template <class JT> inline JT operator*(const JT& x, const JT& y) {
  JT r; JFOR r.c[a][b] = 0;
  for (int a = 0; a <= JT::K; ++a) for (int i = 0; i <= a; ++i) {
    const int j = a - i;
    r.c[a][0] += x.c[i][0] * y.c[j][0];
    for (int d = 1; d < JT::ND; ++d) r.c[a][d] += x.c[i][0] * y.c[j][d] + x.c[i][d] * y.c[j][0];
  }
  return r;
}
// f(x) from f and its derivatives f[0..NDER] at the constant term of x
template <class JT> inline JT apply(const JT& x, const double* f) {
  JT r = cst<JT>(f[0]);
  if (JT::NDER == 0) return r;
  JT d = x; d.c[0][0] = 0;
  JT p = d; double fact = 1;
  for (int k = 1; k <= JT::NDER; ++k) {
    fact *= k; const double cf = f[k] / fact;
    JFOR r.c[a][b] += cf * p.c[a][b];
    if (k < JT::NDER) p = p * d;
  }
  return r;
}
#undef JFOR
template <class JT> inline JT jexp(const JT& x) { double e = std::exp(val(x)), f[5] = {e, e, e, e, e}; return apply(x, f); }
template <class JT> inline JT jlog(const JT& x) { double v = val(x), f[5] = {std::log(v), 1 / v, -1 / (v * v), 2 / (v * v * v), -6 / (v * v * v * v)}; return apply(x, f); }
template <class JT> inline JT jlog1p(const JT& x) { double v = 1 + val(x), f[5] = {std::log1p(val(x)), 1 / v, -1 / (v * v), 2 / (v * v * v), -6 / (v * v * v * v)}; return apply(x, f); }
template <class JT> inline JT jinv(const JT& x) { double v = val(x), f[5] = {1 / v, -1 / (v * v), 2 / (v * v * v), -6 / (v * v * v * v), 24 / (v * v * v * v * v)}; return apply(x, f); }
template <class JT> inline JT operator/(const JT& x, const JT& y) { return x * jinv(y); }
template <class JT> inline JT operator/(double k, const JT& y) { return k * jinv(y); }
template <class JT> inline JT jsq(const JT& x) { return x * x; }
template <class JT> inline JT jsqrt(const JT& x) { double v = val(x), s = std::sqrt(v), f[5] = {s, 0.5 / s, -0.25 / (s * v), 0.375 / (s * v * v), -0.9375 / (s * v * v * v)}; return apply(x, f); }
// digamma and its first nd - 1 derivatives at x > 0 in one pass: recurrence up to x >= 10, then the
// asymptotic series (relative error below 1e-15)
inline void polygamma_all(double x, int nd, double* p) {
  if (!(x > -1e7)) { for (int k = 0; k < nd; ++k) p[k] = NAN; return; }   // -Inf or NaN: the recurrence would never end
  double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
  while (x < 10) { double r = 1 / x, r2 = r * r; a0 -= r; a1 += r2; a2 -= 2 * r2 * r; a3 += 6 * r2 * r2; x += 1; }
  const double r = 1 / x, r2 = r * r;
  p[0] = a0 + std::log(x) - 0.5 * r - r2 * (1.0 / 12 - r2 * (1.0 / 120 - r2 * (1.0 / 252 - r2 * (1.0 / 240 - r2 * (1.0 / 132 - r2 * (691.0 / 32760 - r2 / 12))))));
  if (nd > 1) p[1] = a1 + r + 0.5 * r2 + r * r2 * (1.0 / 6 - r2 * (1.0 / 30 - r2 * (1.0 / 42 - r2 * (1.0 / 30 - r2 * (5.0 / 66 - r2 * (691.0 / 2730 - r2 * 7.0 / 6))))));
  if (nd > 2) p[2] = a2 - r2 - r * r2 - r2 * r2 * (0.5 - r2 * (1.0 / 6 - r2 * (1.0 / 6 - r2 * (3.0 / 10 - r2 * (5.0 / 6 - r2 * (691.0 / 210 - r2 * 35.0 / 2))))));
  if (nd > 3) p[3] = a3 + 2 * r * r2 + 3 * r2 * r2 + r * r2 * r2 * (2 - r2 * (1 - r2 * (4.0 / 3 - r2 * (3 - r2 * (10 - r2 * 691.0 / 15)))));
}
inline double fdigamma(double x) { double p[1]; polygamma_all(x, 1, p); return p[0]; }
inline double ftrigamma(double x) { double p[2]; polygamma_all(x, 2, p); return p[1]; }
inline double ftetragamma(double x) { double p[3]; polygamma_all(x, 3, p); return p[2]; }
template <class JT> inline JT jlgamma(const JT& x) {
  double v = val(x), f[5] = {lgam_ts(v), 0, 0, 0, 0};
  if (JT::NDER >= 1) polygamma_all(v, JT::NDER, f + 1);
  return apply(x, f);
}
template <class JT> inline JT jPhi(const JT& x) { double v = val(x), p = R::dnorm(v, 0, 1, 0);
  double f[5] = {R::pnorm(v, 0, 1, 1, 0), p, -v * p, (v * v - 1) * p, (3 * v - v * v * v) * p}; return apply(x, f); }
template <class JT> inline JT jlogPhi(const JT& x) {          // log Phi(x), stable in both tails
  double v = val(x), lp = R::pnorm(v, 0, 1, 1, 1), r = std::exp(R::dnorm(v, 0, 1, 1) - lp);
  double r1 = -r * (v + r), r2 = r * (v + r) * (v + r) - r + r * r * (v + r);
  double r3 = r1 * (v + r) * (v + r) + 2 * r * (v + r) * (1 + r1) - r1 + 2 * r * r1 * (v + r) + r * r * (1 + r1);
  double f[5] = {lp, r, r1, r2, r3}; return apply(x, f); }
template <class JT> inline JT jlog1mexp(const JT& x) {        // log(1 - exp(x)), x < 0
  double v = val(x), r = std::exp(v) / (-std::expm1(v));
  double f[5] = {std::log(-std::expm1(v)), -r, -r * (1 + r), -r * (1 + r) * (1 + 2 * r), -r * (1 + r) * (1 + 6 * r + 6 * r * r)}; return apply(x, f); }
template <class JT> inline JT jinvlogit(const JT& x) { double v = val(x), p = 1 / (1 + std::exp(-v)), q = 1 - p;
  double f[5] = {p, p * q, p * q * (1 - 2 * p), p * q * (1 - 6 * p * q), p * q * (1 - 2 * p) * (1 - 12 * p * q)}; return apply(x, f); }
template <class JT> inline JT jloginvlogit(const JT& x) { double v = val(x), p = 1 / (1 + std::exp(-v)), q = 1 - p;
  double l = v < 0 ? v - std::log1p(std::exp(v)) : -std::log1p(std::exp(-v));
  double f[5] = {l, q, -p * q, -p * q * (1 - 2 * p), -p * q * (1 - 6 * p * q)}; return apply(x, f); }
// inverse links: 0 identity, 1 log, 2 logit, 3 probit, 4 cloglog, 5 inverse, 6 sqrt
template <class JT> inline JT linkinv(int lk, const JT& e) {
  switch (lk) {
    case 1: return jexp(e);
    case 2: return jinvlogit(e);
    case 3: return jPhi(e);
    case 4: return 1.0 - jexp(-jexp(e));
    case 5: return jinv(e);
    case 6: return e * e;
  }
  return e;
}
typedef Jet<0, 1> J0;
inline double linkinvD(int lk, double e) { return val(linkinv(lk, cst<J0>(e))); }
// Newton steps on jets that make a root exact to the jet's order (each step doubles it)
template <class JT> inline int newton_steps() { return JT::NDER == 0 ? 0 : JT::NDER == 1 ? 1 : JT::NDER <= 3 ? 2 : 3; }

// NB2 log-likelihood with size k and mean mu
template <class JT> inline JT nb2ll(const JT& k, const JT& mu, double y) {
  JT lkm = jlog(k + mu);
  return jlgamma(k + y) - jlgamma(k) - lgam_ts(y + 1) + k * (jlog(k) - lkm) + y * (jlog(mu) - lkm);
}

// Conway-Maxwell-Poisson, mean parameterization (Huang 2017): log lambda (x) solves E[Y] = mu.
// The root is found in doubles (warm-started from the previous root of the observation when given);
// one pass over the series then gives the joint cumulants of (Y, log Y!) at the root, which are the
// derivatives of log Z(x, nu). The jets for x and log Z follow from a Taylor polynomial of log Z,
// with no further series sums.
// lgamma(k + 1) for integer k: a table of the first 65,536 values, built once (thread-safe static
// initialization) and read-only afterwards, since observations are evaluated in parallel threads
inline double lfact(int k) {
  static const std::vector<double> t = [] {
    std::vector<double> v(65536);
    for (int j = 0; j < (int)v.size(); ++j) v[j] = lgam_ts(j + 1.0);
    return v;
  }();
  return k < (int)t.size() ? t[k] : lgam_ts(k + 1.0);
}
inline void compois_root(double m0, double n0, double& x, int& lo, int& hi, double x_init = NAN) {
  auto range = [&](double xx, int& l, int& h) {         // terms within exp(-40) of the largest
    double km = std::max(0.0, std::exp(xx / n0) - 1);
    int k0 = (int)std::min(km, 1e6);
    double top = k0 * xx - n0 * lfact(k0);
    l = k0; while (l > 0 && (l - 1) * xx - n0 * lfact(l - 1) > top - 40) --l;
    h = k0; while (h < 2000000 && (h + 1) * xx - n0 * lfact(h + 1) > top - 40) ++h;
  };
  x = std::isfinite(x_init) ? x_init : n0 * std::log(m0 + (n0 - 1) / (2 * n0) + 1e-8);
  if (!std::isfinite(x)) x = std::log(m0);
  for (int it = 0; it < 100; ++it) {
    range(x, lo, hi);
    double M = -INFINITY; for (int k = lo; k <= hi; ++k) M = std::max(M, k * x - n0 * lfact(k));
    double S0 = 0, S1 = 0, S2 = 0;
    for (int k = lo; k <= hi; ++k) { double w = std::exp(k * x - n0 * lfact(k) - M); S0 += w; S1 += k * w; S2 += (double)k * k * w; }
    double E = S1 / S0, V = S2 / S0 - E * E;
    double step = (std::log(E) - std::log(m0)) / (V / E);
    if (!std::isfinite(step)) break;
    step = std::max(-5.0, std::min(5.0, step)); x -= step;
    if (std::fabs(step) < 1e-13 * (1 + std::fabs(x))) break;
  }
  range(x, lo, hi);
}
template <class JT> inline void compois_solve(const JT& mu, const JT& nu, JT& lx, JT& lZ, double* xcache = nullptr) {
  const double m0 = std::max(val(mu), 1e-12), n0 = val(nu);
  double x0; int lo, hi; compois_root(m0, n0, x0, lo, hi, xcache ? *xcache : NAN);
  if (xcache) *xcache = x0;
  const int L = hi - lo + 1;
  std::vector<double> lg(L), w(L);
  double M = -INFINITY;
  for (int k = lo; k <= hi; ++k) { lg[k - lo] = lfact(k); M = std::max(M, k * x0 - n0 * lg[k - lo]); }
  double S0 = 0, m = 0, Lm = 0;
  for (int t = 0; t < L; ++t) { w[t] = std::exp((lo + t) * x0 - n0 * lg[t] - M); S0 += w[t]; m += (lo + t) * w[t]; Lm += lg[t] * w[t]; }
  m /= S0; Lm /= S0;
  double c20 = 0, c30 = 0, c40 = 0, c50 = 0, c11 = 0, c21 = 0, c31 = 0, c41 = 0;
  for (int t = 0; t < L; ++t) {
    const double p = w[t] / S0, a = (lo + t) - m, b = lg[t] - Lm, a2 = a * a;
    c20 += p * a2; c30 += p * a2 * a; c40 += p * a2 * a2; c50 += p * a2 * a2 * a;
    c11 += p * a * b; c21 += p * a2 * b; c31 += p * a2 * a * b; c41 += p * a2 * a2 * b;
  }
  // cumulants: d^a/dx^a log Z and d^a/dx^a d/dnu log Z at the root
  const double k2 = c20, k3 = c30, k4 = c40 - 3 * c20 * c20, k5 = c50 - 10 * c30 * c20;
  const double q1 = -c11, q2 = -c21, q3 = -(c31 - 3 * c20 * c11), q4 = -(c41 - 6 * c20 * c21 - 4 * c11 * c30);
  JT dn = nu; dn.c[0][0] = 0;                                     // nu - nu0
  auto E = [&](const JT& d) { JT d2 = d * d; return m + k2 * d + (k3 / 2) * d2 + (k4 / 6) * (d2 * d) + (k5 / 24) * (d2 * d2)
                                               + dn * (q1 + q2 * d + (q3 / 2) * d2 + (q4 / 6) * (d2 * d)); };
  auto Ed = [&](const JT& d) { JT d2 = d * d; return k2 + k3 * d + (k4 / 2) * d2 + (k5 / 6) * (d2 * d) + dn * (q2 + q3 * d + (q4 / 2) * d2); };
  JT dx = cst<JT>(0);
  for (int st = 0; st < newton_steps<JT>(); ++st) dx = dx - (E(dx) - mu) / Ed(dx);
  JT d2 = dx * dx;
  lx = x0 + dx;
  lZ = (std::log(S0) + M) + m * dx + (k2 / 2) * d2 + (k3 / 6) * (d2 * dx) + (k4 / 24) * (d2 * d2) + (k5 / 120) * (d2 * d2 * dx)
       + dn * (-Lm + q1 * dx + (q2 / 2) * d2 + (q3 / 6) * (d2 * dx) + (q4 / 24) * (d2 * d2));
}

// Tweedie (1 < p < 2): the series a(y, phi, p) of Dunn & Smyth (2005) does not involve mu, so it and its
// first derivatives in log phi and in s1 (p = 1 + plogis(s1)) are computed once in doubles.
inline void tweedie_series(double y, double ell, double s1, bool derivs, double& la, double& d_ell, double& d_s1) {
  const double p0 = 1 + 1 / (1 + std::exp(-s1)), a0 = (2 - p0) / (1 - p0), ly = std::log(y), ph0 = std::exp(ell);
  const double c1 = -a0 * ly + a0 * std::log(p0 - 1) - (1 - a0) * ell - std::log(2 - p0);
  auto lw = [&](double j) { return j * c1 - lgam_ts(j + 1) - lgam_ts(-j * a0); };
  double jm = std::max(1.0, std::round(std::pow(y, 2 - p0) / (ph0 * (2 - p0))));
  if (!(p0 > 1 && p0 < 2) || !std::isfinite(jm)) { la = d_ell = d_s1 = NAN; return; }   // p rounded to 1 or 2, or phi to 0
  const double top = lw(jm);
  const double ap = 1 / ((1 - p0) * (1 - p0)), dp = (p0 - 1) * (2 - p0);      // d alpha / dp, dp / ds1
  double S = 0, Se = 0, Sp = 0;
  auto add = [&](double j, double wt) {
    const double t = wt * std::exp(lw(j) - top); S += t;
    if (derivs) { Se += t * (-j * (1 - a0));
      Sp += t * j * (ap * (-ly + std::log(p0 - 1) + ell + fdigamma(-j * a0)) + a0 / (p0 - 1) + 1 / (2 - p0)); }
  };
  // the terms are a smooth, log-concave function of j with width sigma = (-d2 lw / dj2)^(-1/2) at the mode. When
  // sigma is large (p near 2, or y large against phi) every term need not be summed: by Poisson summation the
  // sum over j + h Z, times h, differs from the sum over all integers by about exp(-2 pi^2 sigma^2 / h^2), far
  // below rounding for h <= sigma / 4. Otherwise every term within exp(-37) of the largest is summed.
  const double c2 = jetns::ftrigamma(jm + 1) + a0 * a0 * jetns::ftrigamma(-jm * a0), sig = 1 / std::sqrt(std::max(c2, 1e-300));
  // Either way the walk stops within a few dozen widths of the mode: near p = 1 the terms are lgamma differences of
  // arguments near 1e15, whose rounding noise can keep them within the threshold indefinitely. Beyond j ~ 1e12
  // (a dispersion far below any fitted value, which an optimizer can still try) integers are no longer counted
  // one by one, and the Laplace approximation of the sum about its mode, exact there to O(1/j), stands in.
  if (jm > 1e12) {
    la = top + (sig > 1 ? 0.5 * std::log(2 * M_PI) + std::log(sig) : 0.0) - ly;
    d_ell = derivs ? -jm * (1 - a0) : 0;
    d_s1 = derivs ? jm * (ap * (-ly + std::log(p0 - 1) + ell + fdigamma(-jm * a0)) + a0 / (p0 - 1) + 1 / (2 - p0)) * dp : 0;
    return;
  }
  if (sig >= 32) {
    const double h = std::floor(sig / 4), cap = 60 * sig;
    add(jm, h);
    for (double j = jm - h; j >= 1 && jm - j <= cap && lw(j) > top - 40; j -= h) add(j, h);
    for (double j = jm + h; j - jm <= cap && lw(j) > top - 40; j += h) add(j, h);
  } else {
    const double cap = std::max(1000.0, 60 * sig);
    double lo = jm, hi = jm;
    while (lo > 1 && jm - lo < cap && lw(lo - 1) > top - 37) lo -= 1;
    while (hi - jm < cap && lw(hi + 1) > top - 37) hi += 1;
    for (double j = lo; j <= hi; j += 1) add(j, 1.0);
  }
  la = std::log(S) + top - ly; d_ell = derivs ? Se / S : 0; d_s1 = derivs ? Sp / S * dp : 0;
}
template <class JT> inline JT tweedie_ll(const JT& mu, const JT& ell, const JT& s1, double y, double* cache = nullptr) {
  JT pw = 1.0 + jinvlogit(s1), phi = jexp(ell);
  JT kappa = jexp((2.0 - pw) * jlog(mu)) / (2.0 - pw);
  if (y <= 0) return -kappa / phi;
  JT theta = jexp((1.0 - pw) * jlog(mu)) / (1.0 - pw);
  double la, de, ds;
  if (cache && cache[0] == val(ell) && cache[1] == val(s1) && (JT::ND == 1 || cache[5] > 0)) { la = cache[2]; de = cache[3]; ds = cache[4]; }
  else { tweedie_series(y, val(ell), val(s1), JT::ND > 1, la, de, ds);      // the series depends on (phi, p) only: kept per observation
    if (cache) { cache[0] = val(ell); cache[1] = val(s1); cache[2] = la; cache[3] = de; cache[4] = ds; cache[5] = JT::ND > 1; } }
  JT A = cst<JT>(la); if constexpr (JT::ND > 1) { A.c[0][1] = de; A.c[0][2] = ds; }
  return A + (y * theta - kappa) / phi;
}

// family log-likelihoods (engine codes 20+): y response, m trials, yc a constant per observation
template <class JT> inline JT family_ll(int fam, int lk, const JT& eta, const JT& ell, const JT& s1, const JT& s2, double y, double m, double yc,
                                         double* xcache = nullptr) {
  JT mu = linkinv(lk, eta);
  switch (fam) {
    case 20: { JT phi = jexp(ell), k = mu / phi;                                          // NB1: V = mu (1 + phi)
      return jlgamma(k + y) - jlgamma(k) - lgam_ts(y + 1) - k * jlog1p(phi) + y * (ell - jlog1p(phi)); }
    case 21: { JT sq = jexp(0.5 * ell), th = mu / sq, lam = 1.0 - jinv(sq);              // generalized Poisson: V = mu phi
      return jlog(th) + (y - 1) * jlog(th + y * lam) - th - y * lam - lgam_ts(y + 1); }
    case 22: { JT phi = jexp(ell), a = mu * phi, b = (1.0 - mu) * phi;                   // beta-binomial (Morris)
      return jlgamma(y + a) + jlgamma(m - y + b) - jlgamma(m + phi) - jlgamma(a) - jlgamma(b) + jlgamma(phi)
             + (lgam_ts(m + 1) - lgam_ts(y + 1) - lgam_ts(m - y + 1)); }
    case 23: { JT nu = jexp(s1), z = (y - mu) / jexp(ell);                              // Student t: location, scale, df
      return jlgamma(0.5 * (nu + 1.0)) - jlgamma(0.5 * nu) - 0.5 * jlog(nu) - 0.5 * std::log(M_PI) - ell
             - 0.5 * (nu + 1.0) * jlog1p(z * z / nu); }
    case 24: { JT sg = jexp(ell), v = jlog1p(jsq(sg / mu)), ml = jlog(mu) - 0.5 * v;      // lognormal: mean and SD on the data scale
      double ly = std::log(y); JT dz = ly - ml;
      return -ly - 0.5 * std::log(2 * M_PI) - 0.5 * jlog(v) - 0.5 * dz * dz / v; }
    case 25: { JT r = y - mu;                                                          // gaussian, any link
      return -0.5 * std::log(2 * M_PI) - ell - 0.5 * r * r * jexp(-2.0 * ell); }
    case 26: { JT a = jexp(ell);                                                       // Gamma, any link (shape a)
      return a * ell - jlgamma(a) + (a - 1.0) * std::log(y) - a * jlog(mu) - a * y / mu; }
    case 27: return y * jlog(mu) - mu - lgam_ts(y + 1);                              // Poisson, any link
    case 28: return y * jlog(mu) + (m - y) * jlog(1.0 - mu) + (lgam_ts(m + 1) - lgam_ts(y + 1) - lgam_ts(m - y + 1));
    case 29: return y * jlog(mu) - mu - lgam_ts(y + 1) - jlog1mexp(-mu);              // zero-truncated Poisson
    case 30: { JT k = jexp(ell);                                                       // zero-truncated NB2
      return nb2ll(k, mu, y) - jlog1mexp(-(k * jlog1p(mu / k))); }       // log P(0) = -k log(1 + mu / k), no cancellation
    case 31: { JT phi = jexp(ell), k = mu / phi, lp0 = -(k * jlog1p(phi));              // zero-truncated NB1
      return jlgamma(k + y) - jlgamma(k) - lgam_ts(y + 1) + lp0 + y * (ell - jlog1p(phi)) - jlog1mexp(lp0); }
    case 32: { JT sq = jexp(0.5 * ell), th = mu / sq, lam = 1.0 - jinv(sq);             // zero-truncated generalized Poisson
      return jlog(th) + (y - 1) * jlog(th + y * lam) - th - y * lam - lgam_ts(y + 1) - jlog1mexp(-th); }
    case 33: case 34: { JT nu = jexp(-ell), lx, lZ; compois_solve(mu, nu, lx, lZ, xcache); // COM-Poisson (34: zero-truncated)
      JT ll = y * lx - nu * lgam_ts(y + 1) - lZ;
      return fam == 34 ? ll - jlog1mexp(-lZ) : ll; }
    case 35: return tweedie_ll(mu, ell, s1, y, xcache);                                     // Tweedie, power 1 + plogis(s1)
    case 36: { JT al = s1, de = al / jsqrt(1.0 + al * al);                              // skew-normal: mean, SD, shape
      JT om = jexp(ell) / jsqrt(1.0 - (2.0 / M_PI) * de * de), xi = mu - om * de * std::sqrt(2.0 / M_PI), z = (y - xi) / om;
      return std::log(2.0) - jlog(om) - 0.5 * std::log(2 * M_PI) - 0.5 * z * z + jlogPhi(al * z); }
    case 37: {                                                                       // ordered beta (Kubinec 2022)
      if (y <= 0) return jloginvlogit(-(eta - s1));
      if (y >= 1) return jloginvlogit(eta - s2);
      JT phi = jexp(ell), a = mu * phi, b = (1.0 - mu) * phi;
      return jlog(jinvlogit(eta - s1) - jinvlogit(eta - s2)) + jlgamma(phi) - jlgamma(a) - jlgamma(b)
             + (a - 1.0) * std::log(y) + (b - 1.0) * std::log1p(-y); }
    case 38: { JT k = mu / (jexp(ell) + mu / jexp(s1));                                 // NB12: V = mu (1 + phi + mu / psi)
      return nb2ll(k, mu, y); }
    case 40: return nb2ll(jexp(ell), mu, y);                                              // NB2 (multi-predictor mode)
    case 41: { JT phi = jexp(ell), a = mu * phi, b = (1.0 - mu) * phi;                   // beta (multi-predictor mode)
      return jlgamma(phi) - jlgamma(a) - jlgamma(b) + (a - 1.0) * std::log(y) + (b - 1.0) * std::log1p(-y); }
    case 42: case 43: case 44: case 45: case 46: case 47: {
      // accelerated failure time and censored regression: location mu, log scale ell (47: scale 1).
      // y: the time (exact, right- or left-censored) or the lower end of an interval; m: the upper end;
      // yc: 0 exact, 1 right-censored, 2 left-censored, 3 interval-censored. 42 Weibull, 43 lognormal,
      // 44 log-logistic, 47 exponential (on log time); 45 gaussian, 46 logistic (untransformed: Tobit-type)
      const bool logt = fam != 45 && fam != 46;
      const int dist = (fam == 42 || fam == 47) ? 0 : (fam == 43 || fam == 45) ? 1 : 2;
      JT lsg = fam == 47 ? cst<JT>(0.0) : ell;
      JT isg = fam == 47 ? cst<JT>(1.0) : jexp(-ell);
      const int cc = (int)yc;
      const double yl = logt ? std::log(y) : y;
      JT zl = (yl - mu) * isg;
      auto logS = [&](const JT& z) -> JT { return dist == 0 ? -jexp(z) : dist == 1 ? jlogPhi(-z) : jloginvlogit(-z); };
      auto logF = [&](const JT& z) -> JT { return dist == 0 ? jlog1mexp(-jexp(z)) : dist == 1 ? jlogPhi(z) : jloginvlogit(z); };
      // left truncation: the per-observation cache holds the entry time; the likelihood is conditional on
      // survival to it (minus log S at the entry time)
      JT trunc = cst<JT>(0.0);
      if (xcache) { const double e = *xcache; if (std::isfinite(e) && (!logt || e > 0)) trunc = logS(((logt ? std::log(e) : e) - mu) * isg); }
      if (cc == 0) {
        JT lf = dist == 0 ? zl - jexp(zl) : dist == 1 ? -0.5 * zl * zl - 0.5 * std::log(2 * M_PI) : jloginvlogit(zl) + jloginvlogit(-zl);
        return lf - lsg - (logt ? yl : 0.0) - trunc;
      }
      if (cc == 1) return logS(zl) - trunc;
      if (cc == 2) {
        // left-censored after entry: the event lies in (entry, y]
        if (xcache && std::isfinite(*xcache) && (!logt || *xcache > 0)) { JT a = trunc, b = logS(zl); return a + jlog1mexp(b - a) - trunc; }
        return logF(zl);
      }
      const double yu = logt ? std::log(m) : m;
      JT zu = (yu - mu) * isg;
      if (val(zl) > 0) { JT a = logS(zl), b = logS(zu); return a + jlog1mexp(b - a) - trunc; }
      JT a = logF(zu), b = logF(zl); return a + jlog1mexp(b - a) - trunc;
    }
    case 39: { double m0 = std::max(val(mu), 1e-300), t = m0 < 1 ? m0 : std::log(m0);   // Bell: theta e^theta = mu
      for (int it = 0; it < 100; ++it) { double st = (t + std::log(t) - std::log(m0)) / (1 + 1 / t); t -= st; if (t <= 0) t = 1e-12; if (std::fabs(st) < 1e-14 * (1 + t)) break; }
      JT th = cst<JT>(t), lmu = jlog(mu);
      for (int st = 0; st < newton_steps<JT>(); ++st) th = th - (th + jlog(th) - lmu) / (1.0 + jinv(th));
      return y * jlog(th) + 1.0 - jexp(th) + yc - lgam_ts(y + 1); }
  }
  return cst<JT>(0);
}
// log Bell number by Dobinski's formula
inline double logBell(double n) {
  if (n <= 0) return 0;
  double M = -INFINITY; std::vector<double> t;
  for (double k = 1; k < 10 * n + 100; k += 1) { double v = n * std::log(k) - lgam_ts(k + 1); t.push_back(v); M = std::max(M, v); if (v < M - 50 && k > n) break; }
  double s = 0; for (double v : t) s += std::exp(v - M);
  return -1 + M + std::log(s);
}
}  // namespace jetns

struct Cross {                       // Z'WZ blocks between terms t1 > t2
  int t1, t2;
  std::vector<int> l1, l2;           // levels of each block
  std::vector<int> rowBlk;           // block index of every row
  std::vector<double> z;             // nb blocks, k1 x k2 column-major
  std::vector<int> mpos;             // sparse mode: positions in M's value array
  int role = 0;                      // block mode: 1 if t1 is the big term, 2 if t2 is
  std::vector<double> Bv, Gv, MB;    // block mode: B (other x big), G = B A^{-1}, Minv[other, big]
  std::vector<double> MC;            // Minv[unit1, unit2], k1 x k2
};

// C = op(A) op(B) through BLAS for large blocks (Eigen's own product below 24)
static inline void gemmB(bool ta, bool tb, const Mat& A, const Mat& B, Mat& C) {
  const int m = ta ? A.cols() : A.rows(), kk = ta ? A.rows() : A.cols(), nn = tb ? B.rows() : B.cols();
  if ((double)m * nn * kk < 4096.0) {
    if (!ta && !tb) C.noalias() = A * B; else if (ta && !tb) C.noalias() = A.transpose() * B;
    else if (!ta && tb) C.noalias() = A * B.transpose(); else C.noalias() = A.transpose() * B.transpose();
    return; }
  omnila::gemm(ta, tb, A, B, C);
}
// V = T' D T for the k x k block D of one level (D diagonal when every design row has at most one nonzero)
static inline void tdtB(const Mat& T, const double* Dl, int kt, bool diagD, Mat& V) {
  if (kt < 24) { V.noalias() = T.transpose() * Eigen::Map<const Mat>(Dl, kt, kt) * T; return; }
  Mat DT(kt, kt);
  if (diagD) { for (int b = 0; b < kt; ++b) for (int a = 0; a < kt; ++a) DT(a, b) = Dl[a + a * kt] * T(a, b); }
  else gemmB(false, false, Mat(Eigen::Map<const Mat>(Dl, kt, kt)), T, DT);
  gemmB(true, false, T, DT, V);
}

static inline double l1pexp(double x) { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }

// ---- kernels over the Z'WZ cross blocks, with the block sizes fixed at compile time for the common small cases
// out += (Z'WZ)_cross b for one column: block (r, c) adds z b_c to rows r and z' b_r to rows c
template <int K1, int K2>
static void ztzCrossCol(int k1d, int k2d, size_t nb, const int* l1, const int* l2, int o1, int o2, const double* z, const double* bj, double* oj) {
  const int k1 = K1 > 0 ? K1 : k1d, k2 = K2 > 0 ? K2 : k2d; const size_t bs = (size_t)k1 * k2;
  for (size_t bi = 0; bi < nb; ++bi) { const int r0 = o1 + l1[bi] * k1, c0 = o2 + l2[bi] * k2; const double* zb = z + bi * bs;
    for (int b = 0; b < k2; ++b) { const double* zc = zb + (size_t)b * k1; const double bv = bj[c0 + b]; double acc = 0;
      for (int a = 0; a < k1; ++a) { oj[r0 + a] += zc[a] * bv; acc += zc[a] * bj[r0 + a]; }
      oj[c0 + b] += acc; } }
}
// trace pieces: Q[t1][l1] += Mi12 (T2' Zb'), Q[t2][l2] += Mi12' (T1' Zb) for every cross block
template <int K1, int K2>
static void traceCross(int k1d, int k2d, size_t nb, const int* l1, const int* l2, const double* z, const double* MC,
                       const double* T1, const double* T2, double* Q1base, double* Q2base) {
  const int k1 = K1 > 0 ? K1 : k1d, k2 = K2 > 0 ? K2 : k2d; const size_t bs = (size_t)k1 * k2;
  std::vector<double> W1(bs), W2(bs);
  for (size_t bi = 0; bi < nb; ++bi) {
    const double* Zb = z + bi * bs; const double* Mi = MC + bi * bs;
    double* Q1 = Q1base + (size_t)l1[bi] * k1 * k1; double* Q2 = Q2base + (size_t)l2[bi] * k2 * k2;
    for (int c = 0; c < k1; ++c) for (int b = 0; b < k2; ++b) { const double* tc = T2 + (size_t)b * k2; double sm = 0;
      for (int bp = 0; bp < k2; ++bp) sm += tc[bp] * Zb[c + (size_t)bp * k1]; W1[b + (size_t)c * k2] = sm; }
    for (int c = 0; c < k1; ++c) { double* qc = Q1 + (size_t)c * k1;
      for (int b = 0; b < k2; ++b) { const double w = W1[b + (size_t)c * k2]; const double* mc = Mi + (size_t)b * k1; for (int a = 0; a < k1; ++a) qc[a] += mc[a] * w; } }
    for (int c = 0; c < k2; ++c) for (int ap = 0; ap < k1; ++ap) { const double* tc = T1 + (size_t)ap * k1; const double* zc = Zb + (size_t)c * k1; double sm = 0;
      for (int a = 0; a < k1; ++a) sm += tc[a] * zc[a]; W2[ap + (size_t)c * k1] = sm; }
    for (int c = 0; c < k2; ++c) { const double* wc = W2.data() + (size_t)c * k1;
      for (int b = 0; b < k2; ++b) { const double* mc = Mi + (size_t)b * k1; double sm = 0; for (int a = 0; a < k1; ++a) sm += mc[a] * wc[a]; Q2[b + (size_t)c * k2] += sm; } } }
}
#define OMNI_KDISPATCH(F, k1, k2, ...) do { \
  if (k1 == 1 && k2 == 1) F<1, 1>(__VA_ARGS__); else if (k1 == 2 && k2 == 1) F<2, 1>(__VA_ARGS__); \
  else if (k1 == 1 && k2 == 2) F<1, 2>(__VA_ARGS__); else if (k1 == 2 && k2 == 2) F<2, 2>(__VA_ARGS__); \
  else if (k1 == 3 && k2 == 1) F<3, 1>(__VA_ARGS__); else if (k1 == 1 && k2 == 3) F<1, 3>(__VA_ARGS__); \
  else if (k1 == 3 && k2 == 3) F<3, 3>(__VA_ARGS__); else if (k1 == 2 && k2 == 3) F<2, 3>(__VA_ARGS__); \
  else if (k1 == 3 && k2 == 2) F<3, 2>(__VA_ARGS__); else F<0, 0>(__VA_ARGS__); } while (0)

class MM {
public:
  // ---- data and dimensions
  int n, p, q, nT, ntheta, family;   // family: 0 gaussian, 1 binomial, 2 poisson, 3 NB2, 4 Gamma, 5 beta, 6 ordinal
  int link = 0;                      // binomial / ordinal: 0 logit, 1 probit, 2 cloglog
  int nx = 0; std::vector<double> xpar, thr;   // extra parameters: zero-inflation and dispersion coefficients, or ordinal thresholds
  int nzi = 0, nd = 0; Mat Xz, Xd; Vec zeta, ldisp;   // zero-inflation (logit) and log-dispersion linear predictors
  int nsp = 0; double sval[2] = {0, 0};         // family parameters (t df, Tweedie power, ordered-beta cutpoints, ...), unconstrained
  Vec ycon;                                     // per-observation constants of the response (log Bell numbers)
  mutable std::vector<double> xcache;           // per-observation warm starts (COM-Poisson log rate)
  // terms whose design rows are mostly zero (indicator designs: spatial positions, traits, factor slopes):
  // compressed rows, so block assembly and the gradient cost the nonzeros, not k^2 per row
  std::vector<char> spRow; std::vector<std::vector<int>> rpS, ciS; std::vector<std::vector<double>> cvS;
  std::vector<char> diagD;          // every design row of the term has at most one nonzero: its Z'WZ blocks are diagonal
  // ---- multi-predictor mode: random effects in the zero model and/or the log dispersion as well as the mean.
  // Each term feeds one predictor (pred: 0 mean, 1 zero model, 2 log dispersion); per observation the
  // log-likelihood is a function of the P predictors present, with P x P weights and a P^3 third-derivative
  // tensor, all from univariate jets along fixed directions (polarization).
  // terms without the N(0, I) penalty: the fixed effects carried as random effects with a flat prior (REML for
  // non-Gaussian models: the Laplace approximation integrates them out with the random effects)
  std::vector<char> pen; int nUnpen = 0; Vec u0;
  double penNorm(const Vec& uu) const { if (!nUnpen) return uu.squaredNorm(); double s = 0;
    for (int t = 0; t < nT; ++t) if (pen[t]) s += uu.segment(off[t], k[t] * L[t]).squaredNorm(); return s; }
  Vec penU(const Vec& uu) const { if (!nUnpen) return uu; Vec o = uu;
    for (int t = 0; t < nT; ++t) if (!pen[t]) o.segment(off[t], k[t] * L[t]).setZero(); return o; }
  std::vector<int> pred; bool multi = false; int P = 1; int vdim[3] = {0, -1, -1}, dvar[3] = {0, 0, 0};
  Vec zetaFix, ldFix;
  std::vector<double> mS, mW, mT, mDl, mDS, mDW;   // scores, -Hessian, third derivatives, family-parameter pieces
  bool hurdle = false;                          // zero part is a hurdle: P(y = 0) = pi, y > 0 from the truncated / positive family
  Vec pw;                            // prior weights (non-binomial GLMMs)
  std::vector<int> k, L, off, thOff;
  std::vector<std::vector<int>> codes;
  std::vector<Mat> Xt;
  Mat X; Vec y, mtrials, offset;
  // ---- structure
  std::vector<std::vector<double>> D, MinvD;
  std::vector<Cross> cross;
  std::vector<Mat> T;
  bool scalar = true;
  std::vector<Mat> XtR;
  // discretized terms (one level): row i of the design is row ridx[t][i] of the m_t x k unique-row matrix Xu[t]
  std::vector<std::vector<int>> ridx; std::vector<Mat> Xu, XuT; std::vector<char> hasIdx;
  void setIndex(int t, const std::vector<int>& idx, const Mat& U) {
    if (t < 0 || t >= nT || L[t] != 1 || (int)idx.size() != n || U.cols() != k[t]) Rcpp::stop("setIndex: needs a one-level term");
    if (ridx.empty()) { ridx.resize(nT); Xu.resize(nT); XuT.resize(nT); hasIdx.assign(nT, 0); }
    ridx[t] = idx; Xu[t] = U; XuT[t] = U.transpose(); hasIdx[t] = 1; spRow[t] = 0; haveState = false;
  }
  bool isIdx(int t) const { return !hasIdx.empty() && hasIdx[t]; }
  // structures derived from the design values (rebuilt whenever the design changes, e.g. whitened by a residual
  // correlation structure): diagonal Z'WZ blocks, sparse-row storage, row-contiguous copies
  void designCaches() {
    diagD.assign(nT, 0);
    for (int t = 0; t < nT; ++t) { int kt = k[t]; if (kt < 2) continue; bool ok1 = true;
      for (int i = 0; i < n && ok1; ++i) { int c = 0; for (int a = 0; a < kt; ++a) c += Xt[t](i, a) != 0; ok1 = c <= 1; }
      diagD[t] = ok1; }
    spRow.assign(nT, 0); rpS.assign(nT, std::vector<int>()); ciS.assign(nT, std::vector<int>()); cvS.assign(nT, std::vector<double>());
    for (int t = 0; t < nT; ++t) { int kt = k[t]; if (kt < 3 || isIdx(t)) continue;
      size_t nnz = 0; for (int a = 0; a < kt; ++a) for (int i = 0; i < n; ++i) nnz += Xt[t](i, a) != 0;
      if ((double)nnz > 0.25 * n * kt) continue;
      spRow[t] = 1; rpS[t].assign(n + 1, 0); ciS[t].reserve(nnz); cvS[t].reserve(nnz);
      for (int i = 0; i < n; ++i) { for (int a = 0; a < kt; ++a) { double v = Xt[t](i, a); if (v != 0) { ciS[t].push_back(a); cvS[t].push_back(v); } }
        rpS[t][i + 1] = ciS[t].size(); } }
    XtR.assign(nT, Mat());                           // row-contiguous copies of dense multi-level designs
    for (int t = 0; t < nT; ++t) if (k[t] > 1 && !spRow[t] && L[t] > 1) XtR[t] = Xt[t].transpose();
  }
  // sum of v over the rows of each unique design row of term t
  Vec aggIdx(int t, const double* v) const { Vec s = Vec::Zero(Xu[t].rows()); const int* ix = ridx[t].data();
    for (int i = 0; i < n; ++i) s[ix[i]] += v[i]; return s; }
  int mode = 1;
  SpMat M; std::vector<std::vector<int>> dpos;
  Eigen::SimplicialLLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>> llt;
  bool denseM = false; Mat Md;       // sparse mode with a nearly dense M (spatial and other wide terms): LAPACK Cholesky
  std::vector<double> Zsel;
  int ts = -1, q2 = 0; std::vector<int> off2; std::vector<std::vector<std::pair<int, int>>> nbr;
  std::vector<double> Ach1; std::vector<Mat> Achol; std::vector<double> ldAv;
  Mat S, Sinv;                     // block mode: S holds its lower Cholesky factor after factorizeBlock (LAPACK)
  std::vector<int> nbrStart, nbrO, nbrCi, nbrBi;   // scalar block mode: neighbours of each big-term level, flattened
  std::vector<double> nbrG, nbrB, nbrMB;
  std::vector<std::vector<int>> flatOf;             // cross index -> block -> flat neighbour index
  // vector-valued block mode: per big-term level, the stacked neighbour rows of S and the m_l x ks blocks
  std::vector<int> lvStart, lvRows; std::vector<double> lvB, lvC, lvG; bool denseUpd = false; int chunkLv = 1;
  // for each unit u of the S block: the (level of the big term, flat neighbour index) pairs that touch it, in level order
  std::vector<int> ucStart, ucLev, ucPos;
  void buildUnitLists(const std::vector<int>& lvS, const std::vector<int>& rowsFlat) {
    const int Ls = (int)lvS.size() - 1; ucStart.assign(q2 + 1, 0);
    for (int f = 0; f < lvS[Ls]; ++f) ucStart[rowsFlat[f] + 1]++;
    for (int u = 0; u < q2; ++u) ucStart[u + 1] += ucStart[u];
    ucLev.assign(lvS[Ls], 0); ucPos.assign(lvS[Ls], 0); std::vector<int> fill(ucStart.begin(), ucStart.end() - 1);
    for (int l = 0; l < Ls; ++l) for (int f = lvS[l]; f < lvS[l + 1]; ++f) { int u = rowsFlat[f]; ucLev[fill[u]] = l; ucPos[fill[u]] = f; fill[u]++; }
  }
  double ldL2 = 0; bool facOK = false;
  long nDev = 0, nGrad = 0;
  // ---- LMM state
  bool reml = true;
  Mat ZtW, WtW, bW, R; double r2 = 0, ldRX2 = 0;
  double fixScale = 0.0;            // > 0: residual variance held at this value (PQL working models of known-scale families)
  // ---- GLMM state
  Vec u, eta, mu, w, d1, Xb; double pdev = 0, llConst = 0; int pirlsIter = 0;
  // Poisson (log link): y log y - y per observation, taken out of each term y eta - mu and put back in llConst, so that
  // the terms summed are O(1) near the fit rather than O(y log y): with counts of 1e5 the totals otherwise cancel in
  // the last digits of sums of size 1e8 and the log-likelihood loses about six digits
  Vec ylc;
  Vec gT, gR, gX;                    // LMM gradient parts: 2 tr(.), d r^2 / d theta, REML log|R_X|^2 part
  Vec lastE, lastH, lastZLv, lastC; // GLMM gradient pieces at the last gradient call
  // ---- cache
  Vec lastPar; bool haveState = false; double devVal = 0; bool ok = false;

  MM(const Mat& X_, const Vec& y_, const Rcpp::List& codesL, const Rcpp::List& XtL, const Rcpp::IntegerVector& nlev,
     int family_, int modeReq) : family(family_), X(X_), y(y_) {
    n = X.rows(); p = X.cols(); nT = codesL.size();
    k.resize(nT); L.resize(nT); off.resize(nT); thOff.resize(nT); codes.resize(nT); Xt.resize(nT);
    q = 0; ntheta = 0;
    for (int t = 0; t < nT; ++t) {
      Rcpp::IntegerVector c = codesL[t]; codes[t].assign(c.begin(), c.end());
      Rcpp::NumericMatrix xm = XtL[t]; Xt[t] = Eigen::Map<Mat>(xm.begin(), xm.nrow(), xm.ncol());
      k[t] = Xt[t].cols(); L[t] = nlev[t]; if (k[t] != 1) scalar = false;
      off[t] = q; q += k[t] * L[t]; thOff[t] = ntheta; ntheta += k[t] * (k[t] + 1) / 2;
    }
    designCaches();
    T.resize(nT); for (int t = 0; t < nT; ++t) T[t] = Mat::Identity(k[t], k[t]);
    D.resize(nT); MinvD.resize(nT);
    for (int t = 0; t < nT; ++t) { D[t].assign((size_t)L[t] * k[t] * k[t], 0.0); MinvD[t].assign((size_t)L[t] * k[t] * k[t], 0.0); }
    // ---- cross-term blocks: bucket rows by the level of t1, then mark the t2 levels met in each bucket
    for (int t1 = 0; t1 < nT; ++t1) {
      if (t1 == 0) continue;
      std::vector<int> start(L[t1] + 1, 0), order(n);
      for (int i = 0; i < n; ++i) start[codes[t1][i] + 1]++;
      for (int l = 0; l < L[t1]; ++l) start[l + 1] += start[l];
      { std::vector<int> pos(start.begin(), start.end() - 1); for (int i = 0; i < n; ++i) order[pos[codes[t1][i]]++] = i; }
      for (int t2 = 0; t2 < t1; ++t2) {
        Cross cr; cr.t1 = t1; cr.t2 = t2; cr.rowBlk.resize(n);
        std::vector<int> stamp(L[t2], -1), blk(L[t2], 0);
        for (int l1 = 0; l1 < L[t1]; ++l1) for (int r = start[l1]; r < start[l1 + 1]; ++r) {
          int i = order[r], l2 = codes[t2][i];
          if (stamp[l2] != l1) { stamp[l2] = l1; blk[l2] = (int)cr.l1.size(); cr.l1.push_back(l1); cr.l2.push_back(l2); }
          cr.rowBlk[i] = blk[l2];
        }
        cr.z.assign(cr.l1.size() * k[t1] * k[t2], 0.0); cr.MC.assign(cr.z.size(), 0.0);
        cross.push_back(std::move(cr));
      }
    }
    // ---- choose the factorization
    mode = 1;
    if (nT >= 2) {
      ts = 0; for (int t = 1; t < nT; ++t) if (L[t] > L[ts]) ts = t;
      off2.assign(nT, -1); q2 = 0; double nunits2 = 0;
      for (int t = 0; t < nT; ++t) if (t != ts) { off2[t] = q2; q2 += k[t] * L[t]; nunits2 += L[t]; }
      nbr.assign(L[ts], {});
      for (size_t ci = 0; ci < cross.size(); ++ci) { Cross& cr = cross[ci];
        cr.role = (cr.t1 == ts) ? 1 : (cr.t2 == ts ? 2 : 0);
        if (cr.role) for (size_t bi = 0; bi < cr.l1.size(); ++bi) nbr[cr.role == 1 ? cr.l1[bi] : cr.l2[bi]].emplace_back((int)ci, (int)bi);
      }
      double s2 = 0; for (auto& v : nbr) s2 += (double)v.size() * v.size();
      bool dense = q2 <= 6000 && s2 >= 0.5 * nunits2 * nunits2;
      mode = modeReq == 0 ? (dense ? 2 : 1) : modeReq;
    }
    if (mode == 2) {
      for (auto& cr : cross) if (cr.role) { cr.Bv.assign(cr.z.size(), 0.0); cr.Gv.assign(cr.z.size(), 0.0); cr.MB.assign(cr.z.size(), 0.0); }
      for (auto& v : nbr) std::sort(v.begin(), v.end(), [&](const std::pair<int,int>& a, const std::pair<int,int>& b) {
        return oIndex(cross[a.first], a.second) < oIndex(cross[b.first], b.second); });
      S.resize(q2, q2);
      if (scalar) {
        nbrStart.assign(L[ts] + 1, 0); flatOf.assign(cross.size(), {});
        for (size_t ci = 0; ci < cross.size(); ++ci) if (cross[ci].role) flatOf[ci].assign(cross[ci].l1.size(), -1);
        for (int l = 0; l < L[ts]; ++l) { nbrStart[l + 1] = nbrStart[l] + (int)nbr[l].size();
          for (auto& e : nbr[l]) { flatOf[e.first][e.second] = (int)nbrO.size();
            nbrO.push_back(oIndex(cross[e.first], e.second)); nbrCi.push_back(e.first); nbrBi.push_back(e.second); } }
        nbrG.assign(nbrO.size(), 0.0); nbrB.assign(nbrO.size(), 0.0); nbrMB.assign(nbrO.size(), 0.0);
        buildUnitLists(nbrStart, nbrO);
      } else {
        lvStart.assign(L[ts] + 1, 0);
        for (int l = 0; l < L[ts]; ++l) { for (auto& e : nbr[l]) { int o = oIndex(cross[e.first], e.second), ko = otherK(cross[e.first]);
            for (int a = 0; a < ko; ++a) lvRows.push_back(o + a); }
          lvStart[l + 1] = (int)lvRows.size(); }
        size_t tot = lvRows.size() * (size_t)k[ts];
        lvB.assign(tot, 0.0); lvC.assign(tot, 0.0); lvG.assign(tot, 0.0);
        for (auto& cr : cross) if (cr.role) { cr.Bv.clear(); cr.Gv.clear(); }
        double avgm = L[ts] ? (double)lvRows.size() / L[ts] : 0.0;
        denseUpd = avgm >= 0.25 * q2;
        if (!denseUpd) buildUnitLists(lvStart, lvRows);
        chunkLv = std::max(1, (int)(4e6 / ((double)q2 * k[ts] + 1.0)));
      }
    } else buildSparsePattern();
    // ---- family pieces
    mtrials = Vec::Ones(n); offset = Vec::Zero(n); pw = Vec::Ones(n);
  }

  void setTrials(const Vec& m) { mtrials = m; }
  void setPw(const Vec& w_) { pw = w_; }
  void setOffset(const Vec& o) { offset = o; }
  void initGLMM() {
    llConst = 0;
    ylc = Vec::Zero(family == 2 ? n : 0);
    for (int i = 0; i < n; ++i) {
      if (family == 1) llConst += pw[i] * (lgam_ts(mtrials[i] + 1) - lgam_ts(y[i] + 1) - lgam_ts(mtrials[i] - y[i] + 1));
      else if (family == 2) {
        const double yi = y[i];
        if (yi > 0) {
          ylc[i] = yi * std::log(yi) - yi;
          // y log y - y - lgamma(y + 1) = -(log(2 pi y) / 2 + Stirling's series) without cancellation for large y
          double c;
          if (yi <= 15) c = ylc[i] - lgam_ts(yi + 1);
          else { const double r = 1.0 / yi, r2 = r * r;
            c = -(0.5 * std::log(2.0 * M_PI * yi) + r * (1.0 / 12 - r2 * (1.0 / 360 - r2 * (1.0 / 1260 - r2 / 1680)))); }
          llConst += pw[i] * c;
        }
      }
      else if (family == 3) llConst -= pw[i] * lgam_ts(y[i] + 1);
      else if (family == 4 && y[i] > 0) llConst -= pw[i] * std::log(y[i]);        // the -log y of (alpha - 1) log y (zeros: hurdle)

    }
    u = Vec::Zero(q);
  }
  // [X y]'[X y] by BLAS (syrk for X'X, gemv for X'y): multithreaded, symmetric half only
  void crossW() {
    WtW.resize(p + 1, p + 1);
    if (p > 0) {
      Mat XX = Mat::Zero(p, p); const double one = 1.0, zero = 0.0; const int nn = n, pp = p, inc = 1;
      omnila::syrk(true, pp, nn, one, X.data(), nn, zero, XX.data(), pp);
      XX.triangularView<Eigen::StrictlyUpper>() = XX.transpose();
      Vec Xy(p); F77_CALL(dgemv)("T", &nn, &pp, &one, X.data(), &nn, y.data(), &inc, &zero, Xy.data(), &inc FCONE);
      WtW.topLeftCorner(p, p) = XX; WtW.col(p).head(p) = Xy; WtW.row(p).head(p) = Xy.transpose();
    }
    WtW(p, p) = y.squaredNorm();
  }
  Mat ZtXy() const {                                // Z'[X y] without forming [X y]
    Mat out = Mat::Zero(q, p + 1);
    for (int t = 0; t < nT; ++t) { const int* cd = codes[t].data(); int kt = k[t];
      for (int a = 0; a < kt; ++a) { const double* x = Xt[t].col(a).data();
        for (int j = 0; j <= p; ++j) { const double* v = (j < p) ? X.col(j).data() : y.data(); double* o = out.col(j).data();
          for (int i = 0; i < n; ++i) o[off[t] + cd[i] * kt + a] += x[i] * v[i]; } } }
    return out;
  }
  void initLMM(bool reml_) {
    reml = reml_;
    fillBlocks(nullptr);
    crossW(); ZtW = ZtXy();
  }
  void setY(const Vec& ynew) {
    y = ynew; haveState = false;
    if (family == 39) for (int i = 0; i < n; ++i) ycon[i] = jetns::logBell(y[i]);
    if (family != 0) { initGLMM(); return; }      // new response for a GLMM: constants and modes reset
    crossW();
    // only the y column of Z'[X y] changes
    Vec zy = Vec::Zero(q);
    for (int t = 0; t < nT; ++t) { const int* cd = codes[t].data(); int kt = k[t];
      for (int a = 0; a < kt; ++a) { const double* x = Xt[t].col(a).data(); for (int i = 0; i < n; ++i) zy[off[t] + cd[i] * kt + a] += x[i] * y[i]; } }
    ZtW.col(p) = zy;
  }

  // ======================= Z products =======================
  Mat Zt(const Mat& V) const {                     // Z'V (q x m)
    Mat out = Mat::Zero(q, V.cols());
    for (int t = 0; t < nT; ++t) { const int* cd = codes[t].data(); int kt = k[t];
      if (isIdx(t)) { Mat A = Mat::Zero(Xu[t].rows(), V.cols()); const int* ix = ridx[t].data();
        for (int j = 0; j < V.cols(); ++j) { const double* v = V.col(j).data(); double* a = A.col(j).data(); for (int i = 0; i < n; ++i) a[ix[i]] += v[i]; }
        Mat P_; gemmB(true, false, Xu[t], A, P_); out.middleRows(off[t], kt) = P_; continue; }
      if (spRow[t]) { const int* rp = rpS[t].data(); const int* ci = ciS[t].data(); const double* cv = cvS[t].data();
        for (int j = 0; j < V.cols(); ++j) { const double* v = V.col(j).data(); double* o = out.col(j).data();
          for (int i = 0; i < n; ++i) { const int base = off[t] + cd[i] * kt; for (int p_ = rp[i]; p_ < rp[i + 1]; ++p_) o[base + ci[p_]] += cv[p_] * v[i]; } }
        continue; }
      for (int a = 0; a < kt; ++a) { const double* x = Xt[t].col(a).data();
        for (int j = 0; j < V.cols(); ++j) { const double* v = V.col(j).data(); double* o = out.col(j).data();
          for (int i = 0; i < n; ++i) o[off[t] + cd[i] * kt + a] += x[i] * v[i]; } } }
    return out;
  }
  Vec Zmul(const Vec& b) const {                   // Z b (n)
    Vec out = Vec::Zero(n);
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    for (int t = 0; t < nT; ++t) { const int* cd = codes[t].data(); int kt = k[t];
      if (isIdx(t)) { Mat bt = b.segment(off[t], kt), F_; gemmB(false, false, Xu[t], bt, F_); const double* f = F_.data(); const int* ix = ridx[t].data();
        double* o = out.data();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
        for (int i = 0; i < n; ++i) o[i] += f[ix[i]];
        continue; }
      if (spRow[t]) { const int* rp = rpS[t].data(); const int* ci = ciS[t].data(); const double* cv = cvS[t].data(); double* o = out.data();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
        for (int i = 0; i < n; ++i) { const int base = off[t] + cd[i] * kt; double sacc = 0;
          for (int p_ = rp[i]; p_ < rp[i + 1]; ++p_) sacc += cv[p_] * b[base + ci[p_]]; o[i] += sacc; }
        continue; }
      const double* bb = b.data(); double* o = out.data(); const int ot = off[t];
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
      for (int i = 0; i < n; ++i) { double acc = o[i]; const int base = ot + cd[i] * kt;
        for (int a = 0; a < kt; ++a) acc += Xt[t](i, a) * bb[base + a];
        o[i] = acc; } }
    return out;
  }
  Mat lambdaMul(const Mat& B, bool Lt) const {     // Lambda' B (Lt) or Lambda B
    Mat out(B.rows(), B.cols());
    for (int t = 0; t < nT; ++t) { int kt = k[t];
      if (kt == 1) { out.middleRows(off[t], L[t]) = T[t](0, 0) * B.middleRows(off[t], L[t]); continue; }
      if (kt >= 24) { Mat Tm = Lt ? Mat(T[t].transpose()) : T[t];
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt; out.middleRows(r0, kt).noalias() = Tm * B.middleRows(r0, kt); }
        continue; }
      const double* Tt = T[t].data(); const int m = B.cols();
      for (int j = 0; j < m; ++j) { const double* bj = B.col(j).data(); double* oj = out.col(j).data();
        for (int l = 0; l < L[t]; ++l) { const int r0 = off[t] + l * kt; const double* b = bj + r0; double* o = oj + r0;
          if (Lt) { for (int a = 0; a < kt; ++a) { const double* tc = Tt + (size_t)a * kt; double s = 0; for (int i = 0; i < kt; ++i) s += tc[i] * b[i]; o[a] = s; } }
          else { for (int a = 0; a < kt; ++a) o[a] = 0.0;
                 for (int i = 0; i < kt; ++i) { const double bi = b[i]; const double* tc = Tt + (size_t)i * kt; for (int a = 0; a < kt; ++a) o[a] += tc[a] * bi; } } } } }
    return out;
  }
  Mat ztzMul(const Mat& B) const {                 // (Z'WZ) B from the blocks
    Mat out = Mat::Zero(B.rows(), B.cols());
    if (scalar) {
      for (int j = 0; j < B.cols(); ++j) { const double* bj = B.col(j).data(); double* oj = out.col(j).data();
        for (int t = 0; t < nT; ++t) { const double* Dt = D[t].data(); int o = off[t]; for (int l = 0; l < L[t]; ++l) oj[o + l] += Dt[l] * bj[o + l]; }
        for (auto& cr : cross) { const int o1 = off[cr.t1], o2 = off[cr.t2]; const int* l1 = cr.l1.data(); const int* l2 = cr.l2.data(); const double* z = cr.z.data();
          for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r = o1 + l1[bi], c = o2 + l2[bi]; oj[r] += z[bi] * bj[c]; oj[c] += z[bi] * bj[r]; } } }
      return out;
    }
    const int m = B.cols();
    for (int t = 0; t < nT; ++t) { int kt = k[t];
      if (kt >= 24) {
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt;
          out.middleRows(r0, kt).noalias() += Eigen::Map<const Mat>(&D[t][(size_t)l * kt * kt], kt, kt) * B.middleRows(r0, kt); }
        continue; }
      const double* Dt = D[t].data();
      for (int j = 0; j < m; ++j) { const double* bj = B.col(j).data(); double* oj = out.col(j).data();
        for (int l = 0; l < L[t]; ++l) { const int r0 = off[t] + l * kt; const double* Dl = Dt + (size_t)l * kt * kt; double* o = oj + r0;
          for (int b = 0; b < kt; ++b) { const double bv = bj[r0 + b]; const double* dc = Dl + (size_t)b * kt; for (int a = 0; a < kt; ++a) o[a] += dc[a] * bv; } } } }
    for (auto& cr : cross) { const int k1 = k[cr.t1], k2 = k[cr.t2];
      if (k1 >= 24 || k2 >= 24) {
        for (size_t bi = 0; bi < cr.l1.size(); ++bi) {
          int r0 = off[cr.t1] + cr.l1[bi] * k1, c0 = off[cr.t2] + cr.l2[bi] * k2;
          Eigen::Map<const Mat> Zb(&cr.z[bi * k1 * k2], k1, k2);
          out.middleRows(r0, k1).noalias() += Zb * B.middleRows(c0, k2);
          out.middleRows(c0, k2).noalias() += Zb.transpose() * B.middleRows(r0, k1); }
        continue; }
      const int o1 = off[cr.t1], o2 = off[cr.t2]; const int* l1 = cr.l1.data(); const int* l2 = cr.l2.data();
      const double* z = cr.z.data(); const size_t nb = cr.l1.size();
      const int nth = (double)nb * k1 * k2 * m >= 2e5 && m > 1 ? std::min(g_omni_threads, m) : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
      for (int j = 0; j < m; ++j) OMNI_KDISPATCH(ztzCrossCol, k1, k2, k1, k2, nb, l1, l2, o1, o2, z, B.col(j).data(), out.col(j).data()); }
    return out;
  }

  // ======================= Z'WZ blocks =======================
  void fillBlocks(const double* wt) {
    std::vector<const double*> wT(nT, wt), wC(cross.size(), wt); fillBlocksW(wT, wC);
  }
  void fillBlocksW(const std::vector<const double*>& wTv, const std::vector<const double*>& wCv) {
    for (int t = 0; t < nT; ++t) std::fill(D[t].begin(), D[t].end(), 0.0);
    for (auto& cr : cross) std::fill(cr.z.begin(), cr.z.end(), 0.0);
    for (int t = 0; t < nT; ++t) { const int* cd = codes[t].data(); int kt = k[t]; double* Dt = D[t].data(); const double* wt = wTv[t];
      if (kt == 1 && !isIdx(t)) { const double* x = Xt[t].data();
        if (wt) for (int i = 0; i < n; ++i) Dt[cd[i]] += wt[i] * x[i] * x[i]; else for (int i = 0; i < n; ++i) Dt[cd[i]] += x[i] * x[i];
        continue; }
      if (spRow[t]) { const int* rp = rpS[t].data(); const int* ci = ciS[t].data(); const double* cv = cvS[t].data();
        for (int i = 0; i < n; ++i) { double wi = wt ? wt[i] : 1.0; double* Dl = Dt + (size_t)cd[i] * kt * kt;
          for (int pb = rp[i]; pb < rp[i + 1]; ++pb) { double xb = wi * cv[pb]; int b = ci[pb];
            for (int pa = rp[i]; pa < rp[i + 1]; ++pa) Dl[ci[pa] + b * kt] += cv[pa] * xb; } }
        continue; }
      if (isIdx(t)) {                               // discretized: weights summed per unique row, then m x k products
        Vec ws; if (wt) ws = aggIdx(t, wt); else { Vec one = Vec::Ones(n); ws = aggIdx(t, one.data()); }
        Mat WU = ws.asDiagonal() * Xu[t], Dm; gemmB(true, false, Xu[t], WU, Dm); Eigen::Map<Mat>(Dt, kt, kt) = Dm;
        continue; }
      if (L[t] == 1) {                              // one level (smooths, the REML fixed term): one GEMM
        Mat Dm;
        if (wt) { Mat WX = Eigen::Map<const Vec>(wt, n).asDiagonal() * Xt[t]; gemmB(true, false, Xt[t], WX, Dm); }
        else gemmB(true, false, Xt[t], Xt[t], Dm);
        Eigen::Map<Mat>(Dt, kt, kt) = Dm;
        continue; }
      const double* xr = XtR[t].data();               // rows stored contiguously
      for (int i = 0; i < n; ++i) { double wi = wt ? wt[i] : 1.0; double* Dl = Dt + (size_t)cd[i] * kt * kt; const double* xi = xr + (size_t)i * kt;
        for (int b = 0; b < kt; ++b) { double xb = wi * xi[b]; double* Db = Dl + (size_t)b * kt; for (int a = 0; a < kt; ++a) Db[a] += xi[a] * xb; } } }
    for (size_t ci_ = 0; ci_ < cross.size(); ++ci_) { Cross& cr = cross[ci_]; const double* wt = wCv[ci_];
      int k1 = k[cr.t1], k2 = k[cr.t2]; const int* rb = cr.rowBlk.data(); double* z = cr.z.data();
      if ((isIdx(cr.t1) || isIdx(cr.t2)) && cr.l1.size() == 1) {   // discretized term(s), one block
        Eigen::Map<Mat> Zm(z, k1, k2); const bool i1 = isIdx(cr.t1), i2 = isIdx(cr.t2);
        if (i1 && i2 && (double)Xu[cr.t1].rows() * Xu[cr.t2].rows() <= 2e7) {
          Mat Wt = Mat::Zero(Xu[cr.t1].rows(), Xu[cr.t2].rows()); const int* a1 = ridx[cr.t1].data(); const int* a2 = ridx[cr.t2].data();
          for (int i = 0; i < n; ++i) Wt(a1[i], a2[i]) += wt ? wt[i] : 1.0;
          Mat WX2, Zt_; gemmB(false, false, Wt, Xu[cr.t2], WX2); gemmB(true, false, Xu[cr.t1], WX2, Zt_); Zm = Zt_;
          continue; }
        const int ti = i1 ? cr.t1 : cr.t2, to = i1 ? cr.t2 : cr.t1;       // aggregate the other term's weighted rows by index
        const int ko = k[to]; Mat G = Mat::Zero(Xu[ti].rows(), ko); const int* ix = ridx[ti].data();
        if (isIdx(to)) { const int* io = ridx[to].data();
          for (int i = 0; i < n; ++i) { double wi = wt ? wt[i] : 1.0; for (int b = 0; b < ko; ++b) G(ix[i], b) += wi * Xu[to](io[i], b); } }
        else for (int b = 0; b < ko; ++b) { const double* x = Xt[to].col(b).data();
          for (int i = 0; i < n; ++i) G(ix[i], b) += (wt ? wt[i] : 1.0) * x[i]; }
        Mat Zt_; if (i1) gemmB(true, false, Xu[ti], G, Zt_); else gemmB(true, false, G, Xu[ti], Zt_); Zm = Zt_;
        continue; }
      if (k1 == 1 && k2 == 1) { const double* x1 = Xt[cr.t1].data(); const double* x2 = Xt[cr.t2].data();
        if (wt) for (int i = 0; i < n; ++i) z[rb[i]] += wt[i] * x1[i] * x2[i]; else for (int i = 0; i < n; ++i) z[rb[i]] += x1[i] * x2[i];
        continue; }
      if (spRow[cr.t1] || spRow[cr.t2]) {           // nonzeros of each row (all columns of a dense term)
        std::vector<int> c1, c2; std::vector<double> v1, v2;
        auto rowNz = [&](int t, int i, std::vector<int>& cc, std::vector<double>& vv) { cc.clear(); vv.clear();
          if (spRow[t]) { for (int p = rpS[t][i]; p < rpS[t][i + 1]; ++p) { cc.push_back(ciS[t][p]); vv.push_back(cvS[t][p]); } }
          else for (int a = 0; a < k[t]; ++a) { double v = Xt[t](i, a); if (v != 0) { cc.push_back(a); vv.push_back(v); } } };
        for (int i = 0; i < n; ++i) { double wi = wt ? wt[i] : 1.0; double* zb = z + (size_t)rb[i] * k1 * k2;
          rowNz(cr.t1, i, c1, v1); rowNz(cr.t2, i, c2, v2);
          for (size_t pb = 0; pb < c2.size(); ++pb) { double xb = wi * v2[pb]; for (size_t pa = 0; pa < c1.size(); ++pa) zb[c1[pa] + c2[pb] * k1] += v1[pa] * xb; } }
        continue; }
      if (cr.l1.size() == 1) {                        // a single block: one GEMM
        Eigen::Map<Mat> Zm(z, k1, k2); Mat Zt_;
        if (wt) { Mat WX = Eigen::Map<const Vec>(wt, n).asDiagonal() * Xt[cr.t2]; gemmB(true, false, Xt[cr.t1], WX, Zt_); }
        else gemmB(true, false, Xt[cr.t1], Xt[cr.t2], Zt_);
        Zm = Zt_;
        continue; }
      if (isIdx(cr.t1) || isIdx(cr.t2)) {             // discretized side: its rows from the (transposed) unique-row matrix
        const Mat& U1 = isIdx(cr.t1) ? XuT[cr.t1] : Xt[cr.t1]; const Mat& U2 = isIdx(cr.t2) ? XuT[cr.t2] : Xt[cr.t2];
        std::vector<double> x1(k1), x2(k2);
        for (int i = 0; i < n; ++i) { double wi = wt ? wt[i] : 1.0; double* zb = z + (size_t)rb[i] * k1 * k2;
          if (isIdx(cr.t1)) { const double* u = &U1(0, ridx[cr.t1][i]); for (int a = 0; a < k1; ++a) x1[a] = u[a]; } else for (int a = 0; a < k1; ++a) x1[a] = Xt[cr.t1](i, a);
          if (isIdx(cr.t2)) { const double* u = &U2(0, ridx[cr.t2][i]); for (int b = 0; b < k2; ++b) x2[b] = u[b]; } else for (int b = 0; b < k2; ++b) x2[b] = Xt[cr.t2](i, b);
          for (int b = 0; b < k2; ++b) { double xb = wi * x2[b]; for (int a = 0; a < k1; ++a) zb[a + b * k1] += x1[a] * xb; } }
        continue; }
      for (int i = 0; i < n; ++i) { double wi = wt ? wt[i] : 1.0; double* zb = z + (size_t)rb[i] * k1 * k2;
        for (int b = 0; b < k2; ++b) { double xb = wi * Xt[cr.t2](i, b); for (int a = 0; a < k1; ++a) zb[a + b * k1] += Xt[cr.t1](i, a) * xb; } } }
  }

  void setTheta(const double* th) {
    for (int t = 0; t < nT; ++t) { int c = thOff[t];
      T[t].setZero(); for (int j = 0; j < k[t]; ++j) for (int i = j; i < k[t]; ++i) T[t](i, j) = th[c++]; }
  }

  // ======================= sparse mode =======================
  void buildSparsePattern() {
    std::vector<Eigen::Triplet<double>> trip;
    for (int t = 0; t < nT; ++t) for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * k[t];
      for (int b = 0; b < k[t]; ++b) for (int a = b; a < k[t]; ++a) trip.emplace_back(r0 + a, r0 + b, 1.0); }
    for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2];
      for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = off[cr.t1] + cr.l1[bi] * k1, c0 = off[cr.t2] + cr.l2[bi] * k2;
        for (int b = 0; b < k2; ++b) for (int a = 0; a < k1; ++a) trip.emplace_back(r0 + a, c0 + b, 1.0); } }
    M.resize(q, q); M.setFromTriplets(trip.begin(), trip.end()); M.makeCompressed();
    auto posOf = [&](int r, int c) -> int { const int* b = M.innerIndexPtr() + M.outerIndexPtr()[c];
      const int* e = M.innerIndexPtr() + M.outerIndexPtr()[c + 1]; return (int)(std::lower_bound(b, e, r) - M.innerIndexPtr()); };
    dpos.assign(nT, {});
    for (int t = 0; t < nT; ++t) for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * k[t];
      for (int b = 0; b < k[t]; ++b) for (int a = b; a < k[t]; ++a) dpos[t].push_back(posOf(r0 + a, r0 + b)); }
    for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2];
      for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = off[cr.t1] + cr.l1[bi] * k1, c0 = off[cr.t2] + cr.l2[bi] * k2;
        for (int b = 0; b < k2; ++b) for (int a = 0; a < k1; ++a) cr.mpos.push_back(posOf(r0 + a, c0 + b)); } }
    llt.analyzePattern(M);
    denseM = q <= 3000 && (double)M.nonZeros() > 0.3 * q * (q + 1.0) / 2;
  }

  bool factorizeSparse() {
    if (denseM) {                                    // nearly dense M: assemble the lower triangle directly, BLAS products
      Md.setZero(q, q); Mat V;
      for (int t = 0; t < nT; ++t) { int kt = k[t]; const double one = pen.empty() || pen[t] ? 1.0 : 0.0;
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt;
          tdtB(T[t], &D[t][(size_t)l * kt * kt], kt, diagD[t], V);
          Md.block(r0, r0, kt, kt) = V; for (int a = 0; a < kt; ++a) Md(r0 + a, r0 + a) += one; } }
      for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2]; Mat ZT, V2;
        for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = off[cr.t1] + cr.l1[bi] * k1, c0 = off[cr.t2] + cr.l2[bi] * k2;
          gemmB(false, false, Mat(Eigen::Map<const Mat>(&cr.z[bi * k1 * k2], k1, k2)), T[cr.t2], ZT);
          gemmB(true, false, T[cr.t1], ZT, V2); Md.block(r0, c0, k1, k2) = V2; } }
      int info = omnila::potrf(Md);
      if (info != 0) return false;
      ldL2 = 0; for (int j = 0; j < q; ++j) ldL2 += std::log(Md(j, j)); ldL2 *= 2.0; return true;
    }
    double* mv = M.valuePtr();
    for (int t = 0; t < nT; ++t) { int kt = k[t]; const int* pos = dpos[t].data(); int c = 0;
      const double one = pen.empty() || pen[t] ? 1.0 : 0.0;
      if (kt == 1) { double s2 = T[t](0, 0) * T[t](0, 0); for (int l = 0; l < L[t]; ++l) mv[pos[l]] = s2 * D[t][l] + one; continue; }
      Mat V(kt, kt);
      for (int l = 0; l < L[t]; ++l) {
        tdtB(T[t], &D[t][(size_t)l * kt * kt], kt, diagD[t], V);
        for (int b = 0; b < kt; ++b) for (int a = b; a < kt; ++a) mv[pos[c++]] = V(a, b) + (a == b ? one : 0.0); } }
    for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2]; const int* pos = cr.mpos.data();
      if (k1 == 1 && k2 == 1) { double s = T[cr.t1](0, 0) * T[cr.t2](0, 0); for (size_t bi = 0; bi < cr.l1.size(); ++bi) mv[pos[bi]] = s * cr.z[bi]; continue; }
      Mat V(k1, k2); int c = 0;
      for (size_t bi = 0; bi < cr.l1.size(); ++bi) {
        V.noalias() = T[cr.t1].transpose() * Eigen::Map<const Mat>(&cr.z[bi * k1 * k2], k1, k2) * T[cr.t2];
        for (int b = 0; b < k2; ++b) for (int a = 0; a < k1; ++a) mv[pos[c++]] = V(a, b); } }
    if (denseM) {
      int info = omnila::potrf(Md);
      if (info != 0) return false;
      ldL2 = 0; for (int j = 0; j < q; ++j) ldL2 += std::log(Md(j, j)); ldL2 *= 2.0; return true;
    }
    llt.factorize(M);
    if (llt.info() != Eigen::Success) return false;
    const SpMat& Lf = llt.matrixL().nestedExpression();
    ldL2 = 0; for (int j = 0; j < q; ++j) ldL2 += std::log(Lf.valuePtr()[Lf.outerIndexPtr()[j]]);
    ldL2 *= 2.0; return true;
  }

  void selectedInverseSparse() {                    // Takahashi recurrences on the pattern of L
    const SpMat& Lf = llt.matrixL().nestedExpression();
    const int* cp = Lf.outerIndexPtr(); const int* ri = Lf.innerIndexPtr(); const double* lx = Lf.valuePtr();
    int N = Lf.cols(); Zsel.assign(Lf.nonZeros(), 0.0);
    if (N <= 4000 && (double)Lf.nonZeros() > 0.3 * N * (N + 1.0) / 2) {    // a nearly dense factor: LAPACK inverse, then read the pattern
      Mat Ld = Mat::Zero(N, N);
      for (int j = 0; j < N; ++j) for (int p = cp[j]; p < cp[j + 1]; ++p) Ld(ri[p], j) = lx[p];
      int info = omnila::potri(Ld);                                    // L^{-T} L^{-1}, lower triangle
      if (info == 0) { for (int j = 0; j < N; ++j) for (int p = cp[j]; p < cp[j + 1]; ++p) Zsel[p] = Ld(ri[p], j); return; }
    }
    auto find = [&](int r, int c) -> int { const int* b = ri + cp[c]; const int* e = ri + cp[c + 1]; return (int)(std::lower_bound(b, e, r) - ri); };
    std::vector<double> tmp;
    for (int j = N - 1; j >= 0; --j) {
      int p0 = cp[j], m = cp[j + 1] - p0 - 1; double d = lx[p0];
      tmp.assign(m, 0.0);
      for (int a = 0; a < m; ++a) { int i = ri[p0 + 1 + a]; double s = 0;
        for (int b = 0; b < m; ++b) { int kk = ri[p0 + 1 + b]; s += lx[p0 + 1 + b] * (i >= kk ? Zsel[find(i, kk)] : Zsel[find(kk, i)]); }
        tmp[a] = -s / d; }
      double s = 0; for (int b = 0; b < m; ++b) { s += lx[p0 + 1 + b] * tmp[b]; Zsel[p0 + 1 + b] = tmp[b]; }
      Zsel[p0] = 1.0 / (d * d) - s / d;
    }
  }
  double minvSparse(int i, int j) const {
    const SpMat& Lf = llt.matrixL().nestedExpression(); const Eigen::VectorXi& P = llt.permutationP().indices();
    int a = P[i], b = P[j], r = std::max(a, b), c = std::min(a, b);
    const int* cp = Lf.outerIndexPtr(); const int* ri = Lf.innerIndexPtr();
    const int* it = std::lower_bound(ri + cp[c], ri + cp[c + 1], r);
    return (it == ri + cp[c + 1] || *it != r) ? 0.0 : Zsel[it - ri];
  }

  // ======================= block mode =======================
  inline int oIndex(const Cross& cr, size_t bi) const { return cr.role == 1 ? off2[cr.t2] + cr.l2[bi] * k[cr.t2] : off2[cr.t1] + cr.l1[bi] * k[cr.t1]; }
  inline int otherK(const Cross& cr) const { return cr.role == 1 ? k[cr.t2] : k[cr.t1]; }
  inline int otherT(const Cross& cr) const { return cr.role == 1 ? cr.t2 : cr.t1; }
  void Spotrs(Mat& B) const {                      // B <- S^{-1} B with the LAPACK factor in S
    omnila::potrs(S, B);
  }
  void Strsm(Mat& B) const {                       // B <- L_S^{-1} B
    omnila::trsm(S, false, B);
  }

  bool factorizeBlock() {
    const int ks = k[ts], Ls = L[ts];
    double ldA = 0;
    const double oneS = pen.empty() || pen[ts] ? 1.0 : 0.0;
    if (ks == 1) { double s2 = T[ts](0, 0) * T[ts](0, 0); Ach1.resize(Ls);
      for (int l = 0; l < Ls; ++l) { double a = s2 * D[ts][l] + oneS; if (!(a > 0)) return false; Ach1[l] = std::sqrt(a); ldA += std::log(a); } }
    else {                                           // A_l = T' D_l T + I and its Cholesky factor, level by level
      if ((int)Achol.size() != Ls || (Ls && Achol[0].rows() != ks)) Achol.assign(Ls, Mat::Zero(ks, ks));
      ldAv.assign(Ls, 0.0); int bad = 0; const double* Tt = T[ts].data();
      const int nth = (double)Ls * ks * ks * ks >= 2e5 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel num_threads(nth) reduction(|:bad)
#endif
      { std::vector<double> W((size_t)ks * ks), A((size_t)ks * ks);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int l = 0; l < Ls; ++l) {
          const double* Dl = &D[ts][(size_t)l * ks * ks];
          for (int b = 0; b < ks; ++b) for (int a = 0; a < ks; ++a) { double sm = 0; for (int c = 0; c < ks; ++c) sm += Dl[a + (size_t)c * ks] * Tt[c + (size_t)b * ks]; W[a + (size_t)b * ks] = sm; }
          for (int b = 0; b < ks; ++b) for (int a = b; a < ks; ++a) { const double* tc = Tt + (size_t)a * ks; const double* wc = W.data() + (size_t)b * ks; double sm = 0;
            for (int c = 0; c < ks; ++c) sm += tc[c] * wc[c]; A[a + (size_t)b * ks] = sm + (a == b ? oneS : 0.0); }
          double* Lc = Achol[l].data(); double ld = 0;
          for (int j = 0; j < ks; ++j) {
            double d = A[j + (size_t)j * ks]; for (int r = 0; r < j; ++r) d -= Lc[j + (size_t)r * ks] * Lc[j + (size_t)r * ks];
            if (!(d > 0)) { bad = 1; break; }
            const double ljj = std::sqrt(d); Lc[j + (size_t)j * ks] = ljj; ld += 2.0 * std::log(ljj);
            for (int i = 0; i < j; ++i) Lc[i + (size_t)j * ks] = 0.0;
            for (int i = j + 1; i < ks; ++i) { double sm = A[i + (size_t)j * ks]; for (int r = 0; r < j; ++r) sm -= Lc[i + (size_t)r * ks] * Lc[j + (size_t)r * ks]; Lc[i + (size_t)j * ks] = sm / ljj; } }
          ldAv[l] = ld; } }
      if (bad) return false;
      for (int l = 0; l < Ls; ++l) ldA += ldAv[l]; }
    if (scalar) {
      double ths = T[ts](0, 0);
      for (int l = 0; l < Ls; ++l) { double ia = 1.0 / (Ach1[l] * Ach1[l]);
        for (int f = nbrStart[l]; f < nbrStart[l + 1]; ++f) { const Cross& c = cross[nbrCi[f]];
          double b = ths * T[otherT(c)](0, 0) * c.z[nbrBi[f]]; nbrB[f] = b; nbrG[f] = b * ia; } }
    } else {
      // per level: B_l (rows: the level's neighbours), C_l = B_l L_l^{-T}, G_l = C_l L_l^{-1} = B_l A_l^{-1}
      const double* Tts = T[ts].data();
      const int nth = (double)lvStart[Ls] * ks * ks >= 2e5 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel num_threads(nth)
#endif
      { std::vector<double> U;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int l = 0; l < Ls; ++l) {
          const int m = lvStart[l + 1] - lvStart[l]; if (!m) continue;
          const size_t o0 = (size_t)lvStart[l] * ks;
          double* Bl = &lvB[o0]; double* Cl = &lvC[o0]; double* Gl = &lvG[o0];
          int r = 0;
          for (auto& e : nbr[l]) { const Cross& c = cross[e.first]; const int ko = otherK(c), to = otherT(c);
            const double* zb = &c.z[(size_t)e.second * ks * ko]; const double* Tto = T[to].data();
            if (ko == 1) { const double tto = Tto[0];        // the block is a vector either way
              for (int b = 0; b < ks; ++b) { const double* tc = Tts + (size_t)b * ks; double sm = 0; for (int d = 0; d < ks; ++d) sm += zb[d] * tc[d]; Bl[r + (size_t)b * m] = tto * sm; } }
            else {                                          // U = Zx T_ts (ko x ks), Zx the block oriented ko x ks; B = T_to' U
              U.resize((size_t)ko * ks);
              for (int b = 0; b < ks; ++b) for (int cc = 0; cc < ko; ++cc) { double sm = 0;
                if (c.role == 1) { for (int d = 0; d < ks; ++d) sm += zb[d + (size_t)cc * ks] * Tts[d + (size_t)b * ks]; }
                else { for (int d = 0; d < ks; ++d) sm += zb[cc + (size_t)d * ko] * Tts[d + (size_t)b * ks]; }
                U[cc + (size_t)b * ko] = sm; }
              for (int b = 0; b < ks; ++b) for (int a = 0; a < ko; ++a) { const double* tc = Tto + (size_t)a * ko; double sm = 0;
                for (int cc = 0; cc < ko; ++cc) sm += tc[cc] * U[cc + (size_t)b * ko]; Bl[r + a + (size_t)b * m] = sm; } }
            r += ko; }
          if (ks == 1) { const double ia = 1.0 / Ach1[l]; for (int a = 0; a < m; ++a) { Cl[a] = Bl[a] * ia; Gl[a] = Cl[a] * ia; } continue; }
          const Mat& Lc = Achol[l];
          for (int j = 0; j < ks; ++j) { double* cj = Cl + (size_t)j * m; const double* bj = Bl + (size_t)j * m;   // C L' = B
            for (int a = 0; a < m; ++a) cj[a] = bj[a];
            for (int i = 0; i < j; ++i) { const double lji = Lc(j, i); const double* ci = Cl + (size_t)i * m; for (int a = 0; a < m; ++a) cj[a] -= ci[a] * lji; }
            const double il = 1.0 / Lc(j, j); for (int a = 0; a < m; ++a) cj[a] *= il; }
          for (int j = ks - 1; j >= 0; --j) { double* gj = Gl + (size_t)j * m; const double* cj = Cl + (size_t)j * m;   // G L = C
            for (int a = 0; a < m; ++a) gj[a] = cj[a];
            for (int i = j + 1; i < ks; ++i) { const double lij = Lc(i, j); const double* gi = Gl + (size_t)i * m; for (int a = 0; a < m; ++a) gj[a] -= gi[a] * lij; }
            const double il = 1.0 / Lc(j, j); for (int a = 0; a < m; ++a) gj[a] *= il; }
        } }
    }
    // S = C - sum_l G_l B_l' (lower triangle; neighbours are sorted by S index)
    S.setZero();
    for (int t = 0; t < nT; ++t) if (t != ts) { int kt = k[t];
      for (int l = 0; l < L[t]; ++l) { int o = off2[t] + l * kt;
        S.block(o, o, kt, kt).noalias() += T[t].transpose() * Eigen::Map<const Mat>(&D[t][(size_t)l * kt * kt], kt, kt) * T[t];
        S.block(o, o, kt, kt).diagonal().array() += (pen.empty() || pen[t]) ? 1.0 : 0.0; } }
    for (auto& cr : cross) if (!cr.role) { int k1 = k[cr.t1], k2 = k[cr.t2];
      for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int o1 = off2[cr.t1] + cr.l1[bi] * k1, o2 = off2[cr.t2] + cr.l2[bi] * k2;
        Mat V = T[cr.t1].transpose() * Eigen::Map<const Mat>(&cr.z[bi * k1 * k2], k1, k2) * T[cr.t2];
        if (o1 > o2) S.block(o1, o2, k1, k2) += V; else S.block(o2, o1, k2, k1) += V.transpose(); } }
    if (scalar) {                                  // S -= sum_l g_l b_l' column by column: each column's updates in level order
      const int* oo = nbrO.data(); const double* gg = nbrG.data(); const double* bb = nbrB.data();
      const int nth = q2 >= 64 && nbrO.size() >= 20000 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic, 16)
#endif
      for (int u = 0; u < q2; ++u) { double* col = S.col(u).data();
        for (int e = ucStart[u]; e < ucStart[u + 1]; ++e) { const int b = ucPos[e], f1 = nbrStart[ucLev[e] + 1]; const double bv = bb[b];
          for (int a = b; a < f1; ++a) col[oo[a]] -= gg[a] * bv; } }
    } else if (denseUpd) {                         // S -= sum_l C_l C_l' by chunked dense rank-k updates
      for (int l0 = 0; l0 < Ls; l0 += chunkLv) { int l1 = std::min(Ls, l0 + chunkLv), kc = (l1 - l0) * ks;
        Mat Cc = Mat::Zero(q2, kc);
        for (int l = l0; l < l1; ++l) { int m = lvStart[l + 1] - lvStart[l]; Eigen::Map<const Mat> Cl(&lvC[(size_t)lvStart[l] * ks], m, ks);
          const int* rows = &lvRows[lvStart[l]]; for (int b = 0; b < ks; ++b) { double* cc = Cc.col((l - l0) * ks + b).data(); const double* cl = Cl.col(b).data();
            for (int a = 0; a < m; ++a) cc[rows[a]] = cl[a]; } }
        int nq = q2; double mone = -1.0, one = 1.0;
        omnila::syrk(false, nq, kc, mone, Cc.data(), nq, one, S.data(), nq); }
    } else {                                       // sparse neighbourhoods: S -= sum_l C_l C_l' column by column, in level order
      const int nth = q2 >= 64 && lvRows.size() >= 20000 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic, 16)
#endif
      for (int u = 0; u < q2; ++u) { double* col = S.col(u).data();
        for (int e = ucStart[u]; e < ucStart[u + 1]; ++e) { const int l = ucLev[e], s0 = lvStart[l], m = lvStart[l + 1] - s0, a = ucPos[e] - s0;
          const double* Cl = &lvC[(size_t)s0 * ks]; const int* rows = &lvRows[s0];
          for (int ap = a; ap < m; ++ap) { double v = 0; for (int j = 0; j < ks; ++j) v += Cl[ap + (size_t)j * m] * Cl[a + (size_t)j * m]; col[rows[ap]] -= v; } } }
    }
    int info = omnila::potrf(S);   // lower triangle only
    if (info != 0) return false;
    double ldS = 0; for (int j = 0; j < q2; ++j) ldS += std::log(S(j, j));
    ldL2 = ldA + 2.0 * ldS; return true;
  }

  Mat solveBlock(const Mat& r) const {
    const int ks = k[ts], Ls = L[ts], m = r.cols(), mc = m;
    Mat r2(q2, m);
    for (int t = 0; t < nT; ++t) if (t != ts) r2.middleRows(off2[t], k[t] * L[t]) = r.middleRows(off[t], k[t] * L[t]);
    Mat x(q, m);
    if (scalar) {
      for (int j = 0; j < m; ++j) { const double* rj = r.col(j).data(); double* r2j = r2.col(j).data();
        for (int l = 0; l < Ls; ++l) { double rv = rj[off[ts] + l];
          for (int f = nbrStart[l]; f < nbrStart[l + 1]; ++f) r2j[nbrO[f]] -= nbrG[f] * rv; } }
      Mat x2 = r2; Spotrs(x2);
      for (int t = 0; t < nT; ++t) if (t != ts) x.middleRows(off[t], L[t]) = x2.middleRows(off2[t], L[t]);
      for (int j = 0; j < m; ++j) { const double* rj = r.col(j).data(); const double* x2j = x2.col(j).data(); double* xj = x.col(j).data();
        for (int l = 0; l < Ls; ++l) { int r0 = off[ts] + l; double v = rj[r0] / (Ach1[l] * Ach1[l]);
          for (int f = nbrStart[l]; f < nbrStart[l + 1]; ++f) v -= nbrG[f] * x2j[nbrO[f]];
          xj[r0] = v; } }
      return x;
    }
    for (int l = 0; l < Ls; ++l) { const int m = lvStart[l + 1] - lvStart[l]; if (!m) continue; const int r0 = off[ts] + l * ks;
      const double* Gl = &lvG[(size_t)lvStart[l] * ks]; const int* rows = &lvRows[lvStart[l]];
      for (int j = 0; j < mc; ++j) { double* rc = r2.col(j).data(); const double* rl = r.col(j).data() + r0;
        for (int b = 0; b < ks; ++b) { const double v = rl[b]; if (v == 0) continue; const double* gc = Gl + (size_t)b * m;
          for (int a = 0; a < m; ++a) rc[rows[a]] -= gc[a] * v; } } }
    Mat x2 = r2; Spotrs(x2);
    for (int t = 0; t < nT; ++t) if (t != ts) x.middleRows(off[t], k[t] * L[t]) = x2.middleRows(off2[t], k[t] * L[t]);
    for (int l = 0; l < Ls; ++l) { const int r0 = off[ts] + l * ks; const int m = lvStart[l + 1] - lvStart[l];
      const double* Gl = m ? &lvG[(size_t)lvStart[l] * ks] : nullptr; const int* rows = m ? &lvRows[lvStart[l]] : nullptr;
      for (int j = 0; j < mc; ++j) { double* x1 = x.col(j).data() + r0; const double* rl = r.col(j).data() + r0;
        if (ks == 1) x1[0] = rl[0] / (Ach1[l] * Ach1[l]);
        else { const Mat& Lc = Achol[l];
          for (int i = 0; i < ks; ++i) { double sm = rl[i]; for (int c = 0; c < i; ++c) sm -= Lc(i, c) * x1[c]; x1[i] = sm / Lc(i, i); }
          for (int i = ks - 1; i >= 0; --i) { double sm = x1[i]; for (int c = i + 1; c < ks; ++c) sm -= Lc(c, i) * x1[c]; x1[i] = sm / Lc(i, i); } }
        if (m) { const double* x2j = x2.col(j).data();
          for (int b = 0; b < ks; ++b) { const double* gc = Gl + (size_t)b * m; double sm = 0; for (int a = 0; a < m; ++a) sm += gc[a] * x2j[rows[a]]; x1[b] -= sm; } } } }
    return x;
  }

  // ||halfSolve(b)||^2 = b' M^{-1} b (column-wise inner products)
  Mat halfSolve(const Mat& b) const {
    if (mode == 1 && denseM) { Mat x = b; int nq = q, m = b.cols(); double one = 1.0;
      omnila::trsm(Md, false, x); (void)nq; (void)m; (void)one; return x; }
    if (mode == 1) { Mat x = llt.permutationP() * b; llt.matrixL().solveInPlace(x); return x; }
    const int ks = k[ts], Ls = L[ts], m = b.cols();
    Mat out(q, m);                                   // rows: big-term units first, then the S block
    Mat b2p(q2, m);
    for (int t = 0; t < nT; ++t) if (t != ts) b2p.middleRows(off2[t], k[t] * L[t]) = b.middleRows(off[t], k[t] * L[t]);
    if (scalar) {
      for (int j = 0; j < m; ++j) { const double* bj = b.col(j).data(); double* oj = out.col(j).data(); double* pj = b2p.col(j).data();
        for (int l = 0; l < Ls; ++l) { double bv = bj[off[ts] + l]; oj[l] = bv / Ach1[l];
          for (int f = nbrStart[l]; f < nbrStart[l + 1]; ++f) pj[nbrO[f]] -= nbrG[f] * bv; } }
      Strsm(b2p); out.bottomRows(q2) = b2p; return out;
    }
    for (int l = 0; l < Ls; ++l) { const int r0 = off[ts] + l * ks; const int mm = lvStart[l + 1] - lvStart[l];
      const double* Gl = mm ? &lvG[(size_t)lvStart[l] * ks] : nullptr; const int* rows = mm ? &lvRows[lvStart[l]] : nullptr;
      for (int j = 0; j < m; ++j) { const double* bl = b.col(j).data() + r0; double* y1 = out.col(j).data() + (size_t)l * ks;
        if (ks == 1) y1[0] = bl[0] / Ach1[l];
        else { const Mat& Lc = Achol[l]; for (int i = 0; i < ks; ++i) { double sm = bl[i]; for (int c = 0; c < i; ++c) sm -= Lc(i, c) * y1[c]; y1[i] = sm / Lc(i, i); } }
        if (!mm) continue;
        double* bc = b2p.col(j).data();
        for (int c = 0; c < ks; ++c) { const double v = bl[c]; if (v == 0) continue; const double* gc = Gl + (size_t)c * mm; for (int a = 0; a < mm; ++a) bc[rows[a]] -= gc[a] * v; } } }
    Strsm(b2p);
    out.bottomRows(q2) = b2p;
    return out;
  }

  bool factorize() { facOK = (mode == 1) ? factorizeSparse() : factorizeBlock(); return facOK; }
  Mat solveM(const Mat& r) const {
    if (mode == 2) return solveBlock(r);
    if (denseM) { Mat x = r; omnila::potrs(Md, x); return x; }
    Mat x = llt.permutationP() * r; llt.matrixL().solveInPlace(x); llt.matrixU().solveInPlace(x); return llt.permutationPinv() * x;
  }

  // ---- M^{-1} on the block pattern: unit diagonal blocks (MinvD) and cross blocks (MC)
  void computeMinv() {
    if (mode == 1 && denseM) {                      // full inverse from the LAPACK factor, then the blocks
      Mat Mi = Md; omnila::potri(Mi);
      for (int j = 0; j < q; ++j) for (int i = 0; i < j; ++i) Mi(i, j) = Mi(j, i);
      for (int t = 0; t < nT; ++t) { int kt = k[t];
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt;
          Eigen::Map<Mat>(&MinvD[t][(size_t)l * kt * kt], kt, kt) = Mi.block(r0, r0, kt, kt); } }
      for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2];
        for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = off[cr.t1] + cr.l1[bi] * k1, c0 = off[cr.t2] + cr.l2[bi] * k2;
          Eigen::Map<Mat>(&cr.MC[bi * k1 * k2], k1, k2) = Mi.block(r0, c0, k1, k2); } }
      return;
    }
    if (mode == 1) {
      selectedInverseSparse();
      for (int t = 0; t < nT; ++t) { int kt = k[t];
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt; double* o = &MinvD[t][(size_t)l * kt * kt];
          for (int b = 0; b < kt; ++b) for (int a = 0; a < kt; ++a) o[a + b * kt] = minvSparse(r0 + a, r0 + b); } }
      for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2];
        for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = off[cr.t1] + cr.l1[bi] * k1, c0 = off[cr.t2] + cr.l2[bi] * k2;
          double* o = &cr.MC[bi * k1 * k2];
          for (int b = 0; b < k2; ++b) for (int a = 0; a < k1; ++a) o[a + b * k1] = minvSparse(r0 + a, c0 + b); } }
      return;
    }
    const int ks = k[ts], Ls = L[ts];
    Sinv = S; omnila::potri(Sinv);
    { const int nth = q2 >= 256 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic, 32)
#endif
      for (int j = 0; j < q2; ++j) for (int i = 0; i < j; ++i) Sinv(i, j) = Sinv(j, i); }
    for (int t = 0; t < nT; ++t) if (t != ts) { int kt = k[t];
      for (int l = 0; l < L[t]; ++l) { int o = off2[t] + l * kt;
        Eigen::Map<Mat>(&MinvD[t][(size_t)l * kt * kt], kt, kt) = Sinv.block(o, o, kt, kt); } }
    if (scalar) {
      const int* oo = nbrO.data(); const double* gg = nbrG.data();
      const int nth = nbrO.size() >= 20000 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic, 16)
#endif
      for (int l = 0; l < Ls; ++l) { int f0 = nbrStart[l], f1 = nbrStart[l + 1];
        double MA = 1.0 / (Ach1[l] * Ach1[l]);
        for (int a = f0; a < f1; ++a) { double H = 0; const double* col = Sinv.col(oo[a]).data();
          for (int b = f0; b < f1; ++b) H += col[oo[b]] * gg[b];
          nbrMB[a] = -H; MA += gg[a] * H; }
        MinvD[ts][l] = MA; }
    } else {
      // Hl = Sinv[rows_l, rows_l] G_l (m x ks), read as Hl(a, b) = H[(hr ? hr[a] : a) + b * ldH]
      auto finishLevel = [&](int l, const double* H, int ldH, const int* hr, double* Linv) {
        const int m = lvStart[l + 1] - lvStart[l];
        double* MA = &MinvD[ts][(size_t)l * ks * ks];
        if (ks == 1) MA[0] = 1.0 / (Ach1[l] * Ach1[l]);
        else {                                         // A_l^{-1} = L^{-T} L^{-1}
          const Mat& Lc = Achol[l]; std::fill(Linv, Linv + (size_t)ks * ks, 0.0);
          for (int j = 0; j < ks; ++j) { Linv[j + (size_t)j * ks] = 1.0 / Lc(j, j);
            for (int i = j + 1; i < ks; ++i) { double sm = 0; for (int r = j; r < i; ++r) sm += Lc(i, r) * Linv[r + (size_t)j * ks]; Linv[i + (size_t)j * ks] = -sm / Lc(i, i); } }
          for (int j = 0; j < ks; ++j) for (int i = 0; i < ks; ++i) { double sm = 0;
            for (int r = std::max(i, j); r < ks; ++r) sm += Linv[r + (size_t)i * ks] * Linv[r + (size_t)j * ks]; MA[i + (size_t)j * ks] = sm; } }
        if (!m) return;
        const double* Gl = &lvG[(size_t)lvStart[l] * ks];
        for (int j = 0; j < ks; ++j) { const double* hc = H + (size_t)j * ldH;
          for (int i = 0; i < ks; ++i) { const double* gc = Gl + (size_t)i * m; double sm = 0;
            if (hr) { for (int a = 0; a < m; ++a) sm += gc[a] * hc[hr[a]]; } else { for (int a = 0; a < m; ++a) sm += gc[a] * hc[a]; }
            MA[i + (size_t)j * ks] += sm; } }
        int r = 0;
        for (auto& e : nbr[l]) { Cross& c = cross[e.first]; const int ko = otherK(c); double* mb = &c.MB[(size_t)e.second * ko * ks];
          for (int j = 0; j < ks; ++j) { const double* hc = H + (size_t)j * ldH;
            if (hr) { for (int a = 0; a < ko; ++a) mb[a + (size_t)j * ko] = -hc[hr[r + a]]; } else { for (int a = 0; a < ko; ++a) mb[a + (size_t)j * ko] = -hc[r + a]; } }
          r += ko; }
      };
      if (denseUpd) {
        for (int l0 = 0; l0 < Ls; l0 += chunkLv) { int l1 = std::min(Ls, l0 + chunkLv), kc = (l1 - l0) * ks;
          Mat Gc = Mat::Zero(q2, kc);
          for (int l = l0; l < l1; ++l) { int m = lvStart[l + 1] - lvStart[l]; Eigen::Map<const Mat> Gl(&lvG[(size_t)lvStart[l] * ks], m, ks);
            const int* rows = &lvRows[lvStart[l]]; for (int b = 0; b < ks; ++b) for (int a = 0; a < m; ++a) Gc(rows[a], (l - l0) * ks + b) = Gl(a, b); }
          Mat Hc; gemmB(false, false, Sinv, Gc, Hc);
          const int nth = (double)kc * q2 >= 2e5 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel num_threads(nth)
#endif
          { std::vector<double> Linv((size_t)ks * ks);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (int l = l0; l < l1; ++l) finishLevel(l, Hc.data() + (size_t)(l - l0) * ks * q2, q2, &lvRows[lvStart[l]], Linv.data()); } }
      } else {                                     // H_l = Sinv[rows_l, rows_l] G_l level by level (columns of Sinv read at the level's rows)
        const int nth = lvRows.size() >= 20000 ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel num_threads(nth)
#endif
        { std::vector<double> Hl, acc, Linv((size_t)ks * ks);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
          for (int l = 0; l < Ls; ++l) { const int s0 = lvStart[l], m = lvStart[l + 1] - s0; const int* rows = &lvRows[s0];
            Hl.assign((size_t)m * ks, 0.0); acc.resize(ks);
            const double* Gl = &lvG[(size_t)s0 * ks]; double* H = Hl.data();
            // Sinv[rows_l, rows_l] is symmetric: read each column below the diagonal only (rows are ascending)
            for (int b = 0; b < m; ++b) { const double* col = Sinv.col(rows[b]).data();
              const double sbb = col[rows[b]];
              for (int j = 0; j < ks; ++j) acc[j] = sbb * Gl[b + (size_t)j * m];
              for (int a = b + 1; a < m; ++a) { const double sv = col[rows[a]];
                for (int j = 0; j < ks; ++j) { H[a + (size_t)j * m] += sv * Gl[b + (size_t)j * m]; acc[j] += sv * Gl[a + (size_t)j * m]; } }
              for (int j = 0; j < ks; ++j) H[b + (size_t)j * m] += acc[j]; }
            finishLevel(l, Hl.data(), m, nullptr, Linv.data()); } }
      }
    }
    if (scalar) {
      for (size_t ci = 0; ci < cross.size(); ++ci) { Cross& cr = cross[ci];
        for (size_t bi = 0; bi < cr.l1.size(); ++bi)
          cr.MC[bi] = cr.role ? nbrMB[flatOf[ci][bi]] : Sinv(off2[cr.t1] + cr.l1[bi], off2[cr.t2] + cr.l2[bi]); }
      return;
    }
    for (auto& cr : cross) { int k1 = k[cr.t1], k2 = k[cr.t2];
      for (size_t bi = 0; bi < cr.l1.size(); ++bi) {
        Eigen::Map<Mat> mc(&cr.MC[bi * k1 * k2], k1, k2);
        if (cr.role == 0) mc = Sinv.block(off2[cr.t1] + cr.l1[bi] * k1, off2[cr.t2] + cr.l2[bi] * k2, k1, k2);
        else if (cr.role == 1) mc = Eigen::Map<const Mat>(&cr.MB[bi * k1 * k2], k2, k1).transpose();
        else mc = Eigen::Map<const Mat>(&cr.MB[bi * k1 * k2], k1, k2); } }
  }

  // ---- Q_u = sum_x Minv[u, x] T_x' (Z'WZ)[x, u] for every unit u; tr(M^{-1} Lambda' Z'WZ E_k) = sum_l Q_u[j0, i0]
  std::vector<std::vector<double>> traceQ() const {
    std::vector<std::vector<double>> Q(nT);
    for (int t = 0; t < nT; ++t) Q[t].assign((size_t)L[t] * k[t] * k[t], 0.0);
    if (scalar) {
      for (int t = 0; t < nT; ++t) { double th = T[t](0, 0); for (int l = 0; l < L[t]; ++l) Q[t][l] += MinvD[t][l] * th * D[t][l]; }
      for (auto& cr : cross) { double th1 = T[cr.t1](0, 0), th2 = T[cr.t2](0, 0);
        for (size_t bi = 0; bi < cr.l1.size(); ++bi) { double mz = cr.MC[bi] * cr.z[bi];
          Q[cr.t1][cr.l1[bi]] += mz * th2; Q[cr.t2][cr.l2[bi]] += mz * th1; } }
      return Q;
    }
    for (int t = 0; t < nT; ++t) { int kt = k[t];
      if (kt >= 24) {                                 // Minv (T' D): T'D by column scaling when D is diagonal, then one BLAS product
        Mat TD(kt, kt), Ql;
        for (int l = 0; l < L[t]; ++l) { const double* Dl = &D[t][(size_t)l * kt * kt];
          if (diagD[t]) { for (int b = 0; b < kt; ++b) for (int a = 0; a < kt; ++a) TD(a, b) = T[t](b, a) * Dl[b + b * kt]; }
          else gemmB(true, false, T[t], Mat(Eigen::Map<const Mat>(Dl, kt, kt)), TD);
          gemmB(false, false, Mat(Eigen::Map<const Mat>(&MinvD[t][(size_t)l * kt * kt], kt, kt)), TD, Ql);
          Eigen::Map<Mat>(&Q[t][(size_t)l * kt * kt], kt, kt) += Ql; }
        continue; }
      // Q_l += Minv_l (T' D_l)
      std::vector<double> W((size_t)kt * kt); const double* Tt = T[t].data();
      for (int l = 0; l < L[t]; ++l) {
        const double* Dl = &D[t][(size_t)l * kt * kt]; const double* Mi = &MinvD[t][(size_t)l * kt * kt]; double* Ql = &Q[t][(size_t)l * kt * kt];
        for (int c = 0; c < kt; ++c) for (int a = 0; a < kt; ++a) { const double* tc = Tt + (size_t)a * kt; const double* dc = Dl + (size_t)c * kt;
          double s = 0; for (int b = 0; b < kt; ++b) s += tc[b] * dc[b]; W[a + (size_t)c * kt] = s; }
        for (int c = 0; c < kt; ++c) { double* qc = Ql + (size_t)c * kt;
          for (int a = 0; a < kt; ++a) { const double w = W[a + (size_t)c * kt]; const double* mc = Mi + (size_t)a * kt; for (int i = 0; i < kt; ++i) qc[i] += mc[i] * w; } } } }
    for (auto& cr : cross) { const int k1 = k[cr.t1], k2 = k[cr.t2];
      if (k1 >= 24 || k2 >= 24) {
        for (size_t bi = 0; bi < cr.l1.size(); ++bi) {
          Eigen::Map<const Mat> Zb(&cr.z[bi * k1 * k2], k1, k2), Mi12(&cr.MC[bi * k1 * k2], k1, k2);
          Eigen::Map<Mat>(&Q[cr.t1][(size_t)cr.l1[bi] * k1 * k1], k1, k1).noalias() += Mi12 * T[cr.t2].transpose() * Zb.transpose();
          Eigen::Map<Mat>(&Q[cr.t2][(size_t)cr.l2[bi] * k2 * k2], k2, k2).noalias() += Mi12.transpose() * T[cr.t1].transpose() * Zb; }
        continue; }
      OMNI_KDISPATCH(traceCross, k1, k2, k1, k2, cr.l1.size(), cr.l1.data(), cr.l2.data(), cr.z.data(), cr.MC.data(),
                     T[cr.t1].data(), T[cr.t2].data(), Q[cr.t1].data(), Q[cr.t2].data()); }
    return Q;
  }

  // sum over levels of a[r0 + i0] * b[r0 + j0] for every theta index, plus optional Q term
  void thetaContract(const Vec& a, const Vec& b, double scale, double* g) const {
    for (int t = 0; t < nT; ++t) { int kt = k[t], c = thOff[t];
      for (int j0 = 0; j0 < kt; ++j0) for (int i0 = j0; i0 < kt; ++i0, ++c) { double s = 0;
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt; s += a[r0 + i0] * b[r0 + j0]; }
        g[c] += scale * s; } }
  }
  void thetaQ(const std::vector<std::vector<double>>& Q, double scale, double* g) const {
    for (int t = 0; t < nT; ++t) { int kt = k[t], c = thOff[t];
      for (int j0 = 0; j0 < kt; ++j0) for (int i0 = j0; i0 < kt; ++i0, ++c) { double s = 0;
        for (int l = 0; l < L[t]; ++l) s += Q[t][(size_t)l * kt * kt + j0 + i0 * kt];
        g[c] += scale * s; } }
  }

  // ======================= LMM =======================
  double finishLMM(const Mat& SW) {
    Eigen::LLT<Mat> sl(SW);
    if (sl.info() != Eigen::Success) return INF;
    R = sl.matrixU(); r2 = R(p, p) * R(p, p);
    ldRX2 = 0; for (int j = 0; j < p; ++j) ldRX2 += std::log(R(j, j)); ldRX2 *= 2.0;
    if (fixScale > 0) { double c = reml ? (double)(n - p) : (double)n;
      return ldL2 + (reml ? ldRX2 : 0.0) + r2 / fixScale + c * std::log(2.0 * M_PI * fixScale); }
    if (reml) { double nmp = n - p; return ldL2 + ldRX2 + nmp * (1.0 + std::log(2.0 * M_PI * r2 / nmp)); }
    return ldL2 + n * (1.0 + std::log(2.0 * M_PI * r2 / n));
  }
  // weighted working model (PQL): weights w, response z; the cross-products are rebuilt, the design is unchanged
  void setLMMWeights(const Vec& w, const Vec& z) {
    if (family != 0) Rcpp::stop("setLMMWeights: LMM engines only");
    y = z; haveState = false;
    fillBlocks(w.data());
    WtW.resize(p + 1, p + 1);
    Vec sw = w.cwiseSqrt();
    if (p > 0) {
      Mat Xs = X; for (int j = 0; j < p; ++j) Xs.col(j).array() *= sw.array();
      Mat XX = Mat::Zero(p, p); const double one = 1.0, zero = 0.0; const int nn = n, pp = p;
      omnila::syrk(true, pp, nn, one, Xs.data(), nn, zero, XX.data(), pp);
      XX.triangularView<Eigen::StrictlyUpper>() = XX.transpose();
      Vec wz = w.cwiseProduct(z); Vec Xy = X.transpose() * wz;
      WtW.topLeftCorner(p, p) = XX; WtW.col(p).head(p) = Xy; WtW.row(p).head(p) = Xy.transpose();
    }
    WtW(p, p) = (w.array() * z.array() * z.array()).sum();
    Mat V(n, p + 1);
    for (int j = 0; j < p; ++j) V.col(j) = X.col(j).cwiseProduct(w);
    V.col(p) = z.cwiseProduct(w);
    ZtW = Zt(V);
  }
  double lmmDeviance(const double* th) {
    ++nDev;
    Vec v = Eigen::Map<const Vec>(th, ntheta);
    if (haveState && v == lastPar) return devVal;
    lastPar = v; haveState = true;
    setTheta(th);
    if (!factorize()) { ok = false; return devVal = INF; }
    bW = lambdaMul(ZtW, true);
    Mat Y = halfSolve(bW);
    Mat SW = WtW; SW.noalias() -= Y.transpose() * Y;
    devVal = finishLMM(SW); ok = std::isfinite(devVal);
    return devVal;
  }
  // d vcov / d theta for LMMs: C = (X'V^{-1}X)^{-1} (V = I + Z Lambda Lambda' Z', unscaled). With P = Z'V^{-1}X and
  // Lambda'P = M^{-1} Lambda'Z'X, dC/dtheta_c = C (Y_c + Y_c') C where Y_c = P'E_c Lambda'P and E_c = dLambda/dtheta_c
  // has a 1 in row i0, column j0 of every level block of its term: Y_c = sum_l P[l, i0]' (Lambda'P)[l, j0].
  void vcovJac(const double* th, Mat& C, std::vector<Mat>& dC) {
    haveState = false; lmmDeviance(th);
    if (!ok) Rcpp::stop("factorization failed");
    Mat Am = solveM(Mat(bW.leftCols(p)));
    Mat Bm = ZtW.leftCols(p) - ztzMul(lambdaMul(Am, false));
    Mat Rxx = R.topLeftCorner(p, p);
    C = Rxx.triangularView<Eigen::Upper>().solve(Mat::Identity(p, p));
    C = C * C.transpose();
    dC.assign(ntheta, Mat());
    for (int t = 0; t < nT; ++t) { int kt = k[t], c = thOff[t];
      std::vector<Mat> Pi(kt, Mat(L[t], p)), Ai(kt, Mat(L[t], p));
      for (int a = 0; a < kt; ++a) for (int l = 0; l < L[t]; ++l) { int r = off[t] + l * kt + a; Pi[a].row(l) = Bm.row(r); Ai[a].row(l) = Am.row(r); }
      for (int j0 = 0; j0 < kt; ++j0) for (int i0 = j0; i0 < kt; ++i0, ++c) {
        Mat Y = Pi[i0].transpose() * Ai[j0];
        Mat S = Y + Y.transpose();
        dC[c] = C * S * C;
      } }
  }
  Vec betaLMM() const { return R.topLeftCorner(p, p).triangularView<Eigen::Upper>().solve(Vec(R.col(p).head(p))); }
  void lmmGradient(const double* th, double* g) {
    ++nGrad; lmmDeviance(th); --nDev;
    std::fill(g, g + ntheta, 0.0);
    if (!ok) return;
    Vec beta = betaLMM();
    Vec uu = solveM(Mat(bW.col(p) - bW.leftCols(p) * beta));
    Vec ZtE = ZtW.col(p) - ZtW.leftCols(p) * beta - ztzMul(lambdaMul(uu, false));
    computeMinv();
    std::vector<std::vector<double>> Q = traceQ();
    double nn = reml ? (double)(n - p) : (double)n;
    gT = Vec::Zero(ntheta); gR = Vec::Zero(ntheta); gX = Vec::Zero(ntheta);
    thetaQ(Q, 2.0, gT.data());
    thetaContract(ZtE, uu, -2.0, gR.data());
    if (reml) {
      Mat Am = solveM(Mat(bW.leftCols(p)));
      Mat Bm = ZtW.leftCols(p) - ztzMul(lambdaMul(Am, false));
      Mat Rxx = R.topLeftCorner(p, p); Mat Sxx = Rxx.transpose() * Rxx; Eigen::LLT<Mat> ls(Sxx);
      Mat Cm = ls.solve(Am.transpose()).transpose();
      for (int j = 0; j < p; ++j) thetaContract(Vec(Bm.col(j)), Vec(Cm.col(j)), -2.0, gX.data());
    }
    const double rf = fixScale > 0 ? 1.0 / fixScale : nn / r2;
    for (int i = 0; i < ntheta; ++i) g[i] = gT[i] + rf * gR[i] + gX[i];
  }
  // Average information (Gilmour, Thompson and Cullis 1995) of the profiled (RE)ML criterion in theta, at the last
  // deviance evaluation: AI_ij = y'P V_i P V_j P y / 2 with V_i = dV/dtheta_i. Here V_i P y = Z v_i with
  // v_i = E_i u + Lambda E_i' Z'eps (u the conditional modes, eps the conditional residuals, E_i = dLambda/dtheta_i), so
  // every quadratic form is computed in random-effects space from the cross-products: w_i'H^{-1}w_j = v_i'Z'Z v_j -
  // c_i'M^{-1}c_j with c = Lambda'Z'Z v. The residual variance is profiled out by the Schur complement of its entry.
  // Returns the deviance-scale matrix (2 AI).
  // Directions of the covariance parameters: v_i = E_i u + Lambda E_i'(.) for each theta_i, or, given a Jacobian J
  // (ntheta x m) of a parameter map, the m combinations V J (the information in the mapped parameters, J'AJ, costs m
  // columns instead of ntheta). E_i is the unit lower-triangular entry of term t's factor, so V is built by scatter.
  Mat aiDirections(const Vec& uu, const Vec& ZtE, const Mat* J) {
    Mat Wv = Mat::Zero(q, ntheta), Ev = Mat::Zero(q, ntheta);
    for (int t = 0; t < nT; ++t) { int kt = k[t], c = thOff[t];
      for (int j0 = 0; j0 < kt; ++j0) for (int i0 = j0; i0 < kt; ++i0, ++c)
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt; Wv(r0 + i0, c) += uu[r0 + j0]; Ev(r0 + j0, c) += ZtE[r0 + i0]; } }
    if (J) { Mat WJ = Wv * (*J); Mat EJ = Ev * (*J); WJ += lambdaMul(EJ, false); return WJ; }
    Wv += lambdaMul(Ev, false);
    return Wv;
  }
  // Derivatives of the conditional modes in mapped covariance parameters (GLMMs, at the current mode): the mode
  // solves Lambda'Z'd1 = u (penalized rows), so by implicit differentiation
  //   du/dpsi_j = M^{-1} (D_j'Z'd1 - Lambda'Z'W Z D_j u),   db/dpsi_j = D_j u + Lambda du/dpsi_j,
  // D_j = sum_i J_ij E_i. Returns db (q x m).
  Mat modeDeriv(const Mat& J) {
    Vec Ztr = Zt(Mat(d1)).col(0);
    Mat Wv = Mat::Zero(q, ntheta), Ev = Mat::Zero(q, ntheta);
    for (int t = 0; t < nT; ++t) { int kt = k[t], c = thOff[t];
      for (int j0 = 0; j0 < kt; ++j0) for (int i0 = j0; i0 < kt; ++i0, ++c)
        for (int l = 0; l < L[t]; ++l) { int r0 = off[t] + l * kt; Wv(r0 + i0, c) += u[r0 + j0]; Ev(r0 + j0, c) += Ztr[r0 + i0]; } }
    Mat Du = Wv * J, DZ = Ev * J;
    Mat rhs = DZ - lambdaMul(ztzMul(Du), true);
    Mat du = solveM(rhs);
    return Du + lambdaMul(du, false);
  }
  Mat lmmAI(const Mat* J = nullptr) {
    Vec beta = betaLMM();
    Vec uu = solveM(Mat(bW.col(p) - bW.leftCols(p) * beta));
    Vec ZtE = ZtW.col(p) - ZtW.leftCols(p) * beta - ztzMul(lambdaMul(uu, false));
    Mat Wv = aiDirections(uu, ZtE, J);
    Mat A1 = ztzMul(Wv), C = lambdaMul(A1, true), Sm = solveM(C);
    Mat G = Wv.transpose() * A1; G.noalias() -= C.transpose() * Sm;
    if (p > 0) {
      Mat Am = solveM(Mat(bW.leftCols(p)));
      Mat XW = ZtW.leftCols(p).transpose() * Wv; XW.noalias() -= Am.transpose() * C;
      Mat F = R.topLeftCorner(p, p).transpose().triangularView<Eigen::Lower>().solve(XW);
      G.noalias() -= F.transpose() * F;
    }
    G = (G + G.transpose()) / 2.0;
    if (fixScale > 0) return G / fixScale;
    const double nn = reml ? (double)(n - p) : (double)n;
    Vec a = Wv.transpose() * ZtE;
    G.noalias() -= a * a.transpose() / r2;
    return G * (nn / r2);
  }
  // Newton iterations on the profiled (RE)ML deviance with the exact gradient and the average-information matrix and
  // Armijo backtracking. Bounds: a step that would cross a bound moves the coordinate a tenth of the way to it (so a
  // standard deviation is not sent to zero, where its gradient and information vanish, by one long step); a coordinate
  // within 1e-8 of its bound with the gradient pointing out is held there.
  // The GLMM analogue at the conditional modes (Laplace fits, one linear predictor, no extra parameters): the
  // working linear mixed model with weights W and response z = eta + d1/W, scale 1. On the deviance scale the
  // theta block is the average information w_i'H^{-1}w_j with w_i = Z v_i, v_i = E_i u + Lambda E_i'Z'd1 (the working
  // residual H^{-1}(z - X beta) is the score d1, and Lambda'Z'd1 = u at the mode); the beta block is 2 X'H^{-1}X; the
  // cross block is X'H^{-1}w_i (the average of its observed value 2 X'H^{-1}w_i and its expectation 0).
  // H^{-1} = W - W Z Lambda M^{-1} Lambda'Z'W, so every block comes from Z'WZ, Z'WX and X'WX. Terms with a flat
  // prior (Laplace REML: the fixed effects carried as random effects) have no identity in M, which makes H^{-1}
  // the projection of the integrated model, and no covariance parameters (E_i is zero on them).
  Mat glmmAI(const Mat* J = nullptr) {
    const int nth = J ? (int)J->cols() : ntheta;
    const int np = nth + p;
    Vec Ztr = Zt(Mat(d1)).col(0);
    Mat Wv = aiDirections(u, Ztr, J);
    Mat XW(n, p); for (int j = 0; j < p; ++j) XW.col(j) = X.col(j).cwiseProduct(w);
    Mat ZWX = Zt(XW);                                    // Z'WX
        Mat A1 = ztzMul(Wv);                                 // Z'WZ v
    Mat Call(q, nth + p); Call << lambdaMul(A1, true), lambdaMul(ZWX, true);
    Mat Sm = solveM(Call);
    Mat H(np, np);
    Mat Ct = Call.leftCols(nth), Cx = Call.rightCols(p), St = Sm.leftCols(nth), Sx = Sm.rightCols(p);
    H.topLeftCorner(nth, nth) = Wv.transpose() * A1 - Ct.transpose() * St;
    Mat XWX = X.transpose() * XW;
    H.bottomRightCorner(p, p) = 2.0 * (XWX - Cx.transpose() * Sx);
    Mat Xc = ZWX.transpose() * Wv - Cx.transpose() * St;  // X'H^{-1}w
    H.bottomLeftCorner(p, nth) = Xc; H.topRightCorner(nth, p) = Xc.transpose();
    return (H + H.transpose()) / 2.0;
  }
  // Newton iterations on the profiled (RE)ML deviance (LMMs, theta) or the Laplace deviance (GLMMs, theta and beta)
  // with the exact gradient and the average information, Armijo backtracking, and a trust box on the theta steps.
  // A step that would cross a bound moves the coordinate a tenth of the way to it; a coordinate at its bound with the
  // gradient pointing out is held there; a standard deviation heading to zero ends the iterations (its information
  // vanishes there) and the quasi-Newton optimizer takes over from the point reached.
  Rcpp::List aiNewton(Vec x, const Vec& lo, int maxit, double tol) {
    const bool lmm = family == 0; const int np = lmm ? ntheta : ntheta + p; Vec g(np);
    auto devF = [&](const Vec& v) { return lmm ? lmmDeviance(v.data()) : glmmDeviance(v.data()); };
    auto gradF = [&](const Vec& v) { if (lmm) lmmGradient(v.data(), g.data()); else glmmGradient(v.data(), g.data()); };
    auto proj = [&](Vec v) { for (int i = 0; i < np; ++i) if (std::isfinite(lo[i]) && v[i] < lo[i]) v[i] = lo[i]; return v; };
    auto bent = [&](const Vec& x0, const Vec& v) { Vec o = v;
      for (int i = 0; i < np; ++i) if (std::isfinite(lo[i]) && o[i] < lo[i]) { double gap = x0[i] - lo[i]; o[i] = gap > 1e-8 ? lo[i] + 0.1 * gap : lo[i]; }
      return o; };
    long d0 = nDev, g0 = nGrad;
    x = proj(x); haveState = false;
    double d = devF(x);
    bool conv = false; int it = 0; std::string msg = "iteration limit"; double rad = 0.5;
    if (!std::isfinite(d)) msg = "deviance not finite at the start";
    else {
      gradF(x);
      for (; it < maxit; ++it) {
        Mat H = lmm ? lmmAI() : glmmAI();
        std::vector<int> fr;
        for (int i = 0; i < np; ++i) { bool atLo = std::isfinite(lo[i]) && x[i] <= lo[i] + 1e-8; if (!(atLo && g[i] >= 0)) fr.push_back(i); }
        const int nf = fr.size();
        if (!nf) { conv = true; msg = "converged"; break; }
        Mat Hf(nf, nf); Vec gf(nf);
        for (int a = 0; a < nf; ++a) { gf[a] = g[fr[a]]; for (int b = 0; b < nf; ++b) Hf(a, b) = H(fr[a], fr[b]); }
        if (!Hf.allFinite() || !gf.allFinite()) { msg = "information not finite"; break; }
        double hmax = Hf.diagonal().cwiseAbs().maxCoeff(), ridge = 0;
        Eigen::LLT<Mat> ll(Hf);
        while (ll.info() != Eigen::Success || !(ll.matrixL().toDenseMatrix().diagonal().minCoeff() > 1e-10 * std::sqrt(hmax + 1e-300))) {
          ridge = ridge > 0 ? ridge * 10 : 1e-10 * (hmax + 1e-300);
          if (ridge > 1e6 * (hmax + 1e-300)) break;
          Mat Hr = Hf; Hr.diagonal().array() += ridge; ll.compute(Hr); }
        if (ll.info() != Eigen::Success) { msg = "information not positive definite"; break; }
        Vec dxf = -ll.solve(gf);
        double dec = -gf.dot(dxf);
        if (!(dec >= 0) || !std::isfinite(dec)) { msg = "no descent direction"; break; }
        if (dec <= std::min(tol * (1.0 + std::abs(d)), 1e-10 + 1e-15 * std::abs(d))) { conv = true; msg = "converged"; break; }
        Vec dx = Vec::Zero(np); for (int a = 0; a < nf; ++a) dx[fr[a]] = dxf[a];
        // a predicted decrease at the deviance's rounding level (large n: |d| of 1e6 and more) cannot be checked by a
        // line search, which then takes steps of length zero to the iteration limit; the Newton step is taken as it is
        // (the gradient, unlike the deviance, still resolves it), and the next decrement decides convergence
        const double dres = 256.0 * DBL_EPSILON * (1.0 + std::abs(d));
        if (dec <= 1e3 * dres) {
          Vec xn = bent(x, x + dx); double dn = devF(xn);
          if (std::isfinite(dn) && dn <= d + 1e3 * dres) {
            if ((xn - x).cwiseAbs().maxCoeff() == 0.0) { conv = true; msg = "converged"; ++it; break; }
            x = xn; d = dn; gradF(x); continue;
          }
        }
        bool clipped = false;                                                      // trust box on theta: each step at most rad
        for (int i = 0; i < ntheta; ++i) if (std::abs(dx[i]) > rad) { dx[i] = dx[i] > 0 ? rad : -rad; clipped = true; }
        const double pred = -(g.dot(dx) + 0.5 * dx.dot(H * dx));
        double t = 1.0, dn = INF; Vec xn; bool acc = false;
        for (int ls = 0; ls < 40; ++ls) { xn = bent(x, x + t * dx); dn = devF(xn);
          if (std::isfinite(dn) && dn <= d + 1e-4 * g.dot(xn - x)) { acc = true; break; }
          t *= 0.5; }
        if (!acc) { haveState = false; devF(x);                                  // no decrease left at working precision
          if (dec <= 1e-8 * (1.0 + std::abs(d))) { conv = true; msg = "converged"; } else msg = "line search failed";
          break; }
        double dd = d - dn;
        { const double rho = pred > 0 ? dd / pred : 0.0;
          double used = 0; for (int i = 0; i < ntheta; ++i) used = std::max(used, std::abs(xn[i] - x[i]));
          if (t < 1.0 || rho < 0.25) rad = std::max(1e-4, 0.5 * std::max(used, 1e-3));
          else if (rho > 0.75 && clipped) rad = std::min(1e3, 2.0 * rad); }
        x = xn; d = dn; gradF(x);
        if (dd <= 0.1 * tol * (1.0 + std::abs(d)) && t == 1.0) { conv = true; msg = "converged"; ++it; break; }
        bool nearBound = false;
        for (int i = 0; i < np; ++i) if (std::isfinite(lo[i]) && x[i] - lo[i] < 1e-3) nearBound = true;
        if (nearBound) { msg = "boundary"; ++it; break; }
      }
    }
    return Rcpp::List::create(Rcpp::Named("par") = x, Rcpp::Named("deviance") = d, Rcpp::Named("converged") = conv,
      Rcpp::Named("iter") = it, Rcpp::Named("message") = msg, Rcpp::Named("n_dev") = (double)(nDev - d0), Rcpp::Named("n_grad") = (double)(nGrad - g0));
  }
  Rcpp::List lmmResults() {
    // no factor when the cross-product [X y]'[X y] is singular: the fixed effects reproduce the response exactly
    if (R.rows() < p + 1 || R.cols() < p + 1) Rcpp::stop("the fixed effects fit the response exactly (zero residual sum of squares), so the residual variance is not estimable");
    Vec beta = betaLMM();
    Vec uu = solveM(Mat(bW.col(p) - bW.leftCols(p) * beta));
    Vec b = lambdaMul(uu, false);
    double sigma2 = fixScale > 0 ? fixScale : r2 / (reml ? (double)(n - p) : (double)n);
    Mat Rinv = R.topLeftCorner(p, p).triangularView<Eigen::Upper>().solve(Mat::Identity(p, p));
    return Rcpp::List::create(Rcpp::Named("beta") = beta, Rcpp::Named("b") = b, Rcpp::Named("u") = uu,
      Rcpp::Named("sigma") = std::sqrt(sigma2), Rcpp::Named("vcov") = Mat(sigma2 * Rinv * Rinv.transpose()),
      Rcpp::Named("deviance") = devVal, Rcpp::Named("ldL2") = ldL2, Rcpp::Named("ldRX2") = ldRX2, Rcpp::Named("pwrss") = r2);
  }

  // ======================= GLMM =======================
  // ---- per-observation log-likelihood and its first three eta-derivatives
  static inline double lPhi(double x) { return R::pnorm(x, 0.0, 1.0, 1, 1); }
  static inline double phiOverPhi(double x) { return std::exp(R::dnorm(x, 0.0, 1.0, 1) - lPhi(x)); }   // phi(x)/Phi(x)
  static inline void logPhiDeriv(double x, double& f, double& f1, double& f2, double& f3) {           // f = log Phi(x)
    f = lPhi(x); double l = phiOverPhi(x); double a = x + l;
    f1 = l; f2 = -l * a; f3 = l * (a * a - 1.0 + l * a);
  }
  // latent cdf F and its density derivatives for ordinal links (0 logit, 1 probit, 2 cloglog)
  inline void cdfD(double x, double& F, double& f, double& f1, double& f2) const {
    if (!std::isfinite(x)) { F = x > 0 ? 1.0 : 0.0; f = f1 = f2 = 0.0; return; }
    if (link == 0) { F = 1.0 / (1.0 + std::exp(-x)); f = F * (1.0 - F); f1 = f * (1.0 - 2.0 * F); f2 = f * (1.0 - 6.0 * F + 6.0 * F * F); }
    else if (link == 1) { F = R::pnorm(x, 0, 1, 1, 0); f = R::dnorm(x, 0, 1, 0); f1 = -x * f; f2 = (x * x - 1.0) * f; }
    else { double s = std::exp(x); F = -std::expm1(-s); f = s * std::exp(-s); f1 = f * (1.0 - s); f2 = f * ((1.0 - s) * (1.0 - s) - s); }
  }
  // ordinal pieces: u = F(a) - F(b) and its eta-derivatives, a = thr[y] - eta, b = thr[y-1] - eta
  inline void ordPieces(int i, double e, double& u, double& u1, double& u2, double& u3,
                        double& Fa, double& fa, double& fa1, double& fa2, double& Fb, double& fb, double& fb1, double& fb2) const {
    int yi = (int)y[i]; double a = (yi >= nx + 1) ? INF : thr[yi - 1] - e, b = (yi <= 1) ? -INF : thr[yi - 2] - e;
    cdfD(a, Fa, fa, fa1, fa2); cdfD(b, Fb, fb, fb1, fb2);
    u = Fa - Fb;
    if (link == 0 && std::isfinite(a) && std::isfinite(b) && a < 0) {   // upper tail: difference of survivals is more accurate
      double Sa = 1.0 / (1.0 + std::exp(a)), Sb = 1.0 / (1.0 + std::exp(b)); u = Sb - Sa; }
    if (u < 1e-300) u = 1e-300;
    u1 = -(fa - fb); u2 = fa1 - fb1; u3 = -(fa2 - fb2);
  }
  // jet families (codes 20+): log-likelihood with eta-derivatives and derivatives in the log dispersion (dl) and shape (ds)
  // jet families: log-likelihood and eta-derivatives to order K
  template <int K> inline void jetObs(int i, double e, double& ll, double& g1, double& g2, double& g3) const {
    using namespace jetns; typedef Jet<K, 1> JT;
    JT r = family_ll<JT>(family, link, var<JT>(e, 0), cst<JT>(ldOf(i)), cst<JT>(sval[0]), cst<JT>(sval[1]), y[i], mtrials[i],
                         ycon.size() ? ycon[i] : 0.0, xcache.size() ? &xcache[(size_t)i * (family == 35 ? 6 : 1)] : nullptr);
    ll = r.c[0][0]; g1 = K >= 1 ? r.c[K >= 1 ? 1 : 0][0] : 0; g2 = K >= 2 ? 2 * r.c[K >= 2 ? 2 : 0][0] : 0; g3 = K >= 3 ? 6 * r.c[K >= 3 ? 3 : 0][0] : 0;
  }
  // jet families, first order: ll, its eta-derivative and its derivatives in the log dispersion and the family parameters
  inline void jetFirst(int i, double e, double& ll, double& g1, double& dl, double* ds) const {
    using namespace jetns; typedef Jet<1, 4> JT;
    JT r = family_ll<JT>(family, link, var<JT>(e, 0), var<JT>(ldOf(i), 1), var<JT>(sval[0], 2), var<JT>(sval[1], 3), y[i], mtrials[i],
                         ycon.size() ? ycon[i] : 0.0, xcache.size() ? &xcache[(size_t)i * (family == 35 ? 6 : 1)] : nullptr);
    ll = r.c[0][0]; g1 = r.c[1][0]; dl = r.c[0][1]; ds[0] = r.c[0][2]; ds[1] = r.c[0][3];
  }
  // jet families: ll, g1, g2 and, for the log dispersion (dl) and each family parameter (ds), (dll, dg1, dw) with w = -g2
  inline void jetDirs(int i, double e, double& ll, double& g1, double& g2, double* dl, double* ds) const {
    using namespace jetns; typedef Jet<2, 4> JT;
    JT r = family_ll<JT>(family, link, var<JT>(e, 0), var<JT>(ldOf(i), 1), var<JT>(sval[0], 2), var<JT>(sval[1], 3), y[i], mtrials[i],
                         ycon.size() ? ycon[i] : 0.0, xcache.size() ? &xcache[(size_t)i * (family == 35 ? 6 : 1)] : nullptr);
    ll = r.c[0][0]; g1 = r.c[1][0]; g2 = 2 * r.c[2][0];
    dl[0] = r.c[0][1]; dl[1] = r.c[1][1]; dl[2] = -2 * r.c[2][1];
    for (int k = 0; k < 2; ++k) { ds[3 * k] = r.c[0][2 + k]; ds[3 * k + 1] = r.c[1][2 + k]; ds[3 * k + 2] = -2 * r.c[2][2 + k]; }
  }
  // unweighted log-likelihood of families 2-5 and its eta-derivatives (log dispersion per observation)
  template <int K = 3> inline void obsBase(int i, double e, double& ll, double& g1, double& g2, double& g3) const {
    const double yi = y[i];
    if (family >= 20) { jetObs<K>(i, e, ll, g1, g2, g3); return; }
    switch (family) {
    case 2: { double m_ = std::exp(e); ll = yi * e - m_ - (ylc.size() ? ylc[i] : 0.0); g1 = yi - m_; g2 = -m_; g3 = -m_; break; }
    case 3: { double k = std::exp(ldOf(i)), m_ = std::exp(e), km = k + m_;
      ll = lgam_ts(yi + k) - lgam_ts(k) + k * std::log(k) + yi * e - (yi + k) * std::log(km);
      g1 = yi - (yi + k) * m_ / km; g2 = -(yi + k) * k * m_ / (km * km); g3 = -(yi + k) * k * m_ * (k - m_) / (km * km * km); break; }
    case 4: { double a = std::exp(ldOf(i)), ye = yi * std::exp(-e);
      ll = a * std::log(a) - lgam_ts(a) + a * std::log(yi) - a * e - a * ye;
      g1 = a * (ye - 1.0); g2 = -a * ye; g3 = a * ye; break; }
    case 5: { double ph = std::exp(ldOf(i));
      double m_ = 1.0 / (1.0 + std::exp(-e)); m_ = std::min(std::max(m_, 1e-15), 1.0 - 1e-15);
      double d1m = m_ * (1.0 - m_), d2m = d1m * (1.0 - 2.0 * m_), d3m = d1m * (1.0 - 6.0 * m_ + 6.0 * m_ * m_);
      double a = m_ * ph, b = (1.0 - m_) * ph, ly = std::log(yi), l1y = std::log1p(-yi);
      ll = lgam_ts(ph) - lgam_ts(a) - lgam_ts(b) + (a - 1.0) * ly + (b - 1.0) * l1y;
      double lm = ph * (ly - l1y - jetns::fdigamma(a) + jetns::fdigamma(b));
      double lmm = -ph * ph * (jetns::ftrigamma(a) + jetns::ftrigamma(b));
      double lmmm = -ph * ph * ph * (jetns::ftetragamma(a) - jetns::ftetragamma(b));
      g1 = lm * d1m; g2 = lmm * d1m * d1m + lm * d2m; g3 = lmmm * d1m * d1m * d1m + 3.0 * lmm * d1m * d2m + lm * d3m; break; }
    default: ll = g1 = g2 = g3 = 0;
    }
  }
  // derivatives of the unweighted base pieces with respect to the log dispersion, at fixed eta: ll, g1, w = -g2
  inline void obsBaseDisp(int i, double e, double& dll, double& dg1, double& dw) const {
    const double yi = y[i];
    if (family >= 20) { double a, b, c, dl[3], ds[6]; jetDirs(i, e, a, b, c, dl, ds); dll = dl[0]; dg1 = dl[1]; dw = dl[2]; return; }
    if (family == 3) { double k = std::exp(ldOf(i)), m_ = std::exp(e), km = k + m_;
      dll = k * (jetns::fdigamma(yi + k) - jetns::fdigamma(k) + std::log(k) + 1.0 - std::log(km) - (yi + k) / km);
      dg1 = k * m_ * (yi - m_) / (km * km);
      dw = k * m_ * (yi * m_ + 2.0 * k * m_ - k * yi) / (km * km * km); }
    else if (family == 4) { double a = std::exp(ldOf(i)), ye = yi * std::exp(-e);
      dll = a * (std::log(a) + 1.0 - jetns::fdigamma(a) + std::log(yi) - e - ye); dg1 = a * (ye - 1.0); dw = a * ye; }
    else if (family == 5) { double ph = std::exp(ldOf(i));
      double m_ = 1.0 / (1.0 + std::exp(-e)); m_ = std::min(std::max(m_, 1e-15), 1.0 - 1e-15);
      double d1m = m_ * (1.0 - m_), d2m = d1m * (1.0 - 2.0 * m_);
      double a = m_ * ph, b = (1.0 - m_) * ph, ly = std::log(yi), l1y = std::log1p(-yi);
      double ystar = ly - l1y, mstar = jetns::fdigamma(a) - jetns::fdigamma(b);
      dll = ph * (jetns::fdigamma(ph) - m_ * jetns::fdigamma(a) - (1.0 - m_) * jetns::fdigamma(b) + m_ * ly + (1.0 - m_) * l1y);
      double t1 = jetns::ftrigamma(a), t2 = jetns::ftrigamma(b);
      double dlm = (ystar - mstar) - ph * (m_ * t1 - (1.0 - m_) * t2);
      dg1 = ph * dlm * d1m;
      double dlmm = 2.0 * ph * (t1 + t2) + ph * ph * (m_ * jetns::ftetragamma(a) + (1.0 - m_) * jetns::ftetragamma(b));
      dw = ph * (dlmm * d1m * d1m - dlm * d2m); }
    else { dll = dg1 = dw = 0; }
  }
  inline double ldOf(int i) const { return nd ? ldisp[i] : 0.0; }
  // zero-inflation at y = 0: combine pi with the base zero probability exp(a)
  struct ZI0 { double ll, r, g1, g2, g3; };
  inline ZI0 ziZero(double pi, double a, double a1, double a2, double a3) const {
    double lp = std::log(pi), l1p = std::log1p(-pi), b = l1p + a, mx = std::max(lp, b);
    double logL = mx + std::log(std::exp(lp - mx) + std::exp(b - mx));
    double r = std::exp(b - logL);
    ZI0 z; z.ll = logL; z.r = r;
    z.g1 = r * a1; z.g2 = r * a2 + r * (1.0 - r) * a1 * a1;
    z.g3 = r * a3 + 3.0 * r * (1.0 - r) * a1 * a2 + r * (1.0 - r) * (1.0 - 2.0 * r) * a1 * a1 * a1;
    return z;
  }
  template <int K = 3> inline void obs(int i, double e, double& ll, double& g1, double& g2, double& g3) const {
    const double yi = y[i];
    switch (family) {
    case 1: {
      const double m = mtrials[i];
      if (link == 0) { double pi = 1.0 / (1.0 + std::exp(-e)), v = pi * (1.0 - pi);
        ll = yi * e - m * l1pexp(e); g1 = yi - m * pi; g2 = -m * v; g3 = -m * v * (1.0 - 2.0 * pi); }
      else if (link == 1) { double f, f1, f2, f3, h, h1, h2, h3;
        logPhiDeriv(e, f, f1, f2, f3); logPhiDeriv(-e, h, h1, h2, h3);              // log(1 - Phi(e)) = log Phi(-e)
        ll = yi * f + (m - yi) * h; g1 = yi * f1 - (m - yi) * h1; g2 = yi * f2 + (m - yi) * h2; g3 = yi * f3 - (m - yi) * h3; }
      else { double s = std::exp(e), f, f1, f2, f3;
        if (s > 700) { f = 0; f1 = f2 = f3 = 0; }
        else { f = std::log(-std::expm1(-s)); double a = s / std::expm1(s), b = a * std::exp(s);
          f1 = a; f2 = a * (1.0 - b); f3 = a * (1.0 - b) * (1.0 - b) - a * b * (1.0 - b + s); }
        ll = yi * f - (m - yi) * s; g1 = yi * f1 - (m - yi) * s; g2 = yi * f2 - (m - yi) * s; g3 = yi * f3 - (m - yi) * s; }
      break; }
    case 2: case 3: case 4: case 5: default: {
      if (family == 0 || family == 1 || family == 6) { ll = g1 = g2 = g3 = 0; break; }
      if (hurdle && nzi) {                        // hurdle: zeros from pi alone, positives from the truncated / positive family
        double pi = 1.0 / (1.0 + std::exp(-zeta[i]));
        if (yi <= 0) { ll = std::log(pi); g1 = g2 = g3 = 0; }
        else { obsBase<K>(i, e, ll, g1, g2, g3); ll += std::log1p(-pi); }
        break;
      }
      obsBase<K>(i, e, ll, g1, g2, g3);
      if (nzi) { double pi = 1.0 / (1.0 + std::exp(-zeta[i]));
        if (yi > 0) ll += std::log1p(-pi);
        else { ZI0 z = ziZero(pi, ll, g1, g2, g3); ll = z.ll; g1 = z.g1; g2 = z.g2; g3 = z.g3; } }
      break; }
    case 6: { double u, u1, u2, u3, Fa, fa, fa1, fa2, Fb, fb, fb1, fb2;
      ordPieces(i, e, u, u1, u2, u3, Fa, fa, fa1, fa2, Fb, fb, fb1, fb2);
      double r1 = u1 / u, r2 = u2 / u, r3 = u3 / u;
      ll = std::log(u); g1 = r1; g2 = r2 - r1 * r1; g3 = r3 - 3.0 * r2 * r1 + 2.0 * r1 * r1 * r1; break; }
    }
    const double wi = pw[i]; ll *= wi; g1 *= wi; g2 *= wi; g3 *= wi;
  }
  // expected information (used only for PIRLS steps when the observed information fails)
  inline double winfoExpected(int i, double e) const {
    double om = nzi ? 1.0 - 1.0 / (1.0 + std::exp(-zeta[i])) : 1.0;
    if (family == 2) return pw[i] * om * std::exp(e);
    if (family == 3) { double k = std::exp(ldOf(i)), m_ = std::exp(e); return pw[i] * om * k * m_ / (k + m_); }
    if (family == 5) { double ph = std::exp(ldOf(i)); double m_ = 1.0 / (1.0 + std::exp(-e)); double d1m = m_ * (1.0 - m_);
      return pw[i] * ph * ph * (jetns::ftrigamma(m_ * ph) + jetns::ftrigamma((1.0 - m_) * ph)) * d1m * d1m; }
    double ll, g1, g2, g3; obs<2>(i, e, ll, g1, g2, g3); return std::max(-g2, 0.0);
  }
  // accumulate d/d xpar of [-2 ll_i + w_i h_i + zlv_i g1_i] (the Laplace deviance pieces at fixed eta)
  inline void addExtraGrad(int i, double e, double h, double zl, double* gx) const {
    const double yi = y[i], wi = pw[i];
    if (hurdle && nzi) {
      double pi = 1.0 / (1.0 + std::exp(-zeta[i])), lz = yi <= 0 ? 1.0 - pi : -pi;
      const double* xz = Xz.data() + i;
      for (int j = 0; j < nzi; ++j) gx[j] += wi * (-2.0 * lz) * xz[(size_t)j * n];
      if (yi <= 0) return;
      double dl[3], ds[6];
      if (family >= 20) { double a, a1, a2; jetDirs(i, e, a, a1, a2, dl, ds); } else obsBaseDisp(i, e, dl[0], dl[1], dl[2]);
      if (nd) { double c = wi * (-2.0 * dl[0] + dl[2] * h + zl * dl[1]); const double* xd = Xd.data() + i;
        for (int j = 0; j < nd; ++j) gx[nzi + j] += c * xd[(size_t)j * n]; }
      for (int k = 0; k < nsp; ++k) gx[nzi + nd + k] += wi * (-2.0 * ds[3 * k] + ds[3 * k + 2] * h + zl * ds[3 * k + 1]);
      return;
    }
    if ((family >= 2 && family <= 5) || family >= 20) {
      double a, a1, a2, a3 = 0, dl[3], ds[6];
      if (family >= 20) {                             // one jet evaluation gives the family, dispersion and parameter pieces
        jetDirs(i, e, a, a1, a2, dl, ds);
        for (int k = 0; k < nsp; ++k) gx[nzi + nd + k] += wi * (-2.0 * ds[3 * k] + ds[3 * k + 2] * h + zl * ds[3 * k + 1]);   // (not with zero-inflation)
      } else { obsBase(i, e, a, a1, a2, a3); if (nd) obsBaseDisp(i, e, dl[0], dl[1], dl[2]); }
      double pi = 0, r = 1; bool zz = nzi && yi <= 0;
      if (nzi) {
        pi = 1.0 / (1.0 + std::exp(-zeta[i]));
        double lz, g1z, wz;
        if (!zz) { lz = -pi; g1z = 0; wz = 0; }
        else { ZI0 z = ziZero(pi, a, a1, a2, a3); r = z.r; double L = std::exp(z.ll);
          lz = pi * (1.0 - pi) * (1.0 - std::exp(a)) / L;
          double rz = r * (-pi - lz);
          g1z = a1 * rz; wz = -(a2 + (1.0 - 2.0 * r) * a1 * a1) * rz; }
        double c = wi * (-2.0 * lz + wz * h + zl * g1z);
        const double* xz = Xz.data() + i;
        for (int j = 0; j < nzi; ++j) gx[j] += c * xz[(size_t)j * n];
      }
      if (nd) {
        double dll = dl[0], dg1 = dl[1], dw = dl[2];
        if (zz) {                                     // zero-inflated zero: chain through r
          double rd = r * (1.0 - r) * dll, a2d = -dw;
          double ld = r * dll, g1d = rd * a1 + r * dg1;
          double l2d = rd * a2 + r * a2d + (1.0 - 2.0 * r) * rd * a1 * a1 + 2.0 * r * (1.0 - r) * a1 * dg1;
          dll = ld; dg1 = g1d; dw = -l2d;
        }
        double c = wi * (-2.0 * dll + dw * h + zl * dg1);
        const double* xd = Xd.data() + i;
        for (int j = 0; j < nd; ++j) gx[nzi + j] += c * xd[(size_t)j * n];
      }
    } else if (family == 6) {
      double u, u1, u2, u3, Fa, fa, fa1, fa2, Fb, fb, fb1, fb2;
      ordPieces(i, e, u, u1, u2, u3, Fa, fa, fa1, fa2, Fb, fb, fb1, fb2);
      int yi_ = (int)yi;
      for (int side = 0; side < 2; ++side) {
        int m = side == 0 ? yi_ : yi_ - 1;
        if (m < 1 || m > nx) continue;
        double du = side == 0 ? fa : -fb, du1 = side == 0 ? -fa1 : fb1, du2 = side == 0 ? fa2 : -fb2;
        double dll = du / u;
        double dg1 = (du1 * u - u1 * du) / (u * u);
        double dl2 = (du2 * u - u2 * du) / (u * u) - 2.0 * (u1 / u) * dg1;
        double val = wi * (-2.0 * dll - dl2 * h + zl * dg1);
        gx[0] += val;
        for (int j = 1; j < m; ++j) gx[j] += val * std::exp(xpar[j]);
      }
    }
  }
  void setExtra(const double* x) {
    for (int j = 0; j < nx; ++j) xpar[j] = x[j];
    if (family == 6) { thr.resize(nx); thr[0] = xpar[0]; for (int j = 1; j < nx; ++j) thr[j] = thr[j - 1] + std::exp(xpar[j]); return; }
    if (nzi) zeta = Xz * Eigen::Map<const Vec>(x, nzi);
    if (nd) ldisp = Xd * Eigen::Map<const Vec>(x + nzi, nd);
    for (int k = 0; k < nsp; ++k) sval[k] = x[nzi + nd + k];
    if (multi) { zetaFix = nzi ? zeta : Vec::Zero(n); ldFix = nd ? ldisp : Vec::Zero(n); }
  }

  // ======================= multi-predictor mode =======================
  void setupMulti(const std::vector<int>& pr) {
    pred = pr; multi = false; for (int t = 0; t < nT; ++t) if (pred[t] > 0) multi = true;
    if (!multi) return;
    P = 1; vdim[0] = 0; dvar[0] = 0; vdim[1] = vdim[2] = -1;
    if (nzi) { vdim[1] = P; dvar[P++] = 1; }
    if (nd) { vdim[2] = P; dvar[P++] = 2; }
    for (int t = 0; t < nT; ++t) if (pred[t] > 0 && vdim[pred[t]] < 0) Rcpp::stop("random effects in a part of the model that has no linear predictor");
    zetaFix = Vec::Zero(n); ldFix = Vec::Zero(n);
  }
  Vec ZmulVar(const Vec& b, int var) const {      // Z b over the terms of one predictor
    Vec out = Vec::Zero(n);
    for (int t = 0; t < nT; ++t) { if (pred[t] != var) continue; const int* cd = codes[t].data(); int kt = k[t];
      if (isIdx(t)) { Mat bt = b.segment(off[t], kt), F_; gemmB(false, false, Xu[t], bt, F_); const double* f = F_.data(); const int* ix = ridx[t].data();
        for (int i = 0; i < n; ++i) out[i] += f[ix[i]]; continue; }
      if (spRow[t]) { const int* rp = rpS[t].data(); const int* ci = ciS[t].data(); const double* cv = cvS[t].data();
        for (int i = 0; i < n; ++i) { const int base = off[t] + cd[i] * kt; double sacc = 0;
          for (int p_ = rp[i]; p_ < rp[i + 1]; ++p_) sacc += cv[p_] * b[base + ci[p_]]; out[i] += sacc; }
        continue; }
      for (int a = 0; a < kt; ++a) { const double* x = Xt[t].col(a).data();
        for (int i = 0; i < n; ++i) out[i] += x[i] * b[off[t] + cd[i] * kt + a]; } }
    return out;
  }
  Mat ZtDims(const std::vector<Mat>& V) const {   // sum over predictors of Z_d' V_d (V[d] is n x m)
    const int m = V[0].cols(); Mat out = Mat::Zero(q, m);
    for (int t = 0; t < nT; ++t) { const Mat& Vd = V[vdim[pred[t]]]; const int* cd = codes[t].data(); int kt = k[t];
      if (isIdx(t)) { Mat A = Mat::Zero(Xu[t].rows(), m); const int* ix = ridx[t].data();
        for (int j = 0; j < m; ++j) { const double* v = Vd.col(j).data(); double* a = A.col(j).data(); for (int i = 0; i < n; ++i) a[ix[i]] += v[i]; }
        Mat P_; gemmB(true, false, Xu[t], A, P_); out.middleRows(off[t], kt) = P_; continue; }
      if (spRow[t]) { const int* rp = rpS[t].data(); const int* ci = ciS[t].data(); const double* cv = cvS[t].data();
        for (int j = 0; j < m; ++j) { const double* v = Vd.col(j).data(); double* o = out.col(j).data();
          for (int i = 0; i < n; ++i) { const int base = off[t] + cd[i] * kt; for (int p_ = rp[i]; p_ < rp[i + 1]; ++p_) o[base + ci[p_]] += cv[p_] * v[i]; } }
        continue; }
      for (int a = 0; a < kt; ++a) { const double* x = Xt[t].col(a).data();
        for (int j = 0; j < m; ++j) { const double* v = Vd.col(j).data(); double* o = out.col(j).data();
          for (int i = 0; i < n; ++i) o[off[t] + cd[i] * kt + a] += x[i] * v[i]; } } }
    return out;
  }
  void linPreds(const Vec& uu, Vec& e, Vec& z, Vec& l) const {
    Vec lb = lambdaMul(uu, false);
    e = Xb + ZmulVar(lb, 0);
    z = vdim[1] >= 0 ? Vec(zetaFix + ZmulVar(lb, 1)) : Vec::Zero(n);
    l = vdim[2] >= 0 ? Vec(ldFix + ZmulVar(lb, 2)) : Vec::Zero(n);
  }
  // complete log-likelihood of observation i (family and zero part) on jets
  template <class JT> inline JT fullLL(int i, const JT& e, const JT& z, const JT& l, const JT& s1, const JT& s2) const {
    using namespace jetns;
    const double yi = y[i];
    auto base = [&]() { return family_ll<JT>(family, link, e, l, s1, s2, yi, mtrials[i], ycon.size() ? ycon[i] : 0.0,
                                             xcache.size() ? &xcache[(size_t)i * (family == 35 ? 6 : 1)] : nullptr); };
    if (!nzi) return base();
    if (hurdle) return yi <= 0 ? jloginvlogit(z) : jloginvlogit(-z) + base();
    if (yi > 0) return jloginvlogit(-z) + base();
    JT a = jloginvlogit(z), b = jloginvlogit(-z) + base(); double M = std::max(val(a), val(b));
    return jlog(jexp(a - M) + jexp(b - M)) + M;
  }
  template <class JT> inline JT dirLL(int i, double e0, double z0, double l0, const double* u) const {
    using namespace jetns;
    JT e = cst<JT>(e0), z = cst<JT>(z0), l = cst<JT>(l0);
    if (JT::K >= 1) { const int o = JT::K >= 1 ? 1 : 0; e.c[o][0] = u[0]; z.c[o][0] = u[1]; l.c[o][0] = u[2]; }
    return fullLL<JT>(i, e, z, l, var<JT>(sval[0], 1), var<JT>(sval[1], 2));
  }
  double penDevMulti(const Vec& e, const Vec& z, const Vec& l, const Vec& uu) const {
    using namespace jetns; double s = 0; const double u0[3] = {0, 0, 0};
    for (int i = 0; i < n; ++i) s += pw[i] * val(dirLL<Jet<0, 1>>(i, e[i], z[i], l[i], u0));
    return -2.0 * s + penNorm(uu);
  }
  // per-observation derivatives in the predictors; Kord = 2 (scores, weights) or 3 (also third derivatives and
  // the family-parameter pieces)
  template <int Kord> void derivsMulti(const Vec& e, const Vec& z, const Vec& l) {
    if (Kord == 3 && nsp == 0) derivsMultiJ<Kord, 1>(e, z, l); else derivsMultiJ<Kord, (Kord == 3 ? 3 : 1)>(e, z, l);
  }
  template <int Kord, int NDs> void derivsMultiJ(const Vec& e, const Vec& z, const Vec& l) {
    using namespace jetns;
    typedef Jet<Kord, NDs> JT;
    const int PP = P * P;
    mS.assign((size_t)n * P, 0); mW.assign((size_t)n * PP, 0);
    if (Kord == 3) { mT.assign((size_t)n * PP * P, 0); mDl.assign((size_t)n * 2, 0); mDS.assign((size_t)n * P * 2, 0); mDW.assign((size_t)n * PP * 2, 0); }
    double ua[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int d = 0; d < P; ++d) ua[d][dvar[d]] = 1;
    const int dz = vdim[1];
    for (int i = 0; i < n; ++i) {
      const double wi = pw[i]; double* S = &mS[(size_t)i * P]; double* W = &mW[(size_t)i * PP];
      double* Tt = Kord == 3 ? &mT[(size_t)i * PP * P] : nullptr;
      // the zero model separates from the rest for positive counts and for hurdles: its pieces are analytic, and
      // the remaining predictors need jets of the family log-likelihood alone
      const bool sepZ = dz >= 0 && (hurdle || y[i] > 0);
      int dims[3], m = 0;
      for (int d = 0; d < P; ++d) if (!(sepZ && d == dz)) dims[m++] = d;
      if (sepZ) {
        const double pi = 1 / (1 + std::exp(-z[i])), v = pi * (1 - pi);
        const bool zeroH = hurdle && y[i] <= 0;
        S[dz] = wi * (zeroH ? 1 - pi : -pi); W[dz + dz * P] = wi * v;
        if (Kord == 3) Tt[dz + dz * P + dz * PP] = -wi * v * (1 - 2 * pi);
        if (zeroH) continue;                          // log pi: nothing else depends on this observation
      }
      auto eval = [&](const double* u) -> JT {
        if (!sepZ) return dirLL<JT>(i, e[i], z[i], l[i], u);
        JT ej = cst<JT>(e[i]), lj = cst<JT>(l[i]);
        if (JT::K >= 1) { const int o = JT::K >= 1 ? 1 : 0; ej.c[o][0] = u[0]; lj.c[o][0] = u[2]; }
        return family_ll<JT>(family, link, ej, lj, var<JT>(sval[0], 1), var<JT>(sval[1], 2), y[i], mtrials[i], ycon.size() ? ycon[i] : 0.0,
                             xcache.size() ? &xcache[(size_t)i * (family == 35 ? 6 : 1)] : nullptr);
      };
      double F3a[3] = {0, 0, 0};
      for (int ai = 0; ai < m; ++ai) { const int a = dims[ai];
        JT r = eval(ua[a]);
        S[a] = wi * r.c[1][0]; W[a + a * P] = -wi * 2 * r.c[2][0];
        if (Kord == 3) { F3a[ai] = 6 * r.c[Kord >= 3 ? 3 : 0][0]; Tt[a + a * P + a * PP] = wi * F3a[ai];
          for (int sd = 0; sd < 2 && NDs > 1; ++sd) { const int dd = NDs > 1 ? 1 + sd : 0;
            if (ai == 0) mDl[(size_t)i * 2 + sd] = wi * r.c[0][dd];
            mDS[((size_t)i * P + a) * 2 + sd] = wi * r.c[1][dd];
            mDW[((size_t)i * PP + a + a * P) * 2 + sd] = -wi * 2 * r.c[2][dd]; } }
      }
      for (int ai = 0; ai < m; ++ai) for (int bi = ai + 1; bi < m; ++bi) { const int a = dims[ai], b = dims[bi];
        double up[3], um[3]; for (int v = 0; v < 3; ++v) { up[v] = ua[a][v] + ua[b][v]; um[v] = ua[a][v] - ua[b][v]; }
        JT rp = eval(up);
        if (Kord < 3) { double F2 = 2 * rp.c[2][0]; double Hab = 0.5 * (F2 + W[a + a * P] / wi + W[b + b * P] / wi);
          W[a + b * P] = W[b + a * P] = -wi * Hab; continue; }
        JT rm = eval(um);
        double Hab = 0.25 * (2 * rp.c[2][0] - 2 * rm.c[2][0]);
        W[a + b * P] = W[b + a * P] = -wi * Hab;
        double Fp = 6 * rp.c[Kord >= 3 ? 3 : 0][0], Fm = 6 * rm.c[Kord >= 3 ? 3 : 0][0];
        double Taab = (Fp - Fm - 2 * F3a[bi]) / 6, Tabb = (Fp + Fm - 2 * F3a[ai]) / 6;
        Tt[a + a * P + b * PP] = Tt[a + b * P + a * PP] = Tt[b + a * P + a * PP] = wi * Taab;
        Tt[a + b * P + b * PP] = Tt[b + a * P + b * PP] = Tt[b + b * P + a * PP] = wi * Tabb;
        for (int sd = 0; sd < 2 && NDs > 1; ++sd) { const int dd = NDs > 1 ? 1 + sd : 0;
          double dH = 0.25 * (2 * rp.c[2][dd] - 2 * rm.c[2][dd]);
          mDW[((size_t)i * PP + a + b * P) * 2 + sd] = mDW[((size_t)i * PP + b + a * P) * 2 + sd] = -wi * dH; }
      }
      if (Kord == 3 && m == 3) {
        double u3[3] = {0, 0, 0}; for (int ai = 0; ai < 3; ++ai) for (int v = 0; v < 3; ++v) u3[v] += ua[dims[ai]][v];
        JT r3 = eval(u3);
        double F = 6 * r3.c[Kord >= 3 ? 3 : 0][0], sum = 0;
        for (int ai = 0; ai < 3; ++ai) sum += F3a[ai];
        for (int ai = 0; ai < 3; ++ai) for (int bi = 0; bi < 3; ++bi) if (ai != bi) { int a = dims[ai], b = dims[bi]; sum += 3 * Tt[a + a * P + b * PP] / wi; }
        double T012 = (F - sum) / 6;
        int ix[3] = {dims[0], dims[1], dims[2]}; std::sort(ix, ix + 3);
        do { Tt[ix[0] + ix[1] * P + ix[2] * PP] = wi * T012; } while (std::next_permutation(ix, ix + 3));
      }
    }
  }
  // Z'WZ blocks with the weight of each predictor pair
  void fillMulti(bool clampDiag) {
    const int PP = P * P;
    std::vector<Vec> wp(PP, Vec(n));
    for (int i = 0; i < n; ++i) for (int a = 0; a < P; ++a) for (int b = 0; b < P; ++b) {
      double v = mW[(size_t)i * PP + a + b * P];
      if (clampDiag) v = (a == b) ? std::max(v, 0.0) : 0.0;
      wp[a + b * P][i] = v; }
    std::vector<const double*> wT(nT), wC(cross.size());
    for (int t = 0; t < nT; ++t) { int d = vdim[pred[t]]; wT[t] = wp[d + d * P].data(); }
    for (size_t c = 0; c < cross.size(); ++c) { int d1 = vdim[pred[cross[c].t1]], d2 = vdim[pred[cross[c].t2]]; wC[c] = wp[d1 + d2 * P].data(); }
    fillBlocksW(wT, wC);
  }
  bool pirlsMulti() {
    if (u.size() != q) u = u0.size() == q ? u0 : Vec::Zero(q);
    Vec e, z, l; linPreds(u, e, z, l); double pd = penDevMulti(e, z, l, u);
    if (!std::isfinite(pd)) { u = u0.size() == q ? u0 : Vec::Zero(q); linPreds(u, e, z, l); pd = penDevMulti(e, z, l, u); }
    double ndPrev = INF; bool current = false;
    for (pirlsIter = 0; pirlsIter < 100; ++pirlsIter) {
      derivsMulti<2>(e, z, l); fillMulti(false);
      if (!factorize()) { fillMulti(true); if (!factorize()) return false; }
      current = true;
      std::vector<Mat> Sv(P, Mat(n, 1)); for (int d = 0; d < P; ++d) for (int i = 0; i < n; ++i) Sv[d](i, 0) = mS[(size_t)i * P + d];
      Vec grad = lambdaMul(ZtDims(Sv), true).col(0) - penU(u);
      Vec delta = solveM(Mat(grad)).col(0);
      double nd2 = grad.dot(delta);
      if (nd2 < 1e-20 * (1.0 + std::fabs(pd)) || (nd2 < 1e-12 && nd2 > 0.1 * ndPrev)) break;
      ndPrev = nd2;
      double step = 1.0, pdn = INF; Vec un, en, zn, ln; int h;
      for (h = 0; h < 30; ++h) { un = u + step * delta; linPreds(un, en, zn, ln); pdn = penDevMulti(en, zn, ln, un);
        if (pdn <= pd + 1e-10 * std::fabs(pd)) break; step *= 0.5; }
      if (h == 30) break;
      u = un; e = en; z = zn; l = ln; pd = pdn; current = false;
    }
    eta = e; zeta = z; ldisp = l; pdev = pd;
    if (!current) { derivsMulti<2>(eta, zeta, ldisp); fillMulti(false); return factorize(); }
    return true;
  }
  void glmmGradientMulti(double* g) {
    computeMinv();
    std::vector<std::vector<double>> Q = traceQ();
    derivsMulti<3>(eta, zeta, ldisp);
    const int PP = P * P;
    std::vector<double> Hm((size_t)n * PP, 0.0);
    std::vector<Vec> ht, hc; leverages(ht, hc);
    for (int i = 0; i < n; ++i) {
      double* H = &Hm[(size_t)i * PP];
      for (int t = 0; t < nT; ++t) { int d = vdim[pred[t]]; H[d + d * P] += ht[t][i]; }
      for (size_t cc = 0; cc < cross.size(); ++cc) { const Cross& cr = cross[cc]; int d1 = vdim[pred[cr.t1]], d2 = vdim[pred[cr.t2]];
        double v = hc[cc][i]; H[d1 + d2 * P] += v; H[d2 + d1 * P] += v; }
    }
    // c_d = tr(H dW / d eta_d) = -sum_ab H_ab T_abd
    std::vector<Mat> Cv(P, Mat(n, 1)), Sv(P, Mat(n, 1));
    for (int i = 0; i < n; ++i) { const double* H = &Hm[(size_t)i * PP]; const double* Tt = &mT[(size_t)i * PP * P];
      for (int d = 0; d < P; ++d) { double c = 0; for (int ab = 0; ab < PP; ++ab) c -= H[ab] * Tt[ab + d * PP]; Cv[d](i, 0) = c;
        Sv[d](i, 0) = mS[(size_t)i * P + d]; } }
    Vec v = solveM(lambdaMul(ZtDims(Cv), true)).col(0);
    Vec lv = lambdaMul(v, false);
    std::vector<Vec> zl(P); for (int d = 0; d < P; ++d) zl[d] = ZmulVar(lv, dvar[d]);
    std::vector<Mat> Ev(P, Mat(n, 1));
    for (int i = 0; i < n; ++i) { const double* W = &mW[(size_t)i * PP];
      for (int d = 0; d < P; ++d) { double s = Cv[d](i, 0); for (int b = 0; b < P; ++b) s -= W[d + b * P] * zl[b][i]; Ev[d](i, 0) = s; } }
    Vec Ztr = ZtDims(Sv).col(0), Zte = ZtDims(Ev).col(0);
    thetaContract(Ztr, u, -2.0, g);
    thetaQ(Q, 2.0, g);
    thetaContract(Zte, u, 1.0, g);
    thetaContract(Ztr, v, 1.0, g);
    Vec gb = -2.0 * X.transpose() * Sv[0].col(0) + X.transpose() * Ev[0].col(0);
    for (int j = 0; j < p; ++j) g[ntheta + j] = gb[j];
    double* gx = g + ntheta + p;
    if (nzi) { int d = vdim[1]; Vec gz = -2.0 * Xz.transpose() * Sv[d].col(0) + Xz.transpose() * Ev[d].col(0); for (int j = 0; j < nzi; ++j) gx[j] += gz[j]; }
    if (nd) { int d = vdim[2]; Vec gd = -2.0 * Xd.transpose() * Sv[d].col(0) + Xd.transpose() * Ev[d].col(0); for (int j = 0; j < nd; ++j) gx[nzi + j] += gd[j]; }
    for (int sdx = 0; sdx < nsp; ++sdx) { double s = 0;
      for (int i = 0; i < n; ++i) { const double* H = &Hm[(size_t)i * PP];
        s += -2.0 * mDl[(size_t)i * 2 + sdx];
        for (int ab = 0; ab < PP; ++ab) s += H[ab] * mDW[((size_t)i * PP + ab) * 2 + sdx];
        for (int d = 0; d < P; ++d) s += zl[d][i] * mDS[((size_t)i * P + d) * 2 + sdx]; }
      gx[nzi + nd + sdx] += s; }
  }

  void muw(const Vec& e) {                        // mean, working weight w = -d2 l / d eta^2, score d1
    mu.resize(n); w.resize(n); d1.resize(n);
    const int nth0 = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth0;
    if (family == 1 && link == 0) {                // binomial logit
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth0) schedule(static)
#endif
      for (int i = 0; i < n; ++i) { double pi = 1.0 / (1.0 + std::exp(-e[i])), m = mtrials[i], wi = pw[i];
        mu[i] = m * pi; w[i] = wi * m * pi * (1.0 - pi); d1[i] = wi * (y[i] - m * pi); }
      return; }
    if (family == 2 && !nzi) {                     // Poisson log
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth0) schedule(static)
#endif
      for (int i = 0; i < n; ++i) { double m_ = std::exp(e[i]), wi = pw[i]; mu[i] = m_; w[i] = wi * m_; d1[i] = wi * (y[i] - m_); }
      return; }
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<2>(i, e[i], ll, g1, g2, g3); w[i] = -g2; d1[i] = g1;
      double ei = e[i];
      if (family == 1) { double pi = link == 0 ? 1.0 / (1.0 + std::exp(-ei)) : (link == 1 ? R::pnorm(ei, 0, 1, 1, 0) : -std::expm1(-std::exp(ei)));
        mu[i] = mtrials[i] * pi; }
      else if (family == 5) mu[i] = 1.0 / (1.0 + std::exp(-ei));
      else if (family >= 20) mu[i] = jetns::linkinvD(link, ei) * ((family == 22 || family == 28) ? mtrials[i] : 1.0);
      else if (family == 6) mu[i] = ei;
      else mu[i] = std::exp(ei); }
  }
  double penDev(const Vec& e, const Vec& uu) const {        // -2 log f(y | u) + ||u||^2
    double s = 0;
    if (n >= OMNI_PAR_MIN && g_omni_threads > 1) {   // terms in parallel, summed in row order (the same sum as below)
      std::vector<double> tv(n); double* tp = tv.data(); const int nth = g_omni_threads; (void)nth;
      if (family == 1 && link == 0) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
        for (int i = 0; i < n; ++i) tp[i] = pw[i] * (y[i] * e[i] - mtrials[i] * l1pexp(e[i])); }
      else if (family == 2 && !nzi) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
        for (int i = 0; i < n; ++i) tp[i] = pw[i] * (y[i] * e[i] - std::exp(e[i]) - (ylc.size() ? ylc[i] : 0.0)); }
      else {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
        for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<0>(i, e[i], ll, g1, g2, g3); tp[i] = ll; } }
      for (int i = 0; i < n; ++i) s += tp[i];
      return -2.0 * (s + llConst) + penNorm(uu);
    }
    if (family == 1 && link == 0) { for (int i = 0; i < n; ++i) s += pw[i] * (y[i] * e[i] - mtrials[i] * l1pexp(e[i])); }
    else if (family == 2 && !nzi) { for (int i = 0; i < n; ++i) s += pw[i] * (y[i] * e[i] - std::exp(e[i]) - (ylc.size() ? ylc[i] : 0.0)); }
    else for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<0>(i, e[i], ll, g1, g2, g3); s += ll; }
    return -2.0 * (s + llConst) + penNorm(uu);
  }
  Vec etaOf(const Vec& uu) const { return Xb + Zmul(lambdaMul(uu, false)); }

  // PIRLS for the conditional modes; leaves W and the factorization at u-hat
  bool pirls() {
    if (u.size() != q) u = u0.size() == q ? u0 : Vec::Zero(q);
    Vec e = etaOf(u); double pd = penDev(e, u);
    if (!std::isfinite(pd)) { u = u0.size() == q ? u0 : Vec::Zero(q); e = etaOf(u); pd = penDev(e, u); }
    double ndPrev = INF; bool current = false;
    for (pirlsIter = 0; pirlsIter < 100; ++pirlsIter) {
      muw(e); fillBlocks(w.data());
      if (!factorize()) { Vec we(n); for (int i = 0; i < n; ++i) we[i] = winfoExpected(i, e[i]);
        fillBlocks(we.data()); if (!factorize()) return false; }
      current = true;
      Vec grad = lambdaMul(Zt(Mat(d1)), true).col(0) - penU(u);
      Vec delta = solveM(Mat(grad)).col(0);
      double nd = grad.dot(delta);                       // Newton decrement^2
      if (nd < 1e-20 * (1.0 + std::fabs(pd)) || (nd < 1e-12 && nd > 0.1 * ndPrev)) break;
      ndPrev = nd;
      double step = 1.0, pdn = INF; Vec un, en; int h;
      for (h = 0; h < 30; ++h) { un = u + step * delta; en = etaOf(un); pdn = penDev(en, un);
        if (pdn <= pd + 1e-10 * std::fabs(pd)) break; step *= 0.5; }
      if (h == 30) break;
      u = un; e = en; pd = pdn; current = false;
    }
    eta = e; pdev = pd;
    if (!current) { muw(eta); fillBlocks(w.data()); return factorize(); }
    return true;
  }
  double glmmDeviance(const double* psi) {
    ++nDev;
    Vec v = Eigen::Map<const Vec>(psi, npar());
    if (haveState && v == lastPar) return devVal;
    lastPar = v; haveState = true;
    setTheta(psi);
    if (nx) setExtra(psi + ntheta + p);
    Xb = X * Eigen::Map<const Vec>(psi + ntheta, p) + offset;
    auto reset = [&]() { if (u0.size() == q) u = u0; else u.setZero(); };
    if (!(multi ? pirlsMulti() : pirls())) { ok = false; reset(); return devVal = INF; }
    devVal = pdev + ldL2 - nUnpen * std::log(2 * M_PI);      // flat prior on unpenalized terms: the Laplace (2 pi)^(p/2)
    if (!std::isfinite(devVal)) { ok = false; reset(); return devVal = INF; }
    ok = true; return devVal;
  }
  // Leverage pieces at the current M^{-1}: ht[t][i] = a_ti' Minv_tt a_ti and hc[c][i] = a_t1' Minv_t1t2 a_t2 for every
  // cross block c, where a_ti = T_t' x_ti. Dense rows are multiplied by T in chunks (one GEMM per chunk), not one
  // small matrix-vector product per row.
  void leverages(std::vector<Vec>& ht, std::vector<Vec>& hc) {
    ht.assign(nT, Vec::Zero(n)); hc.assign(cross.size(), Vec::Zero(n));
    std::vector<char> inCross(nT, 0);
    for (auto& cr : cross) { inCross[cr.t1] = 1; inCross[cr.t2] = 1; }
    std::vector<std::vector<double>> Bsp(nT);
    for (int t = 0; t < nT; ++t) if (spRow[t]) { int kt = k[t]; Bsp[t].resize((size_t)L[t] * kt * kt);
      for (int l = 0; l < L[t]; ++l) { Mat TM, B;
        gemmB(false, false, T[t], Mat(Eigen::Map<const Mat>(&MinvD[t][(size_t)l * kt * kt], kt, kt)), TM);
        gemmB(false, true, TM, T[t], B); Eigen::Map<Mat>(&Bsp[t][(size_t)l * kt * kt], kt, kt) = B; } }
    const int CH = 2048;
    std::vector<Mat> At(nT); std::vector<Vec> as(nT);
    std::vector<Mat> Abar(nT); std::vector<Vec> hbar(nT);           // discretized terms: per unique row
    for (int t = 0; t < nT; ++t) if (isIdx(t)) { const int kt = k[t], m = XuT[t].cols();
      gemmB(true, false, T[t], XuT[t], Abar[t]);
      Mat Mi = Eigen::Map<const Mat>(&MinvD[t][0], kt, kt), MA; gemmB(false, false, Mi, Abar[t], MA);
      hbar[t].resize(m); for (int u = 0; u < m; ++u) hbar[t][u] = MA.col(u).dot(Abar[t].col(u));
      const int* ix = ridx[t].data(); double* hp = ht[t].data(); const double* hb = hbar[t].data(); for (int i = 0; i < n; ++i) hp[i] = hb[ix[i]]; }
    for (int t = 0; t < nT; ++t) if (spRow[t] && inCross[t]) as[t].resize(k[t]);
    // single-block crosses with a discretized side: project MC onto that side's unique rows once, so a row
    // costs one short dot product (side 1 indexed: P1 = MC' a1 per unique row, k2 x m1; else side 2: P2 = MC a2, k1 x m2)
    std::vector<int> cside(cross.size(), 0); std::vector<Mat> Pc(cross.size());
    for (size_t c = 0; c < cross.size(); ++c) { const Cross& cr = cross[c]; if (cr.l1.size() != 1) continue;
      const int k1 = k[cr.t1], k2 = k[cr.t2]; Eigen::Map<const Mat> MC(&cr.MC[0], k1, k2);
      const bool i1 = isIdx(cr.t1), i2 = isIdx(cr.t2);
      if (i1 && (!i2 || k2 <= k1)) { Mat MCm = MC; gemmB(true, false, MCm, Abar[cr.t1], Pc[c]); cside[c] = 1; }
      else if (i2) { Mat MCm = MC; gemmB(false, false, MCm, Abar[cr.t2], Pc[c]); cside[c] = 2; } }
    for (int i0 = 0; i0 < n; i0 += CH) { const int nb = std::min(CH, n - i0);
      for (int t = 0; t < nT; ++t) if (k[t] > 1 && !spRow[t] && !isIdx(t)) {
        Mat Xc = Xt[t].middleRows(i0, nb); gemmB(true, true, T[t], Xc, At[t]); }        // k x nb: column j is a_{i0+j}
      for (int j = 0; j < nb; ++j) { const int i = i0 + j;
        for (int t = 0; t < nT; ++t) { const int kt = k[t]; const int l = codes[t][i];
          if (isIdx(t)) continue;
          if (kt == 1) { double av = T[t](0, 0) * Xt[t](i, 0); ht[t][i] = av * av * MinvD[t][l]; continue; }
          if (spRow[t]) { const int* ci = ciS[t].data(); const double* cv = cvS[t].data(); const int p0 = rpS[t][i], p1 = rpS[t][i + 1];
            const double* B = &Bsp[t][(size_t)l * kt * kt]; double h = 0;
            for (int pa = p0; pa < p1; ++pa) for (int pb = p0; pb < p1; ++pb) h += cv[pa] * cv[pb] * B[ci[pa] + ci[pb] * kt];
            ht[t][i] = h;
            if (inCross[t]) { as[t].setZero(); for (int pa = p0; pa < p1; ++pa) as[t].noalias() += cv[pa] * T[t].row(ci[pa]).transpose(); }
            continue; }
          const double* av = &At[t](0, j); const double* Mv = &MinvD[t][(size_t)l * kt * kt]; double h = 0;
          for (int b2 = 0; b2 < kt; ++b2) { double sb = 0; const double* Mc = Mv + (size_t)b2 * kt;
            for (int a2 = 0; a2 < kt; ++a2) sb += Mc[a2] * av[a2]; h += sb * av[b2]; }
          ht[t][i] = h; }
        for (size_t c = 0; c < cross.size(); ++c) { const Cross& cr = cross[c]; const int k1 = k[cr.t1], k2 = k[cr.t2];
          auto vecOf = [&](int t, double& sc) -> const double* {
            if (isIdx(t)) return &Abar[t](0, ridx[t][i]);
            if (k[t] == 1) { sc = T[t](0, 0) * Xt[t](i, 0); return &sc; }
            return spRow[t] ? as[t].data() : &At[t](0, j); };
          double s1, s2;
          if (cside[c] == 1) { const double* a2 = vecOf(cr.t2, s2); const double* pr = &Pc[c](0, ridx[cr.t1][i]); double h = 0;
            for (int b2 = 0; b2 < k2; ++b2) h += pr[b2] * a2[b2]; hc[c][i] = h; continue; }
          if (cside[c] == 2) { const double* a1 = vecOf(cr.t1, s1); const double* pr = &Pc[c](0, ridx[cr.t2][i]); double h = 0;
            for (int a2 = 0; a2 < k1; ++a2) h += pr[a2] * a1[a2]; hc[c][i] = h; continue; }
          const double* a1 = vecOf(cr.t1, s1); const double* a2 = vecOf(cr.t2, s2);
          const double* MC = &cr.MC[(size_t)cr.rowBlk[i] * k1 * k2]; double h = 0;
          for (int b2 = 0; b2 < k2; ++b2) { double sb = 0; const double* Mc = MC + (size_t)b2 * k1;
            for (int a2 = 0; a2 < k1; ++a2) sb += Mc[a2] * a1[a2]; h += sb * a2[b2]; }
          hc[c][i] = h; }
      }
    }
  }
  void glmmGradient(const double* psi, double* g) {
    ++nGrad; glmmDeviance(psi); --nDev;
    std::fill(g, g + npar(), 0.0);
    if (!ok) return;
    if (multi) { glmmGradientMulti(g); return; }
    computeMinv();
    std::vector<std::vector<double>> Q = traceQ();
    // h_i = (Lambda'z_i)' M^{-1} (Lambda'z_i); c_i = b'''(eta_i) h_i
    Vec c(n), hv(n);
    std::vector<Vec> ht, hc; leverages(ht, hc);
    const int nthg = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nthg;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthg) schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      double h = 0;
      for (int t = 0; t < nT; ++t) h += ht[t][i];
      for (size_t cc = 0; cc < cross.size(); ++cc) h += 2.0 * hc[cc][i];
      double g3;
      if (family == 1 && link == 0) g3 = -w[i] * (1.0 - 2.0 * mu[i] / mtrials[i]);
      else if (family == 2 && !nzi) g3 = -w[i];
      else { double ll, g1, g2; obs(i, eta[i], ll, g1, g2, g3); }
      c[i] = -g3 * h; hv[i] = h;                       // c_i = -l'''(eta_i) h_i
    }
    Vec v = solveM(lambdaMul(Zt(Mat(c)), true)).col(0);
    Vec zlv = Zmul(lambdaMul(v, false));
    Vec e = c - w.cwiseProduct(zlv);
    Vec r = d1;
    lastE = e; lastH = hv; lastZLv = zlv; lastC = c;
    Mat RE(n, 2); RE.col(0) = r; RE.col(1) = e;
    Mat ZtRE = Zt(RE);
    Vec Ztr = ZtRE.col(0), Zte = ZtRE.col(1);
    thetaContract(Ztr, u, -2.0, g);
    thetaQ(Q, 2.0, g);
    thetaContract(Zte, u, 1.0, g);
    thetaContract(Ztr, v, 1.0, g);
    Vec gb = -2.0 * X.transpose() * r + X.transpose() * e;
    for (int j = 0; j < p; ++j) g[ntheta + j] = gb[j];
    if (nx) {
      if (nthg > 1 && family != 6) {   // one term per parameter and row: rows in parallel, then added in row order
        std::vector<double> buf((size_t)n * nx, 0.0);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthg) schedule(static)
#endif
        for (int i = 0; i < n; ++i) addExtraGrad(i, eta[i], hv[i], zlv[i], &buf[(size_t)i * nx]);
        double* gx = g + ntheta + p;
        for (int i = 0; i < n; ++i) for (int j = 0; j < nx; ++j) { double v = buf[(size_t)i * nx + j]; if (v != 0.0) gx[j] += v; }
      } else for (int i = 0; i < n; ++i) addExtraGrad(i, eta[i], hv[i], zlv[i], g + ntheta + p);
    }
  }
  // ---- models without random effects: Newton's method on (fixed effects, extra parameters) of the log-likelihood.
  // The fixed-effect block of the Hessian is the exact observed information X'WX (W = -l''(eta)), formed once per
  // iteration; the rows of the extra parameters (dispersion, zero model, family parameters, ordinal thresholds) are
  // central differences of their exact gradient. Deviance scale (-2 log L) throughout.
  double noreDev(const Vec& x, Vec& e) {
    if (nx) setExtra(x.data() + p);
    e = X * x.head(p) + offset;
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    std::vector<double> lv(n);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<0>(i, e[i], ll, g1, g2, g3); lv[i] = ll; }
    double s = 0; for (int i = 0; i < n; ++i) s += lv[i];
    double d = -2.0 * (s + llConst);
    return std::isfinite(d) ? d : INF;
  }
  // the log-likelihood at linear predictor e (extra parameters from x)
  double noreDevE(const Vec& x, const Vec& e) {
    if (nx) setExtra(x.data() + p);
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    std::vector<double> lv(n);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<0>(i, e[i], ll, g1, g2, g3); lv[i] = ll; }
    double s = 0; for (int i = 0; i < n; ++i) s += lv[i];
    double d = -2.0 * (s + llConst);
    return std::isfinite(d) ? d : INF;
  }
  // gradient at linear predictor e: fixed effects -2 X'l'(e), extra parameters from their per-row terms; wv = -l''(e)
  void noreGradE(const Vec& x, const Vec& e, Vec& G, Vec& wv, bool fixedPart = true) {
    if (nx) setExtra(x.data() + p);
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    G.resize(p + nx);
    if (fixedPart) {
      Vec g1v(n); wv.resize(n);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
      for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<2>(i, e[i], ll, g1, g2, g3); g1v[i] = g1; wv[i] = -g2; }
      G.head(p) = -2.0 * (X.transpose() * g1v);
    }
    if (nx) {
      std::vector<double> buf((size_t)n * nx, 0.0);
      if (family != 6) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
        for (int i = 0; i < n; ++i) addExtraGrad(i, e[i], 0.0, 0.0, &buf[(size_t)i * nx]);
      } else for (int i = 0; i < n; ++i) addExtraGrad(i, e[i], 0.0, 0.0, &buf[(size_t)i * nx]);
      for (int j = 0; j < nx; ++j) G[p + j] = 0;
      for (int i = 0; i < n; ++i) for (int j = 0; j < nx; ++j) { double v = buf[(size_t)i * nx + j]; if (v != 0.0) G[p + j] += v; }
    }
  }
  void noreGrad(const Vec& x, Vec& G, Vec& wv) { Vec e = X * x.head(p) + offset; noreGradE(x, e, G, wv); }
  // gradient and Hessian at e in one pass over X: the fixed-effect block is the exact observed information 2 X'WX
  // (W = -l''(e), one weighted cross-product with the score X'l'(e) beside it); the rows of the extra parameters are
  // central differences of their exact gradient (no pass over X: e does not depend on them)
  // Ordinal (cumulative link) model: the exact gradient and Hessian in (beta, thresholds) in one pass. With
  // u = F(a) - F(b), a = theta_y - eta, b = theta_{y-1} - eta, every derivative of log u in eta, theta_y and
  // theta_{y-1} comes from F, f, f' at a and b; theta_m = x_0 + sum_{j<m} exp(x_j) carries them to the
  // parameters (its Jacobian c_m, and exp(x_j) on the diagonal for the second derivative).
  void noreGradHessOrd(const Vec& x, const Vec& e, Vec& G, Mat& H) {
    setExtra(x.data() + p);
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    const int m = p + nx, K = nx + 1;
    Mat V(n, 1 + nx);                       // column 0: l_eta; columns 1..nx: d l_eta / d x (row i: lea c(y) + leb c(y-1))
    Vec wv(n), la(n), lb(n), laa(n), lbb(n), lab(n);
    std::vector<double> ex(nx, 0.0); for (int j = 1; j < nx; ++j) ex[j] = std::exp(xpar[j]);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      double u, u1, u2, u3, Fa, fa, fa1, fa2, Fb, fb, fb1, fb2;
      ordPieces(i, e[i], u, u1, u2, u3, Fa, fa, fa1, fa2, Fb, fb, fb1, fb2);
      const double wi = pw[i], r1 = u1 / u, ui = 1.0 / u; const int yi = (int)y[i];
      V(i, 0) = wi * r1; wv[i] = -wi * (u2 / u - r1 * r1);
      const bool hasA = yi <= nx, hasB = yi >= 2;
      // a side: du = f(a), d/deta du = -f'(a), d2u/dtheta_a^2 = f'(a); b side: du = -f(b), d/deta = f'(b), d2u = -f'(b)
      const double da = hasA ? fa * ui : 0.0, db = hasB ? -fb * ui : 0.0;
      const double lea = hasA ? -fa1 * ui - r1 * da : 0.0, leb = hasB ? fb1 * ui - r1 * db : 0.0;
      la[i] = wi * da; lb[i] = wi * db;
      laa[i] = hasA ? wi * (fa1 * ui - da * da) : 0.0; lbb[i] = hasB ? wi * (-fb1 * ui - db * db) : 0.0;
      lab[i] = (hasA && hasB) ? -wi * da * db : 0.0;
      for (int j = 0; j < nx; ++j) {
        const double ca = (hasA && j < yi) ? (j == 0 ? 1.0 : ex[j]) : 0.0, cb = (hasB && j < yi - 1) ? (j == 0 ? 1.0 : ex[j]) : 0.0;
        V(i, 1 + j) = wi * (lea * ca + leb * cb);
      }
    }
    Mat S, Gx;
    omnila::wcross(X.data(), n, n, p, wv.data(), V.data(), n, 1 + nx, S, &Gx, nth);
    // per-category sums of the threshold pieces, then the Jacobians
    std::vector<double> Sa(K + 1, 0.0), Sb(K + 1, 0.0), Saa(K + 1, 0.0), Sbb(K + 1, 0.0), Sab(K + 1, 0.0);
    for (int i = 0; i < n; ++i) { const int yi = (int)y[i]; Sa[yi] += la[i]; Sb[yi] += lb[i]; Saa[yi] += laa[i]; Sbb[yi] += lbb[i]; Sab[yi] += lab[i]; }
    auto cvec = [&](int mm) { Vec c = Vec::Zero(nx); if (mm < 1 || mm > nx) return c; c[0] = 1.0; for (int j = 1; j < mm; ++j) c[j] = ex[j]; return c; };
    Vec gt = Vec::Zero(nx); Mat Htt = Mat::Zero(nx, nx);
    for (int k = 1; k <= K; ++k) {
      const Vec ca = cvec(k), cb = cvec(k - 1);
      gt += Sa[k] * ca + Sb[k] * cb;
      Htt += Saa[k] * ca * ca.transpose() + Sbb[k] * cb * cb.transpose() + Sab[k] * (ca * cb.transpose() + cb * ca.transpose());
      for (int j = 1; j < nx; ++j) { if (j < k) Htt(j, j) += Sa[k] * ex[j]; if (j < k - 1) Htt(j, j) += Sb[k] * ex[j]; }
    }
    G.resize(m); G.head(p) = -2.0 * Gx.col(0); G.tail(nx) = -2.0 * gt;
    H.setZero(m, m); H.topLeftCorner(p, p) = 2.0 * S;
    H.topRightCorner(p, nx) = -2.0 * Gx.rightCols(nx); H.bottomLeftCorner(nx, p) = H.topRightCorner(p, nx).transpose();
    H.bottomRightCorner(nx, nx) = -2.0 * Htt;
  }
  // second derivative of family_ll along a direction in (log dispersion, s1, s2) at fixed eta (a first-order jet in t)
  inline double jetSecondDir(int i, double e, double dl0, double d1, double d2) const {
    using namespace jetns; typedef Jet<2, 1> JT;
    JT l = cst<JT>(ldOf(i)), a = cst<JT>(sval[0]), b = cst<JT>(sval[1]);
    l.c[1][0] = dl0; a.c[1][0] = d1; b.c[1][0] = d2;
    JT r = family_ll<JT>(family, link, cst<JT>(e), l, a, b, y[i], mtrials[i], ycon.size() ? ycon[i] : 0.0,
                         xcache.size() ? &xcache[(size_t)i * (family == 35 ? 6 : 1)] : nullptr);
    return 2.0 * r.c[2][0];
  }
  // d2 l / d(log dispersion)^2 for the negative binomial (3), Gamma (4) and beta (5) families, from dll = d l / d ld:
  // with k = exp(ld), d2 l / d ld2 = dll + k^2 d2 l / dk2
  inline double dispSecond(int i, double e, double dll) const {
    const double yi = y[i];
    if (family == 3) { const double k = std::exp(ldOf(i)), m_ = std::exp(e), km = k + m_;
      return dll + k * k * (jetns::ftrigamma(yi + k) - jetns::ftrigamma(k) + 1.0 / k - 1.0 / km - (m_ - yi) / (km * km)); }
    if (family == 4) { const double a = std::exp(ldOf(i)); return dll + a - a * a * jetns::ftrigamma(a); }
    if (family == 5) { const double ph = std::exp(ldOf(i));
      double m_ = 1.0 / (1.0 + std::exp(-e)); m_ = std::min(std::max(m_, 1e-15), 1.0 - 1e-15);
      return dll + ph * ph * (jetns::ftrigamma(ph) - m_ * m_ * jetns::ftrigamma(m_ * ph) - (1.0 - m_) * (1.0 - m_) * jetns::ftrigamma((1.0 - m_) * ph)); }
    return 0.0;
  }
  // Jet families without zero inflation (and the negative binomial, Gamma and beta families with a dispersion
  // model): the exact gradient and Hessian in (beta, dispersion coefficients,
  // family parameters) in one pass. One second-order jet in eta with first-order directions gives l, its eta
  // derivatives and the mixed eta-parameter derivatives; the parameter block comes from second-order jets along
  // each parameter direction (and along their sums for the cross terms).
  void noreGradHessJet(const Vec& x, const Vec& e, Vec& G, Mat& H) {
    setExtra(x.data() + p);
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    const int m = p + nx, nq = (nd ? 1 : 0) + nsp;     // natural directions: log dispersion (if modelled), then s1, s2
    int dirIdx[3]; { int c = 0; if (nd) dirIdx[c++] = 0; for (int k = 0; k < nsp; ++k) dirIdx[c++] = 1 + k; }
    const int npair = nq * (nq + 1) / 2;
    Mat V(n, 1 + nd + nsp), Q(n, npair); Vec wv(n), Lq(n * (size_t)std::max(nq, 1));
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      double ll, g1, g2, dl[3], ds[6];
      if (family >= 20) jetDirs(i, e[i], ll, g1, g2, dl, ds);
      else { double g3; obsBase<2>(i, e[i], ll, g1, g2, g3); obsBaseDisp(i, e[i], dl[0], dl[1], dl[2]); }
      const double wi = pw[i];
      V(i, 0) = wi * g1; wv[i] = -wi * g2;
      double q1[3], qe[3];                       // first derivatives and eta-mixed derivatives along each natural direction
      for (int a = 0; a < nq; ++a) { const int d = dirIdx[a]; q1[a] = d == 0 ? dl[0] : ds[3 * (d - 1)]; qe[a] = d == 0 ? dl[1] : ds[3 * (d - 1) + 1]; }
      int c = 1; if (nd) { const double* xd = Xd.data() + i; for (int j = 0; j < nd; ++j) V(i, c++) = wi * qe[0] * xd[(size_t)j * n]; }
      for (int k = 0; k < nsp; ++k) V(i, c++) = wi * qe[(nd ? 1 : 0) + k];
      for (int a = 0; a < nq; ++a) Lq[(size_t)i * nq + a] = wi * q1[a];
      double pure[3]; int pc = 0;
      for (int a = 0; a < nq; ++a) { double dv[3] = {0, 0, 0}; dv[dirIdx[a]] = 1;
        pure[a] = family >= 20 ? jetSecondDir(i, e[i], dv[0], dv[1], dv[2]) : dispSecond(i, e[i], dl[0]); Q(i, pc++) = wi * pure[a]; }
      for (int a = 0; a < nq; ++a) for (int b = a + 1; b < nq; ++b) {
        double dv[3] = {0, 0, 0}; dv[dirIdx[a]] = 1; dv[dirIdx[b]] = 1;
        Q(i, pc++) = wi * 0.5 * (jetSecondDir(i, e[i], dv[0], dv[1], dv[2]) - pure[a] - pure[b]); }
    }
    Mat S, Gx;
    omnila::wcross(X.data(), n, n, p, wv.data(), V.data(), n, 1 + nd + nsp, S, &Gx, nth);
    G.resize(m); H.setZero(m, m);
    G.head(p) = -2.0 * Gx.col(0); H.topLeftCorner(p, p) = 2.0 * S;
    H.block(0, p, p, nx) = -2.0 * Gx.rightCols(nx); H.block(p, 0, nx, p) = H.block(0, p, p, nx).transpose();
    // pair index of (a, b): pure terms first, then a < b in order
    auto pidx = [&](int a, int b) { if (a == b) return a; if (a > b) std::swap(a, b); int k = nq; for (int i2 = 0; i2 < a; ++i2) k += nq - 1 - i2; return k + (b - a - 1); };
    Mat Hpp = Mat::Zero(nx, nx); Vec gp = Vec::Zero(nx);
    if (nd) {
      Vec wdd = Q.col(pidx(0, 0)); Mat Sd, Gd;
      Mat Vd(n, std::max(nsp, 0) + 1); Vd.col(0) = Eigen::Map<const Vec, 0, Eigen::InnerStride<>>(Lq.data(), n, Eigen::InnerStride<>(nq));
      for (int k = 0; k < nsp; ++k) Vd.col(1 + k) = Q.col(pidx(0, 1 + k));
      omnila::wcross(Xd.data(), n, n, nd, wdd.data(), Vd.data(), n, 1 + nsp, Sd, &Gd, nth);
      gp.head(nd) = Gd.col(0); Hpp.topLeftCorner(nd, nd) = Sd;
      for (int k = 0; k < nsp; ++k) { Hpp.block(0, nd + k, nd, 1) = Gd.col(1 + k); Hpp.block(nd + k, 0, 1, nd) = Gd.col(1 + k).transpose(); }
    }
    const int o = nd ? 1 : 0;
    for (int k = 0; k < nsp; ++k) {
      double sg = 0; for (int i = 0; i < n; ++i) sg += Lq[(size_t)i * nq + o + k]; gp[nd + k] = sg;
      for (int l = k; l < nsp; ++l) { double sh = Q.col(pidx(o + k, o + l)).sum(); Hpp(nd + k, nd + l) = Hpp(nd + l, nd + k) = sh; }
    }
    G.tail(nx) = -2.0 * gp; H.bottomRightCorner(nx, nx) = -2.0 * Hpp;
  }
  bool exactNoreHess() const {
    if (!nx || multi) return false;
    if (family == 6) return true;
    // Conway-Maxwell-Poisson (33, 34) and Tweedie (35) evaluate their normalizing series at fixed parameters,
    // so their second derivatives in those parameters stay finite differences
    if (family >= 3 && family <= 5) return nd > 0 && nsp == 0 && nzi == 0 && !hurdle && nx == nd;
    return family >= 20 && family != 33 && family != 34 && family != 35 && nzi == 0 && !hurdle && nx == nd + nsp;
  }
  void noreGradHessE(const Vec& x, const Vec& e, Vec& G, Mat& H) {
    if (exactNoreHess()) { if (family == 6) noreGradHessOrd(x, e, G, H); else noreGradHessJet(x, e, G, H); return; }
    if (nx) setExtra(x.data() + p);
    const int nth = n >= OMNI_PAR_MIN ? g_omni_threads : 1; (void)nth;
    const int m = p + nx;
    Vec g1v(n), wv(n);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; obs<2>(i, e[i], ll, g1, g2, g3); g1v[i] = g1; wv[i] = -g2; }
    Mat S, Gx;
    omnila::wcross(X.data(), n, n, p, wv.data(), g1v.data(), n, 1, S, &Gx, nth);
    G.resize(m); G.head(p) = -2.0 * Gx.col(0);
    H.setZero(m, m); H.topLeftCorner(p, p) = 2.0 * S;
    if (nx) {
      Vec Gt, wt; noreGradE(x, e, Gt, wt, false); G.tail(nx) = Gt.tail(nx);
      for (int j = 0; j < nx; ++j) {
        const double h = 1e-5 * std::max(1.0, std::abs(x[p + j]));
        Vec xp = x, xm = x, Gp, Gm; xp[p + j] += h; xm[p + j] -= h;
        noreGradE(xp, e, Gp, wt); noreGradE(xm, e, Gm, wt);
        Vec col = (Gp - Gm) / (2.0 * h);
        H.col(p + j) = col; H.row(p + j) = col.transpose();
      }
      Mat Bx = H.bottomRightCorner(nx, nx); H.bottomRightCorner(nx, nx) = 0.5 * (Bx + Bx.transpose());
      setExtra(x.data() + p);
    }
  }
  void noreHess(const Vec& x, const Vec& wv, Mat& H) { Vec G, e = X * x.head(p) + offset; (void)wv; noreGradHessE(x, e, G, H); }
  // Newton iterations; the linear predictor is carried along (a trial step costs e + a X d, one pass over X per
  // iteration for X d and one for the cross-products)
  Rcpp::List noreNewton(Vec x, int maxit, double tol) {
    const int m = p + nx; Vec G; Mat H;
    Vec e = X * x.head(p) + offset;
    double dev0 = noreDevE(x, e); if (!std::isfinite(dev0)) return Rcpp::List::create(Rcpp::Named("converged") = false);
    bool conv = false, fresh = false; int it = 0; double dec = NAN;
    for (; it < maxit; ++it) {
      noreGradHessE(x, e, G, H); fresh = true;
      if (!G.allFinite() || !H.allFinite()) break;
      // Newton direction; a ridge where the Hessian is not positive definite
      Vec dlt; double lam = 0, sc = std::max(1e-300, H.diagonal().cwiseAbs().maxCoeff());
      for (int tr = 0; tr < 30; ++tr) {
        Eigen::LLT<Mat> ch(H + lam * Mat::Identity(m, m));
        if (ch.info() == Eigen::Success) { dlt = -ch.solve(G); if (dlt.allFinite()) break; }
        lam = lam == 0 ? 1e-8 * sc : lam * 10; dlt.resize(0);
      }
      if (dlt.size() != m) break;
      dec = -G.dot(dlt);
      Vec Xd = X * dlt.head(p);
      if (dec < tol * (1.0 + std::abs(dev0))) {
        // converged: one more full Newton step takes the estimates to rounding (quadratic convergence)
        Vec xn = x + dlt, en = e + Xd; double dn = noreDevE(xn, en);
        if (std::isfinite(dn) && dn <= dev0 + 1e-10 * (1.0 + std::abs(dev0))) { x = xn; e = en; dev0 = dn; fresh = false; }
        conv = true; break;
      }
      double a = 1; bool acc = false; Vec xn, en;
      for (int ls = 0; ls < 40; ++ls, a *= 0.5) {
        xn = x + a * dlt; en = e + a * Xd; double dn = noreDevE(xn, en);
        if (std::isfinite(dn) && dn <= dev0 - 1e-4 * a * dec) { x = xn; e = en; dev0 = dn; acc = true; fresh = false; break; }
      }
      if (!acc) { conv = dec < 1e-6 * (1.0 + std::abs(dev0)); break; }
    }
    e = X * x.head(p) + offset;                       // the reported estimates' own linear predictor
    if (!fresh) noreGradHessE(x, e, G, H);
    dev0 = noreDevE(x, e);
    haveState = false;
    return Rcpp::List::create(Rcpp::Named("par") = x, Rcpp::Named("deviance") = dev0, Rcpp::Named("gradient") = G,
                              Rcpp::Named("H") = H, Rcpp::Named("iter") = it, Rcpp::Named("decrement") = dec,
                              Rcpp::Named("converged") = conv);
  }
  Rcpp::List glmmResults() {
    return Rcpp::List::create(Rcpp::Named("u") = u, Rcpp::Named("b") = Vec(lambdaMul(u, false)), Rcpp::Named("eta") = eta,
      Rcpp::Named("mu") = mu, Rcpp::Named("deviance") = devVal, Rcpp::Named("ldL2") = ldL2, Rcpp::Named("pendev") = pdev,
      Rcpp::Named("pirls_iter") = pirlsIter, Rcpp::Named("xpar") = xpar, Rcpp::Named("thr") = thr, Rcpp::Named("w") = w, Rcpp::Named("score") = d1,
      Rcpp::Named("zeta") = zeta, Rcpp::Named("ldisp") = ldisp);
  }

  // adaptive Gauss-Hermite deviance for a single scalar random-effects term (nodes/weights for N(0,1))
  double agqDeviance(const double* psi, const Vec& z, const Vec& wq) {
    double dl = glmmDeviance(psi);
    if (!ok || !std::isfinite(dl)) return INF;
    const int Lv = L[0], nq = z.size(); const double th = T[0](0, 0);
    std::vector<double> sdl(Lv);
    for (int l = 0; l < Lv; ++l) sdl[l] = 1.0 / std::sqrt(th * th * D[0][l] + 1.0);
    Mat acc = Mat::Zero(Lv, nq);
    const int* cd = codes[0].data(); const double* x = Xt[0].data();
    for (int i = 0; i < n; ++i) { int l = cd[i]; double base = Xb[i], a = th * x[i];
      for (int kq = 0; kq < nq; ++kq) { double ll, g1, g2, g3; obs<0>(i, base + a * (u[l] + sdl[l] * z[kq]), ll, g1, g2, g3); acc(l, kq) += ll; } }
    double dev = 0;
    for (int l = 0; l < Lv; ++l) { double mx = -INF; std::vector<double> v(nq);
      for (int kq = 0; kq < nq; ++kq) { double uu = u[l] + sdl[l] * z[kq];
        v[kq] = acc(l, kq) - 0.5 * uu * uu + 0.5 * z[kq] * z[kq] + std::log(wq[kq]); mx = std::max(mx, v[kq]); }
      double s = 0; for (int kq = 0; kq < nq; ++kq) s += std::exp(v[kq] - mx);
      dev += -2.0 * (mx + std::log(s) + std::log(sdl[l])); }
    return dev - 2.0 * llConst;
  }
  // Adaptive Gauss-Hermite quadrature for random effects that all share one grouping factor (any number of terms
  // and columns, in any of the conditional, zero-inflation and dispersion predictors). Each group's d-dimensional
  // integral is centred at its Laplace mode and scaled by B_g (B_g B_g' = M_g^{-1}, M_g the group's block of the
  // penalized Hessian at the mode), on the tensor grid of the 1-d nodes. nodes: nq^d points z (d x K), weights wk.
  double agqDevianceGen(const double* psi, const Mat& Zn, const Vec& wk) {
    double dl = glmmDeviance(psi);
    if (!ok || !std::isfinite(dl)) return INF;
    const int Lg = L[0], K = Zn.cols();
    std::vector<int> cumk(nT + 1, 0); for (int t = 0; t < nT; ++t) cumk[t + 1] = cumk[t] + k[t];
    const int d = cumk[nT];
    // per-observation directions in u for each predictor: zeta^(p)_i (n x d each)
    std::vector<Mat> Zd(3);
    for (int pv = 0; pv < 3; ++pv) { bool any = false; for (int t = 0; t < nT; ++t) if (pred[t] == pv) any = true; if (any) Zd[pv] = Mat::Zero(n, d); }
    for (int t = 0; t < nT; ++t) { Mat XT = Xt[t] * T[t]; Zd[pred[t]].middleCols(cumk[t], k[t]) += XT; }
    // M_g = I + sum_i sum_ab W_i[a,b] z^(a)_i z^(b)_i'
    std::vector<Mat> Mg(Lg, Mat::Identity(d, d));
    const int* cd = codes[0].data();
    if (!multi) { muw(eta);
      for (int i = 0; i < n; ++i) { Vec zi = Zd[0].row(i).transpose(); Mg[cd[i]].noalias() += w[i] * zi * zi.transpose(); } }
    else { derivsMulti<2>(eta, zeta, ldisp); const int PP = P * P;
      for (int i = 0; i < n; ++i) for (int pa = 0; pa < 3; ++pa) { if (vdim[pa] < 0 || Zd[pa].size() == 0) continue;
        for (int pb = 0; pb < 3; ++pb) { if (vdim[pb] < 0 || Zd[pb].size() == 0) continue;
          double wab = mW[(size_t)i * PP + vdim[pa] + vdim[pb] * P]; if (wab == 0) continue;
          Mg[cd[i]].noalias() += wab * Zd[pa].row(i).transpose() * Zd[pb].row(i); } } }
    std::vector<Mat> Bg(Lg); std::vector<double> ldB(Lg); std::vector<Vec> uh(Lg, Vec(d));
    for (int l = 0; l < Lg; ++l) {
      Eigen::LLT<Mat> ch((Mg[l] + Mg[l].transpose()) / 2); if (ch.info() != Eigen::Success) return INF;
      Mat Ru = ch.matrixU(); Bg[l] = Ru.triangularView<Eigen::Upper>().solve(Mat::Identity(d, d));
      double s = 0; for (int a = 0; a < d; ++a) s -= std::log(Ru(a, a)); ldB[l] = s;
      for (int t = 0; t < nT; ++t) for (int a = 0; a < k[t]; ++a) uh[l][cumk[t] + a] = u[off[t] + l * k[t] + a];
    }
    // shifts per group and node: delta = B_g z (d x K)
    std::vector<Mat> Dl(Lg); for (int l = 0; l < Lg; ++l) Dl[l] = Bg[l] * Zn;
    Mat acc = Mat::Zero(Lg, K);
    using namespace jetns; const double u0[3] = {0, 0, 0};
    for (int i = 0; i < n; ++i) { const int l = cd[i];
      for (int kq = 0; kq < K; ++kq) {
        double e = eta[i] + (Zd[0].size() ? Zd[0].row(i).dot(Dl[l].col(kq)) : 0.0);
        if (!multi) { double ll, g1, g2, g3; obs<0>(i, e, ll, g1, g2, g3); acc(l, kq) += ll; }
        else { double zz = zeta[i] + (Zd[1].size() ? Zd[1].row(i).dot(Dl[l].col(kq)) : 0.0);
               double lv = ldisp[i] + (Zd[2].size() ? Zd[2].row(i).dot(Dl[l].col(kq)) : 0.0);
               acc(l, kq) += pw[i] * val(dirLL<Jet<0, 1>>(i, e, zz, lv, u0)); } } }
    double dev = 0;
    for (int l = 0; l < Lg; ++l) { double mx = -INF; std::vector<double> v(K);
      for (int kq = 0; kq < K; ++kq) { Vec uu = uh[l] + Dl[l].col(kq);
        v[kq] = acc(l, kq) - 0.5 * uu.squaredNorm() + 0.5 * Zn.col(kq).squaredNorm() + std::log(wk[kq]); mx = std::max(mx, v[kq]); }
      double s = 0; for (int kq = 0; kq < K; ++kq) s += std::exp(v[kq] - mx);
      dev += -2.0 * (mx + std::log(s) + ldB[l]); }
    if (multi) { linPreds(u, eta, zeta, ldisp); }
    return dev - 2.0 * llConst;
  }
  // ---- adaptive Gauss-Hermite quadrature over nested grouping factors (levels 0 = outermost .. D-1), after Pinheiro
  // and Chao (2006): the integrand factorizes over the outermost groups; within one, the joint Laplace quadratic at the
  // conditional modes is eliminated from the innermost level up (block Gaussian elimination over the tree), which gives
  // each group's conditional precision C_g given its ancestors and the shift of its centre when they move,
  // u_g | ancestors ~ u^_g - C_g^{-1} B_g (u_anc - u^_anc). The quadrature then runs from the outermost level down, each
  // group's nodes placed at its conditional centre and scaled by C_g^{-1/2}; the integrand is evaluated exactly. One
  // node per level gives the Laplace approximation; the cost is linear in the number of groups (product of the
  // levels' node counts per innermost group).
  double agqDevianceNested(const double* psi, const std::vector<std::vector<int>>& lvTerms, const std::vector<Mat>& Znl,
                           const std::vector<Vec>& wkl) {
    double dl = glmmDeviance(psi);
    if (!ok || !std::isfinite(dl)) return INF;
    if (multi) Rcpp::stop("nested AGQ: random effects in the conditional model only");
    muw(eta);
    const int D = (int)lvTerms.size();
    std::vector<int> dlev(D, 0), Danc(D + 1, 0), G(D);
    std::vector<Mat> Zl(D);                                   // n x d_l: rows z_i^(l)
    std::vector<std::vector<Vec>> uh(D);                      // modes per group
    for (int l = 0; l < D; ++l) {
      for (int t : lvTerms[l]) dlev[l] += k[t];
      Zl[l] = Mat::Zero(n, dlev[l]); int c0 = 0;
      for (int t : lvTerms[l]) { Zl[l].middleCols(c0, k[t]) = Xt[t] * T[t]; c0 += k[t]; }
      G[l] = L[lvTerms[l][0]];
      uh[l].assign(G[l], Vec(dlev[l]));
      for (int g = 0; g < G[l]; ++g) { int c = 0; for (int t : lvTerms[l]) { for (int a = 0; a < k[t]; ++a) uh[l][g][c + a] = u[off[t] + g * k[t] + a]; c += k[t]; } }
      Danc[l + 1] = Danc[l] + dlev[l];
    }
    // group of each observation at each level; parents; children; observations of innermost groups
    std::vector<const int*> cd(D); for (int l = 0; l < D; ++l) cd[l] = codes[lvTerms[l][0]].data();
    std::vector<std::vector<int>> parent(D), kids(D), obsOf(G[D - 1]);
    std::vector<std::vector<std::vector<int>>> children(D);
    for (int l = 0; l < D; ++l) { parent[l].assign(G[l], -1); children[l].assign(G[l], std::vector<int>()); }
    for (int i = 0; i < n; ++i) {
      for (int l = 1; l < D; ++l) { int g = cd[l][i], pg = cd[l - 1][i];
        if (parent[l][g] < 0) { parent[l][g] = pg; children[l - 1][pg].push_back(g); }
        else if (parent[l][g] != pg) Rcpp::stop("nested AGQ: a level is not nested in the level above"); }
      obsOf[cd[D - 1][i]].push_back(i);
    }
    // raw blocks: H_gg (d_l x d_l) and couplings to the ancestors (d_l x Danc_l), summed over the group's subtree
    std::vector<std::vector<Mat>> C(D), B(D);
    for (int l = 0; l < D; ++l) { C[l].assign(G[l], Mat::Identity(dlev[l], dlev[l])); B[l].assign(G[l], Mat::Zero(dlev[l], Danc[l])); }
    for (int i = 0; i < n; ++i) { const double wi = w[i]; if (wi == 0) continue;
      for (int l = 0; l < D; ++l) { const int g = cd[l][i]; Vec zl = Zl[l].row(i).transpose();
        C[l][g].noalias() += wi * zl * zl.transpose();
        for (int a = 0; a < l; ++a) B[l][g].middleCols(Danc[a], dlev[a]).noalias() += wi * zl * Zl[a].row(i); } }
    // elimination from the innermost level up: C_p -= B_cp' C_c^{-1} B_cp, B_p(anc) -= B_cp' C_c^{-1} B_c(anc)
    std::vector<std::vector<Mat>> S(D), Gs(D); std::vector<std::vector<double>> ldS(D);
    for (int l = D - 1; l >= 0; --l) {
      S[l].resize(G[l]); Gs[l].resize(G[l]); ldS[l].assign(G[l], 0.0);
      for (int g = 0; g < G[l]; ++g) {
        Mat Cg = (C[l][g] + C[l][g].transpose()) / 2;
        Eigen::LLT<Mat> ch(Cg); if (ch.info() != Eigen::Success) return INF;
        Mat Ru = ch.matrixU(); S[l][g] = Ru.triangularView<Eigen::Upper>().solve(Mat::Identity(dlev[l], dlev[l]));
        double sld = 0; for (int a = 0; a < dlev[l]; ++a) sld -= std::log(Ru(a, a)); ldS[l][g] = sld;
        if (l > 0) {
          Gs[l][g] = ch.solve(B[l][g]);                                  // C^{-1} B (d_l x Danc_l)
          const int p = parent[l][g]; Mat Bp = B[l][g].middleCols(Danc[l - 1], dlev[l - 1]);   // coupling to the parent
          C[l - 1][p].noalias() -= Bp.transpose() * Gs[l][g].middleCols(Danc[l - 1], dlev[l - 1]);
          if (l > 1) B[l - 1][p].noalias() -= Bp.transpose() * Gs[l][g].leftCols(Danc[l - 1]);
        }
      }
    }
    // quadrature from the outermost level down; each outermost group is independent
    std::vector<int> Kl(D); for (int l = 0; l < D; ++l) Kl[l] = Znl[l].cols();
    std::function<double(int, int, const Vec&)> integ = [&](int l, int g, const Vec& dAnc) -> double {
      Vec m = uh[l][g]; if (l > 0) m.noalias() -= Gs[l][g] * dAnc;
      std::vector<double> v(Kl[l]); double mx = -INF;
      for (int q = 0; q < Kl[l]; ++q) {
        Vec uu = m + S[l][g] * Znl[l].col(q); Vec dg = uu - uh[l][g];
        double val = std::log(wkl[l][q]) + 0.5 * Znl[l].col(q).squaredNorm() + ldS[l][g] - 0.5 * uu.squaredNorm();
        if (l == D - 1) {
          for (int i : obsOf[g]) { double e = eta[i] + Zl[l].row(i).dot(dg);
            for (int a = 0; a < l; ++a) e += Zl[a].row(i).dot(dAnc.segment(Danc[a], dlev[a]));
            double ll, g1, g2, g3; obs<0>(i, e, ll, g1, g2, g3); val += ll; }
        } else {
          Vec dn(Danc[l + 1]); if (l > 0) dn.head(Danc[l]) = dAnc; dn.tail(dlev[l]) = dg;
          for (int c : children[l][g]) val += integ(l + 1, c, dn);
        }
        v[q] = val; mx = std::max(mx, val);
      }
      if (!std::isfinite(mx)) return -INF;
      double s = 0; for (int q = 0; q < Kl[l]; ++q) s += std::exp(v[q] - mx);
      return mx + std::log(s);
    };
    std::vector<double> part(G[0], 0.0); const Vec none(0);
    long work = (long)n; for (int l = 0; l < D; ++l) work *= Kl[l];
    const int nth = (work >= 200000 && G[0] > 1) ? g_omni_threads : 1; (void)nth;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic)
#endif
    for (int g = 0; g < G[0]; ++g) part[g] = integ(0, g, none);     // summed below in group order (thread count does not matter)
    double tot = 0; for (int g = 0; g < G[0]; ++g) tot += part[g];
    if (!std::isfinite(tot)) return INF;
    return -2.0 * tot - 2.0 * llConst;
  }
  // ---- dispatch
  // Parameters where the likelihood is undefined (a mean outside its range under an identity or inverse
  // link, an underdispersed generalized Poisson that gives a count zero probability, ...) return a value
  // far above the last finite deviance, so line searches back off instead of stopping.
  double lastFinite = NAN;
  double dev(const double* x) {
    double d = family == 0 ? lmmDeviance(x) : glmmDeviance(x);
    if (std::isfinite(d)) { lastFinite = d; return d; }
    return std::isnan(lastFinite) ? 1e10 : lastFinite + 1e6 * (1 + std::fabs(lastFinite));
  }
  void grad(const double* x, double* g) { if (family == 0) lmmGradient(x, g); else glmmGradient(x, g); }
  int npar() const { return family == 0 ? ntheta : ntheta + p + nx; }
};

static double fn_cb(int, double* x, void* ex) { return static_cast<MM*>(ex)->dev(x); }
static void gr_cb(int, double* x, double* g, void* ex) { static_cast<MM*>(ex)->grad(x, g); }

// [[Rcpp::export]]
SEXP engine_setup(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, Rcpp::List codes, Rcpp::List Xt,
              Rcpp::IntegerVector nlev, int family, bool reml, int mode, Rcpp::Nullable<Rcpp::NumericVector> trials = R_NilValue,
              Rcpp::Nullable<Rcpp::NumericVector> offset = R_NilValue, int link = 0,
              Rcpp::Nullable<Rcpp::NumericVector> pweights = R_NilValue, int nx = 0,
              Rcpp::Nullable<Rcpp::NumericMatrix> Xz = R_NilValue, Rcpp::Nullable<Rcpp::NumericMatrix> Xd = R_NilValue,
              int nsp = 0, bool hurdle = false, Rcpp::Nullable<Rcpp::IntegerVector> pred = R_NilValue,
              Rcpp::Nullable<Rcpp::LogicalVector> penalized = R_NilValue, bool init = true,
              Rcpp::Nullable<Rcpp::NumericVector> ycon = R_NilValue, Rcpp::Nullable<Rcpp::NumericVector> entry = R_NilValue) {
  for (int t = 0; t < codes.size(); ++t) { Rcpp::IntegerVector c = codes[t]; Rcpp::NumericMatrix xm = Xt[t];
    if (c.size() != X.rows() || xm.nrow() != X.rows()) Rcpp::stop("random-effects term %d: wrong number of rows", t + 1);
    for (int i = 0; i < c.size(); ++i) if (c[i] == NA_INTEGER || c[i] < 0 || c[i] >= nlev[t]) Rcpp::stop("random-effects term %d: invalid level code", t + 1); }
  MM* m = new MM(Mat(X), Vec(y), codes, Xt, nlev, family, mode);
  m->link = link; m->nx = nx; m->xpar.assign(nx, 0.0);
  if (Xz.isNotNull()) { Rcpp::NumericMatrix z(Xz); m->Xz = Eigen::Map<Mat>(z.begin(), z.nrow(), z.ncol()); m->nzi = z.ncol(); }
  if (Xd.isNotNull()) { Rcpp::NumericMatrix z(Xd); m->Xd = Eigen::Map<Mat>(z.begin(), z.nrow(), z.ncol()); m->nd = z.ncol(); }
  else if ((family >= 3 && family <= 5) || (family >= 20 && family != 27 && family != 28 && family != 29 && family != 39 && family != 47)) { m->Xd = Mat::Ones(X.rows(), 1); m->nd = 1; }
  m->nsp = nsp; m->hurdle = hurdle;
  if (family == 39) { m->ycon.resize(X.rows()); for (int i = 0; i < X.rows(); ++i) m->ycon[i] = jetns::logBell(m->y[i]); }
  if (ycon.isNotNull()) { Rcpp::NumericVector yc(ycon); if (yc.size() != X.rows()) Rcpp::stop("ycon: wrong length"); m->ycon = Eigen::Map<Vec>(yc.begin(), yc.size()); }
  if (family == 33 || family == 34) m->xcache.assign(X.rows(), NAN);
  { std::vector<int> pr(m->nT, 0); if (pred.isNotNull()) { Rcpp::IntegerVector pv(pred); if (pv.size() != m->nT) Rcpp::stop("pred must have one entry per term");
      for (int t = 0; t < m->nT; ++t) pr[t] = pv[t]; }
    m->pred = pr; }
  if (family == 35) m->xcache.assign(6 * X.rows(), NAN);
  if (entry.isNotNull()) {                     // AFT left truncation: entry times in the per-observation cache
    if (family < 42 || family > 47) Rcpp::stop("entry times are for aft() families");
    Rcpp::NumericVector ev(entry); if (ev.size() != X.rows()) Rcpp::stop("entry: wrong length");
    m->xcache.assign(ev.begin(), ev.end()); }
  m->zeta = Vec::Zero(X.rows()); m->ldisp = Vec::Zero(X.rows());
  m->setupMulti(m->pred);
  m->pen.assign(m->nT, 1); m->nUnpen = 0;
  if (penalized.isNotNull()) { Rcpp::LogicalVector pv(penalized); if (pv.size() != m->nT) Rcpp::stop("penalized must have one entry per term");
    for (int t = 0; t < m->nT; ++t) { m->pen[t] = pv[t] ? 1 : 0; if (!pv[t]) { if (m->L[t] != 1) Rcpp::stop("an unpenalized term must have one level"); m->nUnpen += m->k[t]; } } }
  if (m->nUnpen && family == 0) Rcpp::stop("unpenalized terms are for the Laplace (non-LMM) path");
  if (m->multi && (family < 20 || family == 0)) Rcpp::stop("random effects in the zero or dispersion model need a jet family code");
  if (family != 6 && m->nzi + m->nd + m->nsp != nx) Rcpp::stop("nx must equal the zero-inflation, dispersion and shape parameters");
  if (m->nzi && m->Xz.rows() != X.rows()) Rcpp::stop("Xz has the wrong number of rows");
  if (m->nd && m->Xd.rows() != X.rows()) Rcpp::stop("Xd has the wrong number of rows");
  if (pweights.isNotNull()) { Rcpp::NumericVector wv(pweights); m->setPw(Eigen::Map<Vec>(wv.begin(), wv.size())); }
  if (trials.isNotNull()) { Rcpp::NumericVector tv(trials); m->setTrials(Eigen::Map<Vec>(tv.begin(), tv.size())); }
  if (offset.isNotNull()) { Rcpp::NumericVector ov(offset); m->setOffset(Eigen::Map<Vec>(ov.begin(), ov.size())); }
  if (!init && family == 0) m->reml = reml;          // cross-products come later (engine_set_lmm_weights)
  else if (family == 0) m->initLMM(reml); else m->initGLMM();
  return Rcpp::XPtr<MM>(m, true);
}
// [[Rcpp::export]]
double engine_dev(SEXP ptr, Rcpp::NumericVector par) { Rcpp::XPtr<MM> m(ptr); return m->dev(par.begin()); }
// [[Rcpp::export]]
Rcpp::NumericVector engine_grad(SEXP ptr, Rcpp::NumericVector par) {
  Rcpp::XPtr<MM> m(ptr); Rcpp::NumericVector g(par.size()); m->grad(par.begin(), g.begin()); return g; }
// [[Rcpp::export]]
int engine_mode(SEXP ptr) { Rcpp::XPtr<MM> m(ptr); return m->mode; }
// [[Rcpp::export]]
void engine_set_lmm_weights(SEXP ptr, const Eigen::Map<Eigen::VectorXd> w, const Eigen::Map<Eigen::VectorXd> z) {
  Rcpp::XPtr<MM> m(ptr); if (w.size() != m->n || z.size() != m->n) Rcpp::stop("weights and response need n entries"); m->setLMMWeights(Vec(w), Vec(z)); }
// [[Rcpp::export]]
void engine_set_fixscale(SEXP ptr, double phi) { Rcpp::XPtr<MM> m(ptr); m->fixScale = phi; m->haveState = false; }
// [[Rcpp::export]]
void engine_set_reml(SEXP ptr, bool reml) { Rcpp::XPtr<MM> m(ptr); m->reml = reml; m->haveState = false; }
// [[Rcpp::export]]
void engine_set_y(SEXP ptr, const Eigen::Map<Eigen::VectorXd> y) { Rcpp::XPtr<MM> m(ptr); m->setY(Vec(y)); }
// [[Rcpp::export]]
Rcpp::List engine_results(SEXP ptr) { Rcpp::XPtr<MM> m(ptr); return m->family == 0 ? m->lmmResults() : m->glmmResults(); }

// [[Rcpp::export]]
Rcpp::List engine_optimize(SEXP ptr, Rcpp::NumericVector par0, Rcpp::NumericVector lower, double factr, double pgtol, int maxit, int lmm_m) {
  Rcpp::XPtr<MM> m(ptr);
  int np = par0.size();
  std::vector<double> x(par0.begin(), par0.end()), lo(np), up(np, 0.0); std::vector<int> nbd(np);
  for (int i = 0; i < np; ++i) { nbd[i] = std::isfinite(lower[i]) ? 1 : 0; lo[i] = std::isfinite(lower[i]) ? lower[i] : 0.0; }
  double fmin = 0; int fail = 0, fncount = 0, grcount = 0; char msg[60];
  long d0 = m->nDev, g0 = m->nGrad;
  lbfgsb(np, lmm_m, x.data(), lo.data(), up.data(), nbd.data(), &fmin, fn_cb, gr_cb, &fail, (void*)m.get(),
         factr, pgtol, &fncount, &grcount, maxit, msg, 0, 10);
  m->haveState = false; m->dev(x.data());
  Rcpp::List res = m->family == 0 ? m->lmmResults() : m->glmmResults();
  res["par"] = Rcpp::NumericVector(x.begin(), x.end());
  res["convergence"] = fail; res["message"] = std::string(msg);
  res["n_dev"] = (double)(m->nDev - d0); res["n_grad"] = (double)(m->nGrad - g0);
  res["q"] = m->q; res["mode"] = m->mode == 2 ? "block" : "sparse";
  return res;
}

// [[Rcpp::export]]
Rcpp::List engine_ai_newton(SEXP ptr, Rcpp::NumericVector par0, Rcpp::NumericVector lower, int maxit, double tol) {
  Rcpp::XPtr<MM> m(ptr);
  if (m->multi || (m->family != 0 && m->nx)) Rcpp::stop("average-information Newton: not for this model");
  return m->aiNewton(Vec(Eigen::Map<Eigen::VectorXd>(par0.begin(), par0.size())), Vec(Eigen::Map<Eigen::VectorXd>(lower.begin(), lower.size())), maxit, tol);
}
// [[Rcpp::export]]
Eigen::MatrixXd engine_ai(SEXP ptr, Rcpp::NumericVector par) {   // at par (the last evaluation is reused when it was at par)
  Rcpp::XPtr<MM> m(ptr);
  if (m->family == 0) { m->lmmDeviance(par.begin()); return m->lmmAI(); }
  if (m->multi || m->nx) Rcpp::stop("average information: not for this model");
  m->glmmDeviance(par.begin()); return m->glmmAI();
}
// [[Rcpp::export]]
Eigen::MatrixXd engine_mode_deriv(SEXP ptr, Rcpp::NumericVector par, const Eigen::Map<Eigen::MatrixXd> J) {   // d b-hat / d psi (GLMM)
  Rcpp::XPtr<MM> m(ptr); if (J.rows() != m->ntheta) Rcpp::stop("J must have ntheta rows");
  if (m->family == 0 || m->multi || m->nx) Rcpp::stop("mode derivatives: not for this model");
  m->glmmDeviance(par.begin()); if (!m->ok) Rcpp::stop("deviance not finite");
  Mat Jm = J; return m->modeDeriv(Jm);
}
// [[Rcpp::export]]
Eigen::MatrixXd engine_ai_map(SEXP ptr, Rcpp::NumericVector par, const Eigen::Map<Eigen::MatrixXd> J) {   // J'AJ for a parameter map
  Rcpp::XPtr<MM> m(ptr); if (J.rows() != m->ntheta) Rcpp::stop("J must have ntheta rows");
  Mat Jm = J;
  if (m->family == 0) { m->lmmDeviance(par.begin()); return m->lmmAI(&Jm); }
  if (m->multi || m->nx) Rcpp::stop("average information: not for this model");
  m->glmmDeviance(par.begin()); return m->glmmAI(&Jm);
}

// ---------------- primitives for inference (state: last deviance evaluation) ----------------
// [[Rcpp::export]]
Rcpp::List engine_grad_parts(SEXP ptr, Rcpp::NumericVector theta) {
  Rcpp::XPtr<MM> m(ptr); if (m->family != 0) Rcpp::stop("LMM only");
  Rcpp::NumericVector g(theta.size()); m->haveState = false; m->grad(theta.begin(), g.begin());
  return Rcpp::List::create(Rcpp::Named("trace") = m->gT, Rcpp::Named("dr2") = m->gR, Rcpp::Named("rx") = m->gX,
    Rcpp::Named("pwrss") = m->r2, Rcpp::Named("ldL2") = m->ldL2, Rcpp::Named("ldRX2") = m->ldRX2, Rcpp::Named("grad") = g);
}
// [[Rcpp::export]]
Rcpp::List engine_vcov_jac(SEXP ptr, Rcpp::NumericVector theta) {
  Rcpp::XPtr<MM> m(ptr); if (m->family != 0) Rcpp::stop("LMM only");
  Mat C; std::vector<Mat> dC; m->vcovJac(theta.begin(), C, dC);
  Rcpp::NumericVector arr(Rcpp::no_init((size_t)m->p * m->p * dC.size()));
  for (size_t c = 0; c < dC.size(); ++c) std::copy(dC[c].data(), dC[c].data() + m->p * m->p, arr.begin() + c * m->p * m->p);
  arr.attr("dim") = Rcpp::IntegerVector::create(m->p, m->p, (int)dC.size());
  return Rcpp::List::create(Rcpp::Named("C") = C, Rcpp::Named("dC") = arr);
}
// [[Rcpp::export]]
Eigen::MatrixXd engine_Zt(SEXP ptr, const Eigen::Map<Eigen::MatrixXd> E) { Rcpp::XPtr<MM> m(ptr); return m->Zt(Mat(E)); }
// [[Rcpp::export]]
Eigen::MatrixXd engine_Z(SEXP ptr, const Eigen::Map<Eigen::MatrixXd> B) {
  Rcpp::XPtr<MM> m(ptr); Mat out(m->n, B.cols()); for (int j = 0; j < B.cols(); ++j) out.col(j) = m->Zmul(Vec(B.col(j))); return out; }
// [[Rcpp::export]]
Eigen::MatrixXd engine_lambda(SEXP ptr, const Eigen::Map<Eigen::MatrixXd> B, bool transpose) { Rcpp::XPtr<MM> m(ptr); return m->lambdaMul(Mat(B), transpose); }
// [[Rcpp::export]]
Eigen::MatrixXd engine_solveM(SEXP ptr, const Eigen::Map<Eigen::MatrixXd> B) { Rcpp::XPtr<MM> m(ptr); return m->solveM(Mat(B)); }
// [[Rcpp::export]]
Eigen::MatrixXd engine_woodbury(SEXP ptr, const Eigen::Map<Eigen::MatrixXd> E) {   // (I - Z Lambda M^{-1} Lambda' Z') E
  Rcpp::XPtr<MM> m(ptr); Mat Em(E);
  Mat B = m->solveM(m->lambdaMul(m->Zt(Em), true)); Mat LB = m->lambdaMul(B, false);
  for (int j = 0; j < Em.cols(); ++j) Em.col(j) -= m->Zmul(Vec(LB.col(j)));
  return Em;
}
// [[Rcpp::export]]
Eigen::MatrixXd engine_ZtZ_dense(SEXP ptr) {
  Rcpp::XPtr<MM> m(ptr); Mat K = Mat::Zero(m->q, m->q);
  for (int t = 0; t < m->nT; ++t) { int kt = m->k[t];
    for (int l = 0; l < m->L[t]; ++l) { int r0 = m->off[t] + l * kt; K.block(r0, r0, kt, kt) = Eigen::Map<const Mat>(&m->D[t][(size_t)l * kt * kt], kt, kt); } }
  for (auto& cr : m->cross) { int k1 = m->k[cr.t1], k2 = m->k[cr.t2];
    for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = m->off[cr.t1] + cr.l1[bi] * k1, c0 = m->off[cr.t2] + cr.l2[bi] * k2;
      Eigen::Map<const Mat> Zb(&cr.z[bi * k1 * k2], k1, k2); K.block(r0, c0, k1, k2) = Zb; K.block(c0, r0, k2, k1) = Zb.transpose(); } }
  return K;
}
// Kenward-Roger pieces in the q-dimensional random-effects space (Woodbury), with V = s2 (I + Z Lambda Lambda' Z').
// Heavy steps are LAPACK/BLAS level 3: chol(M), L^{-1}S, K - Y'Y (syrk), M^{-1}S, M^{-1}; about 4 q^3 flops.
// dterms: list of list(t = term (1-based), dS = k x k derivative of the term's covariance block).
// [[Rcpp::export]]
Rcpp::List engine_kr(SEXP ptr, Rcpp::NumericVector theta, double s2, Rcpp::List dterms) {
  Rcpp::XPtr<MM> mp(ptr); MM& m = *mp; if (m.family != 0) Rcpp::stop("LMM only");
  m.haveState = false; m.lmmDeviance(theta.begin()); if (!m.ok) Rcpp::stop("factorization failed");
  const int q = m.q, p = m.p, n = m.n; int info = 0; const double one = 1.0, mone = -1.0;
  // K = Z'Z (dense), S = Lambda'K, M = S Lambda + I
  Mat K = Mat::Zero(q, q);
  for (int t = 0; t < m.nT; ++t) { int kt = m.k[t];
    for (int l = 0; l < m.L[t]; ++l) { int r0 = m.off[t] + l * kt; K.block(r0, r0, kt, kt) = Eigen::Map<const Mat>(&m.D[t][(size_t)l * kt * kt], kt, kt); } }
  for (auto& cr : m.cross) { int k1 = m.k[cr.t1], k2 = m.k[cr.t2];
    for (size_t bi = 0; bi < cr.l1.size(); ++bi) { int r0 = m.off[cr.t1] + cr.l1[bi] * k1, c0 = m.off[cr.t2] + cr.l2[bi] * k2;
      Eigen::Map<const Mat> Zb(&cr.z[bi * k1 * k2], k1, k2); K.block(r0, c0, k1, k2) = Zb; K.block(c0, r0, k2, k1) = Zb.transpose(); } }
  Mat S = m.lambdaMul(K, true);                                   // Lambda' K
  Mat Lm = m.lambdaMul(Mat(S.transpose()), true).transpose();     // (Lambda'(Lambda'K)')' = Lambda'K Lambda
  Lm.diagonal().array() += 1.0;
  info = omnila::potrf(Lm); if (info) Rcpp::stop("KR: Cholesky of M failed");
  Mat ZX = m.ZtW.leftCols(p), XX = m.WtW.topLeftCorner(p, p);
  Mat Tm = m.lambdaMul(ZX, true);                                 // Lambda'Z'X
  // Y = L^{-1} S (in place in S), A*s2 = K - Y'Y (in place in K)
  omnila::trsm(Lm, false, S);
  omnila::syrk(true, q, q, mone, S.data(), q, one, K.data(), q);
  K.triangularView<Eigen::StrictlyUpper>() = K.transpose();
  Mat& A = K; A /= s2;                                            // Z'V^{-1}Z
  // v1 = L^{-1}Tm, u1 = M^{-1}Tm, u2 = M^{-1}u1
  Mat v1 = Tm; omnila::trsm(Lm, false, v1);
  Mat u1 = v1; omnila::trsm(Lm, true, u1);
  Mat u2 = u1; omnila::potrs(Lm, u2);
  Mat SMiT = S.transpose() * v1;                                  // S'M^{-1}Tm = Y'v1
  Mat B = (ZX - SMiT) / s2;                                       // Z'V^{-1}X
  // W2 = M^{-1}S = L^{-T}Y: diagonal unit blocks of S'M^{-2}S, and S'M^{-2}Tm
  Mat W2 = S; omnila::trsm(Lm, true, W2);
  Mat Dm = (ZX - SMiT - W2.transpose() * u1) / (s2 * s2);         // Z'V^{-2}X
  std::vector<Mat> Fdiag(m.nT);                                   // per term: k x (k L) unit blocks of Z'V^{-2}Z
  for (int t = 0; t < m.nT; ++t) { int kt = m.k[t]; Fdiag[t].resize(kt, (size_t)kt * m.L[t]);
    for (int l = 0; l < m.L[t]; ++l) { int r0 = m.off[t] + l * kt;
      Fdiag[t].middleCols((size_t)l * kt, kt) = (s2 * A.block(r0, r0, kt, kt) - W2.middleCols(r0, kt).transpose() * W2.middleCols(r0, kt)) / (s2 * s2); } }
  { Mat().swap(W2); Mat().swap(S); }
  Mat Cm = (XX - Tm.transpose() * u1) / s2;
  Mat XV2X = (XX - Tm.transpose() * u1 - u1.transpose() * u1) / (s2 * s2);
  Mat XV3X = (XX - Tm.transpose() * u1 - u1.transpose() * u1 - u1.transpose() * u2) / (s2 * s2 * s2);
  // tr(V^{-2}) = (n - q + ||M^{-1}||_F^2) / s2^2
  double fro;
  { Mat Mi = Lm; info = omnila::potri(Mi);
    Mi.triangularView<Eigen::StrictlyUpper>() = Mi.transpose(); fro = Mi.squaredNorm(); }
  double trV2 = (n - q + fro) / (s2 * s2);
  Mat Phi = Cm.inverse();
  // derivative terms
  const int nd = dterms.size(), ng = nd + 1;
  std::vector<int> tr_(nd); std::vector<Mat> dS(nd), EB(nd);
  for (int r = 0; r < nd; ++r) { Rcpp::List d = dterms[r]; tr_[r] = Rcpp::as<int>(d["t"]) - 1;
    Rcpp::NumericMatrix dm = d["dS"]; dS[r] = Eigen::Map<Mat>(dm.begin(), dm.nrow(), dm.ncol()); }
  auto rowsOf = [&](int t) { return std::make_pair(m.off[t], m.k[t] * m.L[t]); };
  auto applyDS = [&](int r, const Mat& Bt) { int t = tr_[r], kt = m.k[t]; Mat out(Bt.rows(), Bt.cols());
    for (int l = 0; l < m.L[t]; ++l) out.middleRows(l * kt, kt).noalias() = dS[r] * Bt.middleRows(l * kt, kt); return out; };
  std::vector<Mat> P(ng);
  for (int r = 0; r < nd; ++r) { auto rr = rowsOf(tr_[r]); Mat Bt = B.middleRows(rr.first, rr.second);
    EB[r] = applyDS(r, Bt); P[r] = -Bt.transpose() * EB[r]; }
  P[nd] = -XV2X;
  std::vector<Mat> Qs((size_t)ng * ng); Mat Kt = Mat::Zero(ng, ng);
  for (int r = 0; r < ng; ++r) for (int s_ = r; s_ < ng; ++s_) {
    Mat Qrs; double kv;
    if (r < nd && s_ < nd) {
      auto rr = rowsOf(tr_[r]), ss = rowsOf(tr_[s_]);
      Mat Ars = A.block(rr.first, ss.first, rr.second, ss.second);
      Qrs = EB[r].transpose() * (Ars * EB[s_]);
      Mat X1 = applyDS(r, Ars), X2 = applyDS(s_, Mat(Ars.transpose()));
      kv = (X1.array() * X2.transpose().array()).sum();
    } else if (r < nd) {
      auto rr = rowsOf(tr_[r]); int t = tr_[r], kt = m.k[t];
      Qrs = EB[r].transpose() * Dm.middleRows(rr.first, rr.second);
      kv = 0; for (int l = 0; l < m.L[t]; ++l) kv += (dS[r] * Fdiag[t].middleCols((size_t)l * kt, kt)).trace();
    } else { Qrs = XV3X; kv = trV2; }
    Qs[(size_t)r * ng + s_] = Qrs; Kt(r, s_) = Kt(s_, r) = kv;
  }
  Mat IE2(ng, ng);
  for (int i = 0; i < ng; ++i) for (int j = i; j < ng; ++j) {
    const Mat& Qij = Qs[(size_t)i * ng + j];
    IE2(i, j) = IE2(j, i) = Kt(i, j) - 2 * (Phi.array() * Qij.array()).sum() + ((Phi * P[i]).array() * (P[j] * Phi).array()).sum(); }
  Eigen::SelfAdjointEigenSolver<Mat> es(IE2);
  Mat W;
  if (es.eigenvalues().cwiseAbs().minCoeff() > 1e-10) W = 2 * IE2.inverse();
  else { Eigen::JacobiSVD<Mat> sv(IE2, Eigen::ComputeFullU | Eigen::ComputeFullV); Vec d = sv.singularValues();
    double tol = std::sqrt(std::numeric_limits<double>::epsilon()) * d[0]; Vec di = d; for (int i = 0; i < d.size(); ++i) di[i] = d[i] > tol ? 1.0 / d[i] : 0.0;
    W = 2 * sv.matrixV() * di.asDiagonal() * sv.matrixU().transpose(); }
  Mat U = Mat::Zero(p, p);
  for (int i = 0; i < ng; ++i) for (int j = i; j < ng; ++j) {
    Mat term = W(i, j) * (Qs[(size_t)i * ng + j] - P[i] * Phi * P[j]);
    U += (i == j) ? term : Mat(term + term.transpose()); }
  Mat PhiA = Phi + 2 * Phi * U * Phi;
  Rcpp::NumericVector Parr(Rcpp::no_init((size_t)p * p * ng));
  for (int i = 0; i < ng; ++i) std::copy(P[i].data(), P[i].data() + p * p, Parr.begin() + (size_t)i * p * p);
  Parr.attr("dim") = Rcpp::IntegerVector::create(p, p, ng);
  return Rcpp::List::create(Rcpp::Named("Phi") = Phi, Rcpp::Named("PhiA") = PhiA, Rcpp::Named("P") = Parr, Rcpp::Named("W") = W);
}
// [[Rcpp::export]]
void engine_set_index(SEXP ptr, int term, Rcpp::IntegerVector idx, Rcpp::NumericMatrix Xu) {   // discretized one-level term (1-based term, 1-based idx)
  Rcpp::XPtr<MM> m(ptr); std::vector<int> ix(idx.size()); for (int i = 0; i < idx.size(); ++i) ix[i] = idx[i] - 1;
  m->setIndex(term - 1, ix, Eigen::Map<Mat>(Xu.begin(), Xu.nrow(), Xu.ncol()));
}
// [[Rcpp::export]]
Rcpp::NumericMatrix engine_multi_w(SEXP ptr, Rcpp::NumericVector par) {   // per-observation P x P weights (n x P^2), multi-predictor GLMM
  Rcpp::XPtr<MM> m(ptr); if (!m->multi) Rcpp::stop("not a multi-predictor model");
  m->haveState = false; m->dev(par.begin()); m->derivsMulti<2>(m->eta, m->zeta, m->ldisp);
  const int PP = m->P * m->P; Rcpp::NumericMatrix out(m->n, PP);
  for (int i = 0; i < m->n; ++i) for (int j = 0; j < PP; ++j) out(i, j) = m->mW[(size_t)i * PP + j];
  return out;
}
// [[Rcpp::export]]
Rcpp::List engine_glmm_parts(SEXP ptr, Rcpp::NumericVector par) {
  Rcpp::XPtr<MM> m(ptr); if (m->family == 0) Rcpp::stop("GLMM only");
  Rcpp::NumericVector g(par.size()); m->grad(par.begin(), g.begin());
  return Rcpp::List::create(Rcpp::Named("score") = m->d1, Rcpp::Named("e") = m->lastE, Rcpp::Named("h") = m->lastH,
    Rcpp::Named("w") = m->w, Rcpp::Named("mu") = m->mu, Rcpp::Named("eta") = m->eta, Rcpp::Named("u") = m->u, Rcpp::Named("grad") = g);
}

// ---------------- misc helpers ----------------
// [[Rcpp::export]]
Rcpp::List engine_nore_newton(SEXP ptr, const Eigen::Map<Eigen::VectorXd> par0, int maxit, double tol) {
  Rcpp::XPtr<MM> m(ptr);
  if (m->multi) Rcpp::stop("engine_nore_newton: models without random effects only");
  return m->noreNewton(Vec(par0), maxit, tol);
}

// [[Rcpp::export]]
bool engine_ptr_ok(SEXP ptr) { return TYPEOF(ptr) == EXTPTRSXP && R_ExternalPtrAddr(ptr) != nullptr; }
// [[Rcpp::export]]
Eigen::MatrixXd engine_family_derivs(SEXP ptr, const Eigen::Map<Eigen::VectorXd> eta) {   // ll, d1, d2, d3 per observation at eta
  Rcpp::XPtr<MM> m(ptr); Mat out(m->n, 4);
  for (int i = 0; i < m->n; ++i) { double ll, g1, g2, g3; m->obs(i, eta[i], ll, g1, g2, g3); out(i, 0) = ll; out(i, 1) = g1; out(i, 2) = g2; out(i, 3) = g3; }
  return out;
}
// [[Rcpp::export]]
double engine_llconst(SEXP ptr) { Rcpp::XPtr<MM> m(ptr); return m->llConst; }
// [[Rcpp::export]]
void engine_set_extra(SEXP ptr, Rcpp::NumericVector x) { Rcpp::XPtr<MM> m(ptr); m->setExtra(x.begin()); }
// [[Rcpp::export]]
void engine_set_data(SEXP ptr, const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, Rcpp::List Xt) {
  Rcpp::XPtr<MM> m(ptr);
  m->X = X; m->y = y;
  for (int t = 0; t < m->nT; ++t) { Rcpp::NumericMatrix xm = Xt[t]; m->Xt[t] = Eigen::Map<Mat>(xm.begin(), xm.nrow(), xm.ncol()); }
  if (!m->hasIdx.empty()) std::fill(m->hasIdx.begin(), m->hasIdx.end(), 0);   // index storage would keep the old rows
  m->designCaches();
  m->haveState = false;
  if (m->family == 0) m->initLMM(m->reml);
}

// [[Rcpp::export]]
double engine_agq_dev_c(SEXP ptr, Rcpp::NumericVector par, const Eigen::Map<Eigen::VectorXd> z, const Eigen::Map<Eigen::VectorXd> w) {
  Rcpp::XPtr<MM> m(ptr);
  if (m->family == 0 || m->nT != 1 || m->k[0] != 1) Rcpp::stop("AGQ needs a GLMM with one scalar random-effects term");
  m->haveState = false;
  return m->agqDeviance(par.begin(), Vec(z), Vec(w));
}
// [[Rcpp::export]]
double engine_agq_dev_nested(SEXP ptr, Rcpp::NumericVector par, Rcpp::List lvTerms, Rcpp::List Zn, Rcpp::List wk) {
  Rcpp::XPtr<MM> m(ptr);
  if (m->family == 0) Rcpp::stop("AGQ is for non-gaussian models");
  const int D = lvTerms.size(); std::vector<std::vector<int>> lt(D); std::vector<Mat> Z(D); std::vector<Vec> W(D);
  for (int l = 0; l < D; ++l) { Rcpp::IntegerVector v = lvTerms[l]; lt[l].assign(v.begin(), v.end());
    Z[l] = Rcpp::as<Mat>(Zn[l]); W[l] = Rcpp::as<Vec>(wk[l]); }
  m->haveState = false;
  return m->agqDevianceNested(par.begin(), lt, Z, W);
}
// [[Rcpp::export]]
Eigen::VectorXd engine_weights(SEXP ptr) { Rcpp::XPtr<MM> m(ptr); return m->w; }   // PIRLS weights at the last mode
// [[Rcpp::export]]
double engine_agq_dev_gen(SEXP ptr, Rcpp::NumericVector par, const Eigen::Map<Eigen::MatrixXd> Zn, const Eigen::Map<Eigen::VectorXd> wk) {
  Rcpp::XPtr<MM> m(ptr);
  if (m->family == 0) Rcpp::stop("AGQ is for non-gaussian models");
  for (int t = 1; t < m->nT; ++t) { if (m->L[t] != m->L[0]) Rcpp::stop("AGQ needs every random-effects term on one grouping factor");
    for (int i = 0; i < m->n; ++i) if (m->codes[t][i] != m->codes[0][i]) Rcpp::stop("AGQ needs every random-effects term on one grouping factor"); }
  m->haveState = false;
  return m->agqDevianceGen(par.begin(), Mat(Zn), Vec(wk));
}
// [[Rcpp::export]]
Rcpp::List engine_minv_blocks(SEXP ptr, Rcpp::NumericVector par) {   // diagonal blocks of M^{-1} per term (L x k x k), at par
  Rcpp::XPtr<MM> m(ptr); m->haveState = false; m->dev(par.begin());
  if (!m->ok) Rcpp::stop("deviance not finite at par");
  m->computeMinv();
  Rcpp::List out(m->nT);
  for (int t = 0; t < m->nT; ++t) { Rcpp::NumericVector v(m->MinvD[t].begin(), m->MinvD[t].end());
    v.attr("dim") = Rcpp::IntegerVector::create(m->k[t], m->k[t], m->L[t]); out[t] = v; }
  return out;
}
#include <chrono>
// [[Rcpp::export]]
Rcpp::NumericVector engine_time_parts(SEXP ptr, Rcpp::NumericVector theta, int reps) {   // developer timing of LMM stages (seconds per rep)
  Rcpp::XPtr<MM> m(ptr); using clk = std::chrono::steady_clock;
  auto sec = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
  double tf = 0, th = 0, tm = 0, tq = 0, tr = 0, tc = 0;
  for (int r = 0; r < reps; ++r) {
    auto t0 = clk::now(); m->setTheta(theta.begin()); m->factorize(); auto t1 = clk::now();
    m->bW = m->lambdaMul(m->ZtW, true); Mat Y = m->halfSolve(m->bW); Mat SW = m->WtW; SW.noalias() -= Y.transpose() * Y; m->finishLMM(SW); auto t2 = clk::now();
    m->computeMinv(); auto t3 = clk::now();
    auto Q = m->traceQ(); auto t4 = clk::now();
    Vec beta = m->betaLMM(); Vec uu = m->solveM(Mat(m->bW.col(m->p) - m->bW.leftCols(m->p) * beta));
    Vec ZtE = m->ZtW.col(m->p) - m->ZtW.leftCols(m->p) * beta - m->ztzMul(m->lambdaMul(uu, false));
    Vec g = Vec::Zero(m->ntheta); m->thetaQ(Q, 2.0, g.data()); m->thetaContract(ZtE, uu, -2.0, g.data()); auto t5 = clk::now();
    Mat Am = m->solveM(Mat(m->bW.leftCols(m->p))); Mat Bm = m->ZtW.leftCols(m->p) - m->ztzMul(m->lambdaMul(Am, false));
    for (int j = 0; j < m->p; ++j) m->thetaContract(Vec(Bm.col(j)), Vec(Am.col(j)), -2.0, g.data()); auto t6 = clk::now();
    tf += sec(t0, t1); th += sec(t1, t2); tm += sec(t2, t3); tq += sec(t3, t4); tc += sec(t4, t5); tr += sec(t5, t6);
  }
  return Rcpp::NumericVector::create(Rcpp::_["factorize"] = tf / reps, Rcpp::_["halfsolve"] = th / reps, Rcpp::_["minv"] = tm / reps,
    Rcpp::_["traceQ"] = tq / reps, Rcpp::_["contract"] = tc / reps, Rcpp::_["reml"] = tr / reps);
}

// =============================================================================================
// Bayesian fits: the same likelihood as the engine, sampled by the No-U-Turn sampler (multinomial
// NUTS with Stan's windowed adaptation of a diagonal metric and dual-averaging step size).
//
// Unconstrained parameters x:
//   beta (p) | [gaussian] log sigma | per random-effects term: log SDs (us: k, diag: k, homdiag: 1) and,
//   for us terms, k(k-1)/2 canonical partial correlations (tanh, then the Cholesky-factor construction
//   of Lewandowski, Kurowicka and Joe) | [other families] the standardized random effects v (q) and
//   the engine's extra parameters (dispersion / zero-inflation coefficients, ordinal thresholds).
// Gaussian models integrate the random effects out analytically: the target is
//   log N(y | X beta, sigma^2 (I + Z Lambda Lambda' Z')) = -1/2 [n log sigma^2 + log|M| + w'SW w / sigma^2],
// w = (-beta, 1), SW = [X y]'V^{-1}[X y] (unscaled), with the analytic gradient of the engine's REML
// machinery (log|M| through the selected inverse, w'SW w through one solve). Other families sample
// (beta, v, covariance parameters, extras) jointly with u = Lambda v (non-centred).
// =============================================================================================
namespace bayesns {

struct Dual { double v, d; };
inline Dual operator+(Dual a, Dual b) { return {a.v + b.v, a.d + b.d}; }
inline Dual operator-(Dual a, Dual b) { return {a.v - b.v, a.d - b.d}; }
inline Dual operator*(Dual a, Dual b) { return {a.v * b.v, a.d * b.v + a.v * b.d}; }
inline Dual operator*(double a, Dual b) { return {a * b.v, a * b.d}; }
inline Dual dsqrt(Dual a) { double s = std::sqrt(a.v); return {s, a.d / (2.0 * s)}; }
inline Dual dtanh(Dual a) { double t = std::tanh(a.v); return {t, a.d * (1.0 - t * t)}; }
inline Dual dlog1m(Dual a) { return {std::log1p(-a.v), -a.d / (1.0 - a.v)}; }
inline Dual dlog(Dual a) { return {std::log(a.v), a.d / a.v}; }
inline Dual dexp(Dual a) { double e = std::exp(a.v); return {e, a.d * e}; }

// canonical partial correlations (unconstrained y) -> Cholesky factor L of a correlation matrix (row-major k x k),
// plus log Jacobian and the LKJ(eta) log density of L
inline void cpcToL(int k, const std::vector<Dual>& y, double eta, std::vector<Dual>& L, Dual& lp) {
  L.assign((size_t)k * k, Dual{0, 0}); lp = Dual{0, 0};
  std::vector<Dual> z(y.size());
  for (size_t j = 0; j < y.size(); ++j) { z[j] = dtanh(y[j]); lp = lp + dlog1m(z[j] * z[j]); }
  L[0] = Dual{1, 0}; size_t c = 0;
  for (int i = 1; i < k; ++i) {
    L[(size_t)i * k] = z[c++]; Dual ss = L[(size_t)i * k] * L[(size_t)i * k];
    for (int j = 1; j < i; ++j) {
      lp = lp + 0.5 * dlog1m(ss);
      L[(size_t)i * k + j] = z[c++] * dsqrt(Dual{1, 0} - ss);
      ss = ss + L[(size_t)i * k + j] * L[(size_t)i * k + j];
    }
    L[(size_t)i * k + i] = dsqrt(Dual{1, 0} - ss);
  }
  for (int i = 1; i < k; ++i) lp = lp + (double)(k - (i + 1) + 2.0 * eta - 2.0) * dlog(L[(size_t)i * k + i]);
}

// prior log density (up to a constant) and derivative at x; type: 0 flat, 1 normal(a = mean, b = sd),
// 2 student_t(c = df, a = location, b = scale), 3 cauchy(a, b), 4 half-normal(b), 5 half-t(c, b), 6 half-Cauchy(b),
// 7 exponential(a = rate). Half-distributions are for positive quantities (SDs).
inline double priorLp(int type, double a, double b, double c, double x, double& d) {
  switch (type) {
    case 0: d = 0; return 0;
    case 1: { double z = (x - a) / b; d = -z / b; return -0.5 * z * z; }
    case 2: { double z = (x - a) / b; d = -(c + 1.0) * z / (b * (c + z * z)); return -0.5 * (c + 1.0) * std::log1p(z * z / c); }
    case 3: { double z = (x - a) / b; d = -2.0 * z / (b * (1.0 + z * z)); return -std::log1p(z * z); }
    case 4: { double z = x / b; d = -z / b; return -0.5 * z * z; }
    case 5: { double z = x / b; d = -(c + 1.0) * z / (b * (c + z * z)); return -0.5 * (c + 1.0) * std::log1p(z * z / c); }
    case 6: { double z = x / b; d = -2.0 * z / (b * (1.0 + z * z)); return -std::log1p(z * z); }
    case 7: d = -a; return -a * x;
  }
  d = 0; return 0;
}

struct PriorSpec { int type; double a, b, c; };

struct Layout {
  int p = 0, nT = 0, q = 0, nx = 0; bool gauss = false, collapsed = false;
  Vec P0, m0;                               // collapsed gaussian: prior precision (0 = flat) and mean of beta
  std::vector<int> kind, k;                 // kind: 0 us, 1 diag, 2 homdiag, 3 any other structure (R callback)
  // kind 3: the structure's own parameters psi; per parameter a transform code (0 none, 1 SD = exp(x), 2 lower + exp(x),
  // 3 bounded logistic, 4 log-SD = x with the SD prior on exp(x), 5 held fixed at lo), bounds, its position in the term's
  // block of x (-1 when fixed); gstart[t] = first parameter of term t in these vectors, gnp[t] their number
  std::vector<int> tcode, xpos, gstart, gnp; std::vector<double> glo, ghi; SEXP cb = R_NilValue;
  // kind 4: smooth with several penalties (te(), ti()): precision sum_l exp(-2 psi_l) P_l, P per term (reversed order)
  std::vector<std::vector<Mat>> pen;
  std::vector<int> off;                     // start of each term's block in x
  int offSigma = -1, offV = -1, offX = -1, dim = 0;
  std::vector<PriorSpec> pb, psd, px; PriorSpec psig; std::vector<double> lkj;
};

class Model {
public:
  MM& m; Layout lay;
  Model(MM& m_, const Layout& l) : m(m_), lay(l) {}

  // x -> engine theta (and the log prior + log Jacobian of the covariance part with its x-gradient)
  void covToTheta(const Vec& x, double sigma, Vec& theta, double& lp, Vec& glp, std::vector<Mat>& dth) {
    theta = Vec::Zero(m.ntheta); lp = 0;
    dth.assign(lay.nT, Mat());
    for (int t = 0; t < lay.nT; ++t) {
      int kt = lay.k[t], o = lay.off[t], kd = lay.kind[t];
      if (kd == 3) { genericTheta(t, x, sigma, theta, lp, glp, dth); continue; }
      if (kd == 4) { penaltyTheta(t, x, sigma, theta, lp, glp, dth); continue; }
      int nsd = kd == 2 ? 1 : kt, ncp = kd == 0 ? kt * (kt - 1) / 2 : 0, np = nsd + ncp;
      Mat D(m.k[t] * (m.k[t] + 1) / 2, np); D.setZero();
      for (int s = -1; s < np; ++s) {         // s = -1: values; s >= 0: derivative direction
        std::vector<Dual> ls(nsd), yc(ncp);
        for (int a = 0; a < nsd; ++a) ls[a] = Dual{x[o + a], s == a ? 1.0 : 0.0};
        for (int a = 0; a < ncp; ++a) yc[a] = Dual{x[o + nsd + a], s == nsd + a ? 1.0 : 0.0};
        std::vector<Dual> L; Dual lpc{0, 0};
        if (kd == 0) cpcToL(kt, yc, lay.lkj[t], L, lpc);
        else { L.assign((size_t)kt * kt, Dual{0, 0}); for (int a = 0; a < kt; ++a) L[(size_t)a * kt + a] = Dual{1, 0}; }
        // SD priors on the absolute scale, with the log-SD Jacobian
        Dual lps{0, 0};
        for (int a = 0; a < nsd; ++a) { Dual sd = dexp(ls[a]); double dd; const PriorSpec& ps = lay.psd[t];
          double v = priorLp(ps.type, ps.a, ps.b, ps.c, sd.v, dd); lps = lps + Dual{v + ls[a].v, (dd * sd.v + 1.0) * ls[a].d}; }
        int c = 0;
        for (int j = 0; j < kt; ++j) for (int i = j; i < kt; ++i, ++c) {
          Dual sdi = dexp(kd == 2 ? ls[0] : ls[i]);
          Dual val = sdi * L[(size_t)i * kt + j];
          if (s < 0) theta[m.thOff[t] + c] = val.v / sigma; else D(c, s) = val.d / sigma;
        }
        if (s < 0) lp += lpc.v + lps.v; else glp[o + s] += lpc.d + lps.d;
      }
      dth[t] = D;
    }
  }

  // any other covariance structure: psi from x by per-parameter transforms (log Jacobians and SD priors added), then the
  // structure's T(psi) and d vech(T) / d psi from the R callback
  void genericTheta(int t, const Vec& x, double sigma, Vec& theta, double& lp, Vec& glp, std::vector<Mat>& dth) {
    const int g0 = lay.gstart[t], np = lay.gnp[t], o = lay.off[t];
    Rcpp::NumericVector psi(np); std::vector<double> dpsi(np, 0.0);
    const PriorSpec& ps = lay.psd[t]; int nfree = 0;
    for (int a = 0; a < np; ++a) {
      const int code = lay.tcode[g0 + a], xp = lay.xpos[g0 + a]; const double lo = lay.glo[g0 + a], hi = lay.ghi[g0 + a];
      if (code == 5 || xp < 0) { psi[a] = lo; continue; }
      ++nfree; const double xa = x[o + xp]; double dd;
      switch (code) {
        case 1: { double e = std::exp(xa); psi[a] = e; dpsi[a] = e; double v = priorLp(ps.type, ps.a, ps.b, ps.c, e, dd); lp += v + xa; glp[o + xp] += dd * e + 1.0; break; }
        case 4: { double e = std::exp(xa); psi[a] = xa; dpsi[a] = 1.0; double v = priorLp(ps.type, ps.a, ps.b, ps.c, e, dd); lp += v + xa; glp[o + xp] += dd * e + 1.0; break; }
        case 2: { double e = std::exp(xa); psi[a] = lo + e; dpsi[a] = e; lp += xa; glp[o + xp] += 1.0; break; }
        case 3: { double sg = 1.0 / (1.0 + std::exp(-xa)); psi[a] = lo + (hi - lo) * sg; dpsi[a] = (hi - lo) * sg * (1 - sg);
                  lp += std::log(hi - lo) + std::log(sg) + std::log1p(-sg); glp[o + xp] += 1.0 - 2.0 * sg; break; }
        default: psi[a] = xa; dpsi[a] = 1.0;
      }
    }
    Rcpp::Function f(lay.cb);
    PutRNGstate();                                   // the callback may enter compiled code that syncs the RNG state
    Rcpp::List r = f(t + 1, psi);
    GetRNGstate();
    Rcpp::NumericVector th = r["theta"]; Rcpp::NumericMatrix J = r["jac"];
    const int nt = m.k[t] * (m.k[t] + 1) / 2;
    Mat D = Mat::Zero(nt, nfree);
    for (int c = 0; c < nt; ++c) {
      theta[m.thOff[t] + c] = th[c] / sigma;
      for (int a = 0; a < np; ++a) { const int xp = lay.xpos[g0 + a]; if (xp >= 0 && lay.tcode[g0 + a] != 5) D(c, xp) = J(c, a) * dpsi[a] / sigma; }
    }
    dth[t] = D;
  }

  // te()/ti() smooth: T T' = Q^{-1}, T lower triangular from the Cholesky factor of Q in reversed order, and
  // d T / d psi_l from dQ = -2 exp(-2 psi_l) P_l (as the R structure's Tfun / Dfun); x = psi = log SD, SD prior on exp(psi)
  void penaltyTheta(int t, const Vec& x, double sigma, Vec& theta, double& lp, Vec& glp, std::vector<Mat>& dth) {
    const std::vector<Mat>& P = lay.pen[t]; const int mpen = P.size(), kq = P[0].rows(), o = lay.off[t];
    const PriorSpec& ps = lay.psd[t];
    Mat Q = Mat::Zero(kq, kq); std::vector<double> e2(mpen);
    for (int l = 0; l < mpen; ++l) { e2[l] = std::exp(-2.0 * x[o + l]); Q += e2[l] * P[l];
      double dd, sd = std::exp(x[o + l]); double v = priorLp(ps.type, ps.a, ps.b, ps.c, sd, dd); lp += v + x[o + l]; glp[o + l] += dd * sd + 1.0; }
    Eigen::LLT<Mat> ch(Q);
    if (ch.info() != Eigen::Success) { Q.diagonal().array() += 1e-12 * Q.diagonal().maxCoeff(); ch.compute(Q); }
    Mat cq = ch.matrixU(); Mat Ri = cq.triangularView<Eigen::Upper>().solve(Mat::Identity(kq, kq));
    auto rev = [&](const Mat& A) { Mat B(kq, kq); for (int i = 0; i < kq; ++i) for (int j = 0; j < kq; ++j) B(i, j) = A(kq - 1 - i, kq - 1 - j); return B; };
    Mat T = rev(Ri);
    const int nt = kq * (kq + 1) / 2;
    Mat D(nt, mpen);
    for (int l = 0; l < mpen; ++l) {
      Mat dQ = -2.0 * e2[l] * P[l];
      Mat A = Ri.transpose() * dQ * Ri; Mat Ph = A.triangularView<Eigen::Upper>(); Ph.diagonal() = A.diagonal() / 2;
      Mat dRi = -Ri * (Ph * cq) * Ri; Mat dT = rev(dRi);
      int c = 0; for (int j = 0; j < kq; ++j) for (int i = j; i < kq; ++i, ++c) D(c, l) = dT(i, j) / sigma;
    }
    int c = 0; for (int j = 0; j < kq; ++j) for (int i = j; i < kq; ++i, ++c) theta[m.thOff[t] + c] = T(i, j) / sigma;
    dth[t] = D;
  }

  // log posterior and gradient
  double logp(const Vec& x, Vec& g) {
    g = Vec::Zero(lay.dim);
    const int p = lay.p;
    double lp = 0;
    if (!lay.collapsed) for (int j = 0; j < p; ++j) { double d; lp += priorLp(lay.pb[j].type, lay.pb[j].a, lay.pb[j].b, lay.pb[j].c, x[j], d); g[j] += d; }
    double sigma = 1.0;
    if (lay.gauss) { double ls = x[lay.offSigma]; sigma = std::exp(ls); double d;
      lp += priorLp(lay.psig.type, lay.psig.a, lay.psig.b, lay.psig.c, sigma, d) + ls; g[lay.offSigma] += d * sigma + 1.0; }
    Vec theta; double lpc; std::vector<Mat> dth;
    if (lay.nT) { covToTheta(x, sigma, theta, lpc, g, dth); lp += lpc; }
    Vec gth = Vec::Zero(m.ntheta);
    if (lay.collapsed) lp += gaussCollapsed(sigma, theta, g, gth);
    else if (lay.gauss) lp += gaussLik(x, sigma, theta, g, gth);
    else lp += jointLik(x, theta, g, gth);
    if (!std::isfinite(lp)) { g.setZero(); return -INF; }
    // chain rule theta -> x (theta depends on sigma for gaussian: d theta / d log sigma = -theta)
    for (int t = 0; t < lay.nT; ++t) { int nt = m.k[t] * (m.k[t] + 1) / 2; Vec gt = gth.segment(m.thOff[t], nt);
      g.segment(lay.off[t], dth[t].cols()) += dth[t].transpose() * gt;
      if (lay.gauss) g[lay.offSigma] -= gt.dot(theta.segment(m.thOff[t], nt)); }
    return lp;
  }

  // gaussian with flat / normal priors on beta: beta and the random effects integrated out.
  // -2 log p(y | theta, sigma) = n log s2 + log|M| + log|A| - sum log P0 + Q,  A = S_xx / s2 + P0, b = S_xy / s2 + P0 m0,
  // Q = S_yy / s2 + m0'P0 m0 - b'A^{-1}b (S = [X y]'V^{-1}[X y] unscaled). mu = A^{-1} b is the conditional posterior mean of beta.
  Vec cMu; Eigen::LLT<Mat> cA;                 // at the last evaluation
  double gaussCollapsed(double sigma, const Vec& theta, Vec& g, Vec& gth) {
    const int p = lay.p;
    { Vec th = lay.nT ? theta : Vec(Vec::Zero(m.ntheta)); m.lmmDeviance(th.data()); if (!m.ok) return -INF; }
    Mat SW = m.R.transpose() * m.R;
    const double s2 = sigma * sigma;
    Mat A = SW.topLeftCorner(p, p) / s2; A.diagonal() += lay.P0;
    cA.compute(A); if (cA.info() != Eigen::Success) return -INF;
    Vec bb = SW.col(p).head(p) / s2 + (lay.P0.array() * lay.m0.array()).matrix();
    cMu = cA.solve(bb);
    double logdetA = 0; { Mat Lc = cA.matrixL(); for (int j = 0; j < p; ++j) logdetA += 2.0 * std::log(Lc(j, j)); }
    double sumlogP = 0, mPm = 0; for (int j = 0; j < p; ++j) if (lay.P0[j] > 0) { sumlogP += std::log(lay.P0[j]); mPm += lay.P0[j] * lay.m0[j] * lay.m0[j]; }
    double Q = SW(p, p) / s2 + mPm - bb.dot(cMu);
    double ll = -0.5 * (m.n * std::log(s2) + m.ldL2 + logdetA - sumlogP + Q);
    Vec w(p + 1); w.head(p) = -cMu; w[p] = 1.0;
    double wSw = (m.R.triangularView<Eigen::Upper>() * w).squaredNorm();
    Mat Ainv = cA.solve(Mat::Identity(p, p));
    double trAP = (Ainv.diagonal().array() * lay.P0.array()).sum();
    g[lay.offSigma] += -m.n + (p - trAP) + wSw / s2;
    if (lay.nT) {
      Vec uu = m.solveM(Mat(m.bW * w)).col(0);
      Vec ZtE = m.ZtW * w - m.ztzMul(m.lambdaMul(uu, false));
      Mat Am = m.solveM(Mat(m.bW.leftCols(p)));
      Mat Bm = m.ZtW.leftCols(p) - m.ztzMul(m.lambdaMul(Am, false));
      Mat Cm = Bm * Ainv;
      m.computeMinv();
      std::vector<std::vector<double>> Qm = m.traceQ();
      Vec gT = Vec::Zero(m.ntheta), gQ = Vec::Zero(m.ntheta), gA = Vec::Zero(m.ntheta);
      m.thetaQ(Qm, 2.0, gT.data());
      m.thetaContract(ZtE, uu, -2.0 / s2, gQ.data());
      for (int j = 0; j < p; ++j) m.thetaContract(Vec(Cm.col(j)), Vec(Am.col(j)), -2.0 / s2, gA.data());
      gth += -0.5 * (gT + gA + gQ);
    }
    return ll;
  }

  // gaussian: random effects integrated out
  double gaussLik(const Vec& x, double sigma, const Vec& theta, Vec& g, Vec& gth) {
    const int p = lay.p;
    { Vec th = lay.nT ? theta : Vec(Vec::Zero(m.ntheta)); m.lmmDeviance(th.data()); if (!m.ok) return -INF; }
    Vec w(p + 1); w.head(p) = -x.head(p); w[p] = 1.0;
    Vec Rw = m.R.triangularView<Eigen::Upper>() * w;   // SW = R'R
    double Q = Rw.squaredNorm(), s2 = sigma * sigma;
    double ll = -0.5 * (m.n * std::log(s2) + m.ldL2 + Q / s2);
    Vec SWw = m.R.transpose().triangularView<Eigen::Lower>() * Rw;
    // d Q / d beta_j = -2 (SW w)_j, so d ll / d beta_j = (SW w)_j / s2
    for (int j = 0; j < p; ++j) g[j] += SWw[j] / s2;
    g[lay.offSigma] += -m.n + Q / s2;
    if (lay.nT) {
      // d log|M| (gT) and d Q / d theta = -2 contract(Z'V^{-1}(y - X beta), M^{-1} Lambda'Z'(y - X beta))
      Vec uu = m.solveM(Mat(m.bW * w)).col(0);
      Vec ZtE = m.ZtW * w - m.ztzMul(m.lambdaMul(uu, false));
      m.computeMinv();
      std::vector<std::vector<double>> Qm = m.traceQ();
      Vec gT = Vec::Zero(m.ntheta), gR = Vec::Zero(m.ntheta);
      m.thetaQ(Qm, 2.0, gT.data());
      m.thetaContract(ZtE, uu, -2.0, gR.data());
      gth += -0.5 * (gT + gR / s2);
    }
    return ll;
  }

  // random effects in the zero-inflation / dispersion predictors: the three predictors and their per-observation scores
  double jointLikMulti(const Vec& x, Vec& g, Vec& gth) {
    using namespace jetns;
    const int p = lay.p, n = m.n; const double u0[3] = {0, 0, 0};
    Vec v = lay.nT ? Vec(x.segment(lay.offV, lay.q)) : Vec();
    Vec lb; if (lay.nT) lb = m.lambdaMul(Mat(v), false).col(0); else lb = Vec::Zero(m.q);
    Vec e = m.X * x.head(p) + m.offset + m.ZmulVar(lb, 0);
    Vec z = m.vdim[1] >= 0 ? Vec(m.zetaFix + m.ZmulVar(lb, 1)) : Vec(Vec::Zero(n));
    Vec l = m.vdim[2] >= 0 ? Vec(m.ldFix + m.ZmulVar(lb, 2)) : Vec(Vec::Zero(n));
    double s = 0; for (int i = 0; i < n; ++i) s += m.pw[i] * val(m.dirLL<Jet<0, 1>>(i, e[i], z[i], l[i], u0));
    if (!std::isfinite(s)) return -INF;
    if (m.nsp) m.derivsMulti<3>(e, z, l); else m.derivsMulti<2>(e, z, l);
    std::vector<Mat> Sv(m.P, Mat(n, 1));
    for (int i = 0; i < n; ++i) for (int d = 0; d < m.P; ++d) Sv[d](i, 0) = m.mS[(size_t)i * m.P + d];
    g.head(p) += m.X.transpose() * Sv[m.vdim[0]].col(0);
    if (lay.nT) {
      Vec zd = m.ZtDims(Sv).col(0);
      g.segment(lay.offV, lay.q) += m.lambdaMul(zd, true) - v;
      m.thetaContract(zd, v, 1.0, gth.data());
      s -= 0.5 * v.squaredNorm();
    }
    if (lay.nx) {
      Vec gx = Vec::Zero(lay.nx);
      if (m.nzi) { Vec gz = m.Xz.transpose() * Sv[m.vdim[1]].col(0); for (int j = 0; j < m.nzi; ++j) gx[j] = gz[j]; }
      if (m.nd) { Vec gd = m.Xd.transpose() * Sv[m.vdim[2]].col(0); for (int j = 0; j < m.nd; ++j) gx[m.nzi + j] = gd[j]; }
      for (int k2 = 0; k2 < m.nsp; ++k2) { double a = 0; for (int i = 0; i < n; ++i) a += m.mDl[(size_t)i * 2 + k2]; gx[m.nzi + m.nd + k2] = a; }
      for (int j = 0; j < lay.nx; ++j) { double d; s += priorLp(lay.px[j].type, lay.px[j].a, lay.px[j].b, lay.px[j].c, x[lay.offX + j], d);
        g[lay.offX + j] += gx[j] + d; }
    }
    return s + m.llConst;
  }

  // other families: beta, v, covariance and extras jointly
  std::vector<double> ta, tb, tc;              // scratch for the vectorized likelihoods
  double jointLik(const Vec& x, const Vec& theta, Vec& g, Vec& gth) {
    const int p = lay.p, n = m.n;
    if (lay.nT) m.setTheta(theta.data());
    if (lay.nx) m.setExtra(x.data() + lay.offX);
    if (m.multi) return jointLikMulti(x, g, gth);
    Vec v = lay.nT ? Vec(x.segment(lay.offV, lay.q)) : Vec();
    Vec eta = m.X * x.head(p) + m.offset;
    if (lay.nT) eta += m.Zmul(m.lambdaMul(v, false));
    double s = 0; Vec d1(n);
    const bool jet1 = m.family >= 20 && !m.nzi && lay.nx;   // one first-order jet gives ll, its eta-score and the extra-parameter scores
    Vec gxj = Vec::Zero(jet1 ? lay.nx : 0);
    if (jet1) {
      for (int i = 0; i < n; ++i) { double ll, g1, dl, ds[2]; m.jetFirst(i, eta[i], ll, g1, dl, ds); const double wi = m.pw[i];
        s += wi * ll; d1[i] = wi * g1;
        for (int j = 0; j < m.nd; ++j) gxj[j] += -2.0 * wi * dl * m.Xd(i, j);
        for (int k = 0; k < m.nsp; ++k) gxj[m.nd + k] += -2.0 * wi * ds[k]; }
    } else if (m.family == 1 && m.link == 0 && !m.nzi) {
      // binomial logit over the data at once (vector exp and log1p): the same terms as obs()
      ta.resize(n); tb.resize(n); tc.resize(n);
      for (int i = 0; i < n; ++i) ta[i] = -std::fabs(eta[i]);
      penk::vexp(ta.data(), tb.data(), n); penk::vlog1p(tb.data(), tc.data(), n);
      for (int i = 0; i < n; ++i) { const double e = eta[i], t = tb[i], mi = m.mtrials[i], yi = m.y[i];
        const double pi = e >= 0 ? 1.0 / (1.0 + t) : t / (1.0 + t);
        s += yi * e - mi * (std::max(e, 0.0) + tc[i]); d1[i] = yi - mi * pi; }
    } else if (m.family == 2 && !m.nzi && !m.hurdle) {
      // Poisson log over the data at once
      ta.resize(n); tb.resize(n);
      for (int i = 0; i < n; ++i) ta[i] = std::min(eta[i], 700.0);
      penk::vexp(ta.data(), tb.data(), n);
      for (int i = 0; i < n; ++i) { const double yi = m.y[i], mu = eta[i] > 700.0 ? std::exp(eta[i]) : tb[i]; s += yi * eta[i] - mu - (m.ylc.size() ? m.ylc[i] : 0.0); d1[i] = yi - mu; }
    } else
      for (int i = 0; i < n; ++i) { double ll, g1, g2, g3; m.obs<1>(i, eta[i], ll, g1, g2, g3); s += ll; d1[i] = g1; }
    if (!std::isfinite(s)) return -INF;
    g.head(p) += m.X.transpose() * d1;
    if (lay.nT) {
      Vec zd = m.Zt(Mat(d1)).col(0);
      g.segment(lay.offV, lay.q) += m.lambdaMul(zd, true) - v;
      m.thetaContract(zd, v, 1.0, gth.data());
      s -= 0.5 * v.squaredNorm();
    }
    if (lay.nx) {
      Vec gx = Vec::Zero(lay.nx);
      if (jet1) gx = gxj; else for (int i = 0; i < n; ++i) m.addExtraGrad(i, eta[i], 0.0, 0.0, gx.data());
      for (int j = 0; j < lay.nx; ++j) { double d; s += priorLp(lay.px[j].type, lay.px[j].a, lay.px[j].b, lay.px[j].c, x[lay.offX + j], d);
        g[lay.offX + j] += -0.5 * gx[j] + d; }
    }
    return s + m.llConst;
  }
};

// ---------------------------------------------------------------------------------------------
// A chain's own random stream (chains run in threads, where R's generator cannot be used): xoshiro256**
// (Blackman and Vigna 2021) seeded through splitmix64, uniforms from the top 53 bits, normals by the polar method
struct Rng {
  uint64_t s[4]; bool haveSpare = false; double spare = 0.0;
  static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  explicit Rng(uint64_t seed) { uint64_t z = seed; for (int i = 0; i < 4; ++i) { z += 0x9e3779b97f4a7c15ULL; uint64_t t = z;
      t = (t ^ (t >> 30)) * 0xbf58476d1ce4e5b9ULL; t = (t ^ (t >> 27)) * 0x94d049bb133111ebULL; s[i] = t ^ (t >> 31); } }
  uint64_t next() { const uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
  double unif() { return ((next() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }   // in (0, 1)
  double norm() {
    if (haveSpare) { haveSpare = false; return spare; }
    double u, v, r2;
    do { u = 2.0 * unif() - 1.0; v = 2.0 * unif() - 1.0; r2 = u * u + v * v; } while (r2 >= 1.0 || r2 == 0.0);
    const double f = std::sqrt(-2.0 * std::log(r2) / r2); spare = v * f; haveSpare = true; return u * f;
  }
};

// ---------------------------------------------------------------------------------------------
// NUTS (multinomial sampling, generalized no-U-turn criterion with the extra checks across subtrees)
struct PS { Vec q, p, g; double lp; };

class Nuts {
public:
  Model& mod; int dim; Vec minv; double eps = 1.0; int maxDepth = 10; double maxDeltaH = 1000;
  bool dense = false; Mat Minv, Lminv;          // dense metric: Minv = Lminv Lminv'
  PS z; int depth = 0; bool divergent = false; int nLeap = 0;
  Nuts(Model& m_, int d) : mod(m_), dim(d), minv(Vec::Ones(d)), Minv(Mat::Identity(d, d)), Lminv(Mat::Identity(d, d)) {}
  Rng* rng = nullptr;                           // the chain's own stream, else R's generator
  double unif() { return rng ? rng->unif() : R::unif_rand(); }
  double norm() { return rng ? rng->norm() : R::norm_rand(); }
  Vec sharp(const PS& s) const { return dense ? Vec(Minv * s.p) : Vec((minv.array() * s.p.array()).matrix()); }
  double H(const PS& s) const { return -s.lp + 0.5 * s.p.dot(sharp(s)); }
  void evalAt(PS& s) { s.lp = mod.logp(s.q, s.g); }
  void leapfrog(PS& s, double e) {
    s.p += 0.5 * e * s.g; s.q += e * sharp(s); evalAt(s); s.p += 0.5 * e * s.g;
  }
  void drawP(PS& s) {                          // p ~ N(0, M), M = Minv^{-1}
    Vec zz(dim); for (int i = 0; i < dim; ++i) zz[i] = norm();
    if (dense) s.p = Lminv.transpose().triangularView<Eigen::Upper>().solve(zz);
    else for (int i = 0; i < dim; ++i) s.p[i] = zz[i] / std::sqrt(minv[i]);
  }
  static bool crit(const Vec& pm, const Vec& pp, const Vec& rho) { return pp.dot(rho) > 0 && pm.dot(rho) > 0; }
  static double lse(double a, double b) { if (a == -INF) return b; if (b == -INF) return a; double m = std::max(a, b); return m + std::log(std::exp(a - m) + std::exp(b - m)); }

  bool buildTree(int d, PS& zp, Vec& psBeg, Vec& psEnd, Vec& rho, Vec& pBeg, Vec& pEnd, double H0, double sgn, double& lsw, double& sumMetro) {
    if (d == 0) {
      leapfrog(z, sgn * eps); ++nLeap;
      double h = H(z); if (std::isnan(h)) h = INF;
      if (h - H0 > maxDeltaH) divergent = true;
      lsw = lse(lsw, H0 - h);
      sumMetro += (H0 - h > 0) ? 1.0 : std::exp(H0 - h);
      zp = z; psBeg = sharp(z); psEnd = psBeg; rho += z.p; pBeg = z.p; pEnd = pBeg;
      return !divergent;
    }
    double lswInit = -INF; Vec pInitEnd(dim), psInitEnd(dim), rhoInit = Vec::Zero(dim);
    if (!buildTree(d - 1, zp, psBeg, psInitEnd, rhoInit, pBeg, pInitEnd, H0, sgn, lswInit, sumMetro)) return false;
    PS zpf = z; double lswFin = -INF; Vec pFinBeg(dim), psFinBeg(dim), rhoFin = Vec::Zero(dim);
    if (!buildTree(d - 1, zpf, psFinBeg, psEnd, rhoFin, pFinBeg, pEnd, H0, sgn, lswFin, sumMetro)) return false;
    double lswSub = lse(lswInit, lswFin);
    lsw = lse(lsw, lswSub);
    if (lswFin > lswSub) zp = zpf; else if (unif() < std::exp(lswFin - lswSub)) zp = zpf;
    Vec rhoSub = rhoInit + rhoFin; rho += rhoSub;
    bool persist = crit(psBeg, psEnd, rhoSub);
    persist = persist && crit(psBeg, psFinBeg, Vec(rhoInit + pFinBeg));
    persist = persist && crit(psInitEnd, psEnd, Vec(rhoFin + pInitEnd));
    return persist;
  }

  // one transition from the current z; returns the mean Metropolis acceptance
  double transition() {
    drawP(z);
    PS zf = z, zb = z, zs = z, zp = z;
    Vec pff = z.p, psff = sharp(z), pfb = z.p, psfb = psff, pbf = z.p, psbf = psff, pbb = z.p, psbb = psff;
    Vec rho = z.p; double lsw = 0, H0 = H(z), sumMetro = 0; nLeap = 0; depth = 0; divergent = false;
    while (depth < maxDepth) {
      Vec rhoF = Vec::Zero(dim), rhoB = Vec::Zero(dim); bool valid; double lswSub = -INF;
      if (unif() > 0.5) {
        z = zf; rhoB = rho; pbf = pfb; psbf = psfb;
        valid = buildTree(depth, zp, psfb, psff, rhoF, pfb, pff, H0, 1.0, lswSub, sumMetro); zf = z;
      } else {
        z = zb; rhoF = rho; pfb = pbf; psfb = psbf;
        valid = buildTree(depth, zp, psbf, psbb, rhoB, pbf, pbb, H0, -1.0, lswSub, sumMetro); zb = z;
      }
      if (!valid) break;
      ++depth;
      if (lswSub > lsw) zs = zp; else if (unif() < std::exp(lswSub - lsw)) zs = zp;
      lsw = lse(lsw, lswSub);
      rho = rhoB + rhoF;
      bool persist = crit(psbb, psff, rho);
      persist = persist && crit(psbb, psfb, Vec(rhoB + pfb));
      persist = persist && crit(psbf, psff, Vec(rhoF + pbf));
      if (!persist) break;
    }
    z = zs;
    return nLeap ? sumMetro / nLeap : 0.0;
  }

  // Stan's step-size initialization heuristic
  void initStepsize() {
    PS z0 = z; double H0;
    drawP(z);
    H0 = H(z); PS zs = z;
    leapfrog(z, eps); double h = H(z); if (std::isnan(h)) h = INF;
    double delta = H0 - h; int dir = delta > std::log(0.8) ? 1 : -1;
    for (int it = 0; it < 100; ++it) {
      z = zs; drawP(z); H0 = H(z);
      leapfrog(z, eps); h = H(z); if (std::isnan(h)) h = INF; delta = H0 - h;
      if (dir == 1 && !(delta > std::log(0.8))) break;
      if (dir == -1 && !(delta < std::log(0.8))) break;
      eps = dir == 1 ? 2 * eps : 0.5 * eps;
      if (eps > 1e7 || eps < 1e-12) break;
    }
    z = z0;
  }
};

}  // namespace bayesns

static void read_generic(bayesns::Layout& lay, Rcpp::List layout) {
  if (!layout.containsElementNamed("tcode")) return;
  lay.tcode = Rcpp::as<std::vector<int>>(layout["tcode"]); lay.xpos = Rcpp::as<std::vector<int>>(layout["xpos"]);
  lay.gstart = Rcpp::as<std::vector<int>>(layout["gstart"]); lay.gnp = Rcpp::as<std::vector<int>>(layout["gnp"]);
  lay.glo = Rcpp::as<std::vector<double>>(layout["glo"]); lay.ghi = Rcpp::as<std::vector<double>>(layout["ghi"]);
  lay.cb = layout["cb"];
  if (layout.containsElementNamed("pen")) { Rcpp::List pl = layout["pen"]; lay.pen.resize(pl.size());
    for (int t = 0; t < pl.size(); ++t) { Rcpp::List pt = pl[t]; for (int l = 0; l < pt.size(); ++l) { Rcpp::NumericMatrix M_ = pt[l]; lay.pen[t].push_back(Eigen::Map<Mat>(M_.begin(), M_.nrow(), M_.ncol())); } } }
}
namespace bayesns {
struct ChainOut {
  Mat draws, betaDraws, bDraws; Vec minv, bMean, bVar, xLast; double epsFinal = 0.0; bool dense = false, aborted = false;
  std::vector<double> acc, stepv, lpv, energy; std::vector<int> tdep, nlf, div;
};
}  // namespace bayesns

static void parse_layout(bayesns::Layout& lay, Rcpp::List layout) {
  using namespace bayesns;
  lay.p = Rcpp::as<int>(layout["p"]); lay.nT = Rcpp::as<int>(layout["nT"]); lay.q = Rcpp::as<int>(layout["q"]);
  lay.nx = Rcpp::as<int>(layout["nx"]); lay.gauss = Rcpp::as<bool>(layout["gauss"]);
  lay.kind = Rcpp::as<std::vector<int>>(layout["kind"]); lay.k = Rcpp::as<std::vector<int>>(layout["k"]);
  lay.off = Rcpp::as<std::vector<int>>(layout["off"]); lay.offSigma = Rcpp::as<int>(layout["offSigma"]);
  lay.offV = Rcpp::as<int>(layout["offV"]); lay.offX = Rcpp::as<int>(layout["offX"]); lay.dim = Rcpp::as<int>(layout["dim"]);
  lay.lkj = Rcpp::as<std::vector<double>>(layout["lkj"]);
  lay.collapsed = Rcpp::as<bool>(layout["collapsed"]);
  if (lay.collapsed) { lay.P0 = Rcpp::as<Vec>(layout["P0"]); lay.m0 = Rcpp::as<Vec>(layout["m0"]); }
  auto rdp = [](Rcpp::NumericMatrix M_) { std::vector<PriorSpec> v; for (int i = 0; i < M_.nrow(); ++i) v.push_back({(int)M_(i, 0), M_(i, 1), M_(i, 2), M_(i, 3)}); return v; };
  lay.pb = rdp(layout["pb"]); lay.psd = rdp(layout["psd"]); lay.px = rdp(layout["px"]);
  { std::vector<PriorSpec> s = rdp(layout["psig"]); lay.psig = s.empty() ? PriorSpec{0, 0, 1, 1} : s[0]; }
  read_generic(lay, layout);
}

// One chain: the unconstrained draws (iter rows), sampler diagnostics, the final metric and step size, and
// running moments of the random effects (b = Lambda u on the response scale). rng: the chain's own stream
// (null: R's generator); abort: set by the caller to stop the chain (null: R interrupts are checked here).
static void run_chain(MM& m, const bayesns::Layout& lay, const Vec& x0, int warmup, int iter, double adaptDelta, int maxDepth,
                      bool saveRanef, int refresh, int denseMax, const Mat* Minv0, bool saveBdraws, bayesns::Rng* rng,
                      std::atomic<bool>* abort, bayesns::ChainOut& out) {
  using namespace bayesns;
  Model mod(m, lay); Nuts nuts(mod, lay.dim); nuts.maxDepth = maxDepth;
  nuts.dense = lay.dim <= denseMax;
  nuts.rng = rng;
  auto rnorm = [&]() { return rng ? rng->norm() : R::norm_rand(); };
  if (Minv0) {                                   // starting metric, e.g. the inverse Hessian at the mode
    const Mat& Mi = *Minv0;
    if (Mi.rows() == lay.dim) {
      if (nuts.dense) { Eigen::LLT<Mat> lm(Mi); if (lm.info() == Eigen::Success) { nuts.Minv = Mi; nuts.Lminv = lm.matrixL(); } }
      else nuts.minv = Mi.diagonal().cwiseMax(1e-8);
    }
  }
  nuts.z.q = x0; nuts.z.p = Vec::Zero(lay.dim); nuts.evalAt(nuts.z);
  if (!std::isfinite(nuts.z.lp)) throw std::runtime_error("the log posterior is not finite at the initial values");
  nuts.initStepsize();
  // adaptation schedule (Stan defaults, shrunk for short warmups)
  int initBuf = 75, termBuf = 50, baseWin = 25;
  if (warmup < 20) { initBuf = warmup; termBuf = 0; baseWin = 0; }
  else if (initBuf + baseWin + termBuf > warmup) { initBuf = (int)(0.15 * warmup); termBuf = (int)(0.1 * warmup); baseWin = warmup - initBuf - termBuf; }
  int winSize = baseWin, winEnd = initBuf + winSize;
  // dual averaging
  double mu = std::log(10 * nuts.eps), sbar = 0, xbar = 0; int cnt = 0; const double gam = 0.05, t0 = 10, kap = 0.75;
  Vec wMean = Vec::Zero(lay.dim), wM2 = Vec::Zero(lay.dim); Mat wC = Mat::Zero(nuts.dense ? lay.dim : 0, nuts.dense ? lay.dim : 0); int wN = 0;
  const int total = warmup + iter;
  const int nv = lay.gauss ? 0 : (lay.nT ? lay.q : 0), dsave = lay.dim - nv;
  Mat& draws = out.draws; draws.resize(iter, dsave);
  std::vector<double>& acc = out.acc; std::vector<double>& stepv = out.stepv; std::vector<double>& lpv = out.lpv; std::vector<double>& energy = out.energy;
  std::vector<int>& tdep = out.tdep; std::vector<int>& nlf = out.nlf; std::vector<int>& div = out.div;
  acc.assign(total, 0.0); stepv.assign(total, 0.0); lpv.assign(total, 0.0); energy.assign(total, 0.0); tdep.assign(total, 0); nlf.assign(total, 0); div.assign(total, 0);
  const int qb = m.q;
  Vec bMean = Vec::Zero(saveRanef ? qb : 0), bM2 = Vec::Zero(saveRanef ? qb : 0), bCV = Vec::Zero(saveRanef ? qb : 0); int bN = 0;
  Mat& betaDraws = out.betaDraws; betaDraws.resize(lay.collapsed ? iter : 0, lay.p);
  Mat& bDraws = out.bDraws; bDraws.resize(saveBdraws ? iter : 0, saveBdraws ? qb : 0);
  for (int it = 0; it < total; ++it) {
    if (refresh > 0 && (it + 1) % refresh == 0) {
      if (abort) { if (abort->load()) { out.aborted = true; return; } }
      else Rcpp::checkUserInterrupt();
    }
    double a = nuts.transition();
    acc[it] = a; stepv[it] = nuts.eps; tdep[it] = nuts.depth; nlf[it] = nuts.nLeap; div[it] = nuts.divergent ? 1 : 0;
    lpv[it] = nuts.z.lp; energy[it] = nuts.H(nuts.z);
    if (it < warmup) {
      ++cnt; double adapt = std::min(1.0, a), eta_ = 1.0 / (cnt + t0);
      sbar = (1 - eta_) * sbar + eta_ * (adaptDelta - adapt);
      double xx = mu - sbar * std::sqrt((double)cnt) / gam, xe = std::pow((double)cnt, -kap);
      xbar = (1 - xe) * xbar + xe * xx; nuts.eps = std::exp(xx);
      if (baseWin > 0 && it >= initBuf && it < warmup - termBuf) {
        ++wN; Vec dlt = nuts.z.q - wMean; wMean += dlt / wN; Vec dlt2 = nuts.z.q - wMean;
        wM2 += (dlt.array() * dlt2.array()).matrix();
        if (nuts.dense) wC += dlt * dlt2.transpose();
        if (it + 1 == winEnd) {
          if (nuts.dense) {
            Mat C = wC / std::max(wN - 1, 1); C = 0.5 * (C + C.transpose());
            Mat Mi = (wN / (wN + 5.0)) * C; Mi.diagonal().array() += 1e-3 * (5.0 / (wN + 5.0));
            Eigen::LLT<Mat> lm(Mi);
            if (lm.info() == Eigen::Success) { nuts.Minv = Mi; nuts.Lminv = lm.matrixL(); }
            wC.setZero();
          } else {
            Vec var = wM2 / std::max(wN - 1, 1);
            nuts.minv = ((wN / (wN + 5.0)) * var.array() + 1e-3 * (5.0 / (wN + 5.0))).matrix();
          }
          wN = 0; wMean.setZero(); wM2.setZero();
          winSize *= 2; winEnd = it + 1 + winSize;
          if (winEnd + 2 * winSize > warmup - termBuf) winEnd = warmup - termBuf;
          nuts.initStepsize(); mu = std::log(10 * nuts.eps); sbar = 0; xbar = 0; cnt = 0;
        }
      }
      if (it + 1 == warmup) nuts.eps = std::exp(xbar);
    } else {
      int j = it - warmup;
      if (nv == 0) draws.row(j) = nuts.z.q.transpose();
      else { int c = 0; for (int a2 = 0; a2 < lay.dim; ++a2) { if (a2 >= lay.offV && a2 < lay.offV + nv) continue; draws(j, c++) = nuts.z.q[a2]; } }
      Vec betaJ;
      if (lay.collapsed) {     // exact draw of beta from its conditional posterior N(mu, A^{-1}) at this (theta, sigma)
        Vec g; mod.logp(nuts.z.q, g);
        Vec zz(lay.p); for (int a2 = 0; a2 < lay.p; ++a2) zz[a2] = rnorm();
        Mat Lc = mod.cA.matrixL();
        betaJ = mod.cMu + Lc.transpose().triangularView<Eigen::Upper>().solve(zz);
        betaDraws.row(j) = betaJ.transpose();
      }
      if (saveRanef && qb > 0) {
        Vec b;
        if (lay.gauss) {   // conditional mean of b given (theta, sigma, beta) and its conditional variance sigma^2 Lambda M^{-1} Lambda'
          Vec g; if (!lay.collapsed) mod.logp(nuts.z.q, g);
          Vec bt = lay.collapsed ? betaJ : Vec(nuts.z.q.head(lay.p));
          Vec w(lay.p + 1); w.head(lay.p) = -bt; w[lay.p] = 1.0;
          b = m.lambdaMul(m.solveM(Mat(m.bW * w)).col(0), false);
          double sg = std::exp(nuts.z.q[lay.offSigma]), s2 = sg * sg;
          if (lay.nT) {
            if (lay.collapsed == false) m.computeMinv();
            for (int t = 0; t < m.nT; ++t) { int kt = m.k[t];
              for (int l = 0; l < m.L[t]; ++l) { Mat C = m.T[t] * Eigen::Map<const Mat>(&m.MinvD[t][(size_t)l * kt * kt], kt, kt) * m.T[t].transpose();
                for (int a2 = 0; a2 < kt; ++a2) bCV[m.off[t] + l * kt + a2] += s2 * C(a2, a2); } }
          }
        } else {
          Vec v = nuts.z.q.segment(lay.offV, lay.q); Vec th; double lpc; Vec gtmp = Vec::Zero(lay.dim); std::vector<Mat> dth;
          mod.covToTheta(nuts.z.q, 1.0, th, lpc, gtmp, dth); m.setTheta(th.data()); b = m.lambdaMul(v, false);
        }
        ++bN; Vec dlt = b - bMean; bMean += dlt / bN; bM2 += (dlt.array() * (b - bMean).array()).matrix();
        if (saveBdraws) {
          if (lay.gauss) {   // exact draw by perturbation: u* = M^{-1} (Lambda'Z'(r + e) + d), e ~ N(0, s2 I_n), d ~ N(0, s2 I_q)
            double sg = std::exp(nuts.z.q[lay.offSigma]);
            Vec bt = lay.collapsed ? betaJ : Vec(nuts.z.q.head(lay.p));
            Vec r = m.y - m.X * bt;
            for (int i = 0; i < r.size(); ++i) r[i] += sg * rnorm();
            Vec rhs = m.lambdaMul(m.Zt(Mat(r)), true).col(0);
            for (int a2 = 0; a2 < rhs.size(); ++a2) rhs[a2] += sg * rnorm();
            Vec ustar = m.solveM(Mat(rhs)).col(0);
            bDraws.row(j) = m.lambdaMul(ustar, false).transpose();
          } else bDraws.row(j) = b.transpose();
        }
      }
    }
  }
  out.minv = nuts.minv;
  out.bMean = bMean; out.bVar = (bN > 1 ? Vec(bM2 / (bN - 1)) : Vec(bM2)) + (bN > 0 ? Vec(bCV / bN) : bCV);
  out.xLast = nuts.z.q; out.epsFinal = nuts.eps; out.dense = nuts.dense;
}

static Rcpp::List chain_list(const bayesns::ChainOut& o) {
  return Rcpp::List::create(Rcpp::_["draws"] = o.draws, Rcpp::_["accept"] = o.acc, Rcpp::_["stepsize"] = o.stepv, Rcpp::_["treedepth"] = o.tdep,
    Rcpp::_["n_leapfrog"] = o.nlf, Rcpp::_["divergent"] = o.div, Rcpp::_["lp"] = o.lpv, Rcpp::_["energy"] = o.energy, Rcpp::_["minv"] = o.minv,
    Rcpp::_["b_mean"] = o.bMean, Rcpp::_["b_var"] = o.bVar,
    Rcpp::_["x_last"] = o.xLast, Rcpp::_["stepsize_final"] = o.epsFinal, Rcpp::_["beta_draws"] = o.betaDraws, Rcpp::_["dense"] = o.dense,
    Rcpp::_["b_draws"] = o.bDraws);
}

// One chain on R's random number generator.
// [[Rcpp::export]]
Rcpp::List bayes_chain(SEXP ptr, Rcpp::List layout, Eigen::VectorXd x0, int warmup, int iter, double adaptDelta, int maxDepth,
                       bool saveRanef, int refresh, int denseMax, Rcpp::Nullable<Rcpp::NumericMatrix> Minv0 = R_NilValue,
                       bool saveBdraws = false) {
  using namespace bayesns;
  Rcpp::XPtr<MM> mp(ptr); MM& m = *mp;
  Layout lay; parse_layout(lay, layout);
  if (x0.size() != lay.dim) Rcpp::stop("initial value has the wrong length");
  Mat M0; const Mat* pM0 = nullptr;
  if (Minv0.isNotNull()) { Rcpp::NumericMatrix MM0(Minv0); M0 = Eigen::Map<Mat>(MM0.begin(), MM0.nrow(), MM0.ncol()); pM0 = &M0; }
  ChainOut out;
  try { run_chain(m, lay, x0, warmup, iter, adaptDelta, maxDepth, saveRanef, refresh, denseMax, pM0, saveBdraws, nullptr, nullptr, out); }
  catch (std::runtime_error& e) { Rcpp::stop(e.what()); }
  return chain_list(out);
}

static void bayes_chk_int(void*) { R_CheckUserInterrupt(); }
static bool bayes_interrupted() { return R_ToplevelExec(bayes_chk_int, nullptr) == FALSE; }

// Several chains, each with its own engine (ptrs), start (x0s) and random stream (seeds), in threads; a
// structure that calls back into R makes them run one after another in this thread. The draws depend on the
// seeds only, not on the number of threads.
// [[Rcpp::export]]
Rcpp::List bayes_chains(Rcpp::List ptrs, Rcpp::List layout, Rcpp::List x0s, int warmup, int iter, double adaptDelta, int maxDepth,
                        bool saveRanef, int refresh, int denseMax, Rcpp::Nullable<Rcpp::NumericMatrix> Minv0, bool saveBdraws,
                        Rcpp::NumericVector seeds, int nthreads) {
  using namespace bayesns;
  const int C = ptrs.size();
  if (x0s.size() != C || seeds.size() != C) Rcpp::stop("bayes_chains: one engine, start and seed per chain");
  Layout lay; parse_layout(lay, layout);
  std::vector<MM*> ms(C); std::vector<Vec> xs(C);
  for (int c = 0; c < C; ++c) { Rcpp::XPtr<MM> mp(Rcpp::as<SEXP>(ptrs[c])); ms[c] = mp.get(); xs[c] = Rcpp::as<Vec>(x0s[c]);
    if (xs[c].size() != lay.dim) Rcpp::stop("initial value has the wrong length"); }
  Mat M0; const Mat* pM0 = nullptr;
  if (Minv0.isNotNull()) { Rcpp::NumericMatrix MM0(Minv0); M0 = Eigen::Map<Mat>(MM0.begin(), MM0.nrow(), MM0.ncol()); pM0 = &M0; }
  bool rcall = false;                                       // a structure computed by an R callback (kind 3)
  for (int kd : lay.kind) rcall = rcall || kd == 3;
  const int nt = rcall ? 1 : std::max(1, std::min(nthreads, C));
  (void)omnila::blas();                                     // the linear-algebra choice, made before any thread starts
  std::vector<Rng> rngs; rngs.reserve(C);
  for (int c = 0; c < C; ++c) rngs.emplace_back(static_cast<uint64_t>(seeds[c]) * 0x9E3779B97F4A7C15ULL + static_cast<uint64_t>(c));
  std::vector<ChainOut> outs(C);
  std::vector<std::string> errs(C);
  std::atomic<bool> abort(false);
  std::atomic<int> next(0), finished(0);
  const int inner_old = g_omni_threads;
  g_omni_threads = std::max(1, inner_old / nt);              // the engines' own threads share what the chains leave
  bool user_stop = false;
  if (nt == 1) {
    for (int c = 0; c < C; ++c) {
      try { run_chain(*ms[c], lay, xs[c], warmup, iter, adaptDelta, maxDepth, saveRanef, refresh, denseMax, pM0, saveBdraws, &rngs[c], nullptr, outs[c]); }
      catch (Rcpp::internal::InterruptedException&) { g_omni_threads = inner_old; throw; }
      catch (std::exception& e) { errs[c] = e.what(); break; }
    }
  } else {
    auto work = [&]() {
      for (;;) {
        const int c = next.fetch_add(1);
        if (c >= C) break;
        if (!abort.load()) {
          try { run_chain(*ms[c], lay, xs[c], warmup, iter, adaptDelta, maxDepth, saveRanef, refresh, denseMax, pM0, saveBdraws, &rngs[c], &abort, outs[c]); }
          catch (std::exception& e) { errs[c] = e.what(); abort.store(true); }
        }
        finished.fetch_add(1);
      }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < nt; ++t) pool.emplace_back(work);
    while (finished.load() < C) {
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
      if (!user_stop && bayes_interrupted()) { user_stop = true; abort.store(true); }
    }
    for (auto& th : pool) th.join();
  }
  g_omni_threads = inner_old;
  if (user_stop) throw Rcpp::internal::InterruptedException();
  for (int c = 0; c < C; ++c) if (!errs[c].empty()) Rcpp::stop(errs[c]);
  Rcpp::List res(C);
  for (int c = 0; c < C; ++c) res[c] = chain_list(outs[c]);
  return res;
}

// log posterior and gradient at x (for checks)
// [[Rcpp::export]]
Rcpp::List bayes_logp(SEXP ptr, Rcpp::List layout, Eigen::VectorXd x) {
  using namespace bayesns;
  Rcpp::XPtr<MM> mp(ptr);
  Layout lay;
  lay.p = Rcpp::as<int>(layout["p"]); lay.nT = Rcpp::as<int>(layout["nT"]); lay.q = Rcpp::as<int>(layout["q"]);
  lay.nx = Rcpp::as<int>(layout["nx"]); lay.gauss = Rcpp::as<bool>(layout["gauss"]);
  lay.kind = Rcpp::as<std::vector<int>>(layout["kind"]); lay.k = Rcpp::as<std::vector<int>>(layout["k"]);
  lay.off = Rcpp::as<std::vector<int>>(layout["off"]); lay.offSigma = Rcpp::as<int>(layout["offSigma"]);
  lay.offV = Rcpp::as<int>(layout["offV"]); lay.offX = Rcpp::as<int>(layout["offX"]); lay.dim = Rcpp::as<int>(layout["dim"]);
  lay.lkj = Rcpp::as<std::vector<double>>(layout["lkj"]);
  lay.collapsed = Rcpp::as<bool>(layout["collapsed"]);
  if (lay.collapsed) { lay.P0 = Rcpp::as<Vec>(layout["P0"]); lay.m0 = Rcpp::as<Vec>(layout["m0"]); }
  auto rdp = [](Rcpp::NumericMatrix M_) { std::vector<PriorSpec> v; for (int i = 0; i < M_.nrow(); ++i) v.push_back({(int)M_(i, 0), M_(i, 1), M_(i, 2), M_(i, 3)}); return v; };
  lay.pb = rdp(layout["pb"]); lay.psd = rdp(layout["psd"]); lay.px = rdp(layout["px"]);
  { std::vector<PriorSpec> s = rdp(layout["psig"]); lay.psig = s.empty() ? PriorSpec{0, 0, 1, 1} : s[0]; }
  read_generic(lay, layout);
  Model mod(*mp, lay); Vec g; double lp = mod.logp(x, g);
  return Rcpp::List::create(Rcpp::_["lp"] = lp, Rcpp::_["grad"] = g);
}

// ---- moments and random draws of the families (engine codes 1-5 and 20+), for fitted means,
// residuals, R-squared and simulate(). Columns: mean, variance and P(Y = 0) of the untruncated
// distribution; the R side combines them with zero-inflation, truncation or a hurdle.
static int untruncated_code(int code) { return code == 29 ? 27 : code == 31 ? 20 : code == 32 ? 21 : code == 34 ? 33 : code == 40 ? 3 : code == 41 ? 5 : code; }

// [[Rcpp::export]]
Rcpp::NumericMatrix family_moments(int code, int link, Rcpp::NumericVector eta, Rcpp::NumericVector ld, Rcpp::NumericVector s1,
                                   Rcpp::NumericVector s2, Rcpp::NumericVector m) {
  using namespace jetns;
  const int n = eta.size(); Rcpp::NumericMatrix out(n, 3);
  const int cb = untruncated_code(code);
  for (int i = 0; i < n; ++i) {
    const double e = eta[i], d = std::exp(ld[i]), a = s1[i], b = s2[i], mi = m[i];
    double mu = linkinvD(link, e), mean = mu, v = NA_REAL, p0 = 0;
    switch (cb) {
      case 1: case 28: mean = mi * mu; v = mi * mu * (1 - mu); p0 = std::pow(1 - mu, mi); break;
      case 2: case 27: v = mu; p0 = std::exp(-mu); break;
      case 3: case 30: v = mu + mu * mu / d; p0 = std::exp(d * (std::log(d) - std::log(d + mu))); break;
      case 4: case 26: v = mu * mu / d; break;
      case 5: v = mu * (1 - mu) / (1 + d); break;
      case 20: v = mu * (1 + d); p0 = std::exp(-(mu / d) * std::log1p(d)); break;
      case 21: v = mu * d; p0 = std::exp(-mu / std::sqrt(d)); break;
      case 22: mean = mi * mu; v = mi * mu * (1 - mu) * (d + mi) / (d + 1);
        p0 = std::exp(lgam_ts(mi + (1 - mu) * d) + lgam_ts(d) - lgam_ts(mi + d) - lgam_ts((1 - mu) * d)); break;
      case 23: { double df = std::exp(a); v = df > 2 ? d * d * df / (df - 2) : R_PosInf; break; }
      case 24: case 25: case 36: v = d * d; break;
      case 33: { double x; int lo_, hi_; compois_root(std::max(mu, 1e-12), 1 / d, x, lo_, hi_); double nu = 1 / d, z;
        { double M = -INFINITY; for (int k = lo_; k <= hi_; ++k) M = std::max(M, k * x - nu * lgam_ts(k + 1.0)); double S = 0; for (int k = lo_; k <= hi_; ++k) S += std::exp(k * x - nu * lgam_ts(k + 1.0) - M); z = M + std::log(S); }
        double s1_ = 0, s2_ = 0; int K = (int)std::max(50.0, 20 * mu + 50 * std::sqrt(mu * d + 1) + 50);
        for (int k = 0; k <= K; ++k) { double pk = std::exp(k * x - nu * lgam_ts(k + 1.0) - z); s1_ += k * pk; s2_ += (double)k * k * pk; }
        v = s2_ - s1_ * s1_; p0 = std::exp(-z); break; }
      case 35: { double pw = 1 + 1 / (1 + std::exp(-a)); v = d * std::pow(mu, pw); p0 = std::exp(-std::pow(mu, 2 - pw) / (d * (2 - pw))); break; }
      case 37: { double P0 = 1 - 1 / (1 + std::exp(-(e - a))), P1 = 1 / (1 + std::exp(-(e - b))), Pm = 1 - P0 - P1;
        mean = P1 + Pm * mu; double m2 = P1 + Pm * (mu * mu + mu * (1 - mu) / (1 + d)); v = m2 - mean * mean; p0 = P0; break; }
      case 38: { double psi = std::exp(a), k = mu / (d + mu / psi); v = mu * (1 + d + mu / psi); p0 = std::exp(k * (std::log(k) - std::log(k + mu))); break; }
      case 39: { double t = mu < 1 ? mu : std::log(mu); for (int it = 0; it < 100; ++it) { double st = (t + std::log(t) - std::log(mu)) / (1 + 1 / t); t -= st; if (t <= 0) t = 1e-12; if (std::fabs(st) < 1e-14) break; }
        v = mu * (1 + t); p0 = std::exp(1 - std::exp(t)); break; }
      case 42: { double sg = d; mean = sg < 50 ? std::exp(mu + lgam_ts(1 + sg)) : INFINITY;
        v = sg < 25 ? std::exp(2 * mu) * (std::exp(lgam_ts(1 + 2 * sg)) - std::exp(2 * lgam_ts(1 + sg))) : INFINITY; p0 = 0; break; }
      case 47: { mean = std::exp(mu); v = std::exp(2 * mu); p0 = 0; break; }
      case 43: { double sg = d; mean = std::exp(mu + 0.5 * sg * sg); v = std::expm1(sg * sg) * std::exp(2 * mu + sg * sg); p0 = 0; break; }
      case 44: { double sg = d; mean = sg < 1 ? std::exp(mu) * M_PI * sg / std::sin(M_PI * sg) : INFINITY;
        v = sg < 0.5 ? std::exp(2 * mu) * (2 * M_PI * sg / std::sin(2 * M_PI * sg) - std::pow(M_PI * sg / std::sin(M_PI * sg), 2)) : INFINITY; p0 = 0; break; }
      case 45: { mean = mu; v = d * d; p0 = 0; break; }
      case 46: { mean = mu; v = d * d * M_PI * M_PI / 3; p0 = 0; break; }
    }
    out(i, 0) = mean; out(i, 1) = v; out(i, 2) = p0;
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector family_rng(int code, int link, Rcpp::NumericVector eta, Rcpp::NumericVector ld, Rcpp::NumericVector s1,
                               Rcpp::NumericVector s2, Rcpp::NumericVector m) {
  using namespace jetns;
  const int n = eta.size(); Rcpp::NumericVector y(n);
  Rcpp::RNGScope scope;
  for (int i = 0; i < n; ++i) {
    const double e = eta[i], d = std::exp(ld[i]), a = s1[i], b = s2[i], mi = m[i], mu = linkinvD(link, e);
    switch (code) {
      case 22: { double pr = R::rbeta(mu * d, (1 - mu) * d); y[i] = R::rbinom(mi, pr); break; }
      case 23: y[i] = mu + d * R::rt(std::exp(a)); break;
      case 24: { double v = std::log1p(d * d / (mu * mu)); y[i] = std::exp(R::rnorm(std::log(mu) - 0.5 * v, std::sqrt(v))); break; }
      case 25: y[i] = R::rnorm(mu, d); break;
      case 26: y[i] = R::rgamma(d, mu / d); break;
      case 28: y[i] = R::rbinom(mi, mu); break;
      case 41: y[i] = R::rbeta(mu * d, (1 - mu) * d); break;
      case 42: case 47: { double sg = code == 47 ? 1 : d; y[i] = std::exp(mu + sg * std::log(-std::log(R::unif_rand()))); break; }
      case 43: y[i] = std::exp(R::rnorm(mu, d)); break;
      case 44: { double u = R::unif_rand(); y[i] = std::exp(mu + d * std::log(u / (1 - u))); break; }
      case 45: y[i] = R::rnorm(mu, d); break;
      case 46: { double u = R::unif_rand(); y[i] = mu + d * std::log(u / (1 - u)); break; }
      case 35: { double pw = 1 + 1 / (1 + std::exp(-a)), lam = std::pow(mu, 2 - pw) / (d * (2 - pw));
        double N = R::rpois(lam), sh = (2 - pw) / (pw - 1), sc = d * (pw - 1) * std::pow(mu, pw - 1), s = 0;
        for (int k = 0; k < (int)N; ++k) s += R::rgamma(sh, sc);
        y[i] = s; break; }
      case 36: { double de = a / std::sqrt(1 + a * a), om = d / std::sqrt(1 - 2 * de * de / M_PI), xi = mu - om * de * std::sqrt(2 / M_PI);
        y[i] = xi + om * (de * std::fabs(R::rnorm(0, 1)) + std::sqrt(1 - de * de) * R::rnorm(0, 1)); break; }
      case 37: { double P0 = 1 - 1 / (1 + std::exp(-(e - a))), P1 = 1 / (1 + std::exp(-(e - b))), u = R::unif_rand();
        y[i] = u < P0 ? 0.0 : (u < P0 + P1 ? 1.0 : R::rbeta(mu * d, (1 - mu) * d)); break; }
      case 39: { double t = mu < 1 ? mu : std::log(mu); for (int it = 0; it < 100; ++it) { double st = (t + std::log(t) - std::log(mu)) / (1 + 1 / t); t -= st; if (t <= 0) t = 1e-12; if (std::fabs(st) < 1e-14) break; }
        double N = R::rpois(std::expm1(t)), s = 0;
        for (int k = 0; k < (int)N; ++k) { double x; do { x = R::rpois(t); } while (x == 0); s += x; }
        y[i] = s; break; }
      default: {                                     // discrete families: inversion of the probability function
        const bool tr = (code >= 29 && code <= 32) || code == 34;
        double u = R::unif_rand(), cum = 0; double yy = tr ? 1 : 0;
        if (code == 33 || code == 34) {              // COM-Poisson: solve for lambda once
          double x; int lo_, hi_; compois_root(std::max(mu, 1e-12), 1 / d, x, lo_, hi_); double nu = 1 / d, z;
          { double M = -INFINITY; for (int k = lo_; k <= hi_; ++k) M = std::max(M, k * x - nu * lgam_ts(k + 1.0)); double S = 0; for (int k = lo_; k <= hi_; ++k) S += std::exp(k * x - nu * lgam_ts(k + 1.0) - M); z = M + std::log(S); }
          if (code == 34) z += std::log(-std::expm1(-z));
          for (int it = 0; it < 10000000; ++it, yy += 1) { double lp = yy * x - nu * lgam_ts(yy + 1) - z; cum += std::exp(lp);
            if (cum >= u || (yy > 10 * (mu + 10) && lp < -700)) break; }
          y[i] = yy; break;
        }
        for (int it = 0; it < 10000000; ++it, yy += 1) {
          double ll = val(family_ll<J0>(code, link, cst<J0>(e), cst<J0>(ld[i]), cst<J0>(a), cst<J0>(b), yy, mi, 0.0));
          cum += std::exp(ll);
          if (cum >= u || (yy > 10 * (mu + 10) && std::exp(ll) < 1e-300)) break;
        }
        y[i] = yy;
      }
    }
  }
  return y;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix polygamma_check(Rcpp::NumericVector x) {
  Rcpp::NumericMatrix out(x.size(), 4);
  for (int i = 0; i < x.size(); ++i) { double p[4]; jetns::polygamma_all(x[i], 4, p); for (int k = 0; k < 4; ++k) out(i, k) = p[k]; }
  return out;
}

// [[Rcpp::export]]
void engine_set_u0(SEXP ptr, Rcpp::NumericVector u0) {
  Rcpp::XPtr<MM> m(ptr); if (u0.size() != m->q) Rcpp::stop("u0 must have length q");
  m->u0 = Eigen::Map<Vec>(u0.begin(), u0.size()); m->u = m->u0; m->haveState = false;
}

// [[Rcpp::export]]
Rcpp::NumericVector engine_glmm_time(SEXP ptr, Rcpp::NumericVector par, int reps) {   // developer timing of GLMM stages
  Rcpp::XPtr<MM> m(ptr); using clk = std::chrono::steady_clock;
  auto sec = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
  m->haveState = false; m->dev(par.begin()); if (!m->ok) Rcpp::stop("not finite");
  double tw = 0, tf = 0, tc = 0, tmv = 0, tq = 0, tp = 0, td3 = 0, tdev = 0, tgr = 0;
  Vec e = m->eta;
  for (int r = 0; r < reps; ++r) {
    auto t0 = clk::now();
    if (m->multi) m->derivsMulti<2>(m->eta, m->zeta, m->ldisp); else m->muw(e);
    auto t1 = clk::now();
    if (m->multi) m->fillMulti(false); else m->fillBlocks(m->w.data());
    auto t2 = clk::now(); m->factorize(); auto t3 = clk::now(); m->computeMinv(); auto t4 = clk::now();
    auto Q = m->traceQ(); auto t5 = clk::now();
    double pd = m->multi ? m->penDevMulti(m->eta, m->zeta, m->ldisp, m->u) : m->penDev(e, m->u); (void)pd; auto t6 = clk::now();
    if (m->multi) m->derivsMulti<3>(m->eta, m->zeta, m->ldisp); auto t7 = clk::now();
    tw += sec(t0, t1); tf += sec(t1, t2); tc += sec(t2, t3); tmv += sec(t3, t4); tq += sec(t4, t5); tp += sec(t5, t6); td3 += sec(t6, t7);
    m->haveState = false; auto t8 = clk::now(); m->dev(par.begin()); auto t9 = clk::now();
    std::vector<double> g(par.size()); m->haveState = false; m->grad(par.begin(), g.data()); auto t10 = clk::now();
    tdev += sec(t8, t9); tgr += sec(t9, t10);
  }
  return Rcpp::NumericVector::create(Rcpp::_["weights"] = tw / reps, Rcpp::_["fill"] = tf / reps, Rcpp::_["factorize"] = tc / reps,
    Rcpp::_["minv"] = tmv / reps, Rcpp::_["traceQ"] = tq / reps, Rcpp::_["pendev"] = tp / reps, Rcpp::_["derivs3"] = td3 / reps,
    Rcpp::_["dev"] = tdev / reps, Rcpp::_["grad"] = tgr / reps, Rcpp::_["pirls_iter"] = m->pirlsIter, Rcpp::_["denseM"] = m->denseM);
}

// [[Rcpp::export]]
int omni_set_threads(int k) {
  int old = g_omni_threads; g_omni_threads = std::max(1, k);
#ifdef _OPENMP
  Eigen::setNbThreads(g_omni_threads);
#endif
  return old; }
// dense linear algebra backend: 1 the linked BLAS/LAPACK, 0 Eigen, -1 decide by timing (once per session); returns the mode in use
// [[Rcpp::export]]
int omni_set_la(int mode) { if (mode >= 0) omnila::mode() = mode; else if (omnila::mode() < 0) omnila::probe(); return omnila::mode(); }

// Multivariate normal and t probabilities of boxes, P(a <= X <= b), X ~ N(0, R) or multivariate t with correlation R
// and df degrees of freedom (df = 0: normal). Genz's (1992) separation of variables: with R = C C' (Cholesky) the
// probability is the integral over the unit cube of a product of one-dimensional normal probabilities, each limit
// shifted by the earlier variables; for the t the limits are scaled by s = sqrt(chi2_df / df), one more variable of
// the cube (Genz and Bretz 2002), whose inverse distribution function is tabulated once per call on a grid of normal
// scores and interpolated by cubic Hermite polynomials (no chi-square quantile per point). The variables are ordered
// by their expected interval widths (Gibson, Glasier and Hobbs 1994). The integral is computed with randomized rank-1
// (Richtmyer) lattice rules, periodized by the baker's transformation, the random shifts in parallel threads; the
// number of points grows until three standard errors over the shifts fall below the tolerance. The shifts come from
// a fixed internal generator, so the result is deterministic and R's random number stream is untouched.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace Rcpp;
int omni_threads_get();
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
struct SplitMix { uint64_t s; explicit SplitMix(uint64_t seed) : s(seed) {}
  double next() { uint64_t z = (s += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31; return (double)(z >> 11) * (1.0 / 9007199254740992.0); } };

inline double Phi(double x) { return R::pnorm(x, 0.0, 1.0, 1, 0); }
inline double Qnorm(double p) { return R::qnorm(p, 0.0, 1.0, 1, 0); }

// s = sqrt(chi2_df / df) as a function of the normal score z = qnorm(u): values and derivatives on a uniform grid
struct STable {
  double z0 = -8.5, h = 0; int m = 0; std::vector<double> v, d;
  void build(double df) {
    m = 2049; h = 17.0 / (m - 1); v.resize(m); d.resize(m);
    for (int i = 0; i < m; ++i) { const double z = z0 + i * h;
      const double lu = R::pnorm(z, 0, 1, 1, 1);                       // log u, accurate in the lower tail
      const double x = z < 0 ? R::qchisq(lu, df, 1, 1) : R::qchisq(R::pnorm(z, 0, 1, 0, 1), df, 0, 1);
      v[i] = std::sqrt(x / df);
      // ds/dz = phi(z) / f_s(s), f_s(s) = f_chi2(df s^2) 2 df s
      const double fs = R::dchisq(x, df, 0) * 2 * df * v[i];
      d[i] = fs > 0 ? R::dnorm(z, 0, 1, 0) / fs : 0; }
  }
  double at(double z) const {
    double t = (z - z0) / h; if (t <= 0) return v[0]; if (t >= m - 1) return v[m - 1];
    int i = (int)t; double f = t - i, f2 = f * f, f3 = f2 * f;
    return (2 * f3 - 3 * f2 + 1) * v[i] + (f3 - 2 * f2 + f) * h * d[i] + (-2 * f3 + 3 * f2) * v[i + 1] + (f3 - f2) * h * d[i + 1];
  }
};

struct Box {
  int k; std::vector<double> a, b, C;    // C: lower Cholesky factor, row-major k x k, of the reordered correlation
  double df; STable st;
};

// integrand at a point w of [0,1]^(k - 1 + (df > 0))
double integrand(const Box& B, const double* w, std::vector<double>& y) {
  const int k = B.k; int iw = 0;
  double s = 1.0;
  if (B.df > 0) { double u = std::min(std::max(w[iw++], 1e-16), 1 - 1e-16); s = B.st.at(Qnorm(u)); }
  double f = 1.0;
  for (int i = 0; i < k; ++i) {
    double sh = 0; for (int j = 0; j < i; ++j) sh += B.C[i * k + j] * y[j];
    const double cii = B.C[i * k + i];
    const double lo = std::isfinite(B.a[i]) ? Phi((B.a[i] * s - sh) / cii) : 0.0;
    const double hi = std::isfinite(B.b[i]) ? Phi((B.b[i] * s - sh) / cii) : 1.0;
    const double d = hi - lo; if (d <= 0) return 0.0;
    f *= d;
    if (i < k - 1) { double u = lo + w[iw++] * d; u = std::min(std::max(u, 1e-300), 1 - 1e-16); y[i] = Qnorm(u); }
  }
  return f;
}

bool isprime(int n) { if (n < 2) return false; for (int d = 2; d * d <= n; ++d) if (n % d == 0) return false; return true; }
}

// [[Rcpp::export]]
NumericVector pmvt_cpp(NumericVector lower, NumericVector upper, NumericMatrix corr, double df, double abseps = 1e-4, int maxpts = 20000000) {
  const int nthreads = omni_threads_get(); (void)nthreads;
  const int k = lower.size();
  if (k == 0) return NumericVector::create(1.0, 0.0);
  // order: the variable with the narrowest expected interval first (conditional limits given the ones placed)
  std::vector<int> ord(k); for (int i = 0; i < k; ++i) ord[i] = i;
  std::vector<double> Rm(k * k); for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) Rm[i * k + j] = corr(i, j);
  std::vector<double> C(k * k, 0.0), a(k), b(k), yexp(k, 0.0);
  for (int i = 0; i < k; ++i) {
    // choose among ord[i..] the one with the smallest conditional probability
    int best = i; double bp = 2;
    for (int m = i; m < k; ++m) { const int v = ord[m];
      double var = Rm[v * k + v], sh = 0;
      // conditional variance and mean shift given the placed variables (Cholesky rows of the placed ones)
      std::vector<double> c(i);
      for (int j = 0; j < i; ++j) { double s2 = Rm[v * k + ord[j]]; for (int l = 0; l < j; ++l) s2 -= c[l] * C[j * k + l]; c[j] = s2 / C[j * k + j]; var -= c[j] * c[j]; sh += c[j] * yexp[j]; }
      const double sd = std::sqrt(std::max(var, 1e-300));
      const double lo = std::isfinite(lower[v]) ? Phi((lower[v] - sh) / sd) : 0.0, hi = std::isfinite(upper[v]) ? Phi((upper[v] - sh) / sd) : 1.0;
      if (hi - lo < bp) { bp = hi - lo; best = m; } }
    std::swap(ord[i], ord[best]);
    const int v = ord[i];
    double var = Rm[v * k + v];
    for (int j = 0; j < i; ++j) { double s2 = Rm[v * k + ord[j]]; for (int l = 0; l < j; ++l) s2 -= C[i * k + l] * C[j * k + l]; C[i * k + j] = s2 / C[j * k + j]; var -= C[i * k + j] * C[i * k + j]; }
    C[i * k + i] = std::sqrt(std::max(var, 1e-300));
    a[i] = lower[v]; b[i] = upper[v];
    // expected value of the truncated normal for the next choices
    double sh = 0; for (int j = 0; j < i; ++j) sh += C[i * k + j] * yexp[j];
    const double cii = C[i * k + i];
    const double al = std::isfinite(a[i]) ? (a[i] - sh) / cii : -40, be = std::isfinite(b[i]) ? (b[i] - sh) / cii : 40;
    const double pa = Phi(al), pb = Phi(be);
    yexp[i] = pb - pa > 1e-300 ? (R::dnorm(al, 0, 1, 0) - R::dnorm(be, 0, 1, 0)) / (pb - pa) : (al + be) / 2;
  }
  Box B; B.k = k; B.a = a; B.b = b; B.C = C; B.df = df; if (df > 0) B.st.build(df);
  const int dim = k - 1 + (df > 0 ? 1 : 0);
  if (dim == 0) { std::vector<double> y(k); return NumericVector::create(integrand(B, nullptr, y), 0.0); }
  // Richtmyer generators sqrt(prime) for each dimension
  std::vector<double> q(dim); { int p = 2; for (int d = 0; d < dim; ++d) { while (!isprime(p)) ++p; q[d] = std::fmod(std::sqrt((double)p), 1.0); ++p; } }
  const int nshift = 12; SplitMix rng(0x5EEDULL + (uint64_t)k * 1315423911ULL);
  std::vector<double> shift(nshift * dim); for (auto& v : shift) v = rng.next();
  std::vector<double> sums(nshift, 0.0);
  long n = 0, nn = 251; double est = 0, err = 1;
  while (true) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
    for (int sh = 0; sh < nshift; ++sh) {
      std::vector<double> wl(dim), yl(k); double s = 0;
      for (long j = n + 1; j <= nn; ++j) {
        for (int d = 0; d < dim; ++d) { double x = std::fmod(j * q[d] + shift[sh * dim + d], 1.0); wl[d] = std::fabs(2 * x - 1); }   // baker's transformation
        s += integrand(B, wl.data(), yl);
      }
      sums[sh] += s;
    }
    n = nn;
    double m = 0; for (int sh = 0; sh < nshift; ++sh) m += sums[sh] / n; m /= nshift;
    double v = 0; for (int sh = 0; sh < nshift; ++sh) { double d = sums[sh] / n - m; v += d * d; } v /= (nshift * (nshift - 1.0));
    est = m; err = 3 * std::sqrt(v);
    if (err <= abseps || (long)nn * nshift >= maxpts) break;
    nn = (long)(nn * 1.5) + 1;
  }
  return NumericVector::create(std::min(std::max(est, 0.0), 1.0), err);
}

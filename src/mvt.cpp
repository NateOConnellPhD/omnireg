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

inline double Phi(double x) { return 0.5 * std::erfc(-x * M_SQRT1_2); }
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
  std::vector<char> deg;                 // degenerate rows: a linear combination of the earlier variables (singular R)
  std::vector<char> draw;                // rows whose variable is drawn from the cube (needed by a later row)
  std::vector<std::vector<int>> fold;    // fold[j]: degenerate rows whose last nonzero coefficient is on variable j
  int ndraw = 0; double df; STable st;
};

// integrand at a point w of [0,1]^(k - 1 + (df > 0))
double integrand(const Box& B, const double* w, std::vector<double>& y) {
  const int k = B.k; int iw = 0;
  double s = 1.0;
  if (B.df > 0) { double u = std::min(std::max(w[iw++], 1e-16), 1 - 1e-16); s = B.st.at(Qnorm(u)); }
  double f = 1.0;
  for (int i = 0; i < k; ++i) {
    if (B.deg[i]) { y[i] = 0; continue; }    // folded into the limits of its last variable (below)
    double sh = 0; for (int j = 0; j < i; ++j) sh += B.C[i * k + j] * y[j];
    const double cii = B.C[i * k + i];
    double zl = std::isfinite(B.a[i]) ? (B.a[i] * s - sh) / cii : -INFINITY, zh = std::isfinite(B.b[i]) ? (B.b[i] * s - sh) / cii : INFINITY;
    // each degenerate row whose last variable is this one bounds it, given the earlier variables
    for (const int r : B.fold[i]) {
      double shr = 0; for (int j = 0; j < i; ++j) shr += B.C[r * k + j] * y[j];
      const double cr = B.C[r * k + i];
      const double l1 = std::isfinite(B.a[r]) ? (B.a[r] * s - shr) / cr : (cr > 0 ? -INFINITY : INFINITY);
      const double h1 = std::isfinite(B.b[r]) ? (B.b[r] * s - shr) / cr : (cr > 0 ? INFINITY : -INFINITY);
      if (cr > 0) { zl = std::max(zl, l1); zh = std::min(zh, h1); } else { zl = std::max(zl, h1); zh = std::min(zh, l1); }
    }
    if (!(zh > zl)) return 0.0;
    const double lo = Phi(zl), hi = Phi(zh);
    const double d = hi - lo; if (d <= 0) return 0.0;
    f *= d;
    if (B.draw[i]) { double u = lo + w[iw++] * d; u = std::min(std::max(u, 1e-300), 1 - 1e-16); y[i] = Qnorm(u); }
  }
  return f;
}

bool isprime(int n) { if (n < 2) return false; for (int d = 2; d * d <= n; ++d) if (n % d == 0) return false; return true; }


// the reordered Cholesky factor of R with the degenerate rows marked and folded (returns false when some degenerate
// row with no variables lies outside its interval, so that the probability is 0)
bool build_box(Box& B, const std::vector<double>& lower, const std::vector<double>& upper, const NumericMatrix& corr, double df) {
  const int k = lower.size();
  // order: the variable with the narrowest expected interval first (conditional limits given the ones placed)
  std::vector<int> ord(k); for (int i = 0; i < k; ++i) ord[i] = i;
  std::vector<double> Rm(k * k); for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) Rm[i * k + j] = corr(i, j);
  // A singular R (contrasts that are linear combinations of others, as all pairwise differences of k means) leaves
  // conditional variances of zero: such a variable is a fixed combination of the ones placed before it, so its
  // interval becomes a constraint on them, and it gets no column and no variable of the cube (Genz and Bretz 2009,
  // section 2.3.3). Variables with positive conditional variance are placed first.
  const double degtol = 1e-10;
  std::vector<double> C(k * k, 0.0), a(k), b(k), yexp(k, 0.0);
  std::vector<char> deg(k, 0);
  for (int i = 0; i < k; ++i) {
    // choose among ord[i..] the one with the smallest conditional probability, among the non-degenerate ones
    int best = -1; double bp = 2;
    for (int m = i; m < k; ++m) { const int v = ord[m];
      double var = Rm[v * k + v], sh = 0;
      // conditional variance and mean shift given the placed variables (Cholesky rows of the placed ones)
      std::vector<double> c(i, 0.0);
      for (int j = 0; j < i; ++j) { if (deg[j]) continue; double s2 = Rm[v * k + ord[j]]; for (int l = 0; l < j; ++l) s2 -= c[l] * C[j * k + l]; c[j] = s2 / C[j * k + j]; var -= c[j] * c[j]; sh += c[j] * yexp[j]; }
      if (var <= degtol * Rm[v * k + v]) continue;
      const double sd = std::sqrt(var);
      const double lo = std::isfinite(lower[v]) ? Phi((lower[v] - sh) / sd) : 0.0, hi = std::isfinite(upper[v]) ? Phi((upper[v] - sh) / sd) : 1.0;
      if (hi - lo < bp) { bp = hi - lo; best = m; } }
    if (best < 0) best = i;                   // every remaining variable is degenerate
    std::swap(ord[i], ord[best]);
    const int v = ord[i];
    double var = Rm[v * k + v];
    for (int j = 0; j < i; ++j) { if (deg[j]) { C[i * k + j] = 0; continue; }
      double s2 = Rm[v * k + ord[j]]; for (int l = 0; l < j; ++l) s2 -= C[i * k + l] * C[j * k + l]; C[i * k + j] = s2 / C[j * k + j]; var -= C[i * k + j] * C[i * k + j]; }
    a[i] = lower[v]; b[i] = upper[v];
    if (var <= degtol * Rm[v * k + v]) { deg[i] = 1; C[i * k + i] = 0; yexp[i] = 0; continue; }
    C[i * k + i] = std::sqrt(var);
    // expected value of the truncated normal for the next choices
    double sh = 0; for (int j = 0; j < i; ++j) sh += C[i * k + j] * yexp[j];
    const double cii = C[i * k + i];
    const double al = std::isfinite(a[i]) ? (a[i] - sh) / cii : -40, be = std::isfinite(b[i]) ? (b[i] - sh) / cii : 40;
    const double pa = Phi(al), pb = Phi(be);
    yexp[i] = pb - pa > 1e-300 ? (R::dnorm(al, 0, 1, 0) - R::dnorm(be, 0, 1, 0)) / (pb - pa) : (al + be) / 2;
  }
  B.k = k; B.a = a; B.b = b; B.C = C; B.df = df; B.deg = deg; if (df > 0) B.st.build(df);
  // each degenerate row bounds the last variable it involves; one that involves none is a constant 0, inside its
  // interval or not
  B.fold.assign(k, std::vector<int>()); std::vector<int> last(k, -1);
  for (int r = 0; r < k; ++r) { if (!deg[r]) continue;
    double mx = 0; for (int j = 0; j < r; ++j) mx = std::max(mx, std::fabs(C[r * k + j]));
    for (int j = 0; j < r; ++j) if (std::fabs(C[r * k + j]) > 1e-12 * mx && !deg[j]) last[r] = j; else if (std::fabs(C[r * k + j]) <= 1e-12 * mx) C[r * k + j] = 0;
    if (last[r] < 0) { if ((std::isfinite(a[r]) && a[r] > 0) || (std::isfinite(b[r]) && b[r] < 0)) return false; }
    else B.fold[last[r]].push_back(r); }
  B.C = C;
  // a variable is drawn from the cube when a later row, or a degenerate row folded into a later variable, uses it
  B.draw.assign(k, 0); B.ndraw = 0;
  for (int j = 0; j < k; ++j) { if (deg[j]) continue;
    for (int i = j + 1; i < k && !B.draw[j]; ++i) if (C[i * k + j] != 0 && (!deg[i] || last[i] > j)) B.draw[j] = 1;
    B.ndraw += B.draw[j]; }
  return true;
}

// Lattice estimates of several integrals that share one box structure: the box limits of integral m are those of B
// scaled by cs[m] (cs[m] = 1 for B's own limits). The points are shared; integral m stops taking points once three
// standard errors over the random shifts fall below tol[m]. Returns the estimates and their errors.
void lattice(const Box& B0, const std::vector<double>& cs, const std::vector<double>& tol, long maxpts, std::vector<double>& est, std::vector<double>& err) {
  const int nthreads = omni_threads_get(); (void)nthreads;
  const int k = B0.k, nm = cs.size(), dim = B0.ndraw + (B0.df > 0 ? 1 : 0);
  est.assign(nm, 0.0); err.assign(nm, 0.0);
  std::vector<Box> Bs(nm, B0);
  for (int m = 0; m < nm; ++m) for (int i = 0; i < k; ++i) { Bs[m].a[i] = B0.a[i] * cs[m]; Bs[m].b[i] = B0.b[i] * cs[m]; }
  if (dim == 0) { std::vector<double> y(k); for (int m = 0; m < nm; ++m) est[m] = integrand(Bs[m], nullptr, y); return; }
  // Richtmyer generators sqrt(prime) for each dimension
  std::vector<double> q(dim); { int p = 2; for (int d = 0; d < dim; ++d) { while (!isprime(p)) ++p; q[d] = std::fmod(std::sqrt((double)p), 1.0); ++p; } }
  const int nshift = 12; SplitMix rng(0x5EEDULL + (uint64_t)k * 1315423911ULL);
  std::vector<double> shift(nshift * dim); for (auto& v : shift) v = rng.next();
  std::vector<double> sums(nshift * nm, 0.0); std::vector<char> active(nm, 1);
  long n = 0, nn = 251; int nact = nm;
  while (nact > 0) {
    std::vector<int> act; for (int m = 0; m < nm; ++m) if (active[m]) act.push_back(m);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
    for (int sh = 0; sh < nshift; ++sh) {
      std::vector<double> wl(dim), yl(k), s(act.size(), 0.0);
      for (long j = n + 1; j <= nn; ++j) {
        for (int d = 0; d < dim; ++d) { double x = std::fmod(j * q[d] + shift[sh * dim + d], 1.0); wl[d] = std::fabs(2 * x - 1); }   // baker's transformation
        for (size_t t = 0; t < act.size(); ++t) s[t] += integrand(Bs[act[t]], wl.data(), yl);
      }
      for (size_t t = 0; t < act.size(); ++t) sums[sh * nm + act[t]] += s[t];
    }
    n = nn;
    for (const int m : act) {
      double mu = 0; for (int sh = 0; sh < nshift; ++sh) mu += sums[sh * nm + m] / n; mu /= nshift;
      double v = 0; for (int sh = 0; sh < nshift; ++sh) { double d = sums[sh * nm + m] / n - mu; v += d * d; } v /= (nshift * (nshift - 1.0));
      est[m] = std::min(std::max(mu, 0.0), 1.0); err[m] = 3 * std::sqrt(v);
      if (err[m] <= tol[m] || n * nshift >= maxpts) { active[m] = 0; --nact; }
    }
    nn = (long)(nn * 1.5) + 1;
  }
}

// upper tail of the t (df > 0) or normal (df = 0) distribution
inline double Qt(double x, double df) { return df > 0 ? R::pt(x, df, 0, 0) : 0.5 * std::erfc(x * M_SQRT1_2); }
inline double QtInv(double p, double df) { return df > 0 ? R::qt(p, df, 0, 0) : R::qnorm(p, 0, 1, 0, 0); }

// P(|T1| > c, |T2| > c) for a standard bivariate t (normal for df = 0) with correlation rho. Given T1 = x, T2 is
// rho x + sigma(x) T' with T' a t on df + 1 degrees of freedom and sigma(x)^2 = (1 - rho^2)(df + x^2)/(df + 1) (normal:
// T' normal, sigma^2 = 1 - rho^2). By symmetry the probability is 2 int_c^inf f(x) [Q((c - rho x)/sigma) +
// Q((c + rho x)/sigma)] dx, computed on the scale v = Q(x)/Q(c) by Gauss-Legendre nodes xs (precomputed per c).
double biv_tail(double c, double rho, double df, double qc, const std::vector<double>& xs, const std::vector<double>& ws) {
  if (std::fabs(rho) >= 1 - 1e-12) return 2 * qc;
  const double df1 = df > 0 ? df + 1 : 0, r2 = 1 - rho * rho; double s = 0;
  for (size_t i = 0; i < xs.size(); ++i) { const double x = xs[i];
    const double sg = df > 0 ? std::sqrt(r2 * (df + x * x) / df1) : std::sqrt(r2);
    s += ws[i] * (Qt((c - rho * x) / sg, df1) + Qt((c + rho * x) / sg, df1)); }
  return 2 * qc * s;
}

// P(|T_i| <= c_m for all i) when R = Lam Lam' + diag(psi) (psi > 0): given the m common factors Z and the scale s the
// variables are independent, so the probability is the expectation over Z and s of a product of normal interval
// probabilities, a lattice integral over m (+ 1 for the t) dimensions; same points and stopping rule as lattice()
void factor_lattice(const std::vector<double>& Lam, int m, const std::vector<double>& psi, double df, const STable& st,
                    const std::vector<double>& cs, const std::vector<double>& tol, long maxpts, std::vector<double>& est, std::vector<double>& err) {
  const int nthreads = omni_threads_get(); (void)nthreads;
  const int k = psi.size(), nm = cs.size(), dim = m + (df > 0 ? 1 : 0);
  est.assign(nm, 0.0); err.assign(nm, 0.0);
  std::vector<double> isd(k); for (int i = 0; i < k; ++i) isd[i] = 1 / std::sqrt(psi[i]);
  std::vector<double> q(dim); { int p = 2; for (int d = 0; d < dim; ++d) { while (!isprime(p)) ++p; q[d] = std::fmod(std::sqrt((double)p), 1.0); ++p; } }
  const int nshift = 12; SplitMix rng(0xFAC7ULL + (uint64_t)k * 2654435761ULL);
  std::vector<double> shift(nshift * dim); for (auto& v : shift) v = rng.next();
  std::vector<double> sums(nshift * nm, 0.0); std::vector<char> active(nm, 1);
  long n = 0, nn = 127; int nact = nm;
  while (nact > 0) {
    std::vector<int> act; for (int j = 0; j < nm; ++j) if (active[j]) act.push_back(j);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
    for (int sh = 0; sh < nshift; ++sh) {
      std::vector<double> z(m), mu(k), acc(act.size(), 0.0);
      for (long j = n + 1; j <= nn; ++j) {
        double s = 1;
        for (int d = 0; d < dim; ++d) { double x = std::fmod(j * q[d] + shift[sh * dim + d], 1.0); x = std::fabs(2 * x - 1);
          x = std::min(std::max(x, 1e-300), 1 - 1e-16); const double zz = Qnorm(x); if (d < m) z[d] = zz; else s = st.at(zz); }
        for (int i = 0; i < k; ++i) { double v = 0; for (int l = 0; l < m; ++l) v += Lam[i * m + l] * z[l]; mu[i] = v; }
        for (size_t t = 0; t < act.size(); ++t) { const double cc = cs[act[t]] * s; double f = 1;
          for (int i = 0; i < k && f > 0; ++i) f *= 0.5 * (std::erfc((mu[i] - cc) * isd[i] * M_SQRT1_2) - std::erfc((mu[i] + cc) * isd[i] * M_SQRT1_2));
          acc[t] += f; }
      }
      for (size_t t = 0; t < act.size(); ++t) sums[sh * nm + act[t]] += acc[t];
    }
    n = nn;
    for (const int j : act) {
      double mu = 0; for (int sh = 0; sh < nshift; ++sh) mu += sums[sh * nm + j] / n; mu /= nshift;
      double v = 0; for (int sh = 0; sh < nshift; ++sh) { double d = sums[sh * nm + j] / n - mu; v += d * d; } v /= (nshift * (nshift - 1.0));
      est[j] = std::min(std::max(mu, 0.0), 1.0); err[j] = 3 * std::sqrt(v);
      if (err[j] <= tol[j] || n * nshift >= maxpts) { active[j] = 0; --nact; }
    }
    nn = (long)(nn * 1.5) + 1;
  }
}

// monotone cubic (Fritsch and Carlson 1980) interpolation of y(x) on increasing x
double pchip(const std::vector<double>& x, const std::vector<double>& y, double t) {
  const int n = x.size(); if (n == 1) return y[0];
  int i = std::upper_bound(x.begin(), x.end(), t) - x.begin() - 1; i = std::max(0, std::min(n - 2, i));
  auto slope = [&](int j) { return (y[j + 1] - y[j]) / (x[j + 1] - x[j]); };
  auto deriv = [&](int j) { if (j == 0) return slope(0); if (j == n - 1) return slope(n - 2);
    const double a = slope(j - 1), b = slope(j); if (a * b <= 0) return 0.0;
    const double h0 = x[j] - x[j - 1], h1 = x[j + 1] - x[j], w1 = 2 * h1 + h0, w2 = h1 + 2 * h0; return (w1 + w2) / (w1 / a + w2 / b); };
  const double h = x[i + 1] - x[i], u = (t - x[i]) / h, d0 = deriv(i), d1 = deriv(i + 1);
  const double h00 = (1 + 2 * u) * (1 - u) * (1 - u), h10 = u * (1 - u) * (1 - u), h01 = u * u * (3 - 2 * u), h11 = u * u * (u - 1);
  return h00 * y[i] + h10 * h * d0 + h01 * y[i + 1] + h11 * h * d1;
}
}

// [[Rcpp::export]]
NumericVector pmvt_cpp(NumericVector lower, NumericVector upper, NumericMatrix corr, double df, double abseps = 1e-4, int maxpts = 20000000) {
  const int k = lower.size();
  if (k == 0) return NumericVector::create(1.0, 0.0);
  Box B; if (!build_box(B, as<std::vector<double>>(lower), as<std::vector<double>>(upper), corr, df)) return NumericVector::create(0.0, 0.0);
  std::vector<double> est, err; lattice(B, {1.0}, {abseps}, maxpts, est, err);
  return NumericVector::create(est[0], err[0]);
}

// Adjusted p values P(max_j |T_j| >= t_i) and the critical value c with P(max_j |T_j| <= c) = level, for a
// multivariate t (normal for df = 0) with correlation R. Each p value lies between the unadjusted p and Sidak's
// bound 1 - (1 - p)^k (Sidak 1967; for the t by the association inequality over the common scale); where these agree to
// the tolerance no integral is needed. A small p value is bracketed by the degree-two bounds of inclusion-exclusion,
// Hunter's (1976) spanning-tree upper bound and Dawson and Sankoff's (1967) lower bound, from exact bivariate
// probabilities; where they agree to half a percent their midpoint is used. The rest, and the critical value, come from
// the lattice rule with shared points, the tolerance tol = min(1e-3, max(abseps, p / 100)) relative to the size of p;
// with more than 16 such thresholds the probability is computed on a grid of c (shared points make it a smooth increasing
// function of c) and interpolated by monotone cubics. With R = Lam Lam' + diag(psi) (lam, psi given) the integrals are
// over the m common factors and the scale only, the variables being independent given them.
// [[Rcpp::export]]
List mvt_adjust_cpp(NumericVector tabs, NumericMatrix corr, double df, double level, double abseps = 1e-4, int maxpts = 20000000,
                    Nullable<NumericMatrix> lam = R_NilValue, Nullable<NumericVector> psi = R_NilValue) {
  const int k = corr.nrow(), nt = tabs.size();
  NumericVector p(nt); double crit = NA_REAL;
  auto praw_of = [&](double c) { return std::min(1.0, 2 * Qt(c, df)); };
  auto sidak_of = [&](double c) { const double pr = praw_of(c); return pr >= 1 ? 1.0 : -std::expm1(k * std::log1p(-pr)); };
  // Gauss-Legendre nodes on (0, 1)
  const int ngl = 48; std::vector<double> gx(ngl), gw(ngl);
  { for (int i = 0; i < ngl; ++i) { double z = std::cos(M_PI * (i + 0.75) / (ngl + 0.5)), pp = 0, dz = 1;
      for (int it = 0; it < 100 && std::fabs(dz) > 1e-15; ++it) { double p0 = 1, p1 = 0; for (int j = 0; j < ngl; ++j) { double p2 = p1; p1 = p0; p0 = ((2 * j + 1) * z * p1 - j * p2) / (j + 1); }
        pp = ngl * (z * p0 - p1) / (z * z - 1); dz = p0 / pp; z -= dz; }
      gx[i] = (1 - z) / 2; gw[i] = 1 / ((1 - z * z) * pp * pp); } }
  // the degree-two bounds of P(max |T_j| > c): {lower, upper}
  auto bounds = [&](double c) -> std::pair<double, double> {
    const double qc = Qt(c, df), S1 = k * 2 * qc;
    std::vector<double> xs(ngl); for (int i = 0; i < ngl; ++i) xs[i] = QtInv(gx[i] * qc, df);
    std::vector<double> P(k * k, 0.0); double S2 = 0;
    for (int i = 0; i < k; ++i) for (int j = i + 1; j < k; ++j) { const double v = biv_tail(c, corr(i, j), df, qc, xs, gw); P[i * k + j] = P[j * k + i] = v; S2 += v; }
    // maximum spanning tree (Prim)
    std::vector<char> in(k, 0); std::vector<double> best(k, -1); in[0] = 1; for (int j = 1; j < k; ++j) best[j] = P[j];
    double T = 0;
    for (int it = 1; it < k; ++it) { int b = -1; for (int j = 0; j < k; ++j) if (!in[j] && (b < 0 || best[j] > best[b])) b = j;
      in[b] = 1; T += best[b]; for (int j = 0; j < k; ++j) if (!in[j] && P[b * k + j] > best[j]) best[j] = P[b * k + j]; }
    const double up = std::min(1.0, S1 - T);
    double lo = 0; if (S1 > 0) { const double m = 1 + std::floor(2 * S2 / S1); lo = 2 * S1 / (m + 1) - 2 * S2 / (m * (m + 1)); }
    return {std::max(lo, praw_of(c)), std::min(up, sidak_of(c))};
  };
  // A small p value to relative accuracy: P(max |T_j| > c) = sum_j P(|T_j| > c, |T_l| <= c for l < j), and each term is
  // 2 P(T_j > c, |T_l| <= c for l < j) by the symmetry of the distribution and of the box under T -> -T. The tail
  // variable has the smallest probability, so the box ordering takes it first and its probability factors out of the
  // integrand: each term is estimated to a tolerance relative to the lower bound plo (1%, 3% below 1e-4, where the
  // value only has to show its order).
  auto tail_union = [&](double c, double plo) {
    double tot = 0; const double tolj = (plo >= 1e-4 ? 0.01 : 0.03) * std::max(plo, 1e-300) / std::sqrt((double)k);
    for (int j = 0; j < k; ++j) {
      const int kj = j + 1; NumericMatrix Rj(kj, kj); std::vector<int> id(kj); id[0] = j; for (int l = 0; l < j; ++l) id[l + 1] = l;
      for (int a1 = 0; a1 < kj; ++a1) for (int b1 = 0; b1 < kj; ++b1) Rj(a1, b1) = corr(id[a1], id[b1]);
      std::vector<double> lo(kj, -c), hi(kj, c); lo[0] = c; hi[0] = R_PosInf;
      Box Bj; if (!build_box(Bj, lo, hi, Rj, df)) continue;
      std::vector<double> est, err; lattice(Bj, {1.0}, {tolj}, std::min((long)maxpts, 3000000L), est, err); tot += 2 * est[0];
    }
    return tot;
  };
  // reference box at the Sidak critical value, for the variable order
  const double cs_sidak = QtInv((1 - std::pow(level, 1.0 / k)) / 2, df), c1 = QtInv((1 - level) / 2, df);
  std::vector<double> lo1(k, -1.0), hi1(k, 1.0);
  Box B; std::vector<double> lo0(k, -cs_sidak), hi0(k, cs_sidak);
  const bool fac = lam.isNotNull() && psi.isNotNull();
  int mf = 0; std::vector<double> Lv, pv; STable st;
  if (fac) { NumericMatrix L(lam); NumericVector ps(psi); mf = L.ncol(); Lv.resize(k * mf); for (int i = 0; i < k; ++i) for (int l = 0; l < mf; ++l) Lv[i * mf + l] = L(i, l);
    pv = as<std::vector<double>>(ps); if (df > 0) st.build(df); }
  else { build_box(B, lo0, hi0, corr, df); for (int i = 0; i < k; ++i) { B.a[i] = -1; B.b[i] = 1; } }   // unit limits, scaled per integral
  auto cdf = [&](const std::vector<double>& cs, const std::vector<double>& tl, std::vector<double>& est, std::vector<double>& err) {
    if (fac) factor_lattice(Lv, mf, pv, df, st, cs, tl, maxpts, est, err); else lattice(B, cs, tl, maxpts, est, err); };
  // p values
  std::vector<double> ucs, utol; std::vector<int> map(nt, -1);
  for (int i = 0; i < nt; ++i) {
    const double t = std::fabs(tabs[i]);
    if (!std::isfinite(t)) { p[i] = std::isnan(t) ? NA_REAL : 0.0; continue; }
    const double lo = praw_of(t), up = sidak_of(t), tol = std::min(1e-3, std::max(abseps, lo / 100));
    if (up - lo <= std::min(tol, 0.005 * up)) { p[i] = (lo + up) / 2; continue; }
    if (up < 0.02 || std::min(1.0, k * lo) < 0.05) { auto bb = bounds(t); if (bb.second - bb.first <= 0.005 * bb.second) { p[i] = (bb.first + bb.second) / 2; continue; }
      if (bb.second < 0.02 && k <= 30) { p[i] = std::min(bb.second, std::max(bb.first, tail_union(t, bb.first))); continue; } }
    int f = -1; for (size_t u = 0; u < ucs.size(); ++u) if (ucs[u] == t) f = u;
    if (f < 0) { ucs.push_back(t); utol.push_back(tol); f = ucs.size() - 1; } else utol[f] = std::min(utol[f], tol);
    map[i] = f;
  }
  if (ucs.size() > 16) {
    // many thresholds: the probability on a grid (shared points, so a smooth increasing function of c), interpolated
    double tlo = *std::min_element(ucs.begin(), ucs.end()), thi = *std::max_element(ucs.begin(), ucs.end());
    const int ng = std::max(8, std::min(32, (int)std::ceil((thi - tlo) / 0.1) + 1));
    std::vector<double> g(ng), tl(ng), est, err;
    for (int j = 0; j < ng; ++j) { g[j] = ng == 1 ? tlo : tlo + (thi - tlo) * j / (ng - 1.0); tl[j] = std::min(1e-3, std::max(abseps, praw_of(g[j]) / 100)); }
    cdf(g, tl, est, err);
    for (int j = 1; j < ng; ++j) est[j] = std::max(est[j], est[j - 1]);
    for (int i = 0; i < nt; ++i) if (map[i] >= 0) { const double c = ucs[map[i]]; p[i] = std::min(sidak_of(c), std::max(praw_of(c), 1 - pchip(g, est, c))); }
  } else if (ucs.size()) { std::vector<double> est, err; cdf(ucs, utol, est, err);
    for (int i = 0; i < nt; ++i) if (map[i] >= 0) p[i] = std::min(sidak_of(ucs[map[i]]), std::max(praw_of(ucs[map[i]]), 1 - est[map[i]])); }
  // critical value: P(max |T| <= c) = level lies in [c1, Sidak]; a coarse root, then a grid around it with shared points
  if (k == 1) crit = c1;
  else if (std::isfinite(level) && level > 0 && level < 1) {
    auto F = [&](double c, double tol) { std::vector<double> est, err; cdf({c}, {tol}, est, err); return est[0]; };
    double a = c1, b = cs_sidak, fa = F(a, 2e-3) - level, fb = F(b, 2e-3) - level;
    if (fb <= 0) crit = b; else if (fa >= 0) crit = a;
    else {
      double c0 = a; int side = 0;                                       // regula falsi (Illinois) on coarse estimates
      for (int it = 0; it < 40 && b - a > 1e-6; ++it) { c0 = (a * fb - b * fa) / (fb - fa); const double fc = F(c0, 2e-3) - level;
        if (fc > 0) { b = c0; fb = fc; if (side == -1) fa /= 2; side = -1; } else { a = c0; fa = fc; if (side == 1) fb /= 2; side = 1; }
        if (std::fabs(fc) < 2e-3) break; }
      // a grid around the coarse root at the full tolerance with shared points, so that the estimates are a smooth
      // increasing function of c; the root by cubic inverse interpolation on the four grid points around it
      double h = 0.02 * std::max(b - a, 1e-3);
      { const double d0 = F(c0 + 0.05, 2e-3) - F(c0 - 0.05, 2e-3); if (d0 > 0) h = 3e-3 / (d0 / 0.1); }
      for (int rep = 0; rep < 6 && !std::isfinite(crit); ++rep) {
        std::vector<double> g, tl; for (int j = -2; j <= 2; ++j) { g.push_back(c0 + j * h); tl.push_back(abseps); }
        std::vector<double> est, err; cdf(g, tl, est, err);
        int hit = -1; for (int j = 0; j + 1 < (int)g.size(); ++j) if (est[j] <= level && est[j + 1] >= level) { hit = j; break; }
        if (hit < 0) { c0 = est.back() < level ? g.back() + 2 * h : g.front() - 2 * h; h *= 1.5; continue; }
        int j0 = std::max(0, std::min((int)g.size() - 4, hit - 1)); bool mono = true;
        for (int j = j0; j < j0 + 3; ++j) if (!(est[j + 1] > est[j])) mono = false;
        if (mono) { crit = 0; for (int j = j0; j < j0 + 4; ++j) { double w = 1; for (int l = j0; l < j0 + 4; ++l) if (l != j) w *= (level - est[l]) / (est[j] - est[l]); crit += w * g[j]; }
          if (!(crit >= g[hit] && crit <= g[hit + 1])) mono = false; }
        if (!mono) { const double d = est[hit + 1] - est[hit]; crit = d > 0 ? g[hit] + (level - est[hit]) / d * h : g[hit]; }
      }
      if (!std::isfinite(crit)) crit = c0;
    }
  }
  return List::create(_["p"] = p, _["crit"] = crit);
}

// P(|X_i| <= x for all i), X ~ N(0, Lam Lam' + diag(psi)), at each x of xs: the tensor Gauss-Hermite rule over the m
// common factors (nodes zs[[l]], weights ws[[l]] on N(0, 1) for factor l), given which the X_i are independent;
// products of weights below 1e-15 of the largest are dropped
// [[Rcpp::export]]
NumericVector factor_grid_cpp(NumericVector xs, NumericMatrix lam, NumericVector psi, List zs, List ws) {
  const int nthreads = omni_threads_get(); (void)nthreads;
  const int k = lam.nrow(), m = lam.ncol(), nx = xs.size();
  std::vector<std::vector<double>> Z(m), W(m); double wmax = 1;
  for (int l = 0; l < m; ++l) { Z[l] = as<std::vector<double>>(zs[l]); W[l] = as<std::vector<double>>(ws[l]); wmax *= *std::max_element(W[l].begin(), W[l].end()); }
  std::vector<double> pts, pw; std::vector<int> idx(m, 0);
  while (true) {
    double ww = 1; for (int l = 0; l < m; ++l) ww *= W[l][idx[l]];
    if (ww > 1e-15 * wmax) { for (int l = 0; l < m; ++l) pts.push_back(Z[l][idx[l]]); pw.push_back(ww); }
    int l = 0; while (l < m && ++idx[l] == (int)Z[l].size()) { idx[l] = 0; ++l; } if (l == m) break;
  }
  const int np = pw.size();
  std::vector<double> isd(k); for (int i = 0; i < k; ++i) isd[i] = M_SQRT1_2 / std::sqrt(psi[i]);
  std::vector<double> mu((size_t)np * k);
  for (int p = 0; p < np; ++p) for (int i = 0; i < k; ++i) { double v = 0; for (int l = 0; l < m; ++l) v += lam(i, l) * pts[p * m + l]; mu[(size_t)p * k + i] = v * isd[i]; }
  std::vector<double> xv = as<std::vector<double>>(xs), out(nx, 0.0);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
  for (int t = 0; t < nx; ++t) { double tot = 0;
    for (int p = 0; p < np; ++p) { double f = 1; const double* mp = &mu[(size_t)p * k];
      for (int i = 0; i < k && f > 1e-300; ++i) { const double c = xv[t] * isd[i]; f *= 0.5 * (std::erfc(mp[i] - c) - std::erfc(mp[i] + c)); }
      tot += pw[p] * f; }
    out[t] = tot; }
  return wrap(out);
}

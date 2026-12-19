// omnireg: small vectorized kernels used by predict(), simulate() and residuals().

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>

// eta + sum over terms of rowSums(Xt_t * B_t[codes_t, ]) ; codes are 0-based, NA (new level) adds 0
// [[Rcpp::export]]
Rcpp::NumericVector re_eta_add(Rcpp::NumericVector eta, Rcpp::List codesL, Rcpp::List XtL, Rcpp::List BL) {
  Rcpp::NumericVector out = Rcpp::clone(eta);
  const R_xlen_t n = out.size();
  for (R_xlen_t t = 0; t < codesL.size(); ++t) {
    Rcpp::IntegerVector cd = codesL[t]; Rcpp::NumericMatrix Xt = XtL[t]; Rcpp::NumericMatrix B = BL[t];
    const int k = Xt.ncol(), L = B.nrow();
    if (cd.size() != n || Xt.nrow() != n || B.ncol() != k) Rcpp::stop("re_eta_add: dimension mismatch");
    const double* x = Xt.begin(); const double* b = B.begin(); const int* c = cd.begin(); double* o = out.begin();
    for (int a = 0; a < k; ++a) { const double* xa = x + (size_t)a * n; const double* ba = b + (size_t)a * L;
      for (R_xlen_t i = 0; i < n; ++i) { int l = c[i]; if (l == NA_INTEGER || l < 0 || l >= L) continue; o[i] += xa[i] * ba[l]; } }
  }
  return out;
}

// rowSums((L %*% V) * L) without forming L %*% V for very long L: quadratic forms row by row
// [[Rcpp::export]]
Rcpp::NumericVector row_quad(const Eigen::Map<Eigen::MatrixXd> L, const Eigen::Map<Eigen::MatrixXd> V) {
  const Eigen::Index n = L.rows(), p = L.cols();
  Rcpp::NumericVector out(n);
  Eigen::LLT<Eigen::MatrixXd> llt(V);
  if (llt.info() == Eigen::Success) {           // ||R l||^2 with V = R'R: one triangular product per block of rows
    Eigen::MatrixXd U = llt.matrixU();
    const Eigen::Index blk = 4096;
    for (Eigen::Index s = 0; s < n; s += blk) { Eigen::Index m = std::min(blk, n - s);
      Eigen::MatrixXd T = L.middleRows(s, m) * U.transpose();
      for (Eigen::Index i = 0; i < m; ++i) out[s + i] = T.row(i).squaredNorm(); }
    return out;
  }
  const Eigen::Index blk = 4096;
  for (Eigen::Index s = 0; s < n; s += blk) { Eigen::Index m = std::min(blk, n - s);
    Eigen::MatrixXd T = L.middleRows(s, m) * V;
    for (Eigen::Index i = 0; i < m; ++i) out[s + i] = T.row(i).dot(L.row(s + i)); }
  (void)p;
  return out;
}

// k nearest neighbours by exhaustive search (used by the basis-dimension check on a subsample of rows).
// Insertion into a short sorted list (no std::sort: an instantiation of it here slowed the engine's block
// factorization through the shared library).
// [[Rcpp::export]]
Rcpp::IntegerMatrix knn_brute(Rcpp::NumericMatrix X, int k) {
  const int n = X.nrow(), d = X.ncol();
  Rcpp::IntegerMatrix out(n, k);
  std::vector<double> xr((size_t)n * d);
  for (int i = 0; i < n; ++i) for (int j = 0; j < d; ++j) xr[(size_t)i * d + j] = X(i, j);
  std::vector<double> bd(k); std::vector<int> bj(k);
  for (int i = 0; i < n; ++i) {
    int nb = 0;
    const double* xi = &xr[(size_t)i * d];
    for (int j = 0; j < n; ++j) { if (j == i) continue;
      const double* xj = &xr[(size_t)j * d]; double s = 0;
      for (int a = 0; a < d; ++a) { double t = xi[a] - xj[a]; s += t * t; }
      if (nb < k) { int p = nb++; while (p > 0 && bd[p - 1] > s) { bd[p] = bd[p - 1]; bj[p] = bj[p - 1]; --p; } bd[p] = s; bj[p] = j; }
      else if (s < bd[k - 1]) { int p = k - 1; while (p > 0 && bd[p - 1] > s) { bd[p] = bd[p - 1]; bj[p] = bj[p - 1]; --p; } bd[p] = s; bj[p] = j; }
    }
    for (int a = 0; a < k; ++a) out(i, a) = a < nb ? bj[a] + 1 : NA_INTEGER;
  }
  return out;
}

// One pass over the simulations S (n x nsim) for the simulated quantile residuals and their tests: per observation
// the shares of simulations below and at-or-below y; per simulation the variance of S - fitted and the number of
// zeros; the observations beyond every simulation; and whether S and y hold integers only.
// [[Rcpp::export]]
Rcpp::List sim_stats(Rcpp::NumericMatrix S, Rcpp::NumericVector y, Rcpp::NumericVector fitted) {
  const int n = S.nrow(), ns = S.ncol();
  if (y.size() != n || fitted.size() != n) Rcpp::stop("sim_stats: dimension mismatch");
  std::vector<int> below(n, 0), atb(n, 0);
  Rcpp::NumericVector spread(ns), zeros(ns);
  bool integer = true;
  const double* yv = y.begin(); const double* fv = fitted.begin();
  for (int i = 0; i < n && integer; ++i) integer = std::fabs(yv[i] - std::round(yv[i])) < 1e-10;
  for (int s = 0; s < ns; ++s) {
    const double* c = S.begin() + (size_t)s * n;
    double m = 0, ss = 0; int z = 0;
    for (int i = 0; i < n; ++i) {
      const double v = c[i];
      below[i] += v < yv[i]; atb[i] += v <= yv[i]; z += v == 0;
      if (integer && std::fabs(v - std::round(v)) >= 1e-10) integer = false;
      const double r = v - fv[i], d = r - m; m += d / (i + 1); ss += d * (r - m);      // Welford
    }
    spread[s] = n > 1 ? ss / (n - 1) : NA_REAL; zeros[s] = z;
  }
  Rcpp::NumericVector lo(n), hi(n); int outl = 0;
  for (int i = 0; i < n; ++i) { lo[i] = (double)below[i] / ns; hi[i] = (double)atb[i] / ns; outl += (atb[i] == 0) || (below[i] == ns); }
  // beyond every simulation: all S > y (none at or below) or all S < y
  return Rcpp::List::create(Rcpp::Named("lo") = lo, Rcpp::Named("hi") = hi, Rcpp::Named("spread") = spread, Rcpp::Named("zeros") = zeros,
                            Rcpp::Named("outliers") = outl, Rcpp::Named("integer") = integer);
}

// out + (Z b)_i for one random-effects term: row i adds sum_a Xt[i, a] * B[code_i, a] (codes 1-based; a missing
// code or value adds nothing). Returns a new vector.
// [[Rcpp::export]]
Rcpp::NumericVector re_contrib_add(Rcpp::NumericVector out, Rcpp::IntegerVector codes, Rcpp::NumericMatrix Xt, Rcpp::NumericMatrix B) {
  const R_xlen_t n = out.size(); const int k = Xt.ncol(), L = B.nrow();
  if (codes.size() != n || Xt.nrow() != n || B.ncol() != k) Rcpp::stop("re_contrib_add: dimensions");
  Rcpp::NumericVector o = Rcpp::clone(out);
  const int* cd = codes.begin(); const double* x = Xt.begin(); const double* b = B.begin(); double* op = o.begin();
  for (R_xlen_t i = 0; i < n; ++i) { const int c = cd[i]; if (c == NA_INTEGER || c < 1 || c > L) continue;
    double v = 0; for (int a = 0; a < k; ++a) v += x[i + a * n] * b[(c - 1) + (size_t)a * L];
    if (!std::isnan(v)) op[i] += v; }
  return o;
}

// Weighted least squares X'WX b = X'W z by one pass of the weighted cross-product kernel (starting values of GLM
// fits); NA where X'WX is not positive definite
#include "omni_la.h"
int omni_threads_get();
// [[Rcpp::export]]
Rcpp::NumericVector wls_cpp(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> w, const Eigen::Map<Eigen::VectorXd> z) {
  const int n = X.rows(), p = X.cols();
  Eigen::VectorXd wz = w.cwiseProduct(z);
  Eigen::MatrixXd S, G;
  omnila::wcross(X.data(), n, n, p, w.data(), wz.data(), n, 1, S, &G, n >= 20000 ? omni_threads_get() : 1);
  Eigen::LLT<Eigen::MatrixXd> ch(S);
  Rcpp::NumericVector out(p);
  if (ch.info() != Eigen::Success) { std::fill(out.begin(), out.end(), NA_REAL); return out; }
  Eigen::VectorXd b = ch.solve(G.col(0));
  for (int j = 0; j < p; ++j) out[j] = b[j];
  return out;
}

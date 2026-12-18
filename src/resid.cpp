// Block whitening for residual correlation structures: within each cluster c, A_c -> L_c^{-1} A_c with
// R_c = L_c L_c' and log|R| = sum_c log|R_c|. R_c is a submatrix of a full correlation matrix indexed by
// visit (kind 1: unstructured), a function of the lag between visit positions (kind 2: Toeplitz / ARMA),
// or a spatial correlation of the distances between coordinates (kind 3). Factors are cached by pattern.
#include <RcppEigen.h>
#include <map>
#include <vector>
#include <cmath>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
typedef Eigen::MatrixXd Mat;

static double spcor(int type, double d, double range, double nugget) {
  if (d <= 0) return 1.0;
  double r = d / range, v;
  switch (type) {
    case 1: v = std::exp(-r); break;                                  // exponential
    case 2: v = std::exp(-r * r); break;                              // gaussian
    case 3: v = r < 1 ? 1 - r : 0; break;                             // linear
    case 4: v = 1 / (1 + r * r); break;                               // rational quadratic
    case 5: v = r < 1 ? 1 - 1.5 * r + 0.5 * r * r * r : 0; break;     // spherical
    default: v = 0;
  }
  return (1 - nugget) * v;
}

// [[Rcpp::export]]
List rs_block_whiten(NumericMatrix A, IntegerVector ord, IntegerVector cstart, int kind, IntegerVector vis,
                     NumericMatrix Rfull, NumericVector acf, NumericMatrix coords, int sptype, double range, double nugget,
                     bool logdet_only = false) {
  const int n = A.nrow(), m = A.ncol(), nc = cstart.size() - 1;
  NumericMatrix W(logdet_only ? 0 : n, logdet_only ? 0 : m);
  double ld = 0;
  std::map<std::vector<int>, Mat> cache;
  bool ok = true;
  for (int c = 0; c < nc && ok; ++c) {
    const int a = cstart[c], b = cstart[c + 1], k = b - a;
    if (k == 0) continue;
    std::vector<int> rows(k);
    for (int j = 0; j < k; ++j) rows[j] = ord[a + j];
    Mat L;
    std::vector<int> key;
    bool cached = false;
    if (kind == 1 || kind == 2) {
      key.resize(k);
      for (int j = 0; j < k; ++j) key[j] = kind == 1 ? vis[rows[j]] : vis[rows[j]] - vis[rows[0]];
      auto it = cache.find(key);
      if (it != cache.end()) { L = it->second; cached = true; }
    }
    if (!cached) {
      Mat R(k, k);
      for (int i = 0; i < k; ++i) for (int j = 0; j <= i; ++j) {
        double v;
        if (kind == 1) v = Rfull(vis[rows[i]], vis[rows[j]]);
        else if (kind == 2) { int lag = std::abs(vis[rows[i]] - vis[rows[j]]); v = lag < acf.size() ? acf[lag] : 0.0; }
        else { double d2 = 0; for (int q = 0; q < coords.ncol(); ++q) { double dd = coords(rows[i], q) - coords(rows[j], q); d2 += dd * dd; }
               v = i == j ? 1.0 : spcor(sptype, std::sqrt(d2), range, nugget); }
        R(i, j) = R(j, i) = v;
      }
      Eigen::LLT<Mat> llt(R);
      if (llt.info() != Eigen::Success) { ok = false; break; }
      L = llt.matrixL();
      if (kind == 1 || kind == 2) cache[key] = L;
    }
    for (int j = 0; j < k; ++j) ld += 2 * std::log(L(j, j));
    if (!logdet_only) {
      Mat B(k, m);
      for (int j = 0; j < k; ++j) for (int q = 0; q < m; ++q) B(j, q) = A(rows[j], q);
      L.triangularView<Eigen::Lower>().solveInPlace(B);
      for (int j = 0; j < k; ++j) for (int q = 0; q < m; ++q) W(rows[j], q) = B(j, q);
    }
  }
  if (!ok) return List::create(_["W"] = R_NilValue, _["logdet"] = R_PosInf);
  return List::create(_["W"] = W, _["logdet"] = ld);
}

// REML / ML deviance of a gaussian model with residual covariance Sigma[v, v] for the visits v of each
// cluster (no random effects), with beta profiled, and its gradient with respect to the full visit
// covariance Sigma: d dev = sum_c tr(M_c d Sigma_c), M_c = Sigma_c^{-1} - a_c a_c' - [REML] B_c Phi B_c'.
// [[Rcpp::export]]
List visit_gls(NumericMatrix Sigma, NumericMatrix X, NumericVector y, IntegerVector vis, IntegerVector ord, IntegerVector cstart,
               bool reml, bool grad = true) {
  const int p = X.ncol(), T = Sigma.nrow(), nc = cstart.size() - 1;
  Mat S = Eigen::Map<Mat>(Sigma.begin(), T, T);
  struct Fac { Mat L, Si; };
  std::map<std::vector<int>, Fac> cache;
  Mat XtX = Mat::Zero(p, p); Eigen::VectorXd Xty = Eigen::VectorXd::Zero(p);
  double logdet = 0;
  std::vector<const Fac*> fac(nc);
  std::vector<std::vector<int>> rowsv(nc), visv(nc);
  for (int c = 0; c < nc; ++c) {
    const int a = cstart[c], k = cstart[c + 1] - a;
    std::vector<int> rows(k), v(k);
    for (int j = 0; j < k; ++j) { rows[j] = ord[a + j]; v[j] = vis[rows[j]]; }
    auto it = cache.find(v);
    if (it == cache.end()) {
      Mat Sc(k, k); for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) Sc(i, j) = S(v[i], v[j]);
      Eigen::LLT<Mat> llt(Sc);
      if (llt.info() != Eigen::Success) return List::create(_["deviance"] = R_PosInf);
      Fac f; f.L = llt.matrixL(); f.Si = llt.solve(Mat::Identity(k, k));
      it = cache.emplace(v, f).first;
    }
    fac[c] = &it->second; rowsv[c] = rows; visv[c] = v;
    const Mat& L = it->second.L;
    for (int j = 0; j < k; ++j) logdet += 2 * std::log(L(j, j));
    Mat Xc(k, p); Eigen::VectorXd yc(k);
    for (int j = 0; j < k; ++j) { yc[j] = y[rows[j]]; for (int q = 0; q < p; ++q) Xc(j, q) = X(rows[j], q); }
    Mat Xs = Xc; Eigen::VectorXd ys = yc;
    L.triangularView<Eigen::Lower>().solveInPlace(Xs); L.triangularView<Eigen::Lower>().solveInPlace(ys);
    XtX.noalias() += Xs.transpose() * Xs; Xty.noalias() += Xs.transpose() * ys;
  }
  Eigen::LLT<Mat> lx(XtX);
  if (lx.info() != Eigen::Success) return List::create(_["deviance"] = R_PosInf);
  Eigen::VectorXd beta = lx.solve(Xty);
  Mat Phi = lx.solve(Mat::Identity(p, p));
  double ldx = 0; { const Mat& Lx = lx.matrixLLT(); for (int j = 0; j < p; ++j) ldx += 2 * std::log(Lx(j, j)); }
  double rss = 0;
  Mat G = Mat::Zero(T, T);
  for (int c = 0; c < nc; ++c) {
    const std::vector<int>& rows = rowsv[c]; const std::vector<int>& v = visv[c];
    const int k = rows.size();
    Mat Xc(k, p); Eigen::VectorXd r(k);
    for (int j = 0; j < k; ++j) { double e = y[rows[j]]; for (int q = 0; q < p; ++q) { Xc(j, q) = X(rows[j], q); e -= Xc(j, q) * beta[q]; } r[j] = e; }
    const Mat& Si = fac[c]->Si;
    Eigen::VectorXd a = Si * r;
    rss += r.dot(a);
    if (grad) {
      Mat M = Si - a * a.transpose();
      if (reml) { Mat B = Si * Xc; M.noalias() -= B * Phi * B.transpose(); }
      for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) G(v[i], v[j]) += M(i, j);
    }
  }
  double dev = logdet + rss + (reml ? ldx : 0.0);
  return List::create(_["deviance"] = dev, _["gradient"] = G, _["beta"] = beta, _["Phi"] = Phi);
}

// Survey-weighted two-level mixed models by pseudo-likelihood (Pfeffermann et al. 1998; Rabe-Hesketh & Skrondal 2006).
// Cluster j contributes w_j log I_j with
//   I_j = integral of prod_i f(y_ij | b_j)^{a_ij} N(b_j; 0, L L') db_j,
// a_ij the (scaled) level-1 weights. This file returns log I_j for every cluster; the level-2 weights, the sums and the
// design-based variance are formed in R. Rows are sorted by cluster (cluster j holds rows start[j] .. start[j+1]-1).
// Parameters: beta (p), the lower triangle of L by columns (k(k+1)/2), then log sigma (gaussian).
// Gaussian: closed form. With b = L v, M = I + L'Z'AZL / s2 and c = L'Z'A r / s2 (r = y - X beta),
//   log I = -(sum a / 2) log(2 pi s2) - log|M| / 2 - (r'A r / s2 - c'M^{-1} c) / 2.
// Binomial (logit, probit, cloglog) and Poisson (log): the mode of h(v) = sum a l(x beta + z L v) - |v|^2 / 2 by Newton,
// then adaptive Gauss-Hermite quadrature at the mode with the scale H^{-1/2}, H = I + L'Z' diag(a w) Z L (one node:
// the Laplace approximation).
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]

using Mat = Eigen::MatrixXd; using Vec = Eigen::VectorXd;

namespace {
const double LOG2PI = 1.8378770664093454836;
inline double log1pexp(double x) { return x > 35 ? x : (x < -35 ? std::exp(x) : std::log1p(std::exp(x))); }
// log-likelihood of one observation and its first two derivatives in eta (family 1 binomial with m trials, 2 Poisson)
inline void obs_ll(int fam, int link, double y, double m, double e, double& ll, double& d1, double& d2) {
  if (fam == 2) { double mu = std::exp(e); ll = y * e - mu - std::lgamma(y + 1); d1 = y - mu; d2 = -mu; return; }
  const double lc = std::lgamma(m + 1) - std::lgamma(y + 1) - std::lgamma(m - y + 1);
  if (link == 0) {                     // logit
    double p = 1.0 / (1.0 + std::exp(-e));
    ll = lc + y * e - m * log1pexp(e); d1 = y - m * p; d2 = -m * p * (1 - p); return;
  }
  double lp, lq, f1p, f1q, f2p, f2q;   // log F(e), log(1 - F(e)) and their derivatives
  if (link == 1) {                     // probit
    lp = R::pnorm(e, 0, 1, 1, 1); lq = R::pnorm(e, 0, 1, 0, 1);
    double rp = std::exp(R::dnorm(e, 0, 1, 1) - lp), rq = std::exp(R::dnorm(e, 0, 1, 1) - lq);
    f1p = rp; f2p = -rp * (e + rp); f1q = -rq; f2q = rq * (e - rq);
  } else {                             // cloglog: F = 1 - exp(-exp(e))
    double s = std::exp(e); lq = -s; lp = std::log(-std::expm1(-s));
    double r = s / std::expm1(s);       // d log F / de
    f1p = r; f2p = r * (1.0 - s * std::exp(s) / std::expm1(s));        // d r / d e, r = s / (e^s - 1)
    f1q = -s; f2q = -s;
  }
  ll = lc + y * lp + (m - y) * lq; d1 = y * f1p + (m - y) * f1q; d2 = y * f2p + (m - y) * f2q;
}
}

// [[Rcpp::export]]
Rcpp::List svymix_ll(const Eigen::Map<Eigen::VectorXd> par, const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::MatrixXd> Z,
                          const Eigen::Map<Eigen::VectorXd> y, const Eigen::Map<Eigen::VectorXd> m, const Eigen::Map<Eigen::VectorXd> a,
                          const Eigen::Map<Eigen::VectorXd> off, const Rcpp::IntegerVector start, int family, int link,
                          const Eigen::Map<Eigen::MatrixXd> Zn, const Eigen::Map<Eigen::VectorXd> wk, int nthreads, bool modes = false) {
  const int p = X.cols(), k = Z.cols(), G = start.size() - 1, K = Zn.cols();
  Vec beta = par.head(p); Mat L = Mat::Zero(k, k); int c = p;
  for (int j = 0; j < k; ++j) for (int i = j; i < k; ++i) L(i, j) = par[c++];
  const double s2 = family == 0 ? std::exp(2.0 * par[c]) : 1.0;
  Vec eta0 = X * beta + off; Mat ZL = Z * L;
  Vec out(G); Mat B = modes ? Mat::Zero(G, k) : Mat();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 16)
#endif
  for (int g = 0; g < G; ++g) {
    const int r0 = start[g], nr = start[g + 1] - start[g];
    const Mat Zg = ZL.middleRows(r0, nr);
    if (family == 0) {
      Vec r = y.segment(r0, nr) - eta0.segment(r0, nr); Vec ar = a.segment(r0, nr).cwiseProduct(r);
      Mat M = Mat::Identity(k, k); M.noalias() += Zg.transpose() * a.segment(r0, nr).asDiagonal() * Zg / s2;
      Eigen::LLT<Mat> ch(M); Vec cc = Zg.transpose() * ar / s2;
      double ld = 0; Mat U = ch.matrixU(); for (int i = 0; i < k; ++i) ld += 2.0 * std::log(U(i, i));
      Vec vh = ch.solve(cc);
      out[g] = -0.5 * a.segment(r0, nr).sum() * (LOG2PI + std::log(s2)) - 0.5 * ld - 0.5 * (r.dot(ar) / s2 - cc.dot(vh));
      if (modes) B.row(g) = (L * vh).transpose();               // conditional mean of b_j
      continue;
    }
    // mode of h(v)
    Vec v = Vec::Zero(k); double hv = -INFINITY;
    auto evalh = [&](const Vec& vv, Vec* gr, Mat* H) {
      Vec e = eta0.segment(r0, nr) + Zg * vv; double s = -0.5 * vv.squaredNorm();
      Vec g1 = Vec::Zero(nr), w2 = Vec::Zero(nr);
      for (int i = 0; i < nr; ++i) { double ll, d1, d2; obs_ll(family, link, y[r0 + i], m[r0 + i], e[i], ll, d1, d2);
        s += a[r0 + i] * ll; g1[i] = a[r0 + i] * d1; w2[i] = -a[r0 + i] * d2; }
      if (gr) *gr = Zg.transpose() * g1 - vv;
      if (H) { *H = Mat::Identity(k, k); H->noalias() += Zg.transpose() * w2.asDiagonal() * Zg; }
      return s;
    };
    Vec gr; Mat H; hv = evalh(v, &gr, &H);
    for (int it = 0; it < 100; ++it) {
      Vec st = Eigen::LLT<Mat>(H).solve(gr); double t = 1; bool acc = false; Vec vn; double hn = -INFINITY;
      for (int ls = 0; ls < 30; ++ls, t *= 0.5) { vn = v + t * st; hn = evalh(vn, nullptr, nullptr); if (std::isfinite(hn) && hn >= hv - 1e-12 * std::fabs(hv)) { acc = true; break; } }
      if (!acc) break;
      double dec = gr.dot(st); v = vn; hv = evalh(v, &gr, &H);
      if (dec < 1e-12) break;
    }
    Eigen::LLT<Mat> ch(H); Mat U = ch.matrixU(); Mat S = U.triangularView<Eigen::Upper>().solve(Mat::Identity(k, k));
    double ldS = 0; for (int i = 0; i < k; ++i) ldS -= std::log(U(i, i));
    if (modes) B.row(g) = (L * v).transpose();                  // conditional mode of b_j
    if (K == 1) { out[g] = hv + ldS; continue; }
    std::vector<double> val(K); double mx = -INFINITY;
    for (int q = 0; q < K; ++q) { Vec z = Zn.col(q); val[q] = std::log(wk[q]) + 0.5 * z.squaredNorm() + evalh(v + S * z, nullptr, nullptr); mx = std::max(mx, val[q]); }
    double s = 0; for (int q = 0; q < K; ++q) s += std::exp(val[q] - mx);
    out[g] = mx + std::log(s) + ldS;
  }
  return Rcpp::List::create(Rcpp::Named("ll") = out, Rcpp::Named("b") = B);
}

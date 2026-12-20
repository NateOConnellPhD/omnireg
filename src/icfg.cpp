// omnireg: proportional subdistribution hazards for interval-censored competing risks (Mao, Lin and Zeng 2017).
//
// Cause k: F_k(t | x) = 1 - exp(-Lambda_k(t) exp(x'beta_k)), Lambda_k a step function with masses on a time grid.
// An event of cause k in (L, R] contributes F_k(R) - F_k(L) (an exact time is (t-, t]); a subject event-free at L
// contributes 1 - sum_k F_k(L). This returns the log-likelihood, its gradient and its Hessian in
// (masses of cause 1, ..., masses of cause K, beta_1, ..., beta_K). Each contribution depends on the masses only
// through Lambda_k at one or two support points, so the mass blocks are reverse cumulative sums (2-D for the Hessian)
// of coefficients placed at those points: assembly costs O(n + m_k m_l) per pair of causes, not O(n m_k m_l).

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#include <limits>

typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

namespace {
// reverse cumulative sums: out[j] = sum_{g >= j} v[g]
inline void rcumsum(Vec& v) { for (int g = (int)v.size() - 2; g >= 0; --g) v[g] += v[g + 1]; }
}  // namespace

// Masses of cause k sit on its own support (m_k points, the right ends of its events); par = (masses of cause 1, ...,
// masses of cause K, beta_1, ..., beta_K). type: 0 event-free at L, k = 1..K an event of cause k in (L, R].
// LI(i, k): index of Lambda_k(L_i) in cause k's masses (-1: no mass at or before L, so Lambda = 0); for an exact time
// L is t-. RI(i): index of Lambda_k(R_i) for an event of cause k.
// [[Rcpp::export]]
Rcpp::List icfg_eval(const Eigen::VectorXd& par, const Eigen::MatrixXd& X, const Eigen::VectorXi& type,
                     const Eigen::MatrixXi& LI, const Eigen::VectorXi& RI, const Eigen::VectorXi& m, const Eigen::VectorXd& w, bool hess) {
  int n = X.rows(), p = X.cols(), K = m.size();
  std::vector<int> off(K + 1, 0); for (int k = 0; k < K; ++k) off[k + 1] = off[k] + m[k];
  int nm = off[K], D = nm + K * p;
  std::vector<Vec> Lam(K);
  for (int k = 0; k < K; ++k) { Lam[k].resize(m[k]); double s = 0; for (int g = 0; g < m[k]; ++g) { s += par[off[k] + g]; Lam[k][g] = s; } }
  Mat B(p, K); for (int k = 0; k < K; ++k) for (int j = 0; j < p; ++j) B(j, k) = par[nm + k * p + j];
  Mat eta = p ? Mat(X * B) : Mat::Zero(n, K);
  const double ninf = -std::numeric_limits<double>::infinity();
  double ll = 0;
  std::vector<Vec> gm(K); for (int k = 0; k < K; ++k) gm[k] = Vec::Zero(m[k]);
  Vec gb = Vec::Zero(K * p);
  std::vector<Mat> C, Cb; Mat Hbb;
  if (hess) {
    C.resize(K * K); Cb.resize(K * K);
    for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) { C[k * K + l] = Mat::Zero(m[k], m[l]); Cb[k * K + l] = Mat::Zero(m[k], p); }
    Hbb = Mat::Zero(K * p, K * p);
  }
  std::vector<double> q(K), h(K), e(K);
  for (int i = 0; i < n; ++i) {
    double wi = w[i];
    if (type[i] > 0) {
      int k = type[i] - 1, il = LI(i, k), ir = RI[i]; double ek = std::exp(eta(i, k));
      double a = il >= 0 ? Lam[k][il] * ek : 0.0, b = Lam[k][ir] * ek;
      double ea = std::exp(-a), eb = std::exp(-b), Dd = ea - eb;
      if (!(Dd > 0)) return Rcpp::List::create(Rcpp::Named("loglik") = ninf);
      ll += wi * std::log(Dd);
      double ga = -ea / Dd, gbb_ = eb / Dd;
      double gaa = ea / Dd - ea * ea / (Dd * Dd), gab = ea * eb / (Dd * Dd), gbbb = -eb / Dd - eb * eb / (Dd * Dd);
      if (il >= 0) gm[k][il] += wi * ga * ek;
      gm[k][ir] += wi * gbb_ * ek;
      double geta = ga * a + gbb_ * b;
      for (int j = 0; j < p; ++j) gb[k * p + j] += wi * geta * X(i, j);
      if (hess) {
        Mat& Ck = C[k * K + k]; Mat& Cbk = Cb[k * K + k];
        double dLL = gaa * ek * ek, dLR = gab * ek * ek, dRR = gbbb * ek * ek;
        double dLe = (gaa * a + gab * b) * ek + ga * ek, dRe = (gab * a + gbbb * b) * ek + gbb_ * ek;
        double dee = gaa * a * a + 2 * gab * a * b + gbbb * b * b + ga * a + gbb_ * b;
        Ck(ir, ir) += wi * dRR;
        if (il >= 0) { Ck(il, il) += wi * dLL; Ck(il, ir) += wi * dLR; Ck(ir, il) += wi * dLR; }
        for (int j = 0; j < p; ++j) { Cbk(ir, j) += wi * dRe * X(i, j); if (il >= 0) Cbk(il, j) += wi * dLe * X(i, j); }
        for (int j = 0; j < p; ++j) for (int l = 0; l <= j; ++l) Hbb(k * p + j, k * p + l) += wi * dee * X(i, j) * X(i, l);
      }
    } else {
      double Q = 1.0 - K; bool any = false;
      for (int k = 0; k < K; ++k) { e[k] = std::exp(eta(i, k)); h[k] = LI(i, k) >= 0 ? Lam[k][LI(i, k)] * e[k] : 0.0; q[k] = std::exp(-h[k]); Q += q[k]; if (LI(i, k) >= 0) any = true; }
      if (!any) continue;                                    // no mass before L: contributes 1
      if (!(Q > 0)) return Rcpp::List::create(Rcpp::Named("loglik") = ninf);
      ll += wi * std::log(Q);
      for (int k = 0; k < K; ++k) {
        double d1 = -q[k] / Q;
        if (LI(i, k) >= 0) gm[k][LI(i, k)] += wi * d1 * e[k];
        for (int j = 0; j < p; ++j) gb[k * p + j] += wi * d1 * h[k] * X(i, j);
      }
      if (hess) for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) {
        double Hkl = (k == l ? q[k] / Q : 0.0) - q[k] * q[l] / (Q * Q), d1k = -q[k] / Q;
        int ik = LI(i, k), il = LI(i, l);
        if (ik >= 0 && il >= 0) C[k * K + l](ik, il) += wi * Hkl * e[k] * e[l];
        if (ik >= 0) { double dLe = Hkl * e[k] * h[l] + (k == l ? d1k * e[k] : 0.0); for (int j = 0; j < p; ++j) Cb[k * K + l](ik, j) += wi * dLe * X(i, j); }
        if (l <= k) {
          double dee = Hkl * h[k] * h[l] + (k == l ? d1k * h[k] : 0.0);
          for (int j = 0; j < p; ++j) for (int r = 0; r < p; ++r) if (k * p + j >= l * p + r) Hbb(k * p + j, l * p + r) += wi * dee * X(i, j) * X(i, r);
        }
      }
    }
  }
  Vec grad(D);
  for (int k = 0; k < K; ++k) { Vec v = gm[k]; rcumsum(v); grad.segment(off[k], m[k]) = v; }
  grad.tail(K * p) = gb;
  if (!hess) return Rcpp::List::create(Rcpp::Named("loglik") = ll, Rcpp::Named("grad") = grad);
  Mat H = Mat::Zero(D, D);
  for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) {
    Mat Ckl = C[k * K + l];
    for (int g = m[k] - 2; g >= 0; --g) Ckl.row(g) += Ckl.row(g + 1);
    for (int g = m[l] - 2; g >= 0; --g) Ckl.col(g) += Ckl.col(g + 1);
    H.block(off[k], off[l], m[k], m[l]) = Ckl;
    Mat Cbkl = Cb[k * K + l]; for (int g = m[k] - 2; g >= 0; --g) Cbkl.row(g) += Cbkl.row(g + 1);
    H.block(off[k], nm + l * p, m[k], p) = Cbkl; H.block(nm + l * p, off[k], p, m[k]) = Cbkl.transpose();
  }
  Mat Hb = Hbb.selfadjointView<Eigen::Lower>(); H.bottomRightCorner(K * p, K * p) = Hb;
  return Rcpp::List::create(Rcpp::Named("loglik") = ll, Rcpp::Named("grad") = grad, Rcpp::Named("H") = H);
}

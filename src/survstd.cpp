// Standardized (g-computation) survival probabilities and restricted mean survival times from parametric survival
// models whose survival function is S(t | x) = F(z), z = a(t) + b * eta, eta = x'beta: AFT models (z = (log t -
// eta) / sigma), Royston-Parmar models (z = s(log t)'gamma + eta) and piecewise exponential models (z = log h(t) +
// eta). F is exp(-e^z) (form 0), Phi(-z) (form 1) or 1 / (1 + e^z) (form 2). Each requested quantity q is a
// weighted sum over time nodes, G_iq = sum_k W_qk S(t_k | x_i) (a single node for S(t), quadrature weights for the
// RMST), and its gradient in the parameters: in beta through eta, and in the ancillary parameters through
// dz/dgamma_j = C_kj + e_j z (C: a(t)'s derivatives, e: the scale parameter's -1). One pass over the rows,
// O(n * nnz(W) + n * p * Q); the ancillary gradient is accumulated per node and contracted with W at the end.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <Rmath.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {
inline void fz(int form, double z, double& S, double& dS) {
  if (form == 0) {
    if (z > 700) { S = 0; dS = 0; return; }
    const double ez = std::exp(z); S = std::exp(-ez); dS = -ez * S;
  } else if (form == 1) {
    S = 0.5 * std::erfc(z * M_SQRT1_2); dS = -std::exp(-0.5 * z * z) * M_1_SQRT_2PI;
  } else {
    S = z >= 0 ? std::exp(-z) / (1 + std::exp(-z)) : 1 / (1 + std::exp(z)); dS = -S * (1 - S);
  }
}
}  // namespace

// form: 0, 1, 2 as above. eta (n), X (n x p) rows for the beta gradient, a (m), b, C (m x q), e (q), W (Q x m).
// Returns G (n x Q) and the gradients of the means of G's columns: JB (p x Q) and JA (q x Q).
// [[Rcpp::export]]
List surv_std_cpp(int form, NumericVector eta, NumericMatrix X, NumericVector a, double b, NumericMatrix C,
                  NumericVector e, NumericMatrix W, int nthreads) {
  const int n = eta.size(), p = X.ncol(), m = a.size(), q = C.ncol(), Q = W.nrow();
  // sparse rows of W
  std::vector<std::vector<int>> wk(Q); std::vector<std::vector<double>> wv(Q);
  for (int r = 0; r < Q; ++r) for (int k = 0; k < m; ++k) if (W(r, k) != 0) { wk[r].push_back(k); wv[r].push_back(W(r, k)); }
  NumericMatrix G(n, Q);
  Eigen::MatrixXd JB = Eigen::MatrixXd::Zero(p, Q);
  std::vector<double> D1(m, 0.0), D2(m, 0.0);
  const double* xp = X.begin(); const double* ap = a.begin(); double* gp = G.begin();
#pragma omp parallel num_threads(nthreads)
  {
    Eigen::MatrixXd jb = Eigen::MatrixXd::Zero(p, Q);
    std::vector<double> d1(m, 0.0), d2(m, 0.0), Sk(m), Dk(m), de(Q);
#pragma omp for schedule(static)
    for (int i = 0; i < n; ++i) {
      const double be = b * eta[i];
      for (int k = 0; k < m; ++k) { const double z = ap[k] + be; fz(form, z, Sk[k], Dk[k]); d1[k] += Dk[k]; d2[k] += Dk[k] * z; }
      for (int r = 0; r < Q; ++r) {
        double s = 0, d = 0; const int* kk = wk[r].data(); const double* vv = wv[r].data();
        for (size_t u = 0; u < wk[r].size(); ++u) { s += vv[u] * Sk[kk[u]]; d += vv[u] * Dk[kk[u]]; }
        gp[i + (size_t)n * r] = s; de[r] = d * b;
      }
      for (int r = 0; r < Q; ++r) { const double dr = de[r]; if (dr == 0) continue; for (int j = 0; j < p; ++j) jb(j, r) += xp[i + (size_t)n * j] * dr; }
    }
#pragma omp critical
    { JB += jb; for (int k = 0; k < m; ++k) { D1[k] += d1[k]; D2[k] += d2[k]; } }
  }
  JB /= std::max(n, 1);
  NumericMatrix JA(q, Q);
  for (int r = 0; r < Q; ++r) for (size_t u = 0; u < wk[r].size(); ++u) {
    const int k = wk[r][u]; const double w = wv[r][u];
    for (int j = 0; j < q; ++j) JA(j, r) += w * (C(k, j) * D1[k] + e[j] * D2[k]) / std::max(n, 1);
  }
  NumericMatrix JBo(p, Q); for (int r = 0; r < Q; ++r) for (int j = 0; j < p; ++j) JBo(j, r) = JB(j, r);
  return List::create(_["G"] = G, _["JB"] = JBo, _["JA"] = JA);
}

// survival F(a_k + b eta_i) at every node for each eta (n x m), for choosing quadrature panels
// [[Rcpp::export]]
NumericMatrix surv_form_S_cpp(int form, NumericVector eta, NumericVector a, double b) {
  const int n = eta.size(), m = a.size(); NumericMatrix S(n, m);
  for (int k = 0; k < m; ++k) for (int i = 0; i < n; ++i) { double s, d; fz(form, a[k] + b * eta[i], s, d); S(i, k) = s; }
  return S;
}

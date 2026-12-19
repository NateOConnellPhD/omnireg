// Aalen-Johansen transition probabilities of a Markov multi-state model from transition-specific cumulative
// hazard increments (Andersen, Borgan, Gill and Keiding 1993, IV.4 and VII.2), forward in time:
// P(s, u_k) = P(s, u_{k-1}) (I + dA(u_k)), with dA's off-diagonal entries the transitions' hazard increments and
// its diagonal minus their row sums. Covariance of each row of P: the martingale part by the recursion
// C_k = (I + dA)' C_{k-1} (I + dA) + sum_t v_t P_{k-1}[i, from_t]^2 u_t u_t' (u_t = e_to - e_from, v_t the
// increment's variance; transitions independent), plus the coefficients' part D V D' with D = dP/dbeta from the
// recursion D_k = D_{k-1} (I + dA_k) + P_{k-1} dA_k^(j). The step's noise is weighted by P(s, u-) ("greenwood", the
// first-order form above) or by P(s, u) ("aalen"), mstate's two choices. With dC (K x T^2, the increments of the
// transitions' full hazard covariance, coefficients' part included) the noise comes from those instead and no
// derivative is carried: mstate's treatment of Cox models, which drops the coefficients' covariance across times. The increments are sparse (one per transition), so
// each step costs O(S * T) for P and O(S^2 * T) per row for C.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <vector>
using namespace Rcpp;

// S states; transitions t = 0..T-1 from from[t] to to[t] (0-based); dA, dV: K x T; Dq: K x (T * p), column
// t * p + j the derivative of transition t's increment in beta_j; V: p x p. Returns P (K x S*S, column-major
// S x S per time) and the variances of its entries (same layout); with cov = TRUE also each row's full covariance
// (K x S*S*S: row i's S x S block).
// [[Rcpp::export]]
List aj_probtrans_cpp(int S, IntegerVector from, IntegerVector to, NumericMatrix dA, NumericMatrix dV, NumericMatrix Dq,
                      NumericMatrix V, bool cov, int method, NumericMatrix dC) {
  const bool incr = dC.nrow() > 0;                          // noise from the increments of the full hazard covariance
  const int K = dA.nrow(), T = from.size(), p = incr ? 0 : V.nrow();
  Eigen::MatrixXd P = Eigen::MatrixXd::Identity(S, S), Pn(S, S);
  std::vector<Eigen::MatrixXd> C(S, Eigen::MatrixXd::Zero(S, S));
  std::vector<Eigen::MatrixXd> D(p, Eigen::MatrixXd::Zero(S, S));
  Eigen::Map<const Eigen::MatrixXd> Vm(V.begin(), p, p);
  NumericMatrix Pout(K, S * S), Vout(K, S * S), Cout(cov ? K : 0, cov ? S * S * S : 0);
  Eigen::MatrixXd M(S, S), tmp(S, S);
  for (int k = 0; k < K; ++k) {
    // I + dA_k
    M.setIdentity();
    for (int t = 0; t < T; ++t) { const double a = dA(k, t); if (a == 0) continue; M(from[t], to[t]) += a; M(from[t], from[t]) -= a; }
    // derivatives first (they use P_{k-1})
    for (int j = 0; j < p; ++j) {
      tmp.noalias() = D[j] * M;
      for (int t = 0; t < T; ++t) { const double q = Dq(k, t * p + j); if (q == 0) continue;
        for (int i = 0; i < S; ++i) { const double v = P(i, from[t]) * q; tmp(i, to[t]) += v; tmp(i, from[t]) -= v; } }
      D[j] = tmp;
    }
    // covariance of each row: propagated, plus this step's noise weighted by P(s, u) (Aalen type) or P(s, u-)
    // (Greenwood type)
    Pn.noalias() = P * M;
    const Eigen::MatrixXd& Pw = method == 0 ? Pn : P;
    for (int i = 0; i < S; ++i) {
      tmp.noalias() = M.transpose() * C[i] * M;
      if (!incr) {
        for (int t = 0; t < T; ++t) { const double v = dV(k, t); if (v == 0) continue;
          const double w = Pw(i, from[t]) * Pw(i, from[t]) * v; const int a = to[t], b = from[t];
          tmp(a, a) += w; tmp(b, b) += w; tmp(a, b) -= w; tmp(b, a) -= w; }
      } else {
        for (int t = 0; t < T; ++t) for (int r = 0; r < T; ++r) { const double c = dC(k, t + T * r); if (c == 0) continue;
          const double w = Pw(i, from[t]) * Pw(i, from[r]) * c;
          tmp(to[t], to[r]) += w; tmp(from[t], from[r]) += w; tmp(to[t], from[r]) -= w; tmp(from[t], to[r]) -= w; }
      }
      C[i] = tmp;
    }
    P = Pn;
    for (int c = 0; c < S; ++c) for (int r = 0; r < S; ++r) Pout(k, r + S * c) = P(r, c);
    // total covariance per row: martingale + D V D'
    for (int i = 0; i < S; ++i) {
      Eigen::MatrixXd Ci = C[i];
      if (p > 0) {
        Eigen::MatrixXd Di(p, S);
        for (int j = 0; j < p; ++j) Di.row(j) = D[j].row(i);
        Ci.noalias() += Di.transpose() * Vm * Di;
      }
      for (int c = 0; c < S; ++c) Vout(k, i + S * c) = Ci(c, c);
      if (cov) for (int c = 0; c < S; ++c) for (int r = 0; r < S; ++r) Cout(k, i * S * S + r + S * c) = Ci(r, c);
    }
  }
  return List::create(_["P"] = Pout, _["var"] = Vout, _["cov"] = Cout);
}

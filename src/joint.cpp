// Joint longitudinal-survival model with one or more markers: subject-level marginal likelihood over the shared random
// effects b = (b_1, ..., b_K) ~ N(0, L L') by a (pseudo-)adaptive Gauss-Hermite rule centred and scaled at each
// subject's posterior, with the posterior moments the analytic gradient needs (assembled in R).
// Markers: Gaussian (identity), binomial (logit) or Poisson (log); observation j of marker k has linear predictor
// eta0_j + z_j'b_k (z_j in the first q_k columns of Z, b_k = b[boff_k ...]); observations are sorted by subject and,
// within subject, by marker. Hazard at time s: exp(logc(s) + Zs(s)'b), the association parameters folded into logc
// and Zs; at the event time lhT0 + ZT'b. The nodes (standard-normal scale, log weights lw) are mapped to
// b = bhat_i + C_i z (z on the tensor grid of z1, first coordinate fastest), and every subject's computation runs on
// all nodes at once as matrix products.
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
using Mat = Eigen::MatrixXd; using Vec = Eigen::VectorXd; using RowVec = Eigen::RowVectorXd;

// [[Rcpp::export]]
List joint_cpp(IntegerVector lstart, IntegerVector mk, IntegerVector fam, NumericVector sig, IntegerVector boff, IntegerVector bq,
               const Eigen::Map<Eigen::VectorXd> y, const Eigen::Map<Eigen::VectorXd> eta0, const Eigen::Map<Eigen::VectorXd> ntr,
               const Eigen::Map<Eigen::MatrixXd> Z, NumericVector lc,
               NumericVector delta, NumericVector lhT0, const Eigen::Map<Eigen::MatrixXd> ZT, const Eigen::Map<Eigen::VectorXd> logc,
               const Eigen::Map<Eigen::MatrixXd> Zs, IntegerVector qstart,
               const Eigen::Map<Eigen::MatrixXd> L, const Eigen::Map<Eigen::MatrixXd> nodes, const Eigen::Map<Eigen::VectorXd> lw,
               const Eigen::Map<Eigen::MatrixXd> bhat, const Eigen::Map<Eigen::MatrixXd> C, const Eigen::Map<Eigen::VectorXd> z1, int nthreads) {
  const int N = lstart.size() - 1, Q = L.rows(), KN = nodes.rows(), Nq = logc.size(), nobs = y.size(), K = fam.size();
  Vec ll(N), Eh = Vec::Zero(Nq), Emu = Vec::Zero(nobs);
  Mat Eb(N, Q), Ebb(N, Q * Q), Er2 = Mat::Zero(N, K), Ehb(Nq, Q);
  double ldL = 0; for (int a = 0; a < Q; ++a) ldL += std::log(L(a, a));
  const double LOG2PI = std::log(2 * M_PI);
  const Mat Nt = nodes.transpose();                                                  // Q x KN
  const int nK = z1.size();
  { long kk = 1; for (int d = 0; d < Q; ++d) kk *= nK; if (kk != KN) Rcpp::stop("joint_cpp: nodes are not the tensor grid of z1"); }
  const auto TL = L.triangularView<Eigen::Lower>();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
  for (int i = 0; i < N; ++i) {
    const int l0 = lstart[i], l1 = lstart[i + 1], q0 = qstart[i], nq = qstart[i + 1] - q0;
    Mat Ci(Q, Q); for (int c = 0; c < Q; ++c) for (int a = 0; a < Q; ++a) Ci(a, c) = C(i, a + Q * c);
    double ldC = 0; for (int a = 0; a < Q; ++a) ldC += std::log(Ci(a, a));
    double lci = 0; for (int j = l0; j < l1; ++j) lci += lc[j];
    Mat B = Ci.triangularView<Eigen::Lower>() * Nt; B.colwise() += bhat.row(i).transpose();      // Q x KN node values
    const Mat U = TL.solve(B);
    RowVec s = ((-0.5 * U.colwise().squaredNorm()).array() + (lw.transpose().array() - ldL - 0.5 * Q * LOG2PI + lci + ldC)).matrix();
    // longitudinal: marker segments of this subject's observations
    Mat R2 = Mat::Zero(K, KN); Mat Mu(l1 - l0, KN);
    for (int j0 = l0; j0 < l1;) {
      const int k = mk[j0]; int j1 = j0; while (j1 < l1 && mk[j1] == k) ++j1;
      const int nk = j1 - j0;
      Mat Eta = Z.block(j0, 0, nk, bq[k]) * B.middleRows(boff[k], bq[k]); Eta.colwise() += eta0.segment(j0, nk);
      if (fam[k] == 0) { const Mat Rr = (-Eta).colwise() + y.segment(j0, nk); const RowVec r2 = Rr.colwise().squaredNorm();
        R2.row(k) = r2; s.array() += -nk * (std::log(sig[k]) + 0.5 * LOG2PI) - 0.5 * r2.array() / (sig[k] * sig[k]); }
      else if (fam[k] == 1) {
        const Eigen::ArrayXXd E = Eta.array(), sp = E.max(0.0) + (-E.abs()).exp().log1p();   // log(1 + e^eta)
        s.array() += (E.colwise() * y.segment(j0, nk).array() - sp.colwise() * ntr.segment(j0, nk).array()).colwise().sum();
        Mu.middleRows(j0 - l0, nk) = (1 / (1 + (-E).exp())).matrix(); }
      else { const Eigen::ArrayXXd E = Eta.array(), mu = E.exp();
        s.array() += (E.colwise() * y.segment(j0, nk).array() - mu).colwise().sum();
        Mu.middleRows(j0 - l0, nk) = mu.matrix(); }
      j0 = j1;
    }
    if (delta[i] > 0) { s += ZT.row(i) * B; s.array() += lhT0[i]; }
    // hazard at the quadrature points, node by node (KN x nq). On the tensor grid b = bhat + C z the exponent is
    // c_t + sum_d w_td z_{k_d} with w_t = C' Zs_t, so exp() factorizes over dimensions: nq Q nK exponentials and
    // products instead of nq KN exponentials
    Mat HmT(KN, nq);
    {
      const Mat Zq = Zs.middleRows(q0, nq); const Mat Wt = Zq * Ci.triangularView<Eigen::Lower>();      // nq x Q
      const Vec c0 = (logc.segment(q0, nq) + Zq * bhat.row(i).transpose()).array().exp().matrix();
      std::vector<double> P(KN), E(nK);
      for (int t = 0; t < nq; ++t) {
        int len = 1; P[0] = c0[t];
        for (int d = 0; d < Q; ++d) {
          for (int m = 0; m < nK; ++m) E[m] = std::exp(Wt(t, d) * z1[m]);
          for (int m = nK - 1; m >= 0; --m) for (int r = 0; r < len; ++r) P[(size_t)m * len + r] = P[r] * E[m];
          len *= nK;
        }
        std::copy(P.begin(), P.end(), HmT.col(t).data());
      }
    }
    s -= HmT.rowwise().sum().transpose();
    const double M = s.maxCoeff(); const double tot = (s.array() - M).exp().sum();
    ll[i] = M + std::log(tot);
    const Vec p = (s.array() - ll[i]).exp().matrix().transpose();
    const Mat Bp = B * p.asDiagonal();
    Eb.row(i) = (B * p).transpose();
    const Mat BB = Bp * B.transpose(); for (int c = 0; c < Q; ++c) for (int a = 0; a < Q; ++a) Ebb(i, a + Q * c) = BB(a, c);
    Er2.row(i) = (R2 * p).transpose();
    if (l1 > l0) for (int j = l0; j < l1; ++j) if (fam[mk[j]] != 0) Emu[j] = Mu.row(j - l0).dot(p);
    Eh.segment(q0, nq) = HmT.transpose() * p;
    Ehb.middleRows(q0, nq) = HmT.transpose() * Bp.transpose();
  }
  return List::create(_["ll"] = ll, _["Eb"] = Eb, _["Ebb"] = Ebb, _["Er2"] = Er2, _["Emu"] = Emu, _["Eh"] = Eh, _["Ehb"] = Ehb);
}

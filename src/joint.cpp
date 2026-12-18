// Joint longitudinal-survival model: subject-level marginal likelihood over the shared random effects by a
// (pseudo-)adaptive Gauss-Hermite rule, with posterior moments for the analytic gradient (assembled in R).
#include <Rcpp.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// [[Rcpp::export]]
List joint_cpp(NumericVector e0, NumericMatrix Z, IntegerVector lstart, double sigma,
               NumericVector delta, NumericVector lhT0, NumericVector mT0, NumericMatrix ZT, NumericVector dmT0, NumericMatrix dZT,
               NumericVector logc, NumericVector ms0, NumericMatrix Zs, NumericVector dms0, NumericMatrix dZs, IntegerVector qstart,
               double a1, double a2, NumericMatrix L, NumericMatrix nodes, NumericVector lw, NumericMatrix bhat, NumericMatrix C, int nthreads) {
  int N = lstart.size() - 1, q = Z.ncol(), K = nodes.nrow(), Nq = logc.size();
  NumericVector ll(N), Er2(N), EmT(N), EdmT(N), Eh(Nq), Ehm(Nq), Ehd(Nq);
  NumericMatrix Eb(N, q), Ebb(N, q * q);
  double ldL = 0; for (int a = 0; a < q; ++a) ldL += std::log(L(a, a));
  const double LOG2PI = std::log(2 * M_PI);
  bool slope = a2 != 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
  for (int i = 0; i < N; ++i) {
    int l0 = lstart[i], l1 = lstart[i + 1], q0 = qstart[i], q1 = qstart[i + 1], ni = l1 - l0, nq = q1 - q0;
    double ldC = 0; for (int a = 0; a < q; ++a) ldC += std::log(C(i, a + q * a));
    std::vector<double> lk(K), b(q), u(q), r2k(K), mTk(K), dmTk(K), mk((size_t)K * nq), dk((size_t)K * nq), hk((size_t)K * nq), bk((size_t)K * q);
    double M = R_NegInf;
    for (int k = 0; k < K; ++k) {
      for (int a = 0; a < q; ++a) { double t = bhat(i, a); for (int c = 0; c <= a; ++c) t += C(i, a + q * c) * nodes(k, c); b[a] = t; bk[(size_t)k * q + a] = t; }
      // prior N(b; 0, L L')
      double uu = 0; for (int a = 0; a < q; ++a) { double t = b[a]; for (int c = 0; c < a; ++c) t -= L(a, c) * u[c]; u[a] = t / L(a, a); uu += u[a] * u[a]; }
      double s = -0.5 * uu - ldL - 0.5 * q * LOG2PI;
      // longitudinal
      double r2 = 0;
      for (int j = l0; j < l1; ++j) { double r = e0[j]; for (int a = 0; a < q; ++a) r -= Z(j, a) * b[a]; r2 += r * r; }
      r2k[k] = r2; s += -ni * (std::log(sigma) + 0.5 * LOG2PI) - 0.5 * r2 / (sigma * sigma);
      // survival
      double mT = mT0[i], dmT = slope ? dmT0[i] : 0; for (int a = 0; a < q; ++a) { mT += ZT(i, a) * b[a]; if (slope) dmT += dZT(i, a) * b[a]; }
      mTk[k] = mT; dmTk[k] = dmT;
      if (delta[i] > 0) s += lhT0[i] + a1 * mT + a2 * dmT;
      double H = 0;
      for (int t = 0; t < nq; ++t) {
        int p = q0 + t; double m = ms0[p], dm = slope ? dms0[p] : 0;
        for (int a = 0; a < q; ++a) { m += Zs(p, a) * b[a]; if (slope) dm += dZs(p, a) * b[a]; }
        double h = std::exp(logc[p] + a1 * m + a2 * dm);
        mk[(size_t)k * nq + t] = m; dk[(size_t)k * nq + t] = dm; hk[(size_t)k * nq + t] = h; H += h;
      }
      s -= H;
      lk[k] = s + lw[k] + ldC;
      if (lk[k] > M) M = lk[k];
    }
    double tot = 0; for (int k = 0; k < K; ++k) tot += std::exp(lk[k] - M);
    ll[i] = M + std::log(tot);
    double er2 = 0, emT = 0, edmT = 0;
    for (int k = 0; k < K; ++k) {
      double p = std::exp(lk[k] - ll[i]); if (p < 1e-300) continue;
      er2 += p * r2k[k]; emT += p * mTk[k]; edmT += p * dmTk[k];
      for (int a = 0; a < q; ++a) { double ba = bk[(size_t)k * q + a]; Eb(i, a) += p * ba; for (int c = 0; c < q; ++c) Ebb(i, a + q * c) += p * ba * bk[(size_t)k * q + c]; }
      for (int t = 0; t < nq; ++t) { double h = p * hk[(size_t)k * nq + t]; Eh[q0 + t] += h; Ehm[q0 + t] += h * mk[(size_t)k * nq + t]; Ehd[q0 + t] += h * dk[(size_t)k * nq + t]; }
    }
    Er2[i] = er2; EmT[i] = emT; EdmT[i] = edmT;
  }
  return List::create(_["ll"] = ll, _["Eb"] = Eb, _["Ebb"] = Ebb, _["Er2"] = Er2, _["EmT"] = EmT, _["EdmT"] = EdmT, _["Eh"] = Eh, _["Ehm"] = Ehm, _["Ehd"] = Ehd);
}

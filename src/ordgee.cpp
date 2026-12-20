// omnireg: GEE for clustered ordinal responses with a cumulative-link marginal model
// (Lipsitz, Kim and Zhao 1994; Williamson, Kim and Lipsitz 1995).
//
// Each response Y_it in 1..K is coded by its K-1 cumulative indicators Z_itk = I(Y_it <= k), with marginal means
// F_itk = F(theta_k - x_it'beta). Within a response the covariance is F_min(a,b) - F_a F_b (the multinomial
// covariance on the cumulative scale); between two responses of a cluster it is H(F_sa, F_tb; psi) - F_sa F_tb, with
// H the Plackett bivariate distribution at the global odds ratio psi: one psi for all pairs (exchangeable) or one
// per pair of waves (unstructured). Fisher scoring for gamma = (theta, beta) alternates with a Newton solve of the
// moment equations sum (Z_sa Z_tb - H) dH/dlog psi = 0 for log psi. The robust covariance is B^-1 M B^-1.
// Plackett: H = 2 psi u v / (S + Q), S = 1 + (psi - 1)(u + v), Q = sqrt(S^2 - 4 psi (psi - 1) u v): no
// cancellation near psi = 1, where H = u v and dH/dpsi = u v (1 - u)(1 - v).

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <Rmath.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

namespace {

// link: 2 logit, 3 probit, 4 cloglog, 8 loglog, 9 cauchit
inline double ocdf(int link, double e) {
  switch (link) {
  case 2: return e >= 0 ? 1.0 / (1.0 + std::exp(-e)) : std::exp(e) / (1.0 + std::exp(e));
  case 3: return R::pnorm(e, 0.0, 1.0, 1, 0);
  case 4: return -std::expm1(-std::exp(e));
  case 8: return std::exp(-std::exp(-e));
  default: return 0.5 + std::atan(e) / M_PI;
  }
}
inline double opdf(int link, double e) {
  switch (link) {
  case 2: { double p = ocdf(2, e); return p * (1.0 - p); }
  case 3: return R::dnorm(e, 0.0, 1.0, 0);
  case 4: return std::exp(e - std::exp(e));
  case 8: return std::exp(-e - std::exp(-e));
  default: return 1.0 / (M_PI * (1.0 + e * e));
  }
}
inline void plackett(double u, double v, double psi, double& H, double& dHl) {
  double c = psi - 1.0, S = 1.0 + c * (u + v), Q = std::sqrt(std::max(S * S - 4.0 * psi * c * u * v, 0.0));
  double den = S + Q; H = 2.0 * psi * u * v / den;
  double dQ = Q > 0 ? (S * (u + v) - 2.0 * u * v * (2.0 * psi - 1.0)) / Q : 0.0;
  double dH = 2.0 * u * v / den - 2.0 * psi * u * v * ((u + v) + dQ) / (den * den);
  dHl = psi * dH;
}
inline int pair_index(int s, int t, int Tm) { if (s > t) std::swap(s, t); return s * Tm - s * (s + 1) / 2 + (t - s - 1); }

struct Data {
  const Mat& X; const Eigen::VectorXi& y; const Vec& w; const Eigen::VectorXi& start; const Eigen::VectorXi& wave;
  int K, link, Tm, nthreads;
};

// marginal cumulative probabilities and densities for every row and cutpoint (n x (K-1))
void margins(const Data& d, const Vec& gam, Mat& F, Mat& f) {
  int n = d.X.rows(), K1 = d.K - 1, p = d.X.cols();
  Vec xb = p ? Vec(d.X * gam.tail(p)) : Vec::Zero(n);
  F.resize(n, K1); f.resize(n, K1);
#pragma omp parallel for num_threads(d.nthreads) schedule(static)
  for (int i = 0; i < n; ++i) for (int k = 0; k < K1; ++k) { double e = gam[k] - xb[i]; F(i, k) = ocdf(d.link, e); f(i, k) = opdf(d.link, e); }
}

// B = sum D'V^-1 D, u = sum D'V^-1 r, M = sum (D'V^-1 r)(D'V^-1 r)' (if wantM), multinomial log-likelihood
void assemble(const Data& d, const Mat& F, const Mat& f, int assoc, const Vec& lpsi, bool wantM, Mat& B, Vec& u, Mat& M, double& ll, bool& ok) {
  int G = d.start.size() - 1, K1 = d.K - 1, p = d.X.cols(), q = K1 + p;
  B.setZero(q, q); u.setZero(q); M.setZero(q, q); ll = 0; ok = true;
  int nt = d.nthreads;
  std::vector<Mat> Bt(nt, Mat::Zero(q, q)), Mt(nt, Mat::Zero(q, q)); std::vector<Vec> ut(nt, Vec::Zero(q)); std::vector<double> llt(nt, 0.0);
  std::vector<int> okt(nt, 1);
#pragma omp parallel num_threads(nt)
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
#pragma omp for schedule(dynamic, 16)
    for (int g = 0; g < G; ++g) {
      int r0 = d.start[g], m = d.start[g + 1] - r0, dim = m * K1;
      Mat D(dim, q); Vec r(dim); Mat V = Mat::Zero(dim, dim);
      D.setZero();
      for (int j = 0; j < m; ++j) {
        int row = r0 + j; double sw = std::sqrt(d.w[row]);
        int yc = d.y[row];                            // 1..K
        double plo = yc >= 2 ? F(row, yc - 2) : 0.0, phi = yc <= K1 ? F(row, yc - 1) : 1.0;
        llt[tid] += d.w[row] * std::log(std::max(phi - plo, 1e-300));
        for (int a = 0; a < K1; ++a) {
          int ia = j * K1 + a;
          r[ia] = sw * ((yc <= a + 1 ? 1.0 : 0.0) - F(row, a));
          D(ia, a) = sw * f(row, a);
          for (int c = 0; c < p; ++c) D(ia, K1 + c) = -sw * f(row, a) * d.X(row, c);
          for (int b = 0; b <= a; ++b) { double v = F(row, b) - F(row, a) * F(row, b); V(ia, j * K1 + b) = v; V(j * K1 + b, ia) = v; }
        }
        if (assoc > 0) for (int l = 0; l < j; ++l) {
          int row2 = r0 + l; double psi = std::exp(lpsi[assoc == 1 ? 0 : pair_index(d.wave[row], d.wave[row2], d.Tm)]);
          for (int a = 0; a < K1; ++a) for (int b = 0; b < K1; ++b) {
            double H, dH; plackett(F(row, a), F(row2, b), psi, H, dH);
            double v = H - F(row, a) * F(row2, b); V(j * K1 + a, l * K1 + b) = v; V(l * K1 + b, j * K1 + a) = v;
          }
        }
      }
      if (assoc == 0) {                               // block-diagonal: one (K-1) x (K-1) solve per response
        Vec s = Vec::Zero(q);
        for (int j = 0; j < m; ++j) {
          Eigen::LLT<Mat> ch(V.block(j * K1, j * K1, K1, K1));
          if (ch.info() != Eigen::Success) { okt[tid] = 0; continue; }
          Bt[tid].noalias() += D.middleRows(j * K1, K1).transpose() * ch.solve(D.middleRows(j * K1, K1));
          s.noalias() += D.middleRows(j * K1, K1).transpose() * ch.solve(r.segment(j * K1, K1));
        }
        ut[tid] += s;
        if (wantM) Mt[tid].noalias() += s * s.transpose();
      } else {
        Eigen::LDLT<Mat> ch(V);
        if (ch.info() != Eigen::Success || !ch.isPositive()) { okt[tid] = 0; continue; }
        Mat VD = ch.solve(D); Vec s = D.transpose() * ch.solve(r);
        Bt[tid].noalias() += D.transpose() * VD; ut[tid] += s;
        if (wantM) Mt[tid].noalias() += s * s.transpose();
      }
    }
  }
  for (int t = 0; t < nt; ++t) { B += Bt[t]; u += ut[t]; M += Mt[t]; ll += llt[t]; if (!okt[t]) ok = false; }
}

// Newton solve of the global odds-ratio moment equations, marginals held fixed
int update_psi(const Data& d, const Mat& F, int assoc, Vec& lpsi) {
  int G = d.start.size() - 1, K1 = d.K - 1, np = lpsi.size(), it;
  for (it = 0; it < 50; ++it) {
    Vec sc = Vec::Zero(np), inf = Vec::Zero(np);
    int nt = d.nthreads; std::vector<Vec> sct(nt, Vec::Zero(np)), inft(nt, Vec::Zero(np));
#pragma omp parallel num_threads(nt)
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
#pragma omp for schedule(dynamic, 16)
      for (int g = 0; g < G; ++g) {
        int r0 = d.start[g], m = d.start[g + 1] - r0;
        for (int j = 1; j < m; ++j) for (int l = 0; l < j; ++l) {
          int row = r0 + j, row2 = r0 + l, k = assoc == 1 ? 0 : pair_index(d.wave[row], d.wave[row2], d.Tm);
          double psi = std::exp(lpsi[k]), ww = std::sqrt(d.w[row] * d.w[row2]);
          for (int a = 0; a < K1; ++a) for (int b = 0; b < K1; ++b) {
            double H, dH; plackett(F(row, a), F(row2, b), psi, H, dH);
            double z = (d.y[row] <= a + 1 && d.y[row2] <= b + 1) ? 1.0 : 0.0;
            sct[tid][k] += ww * (z - H) * dH; inft[tid][k] += ww * dH * dH;
          }
        }
      }
    }
    for (int t = 0; t < nt; ++t) { sc += sct[t]; inf += inft[t]; }
    double mx = 0;
    for (int k = 0; k < np; ++k) {
      if (inf[k] <= 0) continue;
      double st = sc[k] / inf[k]; st = std::max(-2.0, std::min(2.0, st));
      lpsi[k] = std::max(-15.0, std::min(15.0, lpsi[k] + st)); mx = std::max(mx, std::fabs(st));
    }
    if (mx < 1e-10) break;
  }
  return it;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List ordgee_core(const Eigen::MatrixXd& X, const Eigen::VectorXi& y, const Eigen::VectorXd& w, const Eigen::VectorXi& start,
                       const Eigen::VectorXi& wave, int K, int link, int assoc, int Tm, Eigen::VectorXd gam, Eigen::VectorXd lpsi,
                       int maxit, double tol, int nthreads) {
  Data d{X, y, w, start, wave, K, link, Tm, std::max(1, nthreads)};
  int K1 = K - 1, q = gam.size();
  Mat F, f, B, M; Vec u; double ll; bool ok = true, conv = false; int it;
  margins(d, gam, F, f);
  if (assoc > 0) update_psi(d, F, assoc, lpsi);
  for (it = 0; it < maxit; ++it) {
    assemble(d, F, f, assoc, lpsi, false, B, u, M, ll, ok);
    if (!ok) Rcpp::stop("ordinal GEE: the working covariance is not positive definite (association too strong for the fitted margins)");
    Vec step = B.ldlt().solve(u);
    double h = 1.0; Vec g2;
    for (int k = 0; k < 30; ++k) {                    // keep the thresholds increasing
      g2 = gam + h * step; bool inc = true;
      for (int a = 1; a < K1; ++a) if (g2[a] <= g2[a - 1]) inc = false;
      if (inc) break; h /= 2;
    }
    gam = g2; margins(d, gam, F, f);
    Vec lold = lpsi;
    if (assoc > 0) update_psi(d, F, assoc, lpsi);
    double dmax = (h * step).cwiseAbs().maxCoeff(); if (assoc > 0) dmax = std::max(dmax, (lpsi - lold).cwiseAbs().maxCoeff());
    if (dmax < tol) { conv = true; ++it; break; }
  }
  assemble(d, F, f, assoc, lpsi, true, B, u, M, ll, ok);
  Mat Bi = B.ldlt().solve(Mat::Identity(q, q));
  Mat Vr = Bi * M * Bi;
  // independence information at the estimate (QIC) and the log-likelihood
  Mat B0, M0; Vec u0; double ll0; bool ok0;
  assemble(d, F, f, 0, lpsi, false, B0, u0, M0, ll0, ok0);
  return Rcpp::List::create(Rcpp::Named("gam") = gam, Rcpp::Named("lpsi") = lpsi, Rcpp::Named("V_model") = Bi, Rcpp::Named("V_robust") = Vr,
                            Rcpp::Named("Iind") = B0, Rcpp::Named("loglik") = ll0, Rcpp::Named("score") = u,
                            Rcpp::Named("iter") = it, Rcpp::Named("converged") = conv);
}

// Small dense routines written for omnireg: Moore-Penrose inverse, the unit-lower factor of a symmetric matrix
// (sequential / Type I hypotheses), the Kenward-Roger scaling and denominator df (Kenward and Roger 1997), and the
// rank-r Wald statistic for a smooth term (Wood 2013).
#include <RcppEigen.h>
#include <cmath>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

// Moore-Penrose inverse from the SVD; singular values at or below tol * (largest) count as zero
// [[Rcpp::export]]
Eigen::MatrixXd pinv_cpp(const Eigen::MatrixXd& X, double tol) {
  if (X.size() == 0) return Mat::Zero(X.cols(), X.rows());
#if EIGEN_VERSION_AT_LEAST(3, 4, 90)
  Eigen::BDCSVD<Mat, Eigen::ComputeThinU | Eigen::ComputeThinV> sv(X);
#else
  Eigen::BDCSVD<Mat> sv(X, Eigen::ComputeThinU | Eigen::ComputeThinV);
#endif
  const Vec& s = sv.singularValues();
  const double cut = std::max(tol * (s.size() ? s[0] : 0.0), 0.0);
  Vec inv = Vec::Zero(s.size());
  for (int i = 0; i < s.size(); ++i) if (s[i] > cut) inv[i] = 1.0 / s[i];
  return sv.matrixV() * inv.asDiagonal() * sv.matrixU().transpose();
}

// A = L D L' without pivoting, L unit lower triangular; a pivot below eps (an aliased column) zeroes its column of L.
// The rows of L' are the sequential (Type I) hypotheses of the columns of A = X'X (or the information).
// [[Rcpp::export]]
Eigen::MatrixXd unit_lower_cpp(const Eigen::MatrixXd& A, double eps) {
  const int n = A.rows(); Mat L = Mat::Identity(n, n); Vec d = Vec::Zero(n);
  for (int i = 0; i < n; ++i) {
    double di = A(i, i); for (int k = 0; k < i; ++k) di -= L(i, k) * L(i, k) * d[k];
    d[i] = di;
    for (int j = i + 1; j < n; ++j) {
      if (std::abs(di) < eps) { L(j, i) = 0; continue; }
      double v = A(j, i); for (int k = 0; k < i; ++k) v -= L(j, k) * L(i, k) * d[k];
      L(j, i) = v / di;
    }
  }
  for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) if (std::abs(L(i, j)) < eps) L(i, j) = 0;
  return L;
}

// Kenward-Roger (1997, section 4) for the hypothesis L beta = 0 with ell = rank(L): with Theta = L'(L Phi L')^{-1} L and
// U_i = Theta Phi P_i Phi, A1 = sum_ij W_ij tr(U_i) tr(U_j), A2 = sum_ij W_ij tr(U_i U_j); then B, g, c1..c3, the
// approximate mean E* and variance V* of the Wald statistic / ell, and the matched F(ell, m) with scale lambda.
// [[Rcpp::export]]
List kr_scale_cpp(const Eigen::MatrixXd& Phi, const Eigen::MatrixXd& L, List P, const Eigen::MatrixXd& W, int ell) {
  const int ng = P.size();
  Mat LPL = L * Phi * L.transpose();
  Mat Theta = L.transpose() * LPL.ldlt().solve(L);
  Mat TPhi = Theta * Phi;
  std::vector<Mat> U(ng); Vec tr(ng);
  for (int i = 0; i < ng; ++i) { Mat Pi = as<Mat>(P[i]); U[i] = TPhi * Pi * Phi; tr[i] = U[i].trace(); }
  double A1 = 0, A2 = 0;
  for (int i = 0; i < ng; ++i) for (int j = 0; j < ng; ++j) {
    A1 += W(i, j) * tr[i] * tr[j];
    A2 += W(i, j) * (U[i].cwiseProduct(U[j].transpose())).sum();   // tr(U_i U_j)
  }
  const double l = ell;
  double m = R_PosInf, lambda = 1.0;
  if (A2 > 0 && std::isfinite(A1) && std::isfinite(A2)) {
    double B = (A1 + 6.0 * A2) / (2.0 * l);
    double g = ((l + 1.0) * A1 - (l + 4.0) * A2) / ((l + 2.0) * A2);
    double den = 3.0 * l + 2.0 * (1.0 - g);
    double c1 = g / den, c2 = (l - g) / den, c3 = (l + 2.0 - g) / den;
    double Estar = 1.0 / (1.0 - A2 / l);
    double Vstar = (2.0 / l) * (1.0 + c1 * B) / ((1.0 - c2 * B) * (1.0 - c2 * B) * (1.0 - c3 * B));
    double rho = Vstar / (2.0 * Estar * Estar);
    double mm = 4.0 + (l + 2.0) / (l * rho - 1.0);
    if (std::isfinite(mm) && mm > 2.0) { m = mm; lambda = m / (Estar * (m - 2.0)); }
  }
  return List::create(_["A1"] = A1, _["A2"] = A2, _["df"] = m, _["scale"] = lambda);
}

// Wood's (2013) Wald statistic for a smooth f = X p with covariance V of p, at a possibly non-integer rank r = k + nu.
// X here is R from X = Q R; T = (R p)' (R V R')^{r-} (R p), where the rank-r pseudo-inverse keeps the k leading eigenvalues and,
// for 0 < nu < 1, gives the k-th and (k+1)-th directions the 2 x 2 block Lambda^{-1/2} [1 b; b nu] Lambda^{-1/2},
// b = sqrt(nu (1 - nu) / 2). The block's square root has two signs, so both versions of the statistic are returned
// (their p-values are averaged); the null law is sum_j w_j chi^2_1 with the weights returned.
// [[Rcpp::export]]
List wood_stat_cpp(const Eigen::VectorXd& p, const Eigen::MatrixXd& X, const Eigen::MatrixXd& V, double rank) {
  const Mat& R = X;                                      // the triangular factor of the smooth's model matrix
  Mat M = R * V * R.transpose(); M = 0.5 * (M + M.transpose());
  Eigen::SelfAdjointEigenSolver<Mat> es(M);
  const int m = M.rows();
  Vec lam = es.eigenvalues().reverse(); Mat E = es.eigenvectors().rowwise().reverse();   // decreasing
  // eigenvectors are defined up to sign; fix it (first element non-negative) so the reported statistic, which depends
  // on the relative sign of the two directions in the fractional block, follows mgcv's convention
  for (int j = 0; j < m; ++j) if (E(0, j) < 0) E.col(j) *= -1.0;
  int k = std::max(0, (int)std::floor(rank)); double nu = std::abs(rank - k);
  int k1 = nu > 0 ? k + 1 : k;
  const double lmax = lam.size() ? lam[0] : 0.0;
  int rest = 0; for (int i = 0; i < m; ++i) if (lam[i] > lmax * std::pow(2.220446049250313e-16, 0.9)) ++rest;
  if (rest < k1) { k = k1 = rest; nu = 0; rank = rest; }
  Vec z = E.transpose() * (R * p);                       // coordinates of R p on the eigenvectors
  double d = 0, d1 = 0; Vec w;
  if (nu > 0 && k > 0) {
    for (int i = 0; i < k - 1; ++i) { double t = z[i] * z[i] / lam[i]; d += t; d1 += t; }
    double b = std::sqrt(std::max(0.0, 0.5 * nu * (1.0 - nu)));
    Eigen::Matrix2d Bm; Bm << 1.0, b, b, nu;
    Eigen::Matrix2d Si = Eigen::Vector2d(1.0 / std::sqrt(lam[k - 1]), 1.0 / std::sqrt(lam[k])).asDiagonal();
    Eigen::Matrix2d C = Si * Bm * Si;
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eb(C);
    Eigen::Matrix2d S = eb.eigenvectors() * eb.eigenvalues().cwiseMax(0).cwiseSqrt().asDiagonal() * eb.eigenvectors().transpose();
    Eigen::Vector2d zz(z[k - 1], z[k]);
    Eigen::Vector2d a = S * zz;                            // the two directions combined by C^{1/2}
    Eigen::Matrix2d F; F << -1, 0, 0, 1;
    Eigen::Vector2d a1 = S * (F * zz);
    d += a.squaredNorm(); d1 += a1.squaredNorm();
    w = Vec::Ones(k1);
    if (k1 > 1) { double rp = nu + 1.0; w[k - 1] = (rp + std::sqrt(rp * (2.0 - rp))) / 2.0; w[k1 - 1] = rp - w[k - 1]; }
  } else {
    int kk = k == 0 ? 1 : k;
    for (int i = 0; i < std::min(kk, m); ++i) d += z[i] * z[i] / lam[i];
    d1 = d; if (k == 1) rank = 1;
    w = Vec::Ones(nu > 0 ? 1 : 0);
  }
  return List::create(_["d"] = d, _["d1"] = d1, _["weights"] = w, _["rank"] = rank, _["fractional"] = nu > 0);
}

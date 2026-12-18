// Robust linear regression: M-estimation by IRLS (Huber, bisquare, Hampel; scale by MAD) and MM-estimation
// (Yohai 1987: fast-S initial estimate and scale of Salibian-Barrera and Yohai 2006, then a bisquare M-step at that
// scale); robust quasi-likelihood GLMs (Cantoni and Ronchetti 2001).
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;
int omni_threads_get();

// bisquare chi normalized to sup 1, and its IRLS weight rho'(u)/u
static inline double chi_bs(double u, double c) { const double z = u / c; if (std::fabs(z) >= 1) return 1.0; const double t = 1 - z * z; return 1 - t * t * t; }
static inline double wchi_bs(double u, double c) { const double z = u / c; if (std::fabs(z) >= 1) return 0.0; const double t = 1 - z * z; return 6.0 / (c * c) * t * t; }
static inline double wpsi_bs(double u, double c) { const double z = u / c; if (std::fabs(z) >= 1) return 0.0; const double t = 1 - z * z; return t * t; }

static double median_abs(const Vec& r) {
  std::vector<double> a(r.size()); for (int i = 0; i < r.size(); ++i) a[i] = std::fabs(r[i]);
  const size_t n = a.size(), h = n / 2; std::nth_element(a.begin(), a.begin() + h, a.end());
  double m = a[h]; if (n % 2 == 0) { m = 0.5 * (m + *std::max_element(a.begin(), a.begin() + h)); } return m;
}

// M-scale: s with mean chi(r / s) = b. Safeguarded Newton in log s (f decreasing in s), with the fixed-point
// step s^2 <- s^2 mean chi / b as the fallback; a few iterations instead of the fixed point's dozens
static double mscale(const Vec& r, double c, double b, double s0, double tol, int maxit) {
  double s = s0 > 0 ? s0 : median_abs(r) / 0.6745; if (s <= 0) return 0;
  const int n = r.size(); const double c2 = c * c;
  for (int it = 0; it < maxit; ++it) {
    double m = 0, dm = 0;                                   // mean chi(u) and d mean chi / d log s = -mean chi'(u) u
    for (int i = 0; i < n; ++i) {
      const double u = r[i] / s, z2 = u * u / c2;
      if (z2 >= 1) { m += 1; continue; }
      const double t = 1 - z2; m += 1 - t * t * t; dm -= 6 * z2 * t * t;
    }
    m /= n; dm /= n;
    const double f = m - b;
    double sn;
    if (dm < -1e-12) { double step = -f / dm; step = std::max(-1.0, std::min(1.0, step)); sn = s * std::exp(step); }
    else sn = s * std::sqrt(m / b);
    if (std::fabs(sn - s) <= tol * s) { s = sn; break; }
    s = sn;
  }
  return s;
}

// weighted least squares by the normal equations (p small); QR if they are ill-conditioned
static Vec wls(const Mat& X, const Vec& y, const Vec& w) {
  const int p = X.cols();
  Mat XtWX = Mat::Zero(p, p); Vec XtWy = Vec::Zero(p);
  XtWX.selfadjointView<Eigen::Lower>().rankUpdate((X.array().colwise() * w.array().sqrt()).matrix().transpose());
  XtWy = X.transpose() * (w.array() * y.array()).matrix();
  Eigen::LDLT<Mat> ld(XtWX.selfadjointView<Eigen::Lower>());
  if (ld.info() == Eigen::Success && ld.rcond() > 1e-10) return ld.solve(XtWy);
  Mat Xw = X.array().colwise() * w.array().sqrt();
  Vec yw = y.array() * w.array().sqrt();
  return Xw.colPivHouseholderQr().solve(yw);
}

// candidate S-estimates from random elemental subsets (Salibian-Barrera and Yohai 2006): each subset of p rows
// gives an exact fit, improved by kfast IRLS steps; a candidate's M-scale is computed only if its residuals
// could beat the worst kept scale. Keeps the `keep` smallest scales.
static void s_candidates(const Mat& X, const Vec& y, double c, double b, int nres, int kfast, int keep, double tol, int maxit_scale,
                         std::vector<Vec>& best_b, std::vector<double>& best_s) {
  const int n = X.rows(), p = X.cols();
  std::vector<int> idx(n); for (int i = 0; i < n; ++i) idx[i] = i;
  for (int rs = 0; rs < nres; ++rs) {
    Vec beta; bool ok = false;
    for (int tries = 0; tries < 100 && !ok; ++tries) {
      for (int j = 0; j < p; ++j) { const int k = j + (int)std::floor(unif_rand() * (n - j)); std::swap(idx[j], idx[k]); }
      Mat Xs(p, p); Vec ys(p); for (int j = 0; j < p; ++j) { Xs.row(j) = X.row(idx[j]); ys[j] = y[idx[j]]; }
      Eigen::FullPivLU<Mat> lu(Xs); if (lu.rank() < p) continue;
      beta = lu.solve(ys); ok = true;
    }
    if (!ok) continue;
    Vec r = y - X * beta; double s = mscale(r, c, b, 0, tol, maxit_scale); if (s <= 0) continue;
    for (int k = 0; k < kfast; ++k) {
      Vec w(n); for (int i = 0; i < n; ++i) w[i] = wchi_bs(r[i] / s, c);
      beta = wls(X, y, w); r = y - X * beta;
    }
    if ((int)best_s.size() == keep) {
      const double sw = *std::max_element(best_s.begin(), best_s.end());
      double m = 0; for (int i = 0; i < n; ++i) m += chi_bs(r[i] / sw, c);
      if (m / n >= b) continue;
      s = mscale(r, c, b, sw, tol, maxit_scale);
    } else s = mscale(r, c, b, s, tol, maxit_scale);
    if ((int)best_s.size() < keep) { best_s.push_back(s); best_b.push_back(beta); }
    else { int worst = std::max_element(best_s.begin(), best_s.end()) - best_s.begin(); if (s < best_s[worst]) { best_s[worst] = s; best_b[worst] = beta; } }
  }
}

// IRLS for the S-estimate from beta (scale updated each step, to relative accuracy stol) until the relative
// change in beta is below tol, at most kmax steps
static double s_refine(const Mat& X, const Vec& y, double c, double b, Vec& beta, double s, int kmax, double tol, double stol, int maxit_scale, int& it) {
  const int n = X.rows(); Vec r = y - X * beta; it = 0;
  for (; it < kmax; ++it) {
    Vec w(n); for (int i = 0; i < n; ++i) w[i] = wchi_bs(r[i] / s, c);
    Vec bn = wls(X, y, w);
    const double ch = (bn - beta).norm() / std::max(beta.norm(), 1e-20);
    beta = bn; r = y - X * beta; s = mscale(r, c, b, s, stol, maxit_scale);
    if (ch <= tol) break;
  }
  return s;
}

// Fast-S. For n above nsub the candidate search runs on a random subsample of nsub rows; its 5 * bestr best
// candidates are then taken through two IRLS steps on all the data and the bestr best of those refined fully.
// [[Rcpp::export]]
List rob_fast_s(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, double c, double b, int nres, int kfast,
                int bestr, int kmax, double tol, int maxit_scale, int nsub) {
  const int n = X.rows(), p = X.cols();
  std::vector<Vec> best_b; std::vector<double> best_s;
  GetRNGstate();
  if (nsub > 0 && n > nsub) {
    std::vector<int> idx(n); for (int i = 0; i < n; ++i) idx[i] = i;
    for (int j = 0; j < nsub; ++j) { const int k = j + (int)std::floor(unif_rand() * (n - j)); std::swap(idx[j], idx[k]); }
    Mat Xs(nsub, p); Vec ys(nsub); for (int j = 0; j < nsub; ++j) { Xs.row(j) = X.row(idx[j]); ys[j] = y[idx[j]]; }
    std::vector<Vec> sb; std::vector<double> ss;
    s_candidates(Xs, ys, c, b, nres, kfast, 5 * bestr, tol, maxit_scale, sb, ss);
    for (size_t m = 0; m < ss.size(); ++m) {
      Vec beta = sb[m]; int it;
      const double s = s_refine(X, y, c, b, beta, mscale(y - X * beta, c, b, ss[m], tol, maxit_scale), 2, 0.0, tol, maxit_scale, it);
      if ((int)best_s.size() < bestr) { best_s.push_back(s); best_b.push_back(beta); }
      else { int worst = std::max_element(best_s.begin(), best_s.end()) - best_s.begin(); if (s < best_s[worst]) { best_s[worst] = s; best_b[worst] = beta; } }
    }
  } else s_candidates(Mat(X), Vec(y), c, b, nres, kfast, bestr, tol, maxit_scale, best_b, best_s);
  PutRNGstate();
  if (best_s.empty()) stop("fast-S: no nonsingular subsample");
  double sbest = R_PosInf; Vec bbest; int itbest = 0;
  for (size_t m = 0; m < best_s.size(); ++m) {
    Vec beta = best_b[m]; int it;
    const double s = s_refine(X, y, c, b, beta, best_s[m], kmax, tol, tol, maxit_scale, it);
    if (s < sbest) { sbest = s; bbest = beta; itbest = it; }
  }
  return List::create(_["coefficients"] = bbest, _["scale"] = sbest, _["iterations"] = itbest);
}

// M-step with bisquare psi at a fixed scale (the MM estimate), from beta0
// [[Rcpp::export]]
List rob_mstep_bs(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, Eigen::VectorXd beta, double s, double c, double tol, int maxit) {
  const int n = X.rows(); Vec r = y - X * beta; int it = 0; bool conv = false;
  for (; it < maxit; ++it) {
    Vec w(n); for (int i = 0; i < n; ++i) w[i] = wpsi_bs(r[i] / s, c);
    Vec bn = wls(X, y, w);
    const double ch = (bn - beta).norm() / std::max(beta.norm(), 1e-20);
    beta = bn; r = y - X * beta;
    if (ch <= tol) { conv = true; break; }
  }
  return List::create(_["coefficients"] = beta, _["iterations"] = it, _["converged"] = conv);
}

// M-estimation by IRLS with scale re-estimated by MAD each iteration (MASS::rlm, scale.est = "MAD");
// psi: 1 Huber (k), 2 bisquare (c), 3 Hampel (a, b, c); prior weights w0
// [[Rcpp::export]]
List rob_m_irls(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, Eigen::VectorXd w0, int psi, NumericVector tun,
                double acc, int maxit) {
  const int n = X.rows();
  Vec beta = wls(X, y, w0); Vec r = y - X * beta; double s = 0; int it = 0; bool conv = false;
  Vec w(n);
  for (; it < maxit; ++it) {
    // MASS: scale = median(|resid|) / 0.6745 over the residuals (prior weights enter the fit only)
    s = median_abs(r) / 0.6745;
    for (int i = 0; i < n; ++i) {
      const double u = std::fabs(r[i] / s);
      double wi;
      if (psi == 1) wi = u <= tun[0] ? 1.0 : tun[0] / u;
      else if (psi == 2) { const double z = u / tun[0]; wi = z < 1 ? (1 - z * z) * (1 - z * z) : 0.0; }
      else { const double a = tun[0], bb = tun[1], cc = tun[2];
        wi = u <= a ? 1.0 : (u <= bb ? a / u : (u <= cc ? a * (cc - u) / ((cc - bb) * u) : 0.0)); }
      w[i] = wi * w0[i];
    }
    Vec rold = r;
    beta = wls(X, y, w); r = y - X * beta;
    const double d = std::sqrt((rold - r).squaredNorm() / std::max(1e-20, rold.squaredNorm()));
    if (d <= acc) { conv = true; break; }
  }
  return List::create(_["coefficients"] = beta, _["scale"] = s, _["iterations"] = it + 1, _["converged"] = conv);
}

// Covariance of the MM-estimator (Croux, Dhaene and Hoorelbeke 2003), allowing for the estimated S-scale and
// not assuming symmetric errors. The MM-step solves sum psi(u_i) x_i = 0, u = r / s, at the S-scale s, which
// solves mean chi(u0) = b at the S-residuals u0 = r0 / s; the S-coefficients drop out to first order (their
// own equation makes the scale equation flat in them). Stacking the two equations gives the influence of
// observation i, s M^-1 [psi(u_i) x_i - a (chi(u0_i) - b)] with M = sum psi'(u) x x' and
// a = sum psi'(u) u x / sum chi'(u0) u0, so (using sum psi x = 0 and E chi = b = 1/2 for the variance of chi)
//   V = s^2 M^-1 [ sum psi^2 x x' - w a' - a w' + (sum chi0^2 - n / 4) a a' ] M^-1,   w = sum psi chi0 x.
// Bisquare psi (tuning cpsi) and chi (tuning cchi, chi scaled to sup 1). If rounding leaves V indefinite, its
// negative eigenvalues are set to zero and the variances restored.
// [[Rcpp::export]]
Eigen::MatrixXd rob_mm_vcov(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> r, const Eigen::Map<Eigen::VectorXd> r0,
                            double s, double cpsi, double cchi) {
  const int n = X.rows(), p = X.cols();
  Mat M = Mat::Zero(p, p), B = Mat::Zero(p, p);
  Vec mv = Vec::Zero(p), w = Vec::Zero(p);
  double den = 0, q = 0;
  for (int i = 0; i < n; ++i) {
    const double u = r[i] / s, z = u / cpsi;
    double ps = 0, dps = 0;
    if (std::fabs(z) < 1) { const double t = 1 - z * z; ps = u * t * t; dps = t * (1 - 5 * z * z); }
    const double u0 = r0[i] / s, z0 = u0 / cchi;
    double ch = 1, dch = 0;
    if (std::fabs(z0) < 1) { const double t = 1 - z0 * z0; ch = 1 - t * t * t; dch = 6 * u0 / (cchi * cchi) * t * t; }
    den += dch * u0; q += ch * ch;
    const auto xi = X.row(i).transpose();
    if (dps != 0) { M.selfadjointView<Eigen::Lower>().rankUpdate(xi, dps); mv += (dps * u) * xi; }
    if (ps != 0) { B.selfadjointView<Eigen::Lower>().rankUpdate(xi, ps * ps); w += (ps * ch) * xi; }
  }
  const Mat Ms = M.selfadjointView<Eigen::Lower>(), Bs = B.selfadjointView<Eigen::Lower>();
  const Vec a = mv / den;
  const Mat mid = Bs - w * a.transpose() - a * w.transpose() + (q - 0.25 * n) * a * a.transpose();
  const Mat Mi = Ms.ldlt().solve(Mat::Identity(p, p));
  Mat V = s * s * Mi * mid * Mi;
  V = 0.5 * (V + V.transpose());
  Eigen::SelfAdjointEigenSolver<Mat> es(V);
  if (es.eigenvalues().minCoeff() < 0) {
    const Vec d0 = V.diagonal();
    Mat Vp = es.eigenvectors() * es.eigenvalues().cwiseMax(0.0).asDiagonal() * es.eigenvectors().transpose();
    Vec sc(p); for (int j = 0; j < p; ++j) sc[j] = Vp(j, j) > 0 ? std::sqrt(std::max(0.0, d0[j]) / Vp(j, j)) : 0.0;
    V = sc.asDiagonal() * Vp * sc.asDiagonal();
  }
  return V;
}

// Moments of the Huber psi of the Pearson residual of a binomial (N trials, count Y) or Poisson count, for the
// robust quasi-likelihood of Cantoni and Ronchetti (2001). With m = E Y, sd sigma, r = (Y - m) / sigma and
// psi = max(-c, min(r, c)), psi is -c for Y <= H = floor(m - c sigma), c for Y > K = floor(m + c sigma) and r
// between. The truncated moments come from E[Y 1(Y <= k)] = m F1(k - 1) and E[Y(Y - 1) 1(Y <= k)] = m2 F2(k - 2),
// where F1, F2 are the cdfs of Bin(N - 1, mu), Bin(N - 2, mu) (Poisson: the same Poisson cdf) and
// m2 = E Y(Y - 1). With D_j the F_j-probability of (H - j, K - j] and T = E[(Y - m)^2; H < Y <= K]:
//   E psi = c (1 - F(K) - F(H)) + m (D1 - D0) / sigma,   E psi^2 = c^2 (1 - D0) + T / sigma^2,
//   E[psi (Y - m)] / sigma^2 = c m (F(H) - F1(H - 1) + F(K) - F1(K - 1)) / sigma^2 + T / sigma^3,
//   T = m2 D2 + m (1 - 2 m) D1 + m^2 D0.
// The reduced cdfs need no further cdf calls: Bin(N) = Bin(N - 1) + Bernoulli(mu) gives
// F_{N-1}(k - 1) = F_N(k) - (1 - mu) f_{N-1}(k), and for the Poisson F(k - 1) = F(k) - f(k).
static void huber_moments(double p, double N, double c, bool binom, double* out) {
  double m, sd, m2;
  if (binom) { m = N * p; sd = std::sqrt(N * p * (1 - p)); m2 = N * (N - 1) * p * p; }
  else { m = p; sd = std::sqrt(p); m2 = p * p; }
  if (!(sd > 0)) { out[0] = out[1] = out[2] = 0; return; }
  const double H = std::floor(m - c * sd), K = std::floor(m + c * sd);
  double FH, FK, F1H, F1K, F2H = 0, F2K = 0;
  if (binom) {
    FH = R::pbinom(H, N, p, 1, 0); FK = R::pbinom(K, N, p, 1, 0);
    F1H = FH - (1 - p) * R::dbinom(H, N - 1, p, 0); F1K = FK - (1 - p) * R::dbinom(K, N - 1, p, 0);
    if (N >= 2) { F2H = F1H - (1 - p) * R::dbinom(H - 1, N - 2, p, 0); F2K = F1K - (1 - p) * R::dbinom(K - 1, N - 2, p, 0); }
  } else {
    FH = R::ppois(H, p, 1, 0); FK = R::ppois(K, p, 1, 0);
    F1H = FH - R::dpois(H, p, 0); F1K = FK - R::dpois(K, p, 0);
    F2H = F1H - R::dpois(H - 1, p, 0); F2K = F1K - R::dpois(K - 1, p, 0);
  }
  const double D0 = FK - FH, D1 = F1K - F1H, D2 = F2K - F2H;
  const double T = m2 * D2 + m * (1 - 2 * m) * D1 + m * m * D0;
  out[0] = c * (1 - FK - FH) + m * (D1 - D0) / sd;
  out[1] = c * c * (1 - D0) + T / (sd * sd);
  out[2] = c * m * (FH - F1H + FK - F1K) / (sd * sd) + T / (sd * sd * sd);
}

// [[Rcpp::export]]
NumericMatrix rglm_moments(NumericVector mu, NumericVector ni, double c, bool binom) {
  const int n = mu.size(); NumericMatrix out(n, 3); double o[3];
  for (int i = 0; i < n; ++i) { huber_moments(mu[i], ni[i], c, binom, o); out(i, 0) = o[0]; out(i, 1) = o[1]; out(i, 2) = o[2]; }
  return out;
}

// links for the robust GLM: 0 logit, 1 probit, 2 cauchit, 3 cloglog, 4 log, 5 identity, 6 sqrt
static inline double lk_fun(int lk, double mu) {
  switch (lk) { case 0: return std::log(mu / (1 - mu)); case 1: return R::qnorm(mu, 0, 1, 1, 0); case 2: return R::qcauchy(mu, 0, 1, 1, 0);
    case 3: return std::log(-std::log1p(-mu)); case 4: return std::log(mu); case 5: return mu; default: return std::sqrt(mu); }
}
static inline void lk_inv(int lk, double eta, double& mu, double& d) {
  const double eps = std::numeric_limits<double>::epsilon();
  switch (lk) {
    case 0: { const double e = std::exp(-std::fabs(eta)); mu = eta >= 0 ? 1 / (1 + e) : e / (1 + e); mu = std::min(std::max(mu, eps), 1 - eps); d = std::max(e / ((1 + e) * (1 + e)), eps); break; }
    case 1: { const double t = -R::qnorm(eps, 0, 1, 1, 0); const double e = std::min(std::max(eta, -t), t); mu = R::pnorm(e, 0, 1, 1, 0); d = std::max(R::dnorm(eta, 0, 1, 0), eps); break; }
    case 2: { const double t = -R::qcauchy(eps, 0, 1, 1, 0); const double e = std::min(std::max(eta, -t), t); mu = R::pcauchy(e, 0, 1, 1, 0); d = std::max(R::dcauchy(eta, 0, 1, 0), eps); break; }
    case 3: { mu = std::min(std::max(-std::expm1(-std::exp(eta)), eps), 1 - eps); const double e = std::min(eta, 700.0); d = std::max(std::exp(e) * std::exp(-std::exp(e)), eps); break; }
    case 4: mu = std::max(std::exp(eta), eps); d = mu; break;
    case 5: mu = eta; d = 1; break;
    default: mu = eta * eta; d = 2 * eta; break;
  }
}

// Robust quasi-likelihood GLM (Cantoni and Ronchetti 2001) for binomial (y the proportion, ni trials) or Poisson
// counts. The ML fit by IRLS gives the start; then Fisher scoring on
//   U(theta) = sum_i [psi_c(r_i) - E psi_c(r_i)] v_i x_i,   v_i = mu_i' sqrt(ni_i) / sd_i (sd per trial),
// with slope M = sum_i E[psi_c(r_i) dlogf/dmu_i] mu_i' v_i x_i x_i' (E[psi (Y - m)] / sigma^2 times ni on the
// proportion scale). Covariance M^-1 Q M^-1 n with Q = (1/n) sum_i E[psi_c^2] v_i^2 x_i x_i' - alpha alpha' and
// alpha = (1/n) sum_i E[psi_c] v_i x_i (Q and M as averages).
// [[Rcpp::export]]
List rglm_fit(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, const Eigen::Map<Eigen::VectorXd> ni,
              const Eigen::Map<Eigen::VectorXd> off, bool binom, int link, double c, double tol, int maxit) {
  const int n = X.rows(), p = X.cols();
  const int nth = n >= 20000 ? omni_threads_get() : 1; (void)nth;
  Vec eta(n), mu(n), d(n), r(n), v(n), slope(n), e1(n), e2(n), w(n), z(n);
  auto at = [&](const Vec& th) { eta = X * th + off;
    for (int i = 0; i < n; ++i) lk_inv(link, eta[i], mu[i], d[i]); };
  // ML start (IRLS on the deviance)
  for (int i = 0; i < n; ++i) {
    const double m0 = binom ? (ni[i] * y[i] + 0.5) / (ni[i] + 1) : y[i] + 0.1;
    eta[i] = lk_fun(link, m0); lk_inv(link, eta[i], mu[i], d[i]);
  }
  Vec theta = Vec::Zero(p);
  double dev_old = R_PosInf;
  for (int it = 0; it < 100; ++it) {
    double dev = 0;
    for (int i = 0; i < n; ++i) {
      const double var = binom ? mu[i] * (1 - mu[i]) : mu[i];
      w[i] = ni[i] * d[i] * d[i] / var; z[i] = eta[i] - off[i] + (y[i] - mu[i]) / d[i];
    }
    theta = wls(X, z, w); at(theta);
    for (int i = 0; i < n; ++i) {
      if (binom) { const double a = y[i] > 0 ? y[i] * std::log(y[i] / mu[i]) : 0, b = y[i] < 1 ? (1 - y[i]) * std::log((1 - y[i]) / (1 - mu[i])) : 0; dev += 2 * ni[i] * (a + b); }
      else dev += 2 * ((y[i] > 0 ? y[i] * std::log(y[i] / mu[i]) : 0) - (y[i] - mu[i]));
    }
    if (std::fabs(dev - dev_old) / (std::fabs(dev) + 0.1) < 1e-10) break;
    dev_old = dev;
  }
  auto pieces = [&]() {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      const double sd1 = std::sqrt(binom ? mu[i] * (1 - mu[i]) : mu[i]);
      double o[3]; huber_moments(mu[i], ni[i], c, binom, o);
      e1[i] = o[0]; e2[i] = o[1];
      r[i] = ni[i] > 0 ? (y[i] - mu[i]) * std::sqrt(ni[i]) / sd1 : 0.0;
      v[i] = std::sqrt(ni[i]) * d[i] / sd1;
      slope[i] = ni[i] > 0 ? o[2] * ni[i] * d[i] * v[i] : 0.0;
    }
  };
  bool conv = false; int it = 0;
  for (; it < maxit; ++it) {
    pieces();
    Vec u(n); for (int i = 0; i < n; ++i) u[i] = (std::min(c, std::max(-c, r[i])) - e1[i]) * v[i];
    const Vec U = X.transpose() * u;
    const Mat Mfull = X.transpose() * (X.array().colwise() * slope.array()).matrix();
    const Vec step = Mfull.partialPivLu().solve(U);
    theta += step; at(theta);
    if (step.cwiseAbs().maxCoeff() <= tol * std::max(1.0, theta.cwiseAbs().maxCoeff())) { conv = true; ++it; break; }
  }
  pieces();
  const Mat M = X.transpose() * (X.array().colwise() * slope.array()).matrix() / n;
  const Vec alpha = X.transpose() * (e1.array() * v.array()).matrix() / n;
  const Mat Q = X.transpose() * (X.array().colwise() * (e2.array() * v.array().square())).matrix() / n - alpha * alpha.transpose();
  const Mat Mi = M.partialPivLu().inverse();
  Mat V = Mi * Q * Mi.transpose() / n; V = 0.5 * (V + V.transpose());
  return List::create(_["coefficients"] = theta, _["vcov"] = V, _["iterations"] = it, _["converged"] = conv,
                      _["eta"] = eta, _["mu"] = mu, _["resid"] = r);
}

// omnireg: generalized estimating equations (Liang and Zeger 1986).
//
// Rows are sorted by cluster; waves (0-based) give the position of each row within its cluster for
// the time-structured working correlations. With A = diag(V(mu)/w) and D = d mu / d beta, the working
// covariance is V_i = phi A_i^{1/2} R_i(alpha) A_i^{1/2}. Everything is computed on the standardized scale
// Xs = A^{-1/2} D (rows), r = A^{-1/2}(y - mu) (Pearson residuals), so that
//   D'V^{-1}D = Xs' R^{-1} Xs / phi  and  D'V^{-1}(y - mu) = Xs' R^{-1} r / phi.
// Fisher scoring for beta alternates with moment estimators for phi and alpha:
//   phi = sum r^2 / (N - p); exchangeable alpha = sum_{j<k} r_j r_k / (phi (npairs - p));
//   AR(1) and m-dependent: lag-l products over (pairs at lag l - p); unstructured: per pair of waves.
// R^{-1} is closed-form for independence, exchangeable, and AR(1) with consecutive waves; a Cholesky
// factorization otherwise (cluster sizes are small).
// Covariances: model-based B^{-1} (B = sum D'V^{-1}D), robust B^{-1} M B^{-1}, and the small-sample
// versions of Mancl-DeRouen (residuals scaled by (I - H_ii)^{-1}), Kauermann-Carroll ((I - H_ii)^{-1/2})
// and Fay-Graubard (diagonal p x p scaling of each cluster's score, bound b).

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <vector>

typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

namespace {

// family: 0 gaussian, 1 binomial (proportions with weights), 2 poisson, 3 Gamma, 4 inverse.gaussian
// link: 0 identity, 1 log, 2 logit, 3 probit, 4 cloglog, 5 inverse, 6 sqrt, 7 1/mu^2
inline double linkinv(int link, double e) {
  switch (link) {
    case 0: return e;
    case 1: return std::exp(e);
    case 2: return 1.0 / (1.0 + std::exp(-e));
    case 3: return R::pnorm(e, 0.0, 1.0, 1, 0);
    case 4: return -std::expm1(-std::exp(e));
    case 5: return 1.0 / e;
    case 6: return e * e;
    case 7: return 1.0 / std::sqrt(e);
  }
  return e;
}
inline double mueta(int link, double e) {
  switch (link) {
    case 0: return 1.0;
    case 1: return std::exp(e);
    case 2: { double p = 1.0 / (1.0 + std::exp(-e)); return p * (1.0 - p); }
    case 3: return R::dnorm(e, 0.0, 1.0, 0);
    case 4: return std::exp(e - std::exp(e));
    case 5: return -1.0 / (e * e);
    case 6: return 2.0 * e;
    case 7: return -0.5 * std::pow(e, -1.5);
  }
  return 1.0;
}
inline double varfun(int fam, double mu) {
  switch (fam) {
    case 0: return 1.0;
    case 1: return mu * (1.0 - mu);
    case 2: return mu;
    case 3: return mu * mu;
    case 4: return mu * mu * mu;
  }
  return 1.0;
}
inline double clampmu(int fam, double mu) {
  const double eps = 1e-10;
  if (fam == 1) return std::min(std::max(mu, eps), 1.0 - eps);
  if (fam >= 2) return std::max(mu, eps);
  return mu;
}

struct GEE {
  int n, p, G, fam, link, corstr, Mv, T;   // corstr: 0 independence, 1 exchangeable, 2 ar1, 3 m-dependent, 4 unstructured, 5 fixed
  Mat X; Vec y, off, w; std::vector<int> start, wave;
  Mat Rfix; bool consec = true;
  Vec beta, eta, mu, r, xsScale;           // xsScale: d mu/d eta / sqrt(V/w) per row
  double phi = 1.0; bool scaleFix = false; Vec alpha; Mat Run;   // Run: unstructured T x T
  bool pdAdjusted = false, alphaClamped = false;

  GEE(const Mat& X_, const Vec& y_, const Vec& off_, const Vec& w_, const std::vector<int>& start_, const std::vector<int>& wave_,
      int fam_, int link_, int corstr_, int Mv_, int T_, const Mat& Rfix_)
    : n(X_.rows()), p(X_.cols()), G((int)start_.size() - 1), fam(fam_), link(link_), corstr(corstr_), Mv(Mv_), T(T_),
      X(X_), y(y_), off(off_), w(w_), start(start_), wave(wave_), Rfix(Rfix_) {
    for (int i = 0; i < G && consec; ++i) for (int a = start[i] + 1; a < start[i + 1]; ++a) if (wave[a] != wave[a - 1] + 1) { consec = false; break; }
    if (corstr == 1 || corstr == 2) alpha = Vec::Zero(1);
    else if (corstr == 3) alpha = Vec::Zero(Mv);
    if (corstr == 4) Run = Mat::Identity(T, T);
  }

  void update(const Vec& b) {
    beta = b; eta = X * b + off; mu.resize(n); r.resize(n); xsScale.resize(n);
    for (int i = 0; i < n; ++i) {
      double m = clampmu(fam, linkinv(link, eta[i])), v = varfun(fam, m) / w[i];
      mu[i] = m; double sv = std::sqrt(v);
      r[i] = (y[i] - m) / sv; xsScale[i] = mueta(link, eta[i]) / sv;
    }
  }

  // working correlation of cluster i (dense)
  Mat Rcl(int i) const {
    const int s = start[i], ni = start[i + 1] - s; Mat R = Mat::Identity(ni, ni);
    if (corstr == 0) return R;
    for (int a = 0; a < ni; ++a) for (int b = a + 1; b < ni; ++b) {
      int lag = std::abs(wave[s + b] - wave[s + a]); double v = 0;
      switch (corstr) {
        case 1: v = alpha[0]; break;
        case 2: v = std::pow(alpha[0], lag); break;
        case 3: v = (lag >= 1 && lag <= Mv) ? alpha[lag - 1] : 0.0; break;
        case 4: v = Run(wave[s + a], wave[s + b]); break;
        case 5: v = Rfix(wave[s + a], wave[s + b]); break;
      }
      R(a, b) = R(b, a) = v;
    }
    return R;
  }

  // R_i^{-1} B for the cluster (closed forms where available)
  Mat Rinv_mul(int i, const Mat& B) const {
    const int s = start[i], ni = start[i + 1] - s;
    if (corstr == 0 || ni == 1) return B;
    if (corstr == 1) {
      double a = alpha[0], c = a / (1.0 + (ni - 1) * a);
      Eigen::RowVectorXd cs = B.colwise().sum();
      return (B - c * Vec::Ones(ni) * cs) / (1.0 - a);
    }
    if (corstr == 2 && consec) {             // AR(1) inverse is tridiagonal
      double a = alpha[0], d = 1.0 / (1.0 - a * a);
      Mat out(ni, B.cols());
      for (int j = 0; j < ni; ++j) {
        double diag = (j == 0 || j == ni - 1) ? 1.0 : 1.0 + a * a;
        out.row(j) = diag * B.row(j);
        if (j > 0) out.row(j) -= a * B.row(j - 1);
        if (j < ni - 1) out.row(j) -= a * B.row(j + 1);
        out.row(j) *= d;
      }
      return out;
    }
    Eigen::LLT<Mat> llt(Rcl(i));
    if (llt.info() != Eigen::Success) {
      if (corstr == 3) Rcpp::stop("the estimated %d-dependent working correlation (lag-1 %.3f) is not positive definite for clusters of %d observations; use corstr = \"ar1\" or \"unstructured\", or a smaller Mv", Mv, alpha[0], ni);
      Rcpp::stop("working correlation is not positive definite in cluster %d", i + 1);
    }
    return llt.solve(B);
  }

  void estimateParams() {
    const double N = n;
    if (!scaleFix) phi = r.squaredNorm() / (N - p);
    if (corstr == 0 || corstr == 5) return;
    if (corstr == 1) {
      double sum = 0, np = 0;
      for (int i = 0; i < G; ++i) { int s = start[i], ni = start[i + 1] - s; double t = 0, t2 = 0;
        for (int a = 0; a < ni; ++a) { t += r[s + a]; t2 += r[s + a] * r[s + a]; }
        sum += 0.5 * (t * t - t2); np += 0.5 * ni * (ni - 1.0); }
      alpha[0] = sum / (phi * (np - p));
    } else if (corstr == 2 || corstr == 3) {
      int L = corstr == 2 ? 1 : Mv; Vec sum = Vec::Zero(L), cnt = Vec::Zero(L);
      for (int i = 0; i < G; ++i) { int s = start[i], ni = start[i + 1] - s;
        for (int a = 0; a < ni; ++a) for (int b = a + 1; b < ni; ++b) { int lag = std::abs(wave[s + b] - wave[s + a]);
          if (lag >= 1 && lag <= L) { sum[lag - 1] += r[s + a] * r[s + b]; cnt[lag - 1] += 1; } } }
      for (int l = 0; l < L; ++l) alpha[l] = cnt[l] > p ? sum[l] / (phi * (cnt[l] - p)) : 0.0;
    } else if (corstr == 4) {
      pdAdjusted = false;
      Mat S = Mat::Zero(T, T), C = Mat::Zero(T, T);
      for (int i = 0; i < G; ++i) { int s = start[i], ni = start[i + 1] - s;
        for (int a = 0; a < ni; ++a) for (int b = a + 1; b < ni; ++b) { int ta = wave[s + a], tb = wave[s + b];
          S(ta, tb) += r[s + a] * r[s + b]; C(ta, tb) += 1; } }
      Run = Mat::Identity(T, T);
      for (int a = 0; a < T; ++a) for (int b = a + 1; b < T; ++b) {
        double v = C(a, b) > p ? S(a, b) / (phi * (C(a, b) - p)) : 0.0; Run(a, b) = Run(b, a) = v; }
      // moment estimates need not form a correlation matrix: clip the eigenvalues and rescale to unit diagonal
      Eigen::SelfAdjointEigenSolver<Mat> es(Run);
      if (es.eigenvalues().minCoeff() < 1e-4) {
        Vec ev = es.eigenvalues().cwiseMax(1e-4);
        Mat Rp = es.eigenvectors() * ev.asDiagonal() * es.eigenvectors().transpose();
        Vec d = Rp.diagonal().cwiseSqrt().cwiseInverse();
        Run = d.asDiagonal() * Rp * d.asDiagonal(); pdAdjusted = true;
      }
    }
    if (corstr == 1 || corstr == 2) {      // keep the working correlation positive definite
      int nmax = 1; for (int i = 0; i < G; ++i) nmax = std::max(nmax, start[i + 1] - start[i]);
      double lo = corstr == 1 ? (nmax > 1 ? -1.0 / (nmax - 1) + 1e-4 : -0.999) : -0.999, hi = 0.999;
      alphaClamped = alpha[0] < lo || alpha[0] > hi;
      alpha[0] = std::min(std::max(alpha[0], lo), hi);
    }
  }

  // B = sum Xs'R^{-1}Xs (without 1/phi) and U = sum Xs'R^{-1} r
  void scoring(Mat& B, Vec& U) const {
    B = Mat::Zero(p, p); U = Vec::Zero(p);
    for (int i = 0; i < G; ++i) { int s = start[i], ni = start[i + 1] - s;
      Mat Xs = xsScale.segment(s, ni).asDiagonal() * X.middleRows(s, ni);
      Mat RX = Rinv_mul(i, Xs);
      B.noalias() += Xs.transpose() * RX; U.noalias() += RX.transpose() * r.segment(s, ni); }
  }
};

}  // namespace

// [[Rcpp::export]]
Rcpp::List gee_core(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, const Eigen::Map<Eigen::VectorXd> off,
                    const Eigen::Map<Eigen::VectorXd> w, Rcpp::IntegerVector start, Rcpp::IntegerVector wave, int fam, int link,
                    int corstr, int Mv, int T, const Eigen::Map<Eigen::MatrixXd> Rfix, Eigen::VectorXd beta0,
                    bool scaleFix, double scaleValue, int maxit, double tol, double fgb) {
  std::vector<int> st(start.begin(), start.end()), wv(wave.begin(), wave.end());
  GEE g(Mat(X), Vec(y), Vec(off), Vec(w), st, wv, fam, link, corstr, Mv, T, Mat(Rfix));
  g.scaleFix = scaleFix; if (scaleFix) g.phi = scaleValue;
  Vec b = beta0; g.update(b); g.estimateParams();
  int it = 0; bool conv = false; Mat B; Vec U;
  for (it = 1; it <= maxit; ++it) {
    g.scoring(B, U);
    Eigen::LLT<Mat> lb(B); if (lb.info() != Eigen::Success) Rcpp::stop("GEE information matrix is not positive definite");
    Vec step = lb.solve(U);
    b += step; g.update(b); g.estimateParams();
    double rel = 0; for (int j = 0; j < g.p; ++j) rel = std::max(rel, std::abs(step[j]) / (std::abs(b[j]) + 1e-8));
    if (rel < tol) { conv = true; break; }
  }
  // final pieces at the converged beta, alpha, phi
  g.scoring(B, U);
  const double phi = g.phi; const int p = g.p, G = g.G;
  Mat Binv = Eigen::LLT<Mat>(B).solve(Mat::Identity(p, p));   // (sum Xs'R^{-1}Xs)^{-1}
  Mat Vnaive = phi * Binv;                                    // B_info^{-1} with B_info = B / phi
  Mat Mrob = Mat::Zero(p, p), Mmd = Mat::Zero(p, p), Mkc = Mat::Zero(p, p), Mfg = Mat::Zero(p, p);
  Mat Iind = Mat::Zero(p, p);                                 // independence information (times phi) for QIC
  Mat C = Binv;                                               // = phi * B_info^{-1} / phi: H~ = Xs C Xs' R^{-1}
  Rcpp::NumericVector hlev(g.n);
  for (int i = 0; i < G; ++i) {
    int s = g.start[i], ni = g.start[i + 1] - s;
    Mat Xs = g.xsScale.segment(s, ni).asDiagonal() * g.X.middleRows(s, ni);
    Vec ri = g.r.segment(s, ni);
    Mat R = g.Rcl(i); Eigen::LLT<Mat> lr(R);
    Mat RX = lr.solve(Xs);                                    // R^{-1} Xs
    Vec ui = RX.transpose() * ri;                             // phi * D'V^{-1}(y - mu)
    Mrob.noalias() += ui * ui.transpose();
    Iind.noalias() += Xs.transpose() * Xs;
    // H~ = Xs C Xs' R^{-1}; with R = L L', S = L^{-1} Xs C Xs' L^{-T}; (I - H~)^{-a} = L (I - S)^{-a} L^{-1}
    Mat Lm = lr.matrixL();
    Mat LX = Lm.triangularView<Eigen::Lower>().solve(Xs);
    Mat S = LX * C * LX.transpose(); S = 0.5 * (S + S.transpose());
    Eigen::SelfAdjointEigenSolver<Mat> es(Mat::Identity(ni, ni) - S);
    Vec ev = es.eigenvalues().cwiseMax(1e-10);
    Vec Lr = Lm.triangularView<Eigen::Lower>().solve(ri);           // L^{-1} r
    Vec md = Lm * (es.eigenvectors() * (ev.cwiseInverse().asDiagonal() * (es.eigenvectors().transpose() * Lr)));
    Vec kc = Lm * (es.eigenvectors() * (ev.cwiseSqrt().cwiseInverse().asDiagonal() * (es.eigenvectors().transpose() * Lr)));
    Vec umd = RX.transpose() * md, ukc = RX.transpose() * kc;
    Mmd.noalias() += umd * umd.transpose(); Mkc.noalias() += ukc * ukc.transpose();
    // Fay-Graubard: Q_i = (D'V^{-1}D)_i (sum D'V^{-1}D)^{-1} = (Xs'R^{-1}Xs) Binv; H_i = diag((1 - min(b, Q_jj))^{-1/2})
    Mat Qi = (Xs.transpose() * RX) * Binv;
    Vec hd(p); for (int j = 0; j < p; ++j) hd[j] = 1.0 / std::sqrt(1.0 - std::min(fgb, Qi(j, j)));
    Vec ufg = hd.asDiagonal() * ui; Mfg.noalias() += ufg * ufg.transpose();
    for (int a = 0; a < ni; ++a) hlev[s + a] = S(a, a);
  }
  // sandwich: B_info^{-1} (sum u u' / phi^2) B_info^{-1} = Binv (sum u u') Binv  (phi cancels)
  Mat Vrob = Binv * Mrob * Binv, Vmd = Binv * Mmd * Binv, Vkc = Binv * Mkc * Binv, Vfg = Binv * Mfg * Binv;
  return Rcpp::List::create(
    Rcpp::_["beta"] = b, Rcpp::_["phi"] = phi, Rcpp::_["alpha"] = g.alpha, Rcpp::_["Run"] = g.Run,
    Rcpp::_["iter"] = it, Rcpp::_["converged"] = conv, Rcpp::_["pd_adjusted"] = g.pdAdjusted, Rcpp::_["alpha_clamped"] = g.alphaClamped,
    Rcpp::_["V_model"] = Vnaive, Rcpp::_["V_robust"] = Vrob, Rcpp::_["V_MD"] = Vmd, Rcpp::_["V_KC"] = Vkc, Rcpp::_["V_FG"] = Vfg,
    Rcpp::_["Iind"] = Iind, Rcpp::_["eta"] = g.eta, Rcpp::_["mu"] = g.mu, Rcpp::_["pearson"] = g.r, Rcpp::_["leverage"] = hlev);
}

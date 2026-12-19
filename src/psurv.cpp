// Parametric survival distributions beyond the engine's AFT families: the generalized gamma (Prentice 1974),
// the generalized F (Prentice 1975) and the Gompertz. Each observation's log-likelihood as a function of its
// linear predictor eta, with the first two derivatives in eta (so the coefficients' gradient and Hessian are
// exact); the ancillary parameters are differentiated by the caller. Exact, right-, left- and interval-censored
// times and left truncation (entry > 0) are handled.
//
// Generalized gamma: log T = mu + sigma W, W = log(G / g) / Q with G ~ Gamma(g = Q^-2, 1) (Q = 0: W standard normal);
// mu = eta. Generalized F: W = log(F) / d, F ~ F(2 m1, 2 m2), d = sqrt(Q^2 + 2P), m1 = 2 / (d (d + Q)),
// m2 = 2 / (d (d - Q)) (P -> 0 gives the generalized gamma); mu = eta. Gompertz: hazard b exp(a t), b = exp(eta).
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {

inline double log1mexp_(double x) { return x > -M_LN2 ? std::log(-std::expm1(x)) : std::log1p(-std::exp(x)); }   // log(1 - e^x), x < 0
inline double log1pexp_(double x) { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }
inline double plogis_(double v) { return v >= 0 ? 1 / (1 + std::exp(-v)) : std::exp(v) / (1 + std::exp(v)); }

// W-scale pieces at w: log density L, its first two derivatives g, gp, and log S, log F
struct WPiece { double L, g, gp, lS, lF; };

struct Dist {
  int dist; double sigma, Q, P, a;
  // generalized F constants
  double d, m1, m2, lr, lbe;
  double gam, lgg;                               // generalized gamma: Q^-2 and its log-normalizing pieces
  Dist(int dist_, const NumericVector& anc) : dist(dist_), sigma(1), Q(0), P(0), a(0), d(0), m1(0), m2(0), lr(0), lbe(0), gam(0), lgg(0) {
    if (dist == 2) { a = anc[0]; return; }
    sigma = std::exp(anc[0]); Q = anc[1];
    if (dist == 1) { P = std::exp(anc[2]); if (P < 1e-9) dist = 0; }
    if (dist == 0 && std::abs(Q) >= 1e-8) { gam = 1 / (Q * Q); lgg = std::log(std::abs(Q)) + gam * std::log(gam) - R::lgammafn(gam); }
    if (dist == 1) {
      d = std::sqrt(Q * Q + 2 * P);
      if (Q >= 0) { m1 = 2 / (d * (d + Q)); m2 = (d + Q) / (d * P); } else { m1 = (d - Q) / (d * P); m2 = 2 / (d * (d - Q)); }
      lr = std::log(m1 / m2); lbe = R::lbeta(m1, m2);
    }
  }
  WPiece at(double w) const {
    WPiece r;
    if (dist == 0 && std::abs(Q) < 1e-8) {
      r.L = -0.5 * w * w - 0.5 * std::log(2 * M_PI); r.g = -w; r.gp = -1;
      r.lS = R::pnorm(w, 0, 1, 0, 1); r.lF = R::pnorm(w, 0, 1, 1, 1); return r;
    }
    if (dist == 0) {
      const double u = gam * std::exp(Q * w);
      r.L = lgg + gam * Q * w - u; r.g = Q * (gam - u); r.gp = -Q * Q * u;
      if (Q > 0) { r.lS = R::pgamma(u, gam, 1, 0, 1); r.lF = R::pgamma(u, gam, 1, 1, 1); }
      else { r.lS = R::pgamma(u, gam, 1, 1, 1); r.lF = R::pgamma(u, gam, 1, 0, 1); }
      return r;
    }
    // generalized F
    const double z = d * w, v = z + lr, x = plogis_(v), xc = plogis_(-v);
    r.L = std::log(d) + m1 * lr + m1 * z - lbe - (m1 + m2) * log1pexp_(v);
    r.g = d * (m1 - (m1 + m2) * x); r.gp = -d * d * (m1 + m2) * x * xc;
    if (v > 0) { r.lS = R::pbeta(xc, m2, m1, 1, 1); r.lF = R::pbeta(xc, m2, m1, 0, 1); }
    else { r.lS = R::pbeta(x, m1, m2, 0, 1); r.lF = R::pbeta(x, m1, m2, 1, 1); }
    return r;
  }
  // log density of W at w, without R calls (generalized gamma and F)
  double logdens(double w) const {
    if (dist == 0 && std::abs(Q) < 1e-8) return -0.5 * w * w - 0.5 * std::log(2 * M_PI);
    if (dist == 0) return lgg + gam * Q * w - gam * std::exp(Q * w);
    const double z = d * w, v = z + lr;
    return std::log(d) + m1 * lr + m1 * z - lbe - (m1 + m2) * log1pexp_(v);
  }
  // Gompertz cumulative hazard at t for rate exp(eta)
  double H(double t, double eta) const { return std::exp(eta) * (std::abs(a * t) < 1e-12 ? t * (1 + 0.5 * a * t) : std::expm1(a * t) / a); }
};

// one observation: value and first two derivatives in eta
void obs(const Dist& D, double eta, double y, double up, int cens, double e, double& l, double& d1, double& d2) {
  const bool trunc = std::isfinite(e) && e > 0;
  if (D.dist == 2) {
    const double Hl = D.H(y, eta);
    if (cens == 0) { l = eta + D.a * y - Hl; d1 = 1 - Hl; d2 = -Hl; }
    else if (cens == 1) { l = -Hl; d1 = -Hl; d2 = -Hl; }
    else if (cens == 2) { l = log1mexp_(-Hl); const double em = std::expm1(Hl); d1 = Hl / em; d2 = Hl * (em - Hl * (em + 1)) / (em * em); }
    else {
      const double Hu = std::isfinite(up) ? D.H(up, eta) : INFINITY;
      // D = e^-Hl - e^-Hu; derivatives in eta: d e^-H = -H e^-H, d2 e^-H = (H^2 - H) e^-H
      const double lD = -Hl + log1mexp_(Hl - Hu);
      const double rl = std::exp(-Hl - lD), ru = std::isfinite(Hu) ? std::exp(-Hu - lD) : 0.0;
      const double D1 = -Hl * rl + (std::isfinite(Hu) ? Hu * ru : 0.0);
      const double D2 = (Hl * Hl - Hl) * rl - (std::isfinite(Hu) ? (Hu * Hu - Hu) * ru : 0.0);
      l = lD; d1 = D1; d2 = D2 - D1 * D1;
    }
    if (trunc) { const double He = D.H(e, eta); l += He; d1 += He; d2 += He; }
    return;
  }
  const double s = D.sigma, is = 1 / s, is2 = is * is;
  auto W = [&](double t) { return (std::log(t) - eta) * is; };
  if (cens == 0) {
    const WPiece p = D.at(W(y)); l = p.L - std::log(s) - std::log(y); d1 = -p.g * is; d2 = p.gp * is2;
  } else if (cens == 1) {
    const WPiece p = D.at(W(y)); const double h = std::exp(p.L - p.lS);
    l = p.lS; d1 = h * is; d2 = -h * (p.g + h) * is2;
  } else if (cens == 2) {
    const WPiece p = D.at(W(y)); const double k = std::exp(p.L - p.lF);
    l = p.lF; d1 = -k * is; d2 = k * (p.g - k) * is2;
  } else {
    const WPiece pl = D.at(W(y));
    if (!std::isfinite(up)) { const double h = std::exp(pl.L - pl.lS); l = pl.lS; d1 = h * is; d2 = -h * (pl.g + h) * is2; }
    else {
      const WPiece pu = D.at(W(up));
      // D = S(wl) - S(wu), from whichever tail is smaller
      const double lD = pl.lS < -M_LN2 ? pl.lS + log1mexp_(pu.lS - pl.lS) : pu.lF + log1mexp_(pl.lF - pu.lF);
      const double fl = std::exp(pl.L - lD), fu = std::exp(pu.L - lD);
      // in s (shifting both w by ds): D' = -f_l + f_u, D'' = -f_l g_l + f_u g_u; eta = -sigma s
      const double D1 = -fl + fu, D2 = -fl * pl.g + fu * pu.g;
      l = lD; d1 = -D1 * is; d2 = (D2 - D1 * D1) * is2;
    }
  }
  if (trunc) { const WPiece p = D.at(W(e)); const double h = std::exp(p.L - p.lS); l -= p.lS; d1 -= h * is; d2 += h * (p.g + h) * is2; }
}

}  // namespace

// per-observation log-likelihood and its first two derivatives in eta. dist: 0 generalized gamma (anc: log sigma, Q),
// 1 generalized F (log sigma, Q, log P), 2 Gompertz (shape a). cens: 0 exact, 1 right, 2 left, 3 interval (up
// the upper end, Inf for none); entry: left-truncation times (<= 0 or -Inf for none)
// [[Rcpp::export]]
List psurv_obs_cpp(int dist, NumericVector eta, NumericVector anc, NumericVector y, NumericVector up, IntegerVector cens, NumericVector entry) {
  const int n = eta.size();
  Dist D(dist, anc);
  NumericVector l(n), d1(n), d2(n);
  for (int i = 0; i < n; ++i) { double a, b, c; obs(D, eta[i], y[i], up[i], cens[i], entry[i], a, b, c); l[i] = a; d1[i] = b; d2[i] = c; }
  return List::create(_["ll"] = l, _["d1"] = d1, _["d2"] = d2);
}

// survival function at times for one linear predictor
// [[Rcpp::export]]
NumericVector psurv_S_cpp(int dist, double eta, NumericVector anc, NumericVector times) {
  Dist D(dist, anc);
  NumericVector out(times.size());
  for (int j = 0; j < times.size(); ++j) {
    const double t = times[j];
    if (!(t > 0)) { out[j] = 1; continue; }
    if (dist == 2) out[j] = std::exp(-D.H(t, eta));
    else out[j] = std::exp(D.at((std::log(t) - eta) / D.sigma).lS);
  }
  return out;
}

// Standardized survival and RMST for the generalized gamma, generalized F and Gompertz (see survstd.cpp): per row,
// G_iq = sum_k W_qk S(t_k | eta_i); the gradient of the column means in beta (through eta: dS/deta = f_W(w) / sigma,
// or -H S for the Gompertz) and in the ancillary parameters (log sigma: f_W(w) w; Q and log P by central differences;
// the Gompertz shape analytically). For the generalized gamma and F, S(w) and its derivatives in Q and log P depend
// on the row only through w = (log t - eta) / sigma, so they are tabulated once on a grid over the range of w (R's
// incomplete gamma and beta functions at the grid points) and read off by cubic Hermite interpolation with the
// exact w-derivatives (minus the density and its derivatives), error below 1e-11; the density itself is computed
// exactly. The row loop then calls no R functions and runs in parallel.
// [[Rcpp::export]]
List psurv_std_cpp(int dist, NumericVector eta, NumericMatrix X, NumericVector anc, NumericVector times, NumericMatrix W, int nthreads) {
  const int n = eta.size(), p = X.ncol(), m = times.size(), q = anc.size(), Q = W.nrow();
  Dist D(dist, anc);
  const double h = 1e-5;
  std::vector<Dist> Dp, Dm;
  for (int j = 0; j < q; ++j) { NumericVector ap = clone(anc), am = clone(anc); ap[j] += h; am[j] -= h; Dp.emplace_back(dist, ap); Dm.emplace_back(dist, am); }
  std::vector<std::vector<int>> wk(Q); std::vector<std::vector<double>> wv(Q);
  for (int r = 0; r < Q; ++r) for (int k = 0; k < m; ++k) if (W(r, k) != 0) { wk[r].push_back(k); wv[r].push_back(W(r, k)); }
  std::vector<double> lt(m); for (int k = 0; k < m; ++k) lt[k] = std::log(times[k]);
  // tables for the generalized gamma / F: S and dS/danc_j (j >= 1) with their w-derivatives
  const bool tab = dist != 2;
  double w0 = 0, dw = 1; int ng = 0;
  std::vector<double> TS, TdS;            // (ng) x (q): column 0 is S, column j >= 1 dS/danc_j; TdS their w-derivatives
  if (tab && n > 0 && m > 0) {
    const double emin = *std::min_element(eta.begin(), eta.end()), emax = *std::max_element(eta.begin(), eta.end());
    const double lmin = *std::min_element(lt.begin(), lt.end()), lmax = *std::max_element(lt.begin(), lt.end());
    const double wlo = (lmin - emax) / D.sigma, whi = (lmax - emin) / D.sigma;
    const double sc = std::max(1.0, std::abs(D.Q) + (D.dist == 1 ? D.d : 0.0));
    dw = 0.004 / sc; ng = (int)std::ceil((whi - wlo) / dw) + 2;
    if (ng > 4000000) { ng = 4000000; dw = (whi - wlo) / (ng - 2); }
    w0 = wlo;
    TS.assign((size_t)ng * q, 0.0); TdS.assign((size_t)ng * q, 0.0);
    for (int g = 0; g < ng; ++g) {
      const double w = w0 + g * dw; const WPiece pc = D.at(w);
      TS[g] = std::exp(pc.lS); TdS[g] = -std::exp(pc.L);
      for (int j = 1; j < q; ++j) {
        const double wp = w * D.sigma / Dp[j].sigma, wm = w * D.sigma / Dm[j].sigma;   // same log t - eta
        const WPiece a = Dp[j].at(wp), b = Dm[j].at(wm);
        TS[g + (size_t)ng * j] = (std::exp(a.lS) - std::exp(b.lS)) / (2 * h);
        TdS[g + (size_t)ng * j] = -(std::exp(a.L) - std::exp(b.L)) / (2 * h);
      }
    }
  }
  auto herm = [&](int j, double w) {
    double u = (w - w0) / dw; int c = (int)std::floor(u); if (c < 0) c = 0; if (c > ng - 2) c = ng - 2;
    const double s = u - c, s2 = s * s, s3 = s2 * s;
    const size_t o = (size_t)ng * j + c;
    return (2 * s3 - 3 * s2 + 1) * TS[o] + (s3 - 2 * s2 + s) * dw * TdS[o] + (-2 * s3 + 3 * s2) * TS[o + 1] + (s3 - s2) * dw * TdS[o + 1];
  };
  NumericMatrix G(n, Q), JBo(p, Q), JA(q, Q);
  std::vector<double> A((size_t)m * q, 0.0);
  Eigen::MatrixXd JB = Eigen::MatrixXd::Zero(p, Q);
  double* gp = G.begin(); const double* xp = X.begin();
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> Al((size_t)m * q, 0.0), Sk(m), Dk(m), de(Q);
    Eigen::MatrixXd jb = Eigen::MatrixXd::Zero(p, Q);
#pragma omp for schedule(static)
    for (int i = 0; i < n; ++i) {
      const double et = eta[i];
      for (int k = 0; k < m; ++k) {
        const double t = times[k];
        if (!tab) {
          const double H = D.H(t, et), S = std::exp(-H); Sk[k] = S; Dk[k] = -H * S;
          const double x = D.a * t, g = std::abs(x) > 1e-4 ? (std::exp(x) - std::expm1(x) / x) / x : 0.5 + x / 3 + x * x / 8;
          Al[k] += -S * std::exp(et) * t * t * g;
        } else {
          const double w = (lt[k] - et) / D.sigma, f = std::exp(D.logdens(w));
          Sk[k] = herm(0, w); Dk[k] = f / D.sigma; Al[k] += f * w;
          for (int j = 1; j < q; ++j) Al[k + (size_t)m * j] += herm(j, w);
        }
      }
      for (int r = 0; r < Q; ++r) {
        double s = 0, d = 0;
        for (size_t u = 0; u < wk[r].size(); ++u) { s += wv[r][u] * Sk[wk[r][u]]; d += wv[r][u] * Dk[wk[r][u]]; }
        gp[i + (size_t)n * r] = s; de[r] = d;
      }
      for (int r = 0; r < Q; ++r) if (de[r] != 0) for (int j = 0; j < p; ++j) jb(j, r) += xp[i + (size_t)n * j] * de[r];
    }
#pragma omp critical
    { JB += jb; for (size_t u = 0; u < A.size(); ++u) A[u] += Al[u]; }
  }
  for (int r = 0; r < Q; ++r) for (int j = 0; j < p; ++j) JBo(j, r) = JB(j, r) / std::max(n, 1);
  for (int r = 0; r < Q; ++r) for (size_t u = 0; u < wk[r].size(); ++u) for (int j = 0; j < q; ++j) JA(j, r) += wv[r][u] * A[wk[r][u] + (size_t)m * j] / std::max(n, 1);
  return List::create(_["G"] = G, _["JB"] = JBo, _["JA"] = JA);
}

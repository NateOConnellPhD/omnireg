// Penalized regression engine for omnireg: pathwise coordinate descent for the elastic net, MCP
// and SCAD penalties, written from the published algorithms.
//
//  * Friedman, Hastie and Tibshirani (2010, J Stat Softw 33): coordinate descent on standardized
//    predictors, covariance and naive updates for squared error, a quadratic approximation of the
//    log likelihood (IRLS) for GLMs, warm starts along a geometric penalty sequence, and cycling
//    on the active set between full passes.
//  * Tibshirani et al. (2012, JRSS-B 74): the sequential strong rule, |g_j(lambda_{k-1})| <
//    alpha (2 lambda_k - lambda_{k-1}) w_j discards j, with a check of the optimality conditions
//    at convergence.
//  * Breheny and Huang (2011, Ann Appl Stat 5): univariate solutions for MCP and SCAD.
//  * Tay, Narasimhan and Hastie (2023, J Stat Softw 106): any GLM family by IRLS.
//
// The objective is that of glmnet, so the two give the same fits for the same settings:
//   (1 / sum w) sum_i w_i loss_i + lambda sum_j f_j { alpha |b_j| + (1 - alpha) b_j^2 / 2 }
// on standardized predictors, with the penalty factors f rescaled to sum to the number of
// predictors and, for squared error, the response standardized as well (so that the ridge term
// is divided by the standard deviation of y on the original scale). loss_i is half the squared
// error or minus the log likelihood. MCP and SCAD replace alpha |b| by the nonconvex penalty
// with the same slope at zero.
//
// No R API is used here: the solvers run in worker threads.
#ifndef OMNIREG_PEN_ENGINE_H
#define OMNIREG_PEN_ENGINE_H

#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <functional>
#include "pen_kern.h"

namespace pen {

enum Family { GAUSS = 0, BINOM = 1, POIS = 2, GLM = 3, MULTI = 4, MGAUSS = 5, COX = 6 };
enum Penalty { ENET = 0, MCP = 1, SCAD = 2 };
enum Link { IDENT = 0, LOGL = 1, LOGIT = 2, PROBIT = 3, CLOGLOG = 4, INVERSE = 5, SQRTL = 6, INVSQ = 7, CAUCHIT = 8 };
enum Variance { VCONST = 0, VMU = 1, VBIN = 2, VMU2 = 3, VMU3 = 4, VNB = 5 };

constexpr double INF = std::numeric_limits<double>::infinity();

struct Settings {
  int family = GAUSS;
  int link = IDENT, variance = VCONST;
  double theta = 1.0;                 // negative binomial
  int penalty = ENET;
  double alpha = 1.0, gamma = 3.0;
  bool intercept = true, standardize = true;
  double thresh = 1e-7;               // convergence: the solvers use one tenth of it (as accurate as glmnet at its default)
  long maxit = 100000;
  std::vector<double> pf;             // penalty factors, rescaled to sum to the usable predictors
  std::vector<char> excl;
  std::vector<double> lo, hi;         // coefficient limits, original scale
  double fdev = 1e-5, devmax = 0.999;
  int mnlam = 5;
  int dfmax = std::numeric_limits<int>::max(), pmax = std::numeric_limits<int>::max();
  bool covariance = true;             // squared error: covariance updates
  bool polish = false;                // cross-validation: slope points solved exactly (Newton on the free set)
  int cv_stop = 0;                    // cross-validation: stop fold paths this many grid points past the minimum (0: off)
  std::vector<double> warm;           // cross-validation: a start for every fold path (intercept, then coefficients, original scale)
  double pmin = 1e-9;                 // binomial: probabilities kept in [pmin, 1 - pmin]
  int nclass = 1;                     // multinomial: classes; mgaussian: responses
  bool grouped = false;
  int cox_hess = -1;                  // Cox steps: -1 automatic, 0 diagonal Hessian, 1 exact Hessian               // multinomial: group penalty across classes
  bool early_stop = true;
};

// One training problem. Dense predictors are copied standardized (for squared error, times
// sqrt(w)); sparse predictors stay raw and are standardized implicitly, z_j = (x_j - c_j) / s_j.
struct Prob {
  int n = 0, p = 0;
  bool sparse = false;
  std::vector<double> Z;
  std::vector<int> cp, ri;            // sparse: column pointers, rows (training numbering)
  std::vector<double> cx;
  std::vector<double> w;              // weights normalized to sum to 1
  std::vector<double> sw;             // squared error, dense: sqrt(w)
  bool flat = true;                   // all weights equal
  std::vector<double> y;              // response (squared error: standardized; times sqrt(w) if dense)
  std::vector<double> off;            // offsets (n per linear predictor)
  std::vector<double> c, s;           // centre and scale of each predictor
  std::vector<double> mw;             // sum_i w_i x_ij (sparse)
  std::vector<double> xv;             // squared error: sum_i w_i z_ij^2
  std::vector<double> znorm;          // Euclidean norms of the standardized columns (in the inner product used for gradients)
  std::vector<char> use;
  double ym = 0.0, ys = 1.0;          // squared error: response centre and scale
  double yv = 1.0;                    // squared error: weighted sum of squares of the (scaled) response
  int nusable = 0;
  // mgaussian: q responses, column-major n x q (standardized like y), with their centres and scales
  int q = 1;
  std::vector<double> ymv, ysv;
  // Cox: times, status, entry times, strata, in training order
  std::vector<double> tstop, tstart, status;
  std::vector<int> strata;
  bool counting = false;
  int ties = 0;                       // 0 Breslow, 1 Efron
};

struct Path {
  int nfit = 0;
  std::vector<double> lambda;         // original scale
  std::vector<double> a0;             // nlp per fit
  std::vector<double> beta;           // (p * nlp) per fit, original scale
  std::vector<double> dev;            // fraction of deviance explained
  std::vector<int> df;
  double nulldev = 0.0;
  long npass = 0;
  int err = 0;                        // 0, or -(m+1) if the path stopped at fit m (maxit or pmax)
  std::string msg;
  double lmax = 0.0;                  // default sequence: largest penalty (original scale)
};

// A starting solution on the standardized scale, and the penalty it solves (standardized scale).
struct Start {
  std::vector<double> b;              // p (multinomial / mgaussian: p * nlp, linear predictor by linear predictor)
  std::vector<double> b0;             // intercepts
  double lam = 0.0;
};

struct StopMaxit {};
struct StopPmax {};

// ------------------------------------------------------------------------------------------------
// Data preparation
// ------------------------------------------------------------------------------------------------
struct Seg { int from, len; };

// Dense source X (column-major, leading dimension ld). Training rows are the segments, in order.
// Y has the same layout (nresp columns for mgaussian). O (offsets) has nlp columns.
inline void prepare_dense(const double* X, int ld, int p, const std::vector<Seg>& segs, const double* Y, int nresp,
                          const double* W, const double* O, int nlp, const Settings& S, Prob& P) {
  int n = 0;
  for (const Seg& g : segs) n += g.len;
  P.n = n; P.p = p; P.sparse = false; P.q = nresp;
  auto gather = [&](const double* src, double* dst) {
    int o = 0;
    for (const Seg& g : segs) { std::copy(src + g.from, src + g.from + g.len, dst + o); o += g.len; }
  };
  P.w.resize(n); gather(W, P.w.data());
  double tw = 0.0;
  for (double v : P.w) tw += v;
  if (!(tw > 0)) throw std::runtime_error("a training set has zero total weight");
  P.flat = true;
  for (int i = 0; i < n; ++i) { P.w[i] /= tw; if (P.w[i] != P.w[0]) P.flat = false; }
  P.y.resize(static_cast<size_t>(n) * nresp);
  for (int k = 0; k < nresp; ++k) gather(Y + static_cast<size_t>(k) * ld, P.y.data() + static_cast<size_t>(k) * n);
  P.off.clear();
  if (O) { P.off.resize(static_cast<size_t>(n) * nlp); for (int k = 0; k < nlp; ++k) gather(O + static_cast<size_t>(k) * ld, P.off.data() + static_cast<size_t>(k) * n); }
  const bool sq = S.family == GAUSS || S.family == MGAUSS;
  if (sq) { P.sw.resize(n); for (int i = 0; i < n; ++i) P.sw[i] = std::sqrt(P.w[i]); }
  P.Z.resize(static_cast<size_t>(n) * p);
  P.c.assign(p, 0.0); P.s.assign(p, 1.0); P.xv.assign(p, 0.0); P.use.assign(p, 1); P.znorm.assign(p, 0.0);
  P.nusable = 0;
  for (int j = 0; j < p; ++j) {
    double* z = P.Z.data() + static_cast<size_t>(j) * n;
    gather(X + static_cast<size_t>(j) * ld, z);
    double m = 0.0;
    for (int i = 0; i < n; ++i) m += P.w[i] * z[i];
    double v = 0.0;
    bool varies = false;
    for (int i = 0; i < n; ++i) { const double d = z[i] - m; v += P.w[i] * d * d; varies = varies || z[i] != z[0]; }
    if (S.excl[j] || !varies || !(v > 0)) { P.use[j] = 0; continue; }
    ++P.nusable;
    const double cj = S.intercept ? m : 0.0;
    const double sd = std::sqrt(v);
    const double sj = S.standardize ? sd : 1.0;
    P.c[j] = cj; P.s[j] = sj;
    const double inv = 1.0 / sj;
    if (sq) for (int i = 0; i < n; ++i) z[i] = (z[i] - cj) * inv * P.sw[i];
    else for (int i = 0; i < n; ++i) z[i] = (z[i] - cj) * inv;
    // sum_i w_i z_ij^2
    P.xv[j] = S.intercept ? v / (sj * sj) : (v + m * m) / (sj * sj);
    P.znorm[j] = sq ? std::sqrt(P.xv[j]) : std::sqrt(penk::dot(z, z, n));
  }
  if (P.nusable == 0) throw std::runtime_error("no predictor varies in a training set");
  if (sq) {
    P.ymv.assign(nresp, 0.0); P.ysv.assign(nresp, 1.0);
    for (int k = 0; k < nresp; ++k) {
      double* yk = P.y.data() + static_cast<size_t>(k) * n;
      double m = 0.0;
      if (S.intercept) for (int i = 0; i < n; ++i) m += P.w[i] * yk[i];
      double v = 0.0;
      for (int i = 0; i < n; ++i) { const double d = yk[i] - m; v += P.w[i] * d * d; }
      if (!(v > 0)) throw std::runtime_error("the response is constant in a training set");
      // elastic net: the response is standardized (the glmnet convention); MCP and SCAD: only
      // centred, so that their penalty acts on the coefficients of the response in its own units
      const double sd = S.penalty == ENET ? std::sqrt(v) : 1.0;
      if (k == 0) P.yv = v / (sd * sd);
      for (int i = 0; i < n; ++i) yk[i] = (yk[i] - m) / sd * P.sw[i];
      P.ymv[k] = m; P.ysv[k] = sd;
    }
    P.ym = P.ymv[0]; P.ys = P.ysv[0];
  }
}

// Sparse source in compressed columns (cp, ri, cx over nsrc rows); rowmap[i] gives each source
// row's position in the training set or -1. Y, W, O are already in training order.
inline void prepare_sparse(const int* cp, const int* ri, const double* cx, int p, const std::vector<int>& rowmap, int n,
                           const double* Y, int nresp, const double* W, const double* O, int nlp, const Settings& S, Prob& P) {
  P.n = n; P.p = p; P.sparse = true; P.q = nresp;
  P.Z.clear();
  P.w.assign(W, W + n);
  double tw = 0.0;
  for (double v : P.w) tw += v;
  if (!(tw > 0)) throw std::runtime_error("a training set has zero total weight");
  P.flat = true;
  for (int i = 0; i < n; ++i) { P.w[i] /= tw; if (P.w[i] != P.w[0]) P.flat = false; }
  P.y.assign(Y, Y + static_cast<size_t>(n) * nresp);
  P.off.clear();
  if (O) P.off.assign(O, O + static_cast<size_t>(n) * nlp);
  P.cp.assign(p + 1, 0); P.ri.clear(); P.cx.clear();
  P.c.assign(p, 0.0); P.s.assign(p, 1.0); P.xv.assign(p, 0.0); P.use.assign(p, 1); P.mw.assign(p, 0.0); P.znorm.assign(p, 0.0);
  const bool sq = S.family == GAUSS || S.family == MGAUSS;
  P.nusable = 0;
  for (int j = 0; j < p; ++j) {
    const int b0 = static_cast<int>(P.ri.size());
    double m = 0.0, wnz = 0.0, s1 = 0.0, s2 = 0.0, vmin = INF, vmax = -INF;
    for (int e = cp[j]; e < cp[j + 1]; ++e) {
      const int t = rowmap[ri[e]];
      if (t < 0 || cx[e] == 0.0) continue;
      const double v = cx[e];
      P.ri.push_back(t); P.cx.push_back(v);
      m += P.w[t] * v; wnz += P.w[t]; s1 += v; s2 += v * v;
      vmin = std::min(vmin, v); vmax = std::max(vmax, v);
    }
    const int cnt = static_cast<int>(P.ri.size()) - b0;
    P.cp[j + 1] = static_cast<int>(P.ri.size());
    if (cnt < n) { vmin = std::min(vmin, 0.0); vmax = std::max(vmax, 0.0); }
    double v = 0.0;
    if (vmax > vmin) {
      for (int e = b0; e < b0 + cnt; ++e) { const double d = P.cx[e] - m; v += P.w[P.ri[e]] * d * d; }
      v += (1.0 - wnz) * m * m;
    }
    P.mw[j] = m;
    if (S.excl[j] || !(v > 0)) { P.use[j] = 0; continue; }
    ++P.nusable;
    const double cj = S.intercept ? m : 0.0;
    const double sj = S.standardize ? std::sqrt(v) : 1.0;
    P.c[j] = cj; P.s[j] = sj;
    P.xv[j] = S.intercept ? v / (sj * sj) : (v + m * m) / (sj * sj);
    // sparse gradients are plain inner products z_j' r with r a weighted residual: Euclidean norms
    P.znorm[j] = std::sqrt(std::max(0.0, s2 - 2.0 * cj * s1 + n * cj * cj)) / sj;
  }
  if (P.nusable == 0) throw std::runtime_error("no predictor varies in a training set");
  if (sq) {
    P.ymv.assign(nresp, 0.0); P.ysv.assign(nresp, 1.0);
    for (int k = 0; k < nresp; ++k) {
      double* yk = P.y.data() + static_cast<size_t>(k) * n;
      double m = 0.0;
      if (S.intercept) for (int i = 0; i < n; ++i) m += P.w[i] * yk[i];
      double v = 0.0;
      for (int i = 0; i < n; ++i) { const double d = yk[i] - m; v += P.w[i] * d * d; }
      if (!(v > 0)) throw std::runtime_error("the response is constant in a training set");
      // elastic net: the response is standardized (the glmnet convention); MCP and SCAD: only
      // centred, so that their penalty acts on the coefficients of the response in its own units
      const double sd = S.penalty == ENET ? std::sqrt(v) : 1.0;
      if (k == 0) P.yv = v / (sd * sd);
      for (int i = 0; i < n; ++i) yk[i] = (yk[i] - m) / sd;
      P.ymv[k] = m; P.ysv[k] = sd;
    }
    P.ym = P.ymv[0]; P.ys = P.ysv[0];
  }
}

// ------------------------------------------------------------------------------------------------
// Families: inverse links, their derivatives, variances and unit deviances
// ------------------------------------------------------------------------------------------------
struct Fam {
  int link, var;
  double theta;
  double pmin;
  double eps = 1e-10;
  double mu(double eta) const {
    switch (link) {
      case IDENT: return eta;
      case LOGL: return std::exp(std::min(eta, 700.0));
      case LOGIT: { const double e = std::exp(-std::fabs(eta)); const double m = eta >= 0 ? 1.0 / (1.0 + e) : e / (1.0 + e); return std::min(std::max(m, pmin), 1.0 - pmin); }
      case PROBIT: { const double m = 0.5 * std::erfc(-eta / std::sqrt(2.0)); return std::min(std::max(m, pmin), 1.0 - pmin); }
      case CLOGLOG: { const double m = -std::expm1(-std::exp(std::min(eta, 700.0))); return std::min(std::max(m, pmin), 1.0 - pmin); }
      case CAUCHIT: { const double m = 0.5 + std::atan(eta) / M_PI; return std::min(std::max(m, pmin), 1.0 - pmin); }
      case INVERSE: return 1.0 / eta;
      case SQRTL: return eta * eta;
      case INVSQ: return 1.0 / std::sqrt(eta);
    }
    return eta;
  }
  double dmu(double eta) const {
    switch (link) {
      case IDENT: return 1.0;
      case LOGL: return std::max(std::exp(std::min(eta, 700.0)), 1e-300);
      case LOGIT: { const double e = std::exp(-std::fabs(eta)); return std::max(e / ((1.0 + e) * (1.0 + e)), 1e-300); }
      case PROBIT: return std::max(std::exp(-0.5 * eta * eta) / std::sqrt(2.0 * M_PI), 1e-300);
      case CLOGLOG: { const double t = std::min(eta, 700.0); return std::max(std::exp(t - std::exp(t)), 1e-300); }
      case CAUCHIT: return 1.0 / (M_PI * (1.0 + eta * eta));
      case INVERSE: return -1.0 / (eta * eta);
      case SQRTL: return 2.0 * eta;
      case INVSQ: return -0.5 / (eta * std::sqrt(eta));
    }
    return 1.0;
  }
  // second derivative of the inverse link
  double d2mu(double eta) const {
    switch (link) {
      case IDENT: return 0.0;
      case LOGL: return std::exp(std::min(eta, 700.0));
      case LOGIT: { const double m = mu(eta); return m * (1.0 - m) * (1.0 - 2.0 * m); }
      case PROBIT: return -eta * std::exp(-0.5 * eta * eta) / std::sqrt(2.0 * M_PI);
      case CLOGLOG: { const double t = std::min(eta, 700.0); return std::exp(t - std::exp(t)) * (1.0 - std::exp(t)); }
      case CAUCHIT: return -2.0 * eta / (M_PI * (1.0 + eta * eta) * (1.0 + eta * eta));
      case INVERSE: return 2.0 / (eta * eta * eta);
      case SQRTL: return 2.0;
      case INVSQ: return 0.75 / (eta * eta * std::sqrt(eta));
    }
    return 0.0;
  }
  // derivative of the variance function
  double dvar(double m) const {
    switch (var) {
      case VCONST: return 0.0;
      case VMU: return 1.0;
      case VBIN: return 1.0 - 2.0 * m;
      case VMU2: return 2.0 * m;
      case VMU3: return 3.0 * m * m;
      case VNB: return 1.0 + 2.0 * m / theta;
    }
    return 0.0;
  }
  double variance(double m) const {
    switch (var) {
      case VCONST: return 1.0;
      case VMU: return std::max(m, 1e-300);
      case VBIN: return std::max(m * (1.0 - m), 1e-300);
      case VMU2: return std::max(m * m, 1e-300);
      case VMU3: return std::max(m * m * m, 1e-300);
      case VNB: return std::max(m + m * m / theta, 1e-300);
    }
    return 1.0;
  }
  double linkfun(double m) const {
    switch (link) {
      case IDENT: return m;
      case LOGL: return std::log(m);
      case LOGIT: return std::log(m / (1.0 - m));
      case PROBIT: { // inverse normal cdf by Newton from a logistic start
        double x = std::log(m / (1.0 - m)) / 1.702;
        for (int it = 0; it < 50; ++it) {
          const double f = 0.5 * std::erfc(-x / std::sqrt(2.0)) - m, d = std::exp(-0.5 * x * x) / std::sqrt(2.0 * M_PI);
          const double st = f / d; x -= st; if (std::fabs(st) < 1e-14) break;
        }
        return x; }
      case CLOGLOG: return std::log(-std::log1p(-m));
      case CAUCHIT: return std::tan(M_PI * (m - 0.5));
      case INVERSE: return 1.0 / m;
      case SQRTL: return std::sqrt(m);
      case INVSQ: return 1.0 / (m * m);
    }
    return m;
  }
  // unit deviance d(y, mu) (squared error for constant variance)
  double dev(double y, double m) const {
    switch (var) {
      case VCONST: return (y - m) * (y - m);
      case VMU: return 2.0 * ((y > 0 ? y * std::log(y / m) : 0.0) - (y - m));
      case VBIN: return 2.0 * ((y > 0 ? y * std::log(y / m) : 0.0) + (y < 1 ? (1 - y) * std::log((1 - y) / (1 - m)) : 0.0));
      case VMU2: return 2.0 * (-std::log(std::max(y, 1e-300) / m) + (y - m) / m);
      case VMU3: return (y - m) * (y - m) / (y * m * m);
      case VNB: return 2.0 * ((y > 0 ? y * std::log(y / m) : 0.0) - (y + theta) * std::log((y + theta) / (m + theta)));
    }
    return 0.0;
  }
  bool canonical() const {
    return (var == VCONST && link == IDENT) || (var == VMU && link == LOGL) || (var == VBIN && link == LOGIT);
  }
  bool valid_eta(double eta) const {
    if (link == INVERSE || link == INVSQ) return eta > 0;
    if (link == SQRTL) return eta > 0;
    return std::isfinite(eta);
  }
};

inline Fam make_fam(const Settings& S) {
  Fam F;
  F.link = S.link; F.var = S.variance; F.theta = S.theta; F.pmin = S.pmin;
  if (S.family == BINOM) { F.link = LOGIT; F.var = VBIN; }
  if (S.family == POIS) { F.link = LOGL; F.var = VMU; }
  if (S.family == GAUSS) { F.link = IDENT; F.var = VCONST; }
  return F;
}

// ------------------------------------------------------------------------------------------------
// Univariate penalized least squares: argmin over b in [lo, hi] of
//   a b^2 / 2 - z b + P(b) + l2 b^2 / 2,
// with P the lasso (l1 |b|), MCP or SCAD (slope l1 at zero, concavity gamma). For MCP and SCAD
// the one-dimensional problem is convex when a + l2 exceeds 1/gamma (MCP) or 1/(gamma - 1)
// (SCAD); otherwise the region minimizers are compared directly.
// ------------------------------------------------------------------------------------------------
inline double soft(double z, double t) { return z > t ? z - t : (z < -t ? z + t : 0.0); }

inline double pen_value(double b, double l1, int type, double g) {
  const double x = std::fabs(b);
  if (type == ENET) return l1 * x;
  if (type == MCP) return x <= g * l1 ? l1 * x - x * x / (2.0 * g) : 0.5 * g * l1 * l1;
  if (x <= l1) return l1 * x;                                           // SCAD
  if (x <= g * l1) return (2.0 * g * l1 * x - x * x - l1 * l1) / (2.0 * (g - 1.0));
  return 0.5 * l1 * l1 * (g + 1.0);
}

inline double solve1(double z, double a, double l1, double l2, int type, double g, double lo, double hi) {
  const double q = a + l2;
  double b;
  if (type == ENET) {
    b = soft(z, l1) / q;
  } else if (type == MCP) {
    if (q > 1.0 / g) {
      b = std::fabs(z) <= q * g * l1 ? soft(z, l1) / (q - 1.0 / g) : z / q;
    } else {
      // nonconvex in one dimension: compare 0, the boundary and the outer solution
      const double c[3] = {0.0, (z >= 0 ? 1.0 : -1.0) * g * l1, z / q};
      double best = 0.0, fb = INF;
      for (double v : c) {
        const double f = 0.5 * q * v * v - z * v + pen_value(v, l1, MCP, g);
        if (f < fb) { fb = f; best = v; }
      }
      b = best;
    }
  } else {
    if (q > 1.0 / (g - 1.0)) {
      const double az = std::fabs(z);
      if (az <= l1 * (1.0 + q)) b = soft(z, l1) / q;
      else if (az <= q * g * l1) b = soft(z, g * l1 / (g - 1.0)) / (q - 1.0 / (g - 1.0));
      else b = z / q;
    } else {
      const double sg = z >= 0 ? 1.0 : -1.0;
      const double c[5] = {0.0, soft(z, l1) / q, sg * l1, sg * g * l1, z / q};
      double best = 0.0, fb = INF;
      for (double v : c) {
        const double f = 0.5 * q * v * v - z * v + pen_value(v, l1, SCAD, g);
        if (f < fb) { fb = f; best = v; }
      }
      b = best;
    }
  }
  return std::min(hi, std::max(lo, b));
}

// ------------------------------------------------------------------------------------------------
// Shared pieces of the path loop
// ------------------------------------------------------------------------------------------------
// Limits on the standardized scale: b_std = b * s_j (squared error: divided by sd(y)).
inline void std_limits(const Prob& P, const Settings& S, std::vector<double>& lo, std::vector<double>& hi, double ys = 1.0) {
  lo.assign(P.p, -INF); hi.assign(P.p, INF);
  if (S.lo.empty()) return;
  for (int j = 0; j < P.p; ++j) {
    lo[j] = S.lo[j] == -INF ? -INF : S.lo[j] * P.s[j] / ys;
    hi[j] = S.hi[j] == INF ? INF : S.hi[j] * P.s[j] / ys;
  }
}

// The penalty sequence on the standardized scale. With user penalties they are used as given
// (divided by the response scale for squared error); otherwise the sequence runs geometrically
// from lmax (where every penalized coefficient is zero) down to ratio * lmax.
struct Grid {
  std::vector<double> lam;            // standardized
  bool user = false;
};

inline Grid make_grid(const std::vector<double>& ulam, int nlam, double ratio, double lmax, double scale) {
  Grid G;
  if (!ulam.empty()) {
    G.user = true;
    G.lam.resize(ulam.size());
    for (size_t k = 0; k < ulam.size(); ++k) G.lam[k] = ulam[k] / scale;
    return G;
  }
  G.lam.resize(nlam);
  const double f = nlam > 1 ? std::pow(ratio, 1.0 / (nlam - 1.0)) : 1.0;
  double v = lmax;
  for (int k = 0; k < nlam; ++k) { G.lam[k] = v; v *= f; }
  if (nlam > 1) G.lam[nlam - 1] = lmax * ratio;
  return G;
}

// lambda_max from gradients at the null fit: the smallest penalty with every penalized coefficient at 0.
template <class Gr>
inline double lambda_max(const Prob& P, const Settings& S, Gr grad) {
  double m = 0.0;
  for (int j = 0; j < P.p; ++j) {
    if (!P.use[j] || !(S.pf[j] > 0)) continue;
    m = std::max(m, std::fabs(grad(j)) / S.pf[j]);
  }
  return m / std::max(S.alpha, 1e-3);
}

// The sequential strong rule's level 2 lam - lprev (Tibshirani et al. 2012), not below lam / 2: after
// a large jump in the penalty (the first penalty of a grid that starts inside the path) the rule
// would admit every predictor; the optimality checks add any that the tighter level leaves out.
inline double strong_cut(double lam, double lprev) { return std::max(2.0 * lam - lprev, 0.5 * lam); }

// Early stopping of a default sequence (after mnlam fits): when more than dfmax predictors are
// in the model, the fraction of deviance explained reaches devmax, or it has stopped changing:
// by less than fdev relative to the previous fit for squared error and most families, by less
// than fdev in absolute terms for binomial and multinomial fits, and for Poisson fits by less
// than 10 fdev relative to the fit mnlam - 1 steps back. These reproduce glmnet's path lengths.
inline bool stop_early(const Settings& S, const Grid& G, int m, const std::vector<double>& dr, int df) {
  if (G.user || !S.early_stop || m + 1 < S.mnlam) return false;
  if (df > S.dfmax) return true;
  const double d = dr[m];
  if (d >= S.devmax) return true;
  if (m == 0) return false;
  // MCP and SCAD stop shrinking large coefficients, so the fit can stall while predictors still
  // enter: no stopping on a stalled deviance
  if (S.penalty != ENET) return false;
  if (S.family == BINOM || S.family == MULTI) return d - dr[m - 1] < S.fdev;
  if (S.family == POIS || S.family == COX) {
    const int k = std::max(0, m - S.mnlam + 1);
    return d > 0 && (d - dr[k]) / d < (S.family == COX ? 100.0 : 10.0) * S.fdev;
  }
  return d > 0 && (d - dr[m - 1]) / d < S.fdev;
}

// Coefficients on the original scale.
inline void to_original(const Prob& P, const Settings& S, const double* b, double b0, double ym, double ys,
                        double* beta, double& a0) {
  a0 = S.family == GAUSS || S.family == MGAUSS ? ym : b0;
  for (int j = 0; j < P.p; ++j) {
    beta[j] = P.use[j] ? b[j] * ys / P.s[j] : 0.0;
    a0 -= beta[j] * P.c[j];
  }
  if (!S.intercept) a0 = 0.0;
}

// The predictors that have been nonzero at some penalty, in order of entry.
struct Ever {
  std::vector<int> list;
  std::vector<char> in;
  int cap = 0;
  void init(int p, int pmax) { list.clear(); in.assign(p, 0); cap = pmax; }
  void add(int j) {
    if (in[j]) return;
    if (static_cast<int>(list.size()) >= cap) throw StopPmax();
    in[j] = 1; list.push_back(j);
  }
};

// Bound-based check of the optimality conditions outside the working set. With a reference
// residual r0 at which the inner products g0_j are known exactly, |z_j' r| <= |g0_j| +
// ||z_j|| ||r - r0|| (Cauchy-Schwarz); a predictor whose bound is below its threshold satisfies
// its condition without computing its inner product.
struct Screen {
  std::vector<double> g0, r0;
  const std::vector<double>* nrm = nullptr;
  const double* metric = nullptr;     // weights of the inner product, or null for the plain one
  int n = 0;
  void init(const std::vector<double>& norms, int nobs, const double* wts) { nrm = &norms; n = nobs; metric = wts; g0.assign(norms.size(), 0.0); }
  template <class Gr>
  void reset(const double* r, const std::vector<char>& skip, const std::vector<char>& use, Gr grad) {
    r0.assign(r, r + n);
    for (size_t j = 0; j < g0.size(); ++j) if (use[j] && !skip[j]) g0[j] = std::fabs(grad(static_cast<int>(j)));
  }
  double drift(const double* r) const {
    double s = 0.0;
    if (metric) for (int i = 0; i < n; ++i) { const double d = r[i] - r0[i]; s += metric[i] * d * d; }
    else for (int i = 0; i < n; ++i) { const double d = r[i] - r0[i]; s += d * d; }
    return std::sqrt(s);
  }
  // marks violators in work; returns whether any was found
  template <class Gr, class Thr>
  bool check(const double* r, std::vector<char>& work, const std::vector<char>& use, Gr grad, Thr thr) {
    const double dr = drift(r);
    int cand = 0, open = 0;
    for (size_t j = 0; j < g0.size(); ++j) {
      if (!use[j] || work[j]) continue;
      ++cand;
      if (g0[j] + (*nrm)[j] * dr > thr(static_cast<int>(j))) ++open;
    }
    bool found = false;
    if (4 * open > cand) {             // most bounds fail: recompute every inner product
      reset(r, work, use, grad);
      for (size_t j = 0; j < g0.size(); ++j)
        if (use[j] && !work[j] && g0[j] > thr(static_cast<int>(j))) { work[j] = 1; found = true; }
      return found;
    }
    for (size_t j = 0; j < g0.size(); ++j) {
      if (!use[j] || work[j] || g0[j] + (*nrm)[j] * dr <= thr(static_cast<int>(j))) continue;
      if (std::fabs(grad(static_cast<int>(j))) > thr(static_cast<int>(j))) { work[j] = 1; found = true; }
    }
    return found;
  }
};

}  // namespace pen

#endif

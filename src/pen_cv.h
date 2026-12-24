// Repeated cross-validation on the penalized engine: the curves of many K-fold partitions on a
// penalty grid, the exact right slopes of the curves at chosen penalties, and the status knots of
// a path. These carry the tuning procedure of O'Connell, "The target and stability of
// cross-validated lasso" (averaged curves, the sqrt((K - 1) / K) correction, the slope law and the
// certification rule); the design (folds laid out contiguously, fold-block cross-products for
// squared error, partitions in threads) is that of his cvlambda package, here on omnireg's engine.
#ifndef OMNIREG_PEN_CV_H
#define OMNIREG_PEN_CV_H

#include <thread>
#include <cstdint>
#include <memory>
#include <atomic>
#include <mutex>
#include <limits>
#include <numeric>
#include <functional>
#include <R_ext/Utils.h>
#include "pen_r.h"

namespace pencv {
using namespace pen;

// Fold layout of one partition: observations ordered by fold; block b is rows start[b]..start[b+1].
struct Layout {
  int K = 0;
  std::vector<int> start, order, pos;
};

inline void layout(const int* f, int n, Layout& Lo) {
  int K = 0;
  for (int i = 0; i < n; ++i) K = std::max(K, f[i]);
  Lo.K = K;
  Lo.start.assign(K + 2, 0);
  for (int i = 0; i < n; ++i) Lo.start[f[i] + 1]++;
  for (int k = 1; k <= K + 1; ++k) Lo.start[k] += Lo.start[k - 1];
  Lo.order.resize(n); Lo.pos.resize(n);
  std::vector<int> nx(Lo.start.begin(), Lo.start.end());
  for (int i = 0; i < n; ++i) { const int t = nx[f[i]]++; Lo.order[t] = i; Lo.pos[i] = t; }
  Lo.start.erase(Lo.start.begin());
}

inline double log1p_exp(double e) { return e > 30 ? e : std::log1p(std::exp(e)); }

// The validation loss of one observation (the unit deviance: squared error for squared error),
// its derivative in the linear predictor, and the observed curvature of half of it (the Hessian
// weight of the fitting loss).
struct VLoss {
  int family;
  Fam F;
  explicit VLoss(const Settings& S) : family(S.family), F(make_fam(S)) { F.pmin = 0.0; }
  double unit(double y, double eta) const {
    if (family == GAUSS) { const double d = y - eta; return d * d; }
    if (family == BINOM) {
      double ent = 0.0;
      if (y > 0 && y < 1) ent = y * std::log(y) + (1 - y) * std::log(1 - y);
      return 2.0 * (log1p_exp(eta) - y * eta + ent);
    }
    if (family == POIS) return 2.0 * ((y > 0 ? y * std::log(y) : 0.0) - y * eta - y + std::exp(std::min(eta, 700.0)));
    return F.dev(y, F.mu(eta));
  }
  double d1(double y, double eta) const {
    if (family == GAUSS) return -2.0 * (y - eta);
    if (family == BINOM) { const double e = std::exp(-std::fabs(eta)); const double m = eta >= 0 ? 1.0 / (1.0 + e) : e / (1.0 + e); return 2.0 * (m - y); }
    if (family == POIS) return 2.0 * (std::exp(std::min(eta, 700.0)) - y);
    const double m = F.mu(eta);
    const double r = -2.0 * (y - m) * F.dmu(eta) / F.variance(m);
    return std::isfinite(r) ? r : 0.0;      // a saturated mean (variance 0) contributes nothing
  }
  double hw(double y, double eta) const {
    if (family == GAUSS) return 1.0;
    if (family == BINOM) { const double e = std::exp(-std::fabs(eta)); return e / ((1.0 + e) * (1.0 + e)); }
    if (family == POIS) return std::exp(std::min(eta, 700.0));
    const double m = F.mu(eta), d = F.dmu(eta), V = F.variance(m);
    const double r = d * d / V - (y - m) * (F.d2mu(eta) / V - d * d * F.dvar(m) / (V * V));
    return std::isfinite(r) ? r : 0.0;
  }
};

// Derivative of the solution path in the penalty, at a solution b (standardized scale) with free
// set F = {j : b_j != 0}. Differentiating the optimality conditions
//   grad_F(loss) + lam pf_F (alpha sign(b_F) + (1 - alpha) b_F) = 0,  d loss / d b0 = 0,
// gives (H + lam (1 - alpha) diag(pf_F)) d = -(0; pf_F (alpha sign(b_F) + (1 - alpha) b_F)),
// with H the Hessian of the loss in (b0, b_F) (b0 only when the intercept is fitted).
// gram(F, icpt, H) writes H (m x m, m = |F| + icpt, intercept first). Returns false if the
// system is singular.
template <class Gram>
inline bool path_deriv(const Settings& S, const std::vector<double>& b, double lam, bool icpt, Gram gram,
                       std::vector<double>& db, double& db0) {
  std::vector<int> F;
  for (size_t j = 0; j < b.size(); ++j) if (b[j] != 0.0) F.push_back(static_cast<int>(j));
  const int nf = static_cast<int>(F.size()), o = icpt ? 1 : 0, m = nf + o;
  db.assign(b.size(), 0.0);
  db0 = 0.0;
  if (m == 0) return true;
  Eigen::MatrixXd H(m, m);
  gram(F, icpt, H.data());
  Eigen::VectorXd rhs = Eigen::VectorXd::Zero(m);
  for (int t = 0; t < nf; ++t) {
    const int j = F[t];
    const double f = S.pf[j];
    H(o + t, o + t) += lam * (1.0 - S.alpha) * f;
    rhs(o + t) = -f * (S.alpha * (b[j] > 0 ? 1.0 : -1.0) + (1.0 - S.alpha) * b[j]);
  }
  Eigen::LDLT<Eigen::MatrixXd> ld(H);
  if (ld.info() != Eigen::Success || !ld.isPositive()) return false;
  Eigen::VectorXd d = ld.solve(rhs);
  if (!d.allFinite()) return false;
  if (icpt) db0 = d(0);
  for (int t = 0; t < nf; ++t) db[F[t]] = d(o + t);
  return true;
}

// R upper triangular with R'R = G, columns added or deleted (Givens rotations restore the shape)
struct CholUp {
  int m = 0, cap = 0;
  std::vector<double> R;                    // column-major, cap x cap
  std::vector<double> w;
  double& at(int i, int j) { return R[static_cast<size_t>(j) * cap + i]; }
  void reserve(int c) {
    if (c <= cap) return;
    std::vector<double> N(static_cast<size_t>(c) * c, 0.0);
    for (int j = 0; j < m; ++j) for (int i = 0; i <= j; ++i) N[static_cast<size_t>(j) * c + i] = at(i, j);
    R.swap(N); cap = c;
  }
  // g: G between the current columns and the new one; gjj its own entry
  bool add(const double* g, double gjj) {
    if (m + 1 > cap) reserve(std::max(m + 1, 2 * cap));
    w.resize(m);
    double ss = 0.0;
    for (int i = 0; i < m; ++i) {
      double t = g[i];
      for (int k = 0; k < i; ++k) t -= at(k, i) * w[k];
      w[i] = t / at(i, i);
      ss += w[i] * w[i];
    }
    const double d2 = gjj - ss;
    if (!(d2 > 1e-10 * gjj)) return false;  // (numerically) dependent on the free columns
    for (int i = 0; i < m; ++i) at(i, m) = w[i];
    at(m, m) = std::sqrt(d2);
    ++m;
    return true;
  }
  void remove(int k) {
    for (int j = k; j + 1 < m; ++j) for (int i = 0; i <= j + 1; ++i) at(i, j) = at(i, j + 1);
    for (int j = k; j + 1 < m; ++j) {
      const double a = at(j, j), b = at(j + 1, j);
      const double r = std::hypot(a, b);
      const double c = a / r, s = b / r;
      for (int t = j; t + 1 < m; ++t) {
        const double x = at(j, t), y = at(j + 1, t);
        at(j, t) = c * x + s * y;
        at(j + 1, t) = -s * x + c * y;
      }
      at(j + 1, j) = 0.0;
    }
    --m;
  }
  // solves R'R x = b in place; both triangles are read by columns (contiguous)
  void solve(double* x) {
    for (int i = 0; i < m; ++i) x[i] = (x[i] - penk::dot(&at(0, i), x, i)) / at(i, i);
    for (int i = m - 1; i >= 0; --i) {
      x[i] /= at(i, i);
      if (i > 0) penk::axpy(x, -x[i], &at(0, i), i);
    }
  }
};

// The Hessian of a training problem's loss at a solution: weights h at the linear predictor, and
// the weighted cross-products of the standardized columns (and the intercept).
struct DataGram {
  const Prob& P;
  const Settings& S;
  VLoss L;
  std::vector<double> eta, h, zt;
  bool dense_sq;                            // dense squared error: the columns carry sqrt(w)
  const CovView* view = nullptr;            // squared error by covariance updates: the cached cross-products
  DataGram(const Prob& P_, const Settings& S_) : P(P_), S(S_), L(S_), dense_sq(!P_.sparse && S_.family == GAUSS) {}
  // standardized column j as a dense vector (sparse problems)
  void column(int j, double* out) const {
    std::fill(out, out + P.n, -P.c[j] / P.s[j]);
    for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) out[P.ri[e]] += P.cx[e] / P.s[j];
  }
  // the weights at the solution (b, b0)
  void at(const std::vector<double>& b, double b0) {
    const int n = P.n;
    if (S.family == GAUSS) { h = P.w; return; }
    eta.assign(n, b0);
    if (!P.sparse) {
      for (int j = 0; j < P.p; ++j) if (b[j] != 0.0) penk::axpy(eta.data(), b[j], P.Z.data() + static_cast<size_t>(j) * n, n);
    } else {
      double base = b0;
      for (int j = 0; j < P.p; ++j) if (b[j] != 0.0) base -= b[j] * P.c[j] / P.s[j];
      std::fill(eta.begin(), eta.end(), base);
      for (int j = 0; j < P.p; ++j) {
        if (b[j] == 0.0) continue;
        const double bs = b[j] / P.s[j];
        for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) eta[P.ri[e]] += bs * P.cx[e];
      }
    }
    if (!P.off.empty()) for (int i = 0; i < n; ++i) eta[i] += P.off[i];
    h.resize(n);
    for (int i = 0; i < n; ++i) h[i] = P.w[i] * L.hw(P.y[i], eta[i]);
  }
  void operator()(const std::vector<int>& F, bool icpt, double* H) {
    const int n = P.n, nf = static_cast<int>(F.size()), o = icpt ? 1 : 0, m = nf + o;
    if (S.family == GAUSS && view && view->pool) {
      bool all = true;
      for (int j : F) all = all && view->col(j) != nullptr;
      if (all) {
        for (int a = 0; a < nf; ++a) { const double* ca = view->col(F[a]); for (int c = 0; c < nf; ++c) H[static_cast<size_t>(c) * m + a] = ca[F[c]]; }
        return;
      }
    }
    // squared error on dense data: the columns already carry sqrt(w) (centred: no intercept row), so their
    // products are taken in place
    if (dense_sq && !icpt) {
      std::vector<const double*> cp(nf);
      for (int t = 0; t < nf; ++t) cp[t] = P.Z.data() + static_cast<size_t>(F[t]) * n;
      penk::syrk_cols(cp.data(), n, m, H);
      return;
    }
    // columns (intercept first) and the same scaled by the weights; H = A' (h A) by a matrix product
    Eigen::MatrixXd A(n, m), B(n, m);
    if (icpt) for (int i = 0; i < n; ++i) A(i, 0) = 1.0;
    for (int t = 0; t < nf; ++t) {
      if (P.sparse) column(F[t], A.col(o + t).data());
      else std::copy(P.Z.data() + static_cast<size_t>(F[t]) * n, P.Z.data() + static_cast<size_t>(F[t] + 1) * n, A.col(o + t).data());
    }
    if (dense_sq) { penk::syrk(A.data(), n, m, H); return; }   // the columns carry sqrt(w) (centred: no intercept row)
    bool nonneg = true;
    for (int i = 0; i < n && nonneg; ++i) nonneg = h[i] >= 0.0;
    if (nonneg) {
      // H = C' C with C = sqrt(h) A
      for (int i = 0; i < n; ++i) { const double r = std::sqrt(h[i]); for (int c = 0; c < m; ++c) A(i, c) *= r; }
      penk::syrk(A.data(), n, m, H);
      return;
    }
    Eigen::Map<const Eigen::VectorXd> hv(h.data(), n);
    B = hv.asDiagonal() * A;
    Eigen::Map<Eigen::MatrixXd> Hm(H, m, m);
    Hm.noalias() = A.transpose() * B;
  }

  // --- the path derivative at successive points of one path (dense data) ---------------------
  // The Cholesky factor of the Hessian at an earlier point is kept, its free set updated column by
  // column; it solves exactly when the Hessian has not changed (squared error, alpha = 1) and
  // otherwise preconditions conjugate gradients with products H v = X'(h (X v)) (two passes over
  // the free columns), which reach rounding in a few steps since the Hessian moves little between
  // nearby points. A fresh factor is taken when the free set changes a lot or the steps stall.
  CholUp pc;
  std::vector<int> pcols;                   // -1 the intercept, else a predictor, in factor order
  std::vector<double> ph, u, xr, xz, xp, xq, xh;
  std::vector<double> fH, fbuf; std::vector<const double*> fC;   // fresh(): Gram and scaled columns, reused
  double plam = 0.0;
  bool pvalid = false, pexact = false;
  const double* xcol(int c) const { return c < 0 ? ones.data() : P.Z.data() + static_cast<size_t>(c) * P.n; }
  std::vector<double> ones;
  double hval(int i) const { return dense_sq ? 1.0 : h[i]; }
  double ridge(int c, double lam) const { return c < 0 ? 0.0 : lam * (1.0 - S.alpha) * S.pf[c]; }
  // H v for the columns cols (ridge at lam)
  void hprod(const std::vector<int>& cols, const double* v, double lam, double* out) {
    const int n = P.n, m = static_cast<int>(cols.size());
    u.assign(n, 0.0);
    int t = 0;
    for (; t + 4 <= m; t += 4) penk::axpy4(u.data(), v + t, xcol(cols[t]), xcol(cols[t + 1]), xcol(cols[t + 2]), xcol(cols[t + 3]), n);
    for (; t < m; ++t) if (v[t] != 0.0) penk::axpy(u.data(), v[t], xcol(cols[t]), n);
    if (!dense_sq) for (int i = 0; i < n; ++i) u[i] *= h[i];
    double o4[4];
    for (t = 0; t + 4 <= m; t += 4) {
      penk::dot4(u.data(), xcol(cols[t]), xcol(cols[t + 1]), xcol(cols[t + 2]), xcol(cols[t + 3]), n, o4);
      for (int q = 0; q < 4; ++q) out[t + q] = o4[q] + ridge(cols[t + q], lam) * v[t + q];
    }
    for (; t < m; ++t) out[t] = penk::dot(xcol(cols[t]), u.data(), n) + ridge(cols[t], lam) * v[t];
  }
  // the cached cross-product z_a'z_b of the covariance updates (squared error, dense), or null
  const double* vcol(int a) const {
    if (!dense_sq || !view || !view->pool || a < 0) return nullptr;
    return view->col(a);
  }
  bool fresh(const std::vector<int>& cols, double lam) {
    const int n = P.n, m = static_cast<int>(cols.size());
    ph.assign(h.begin(), h.end()); plam = lam;
    // squared error with the covariance cache: the Gram from the cached columns, no pass over the data
    bool cached = dense_sq && view && view->pool;
    for (int t = 0; t < m && cached; ++t) cached = vcol(cols[t]) != nullptr;
    if (cached) {
      fH.resize(static_cast<size_t>(m) * m);
      for (int c = 0; c < m; ++c) { const double* vc = vcol(cols[c]); for (int a = 0; a < m; ++a) fH[static_cast<size_t>(c) * m + a] = vc[cols[a]]; }
      pc = CholUp();
      pc.reserve(m + 8);
      for (int t = 0; t < m; ++t)
        if (!pc.add(fH.data() + static_cast<size_t>(t) * m, fH[static_cast<size_t>(t) * m + t] + ridge(cols[t], lam))) { pvalid = false; return false; }
      pcols = cols; pvalid = true; pexact = true;
      return true;
    }
    // squared error on dense data: the columns are used in place; otherwise sqrt(h) x in a reused buffer
    fH.resize(static_cast<size_t>(m) * m); fC.resize(m);
    if (dense_sq) for (int t = 0; t < m; ++t) fC[t] = xcol(cols[t]);
    else {
      if (fbuf.size() < static_cast<size_t>(n) * m) fbuf.resize(static_cast<size_t>(n) * m);
      for (int t = 0; t < m; ++t) {
        const double* xc = xcol(cols[t]);
        double* c = fbuf.data() + static_cast<size_t>(t) * n;
        for (int i = 0; i < n; ++i) c[i] = std::sqrt(h[i]) * xc[i];
        fC[t] = c;
      }
    }
    penk::syrk_cols(fC.data(), n, m, fH.data());
    std::vector<double>& H = fH;
    pc = CholUp();
    pc.reserve(m + 8);
    for (int t = 0; t < m; ++t)
      if (!pc.add(H.data() + static_cast<size_t>(t) * m, H[static_cast<size_t>(t) * m + t] + ridge(cols[t], lam))) { pvalid = false; return false; }
    pcols = cols; pvalid = true; pexact = true;
    return true;
  }
  // adds the columns cs to the kept factor (with the factor's own weights and penalty)
  bool add_cols(const std::vector<int>& cs) {
    const int n = P.n;
    std::vector<double> g;
    for (int c : cs) {
      if (const double* vc = vcol(c)) {                 // cached cross-products: no pass over the data
        bool all = true;
        for (int pk : pcols) all = all && pk >= 0;
        if (all) {
          g.resize(pcols.size());
          for (size_t k = 0; k < pcols.size(); ++k) g[k] = vc[pcols[k]];
          if (!pc.add(g.data(), vc[c] + ridge(c, plam))) return false;
          pcols.push_back(c);
          continue;
        }
      }
      const double* xc = xcol(c);
      xh.resize(n);
      if (dense_sq) std::copy(xc, xc + n, xh.data());
      else for (int i = 0; i < n; ++i) xh[i] = ph[i] * xc[i];
      g.resize(pcols.size());
      size_t k = 0;
      double o4[4];
      for (; k + 4 <= pcols.size(); k += 4) {
        penk::dot4(xh.data(), xcol(pcols[k]), xcol(pcols[k + 1]), xcol(pcols[k + 2]), xcol(pcols[k + 3]), n, o4);
        for (int q = 0; q < 4; ++q) g[k + q] = o4[q];
      }
      for (; k < pcols.size(); ++k) g[k] = penk::dot(xcol(pcols[k]), xh.data(), n);
      if (!pc.add(g.data(), penk::dot(xc, xh.data(), n) + ridge(c, plam))) return false;
      pcols.push_back(c);
    }
    return true;
  }
  std::vector<int> mark, fpos;
  std::vector<double> mdiag;
  // the last full optimality check of the zero coefficients (polish_fit): gradients and loss derivatives
  std::vector<double> kg, kwk;
  bool kvalid = false;
  int last_iters = 0;
  // solves (H + lam (1 - alpha) diag(pf)) d = rhs on the free set F (intercept first if icpt);
  // rhs and d in that order, to a residual of rtol times the largest |rhs| (max norm). False if
  // the system is singular.
  // The kept factor preconditions conjugate gradients with exact products at the current weights.
  // Columns that left the free set leave the factor; a few new ones join it, more are
  // preconditioned by their own diagonal (a fresh factor when too many have changed or the steps
  // stall). approx: only the preconditioner's solve (a simplified Newton step).
  bool solve(const std::vector<int>& F, bool icpt, double lam, const std::vector<double>& rhs, std::vector<double>& d,
             bool approx = false, double rtol = 1e-14, const double* x0 = nullptr) {
    const int n = P.n;
    if (ones.size() != static_cast<size_t>(n)) ones.assign(n, 1.0);
    std::vector<int> cols;
    if (icpt) cols.push_back(-1);
    cols.insert(cols.end(), F.begin(), F.end());
    const int m = static_cast<int>(cols.size());
    d.assign(m, 0.0);
    last_iters = 0;
    if (m == 0) return true;
    // squared error with alpha = 1: the Hessian depends on the free set only
    const bool constant = dense_sq && S.alpha == 1.0;
    bool rebuild = !pvalid || m <= 12;
    std::vector<int> miss;
    if (!rebuild) {
      mark.assign(P.p + 1, 0);
      for (int c : cols) mark[c + 1] = 1;
      for (int t = static_cast<int>(pcols.size()) - 1; t >= 0; --t)
        if (!mark[pcols[t] + 1]) { pc.remove(t); pcols.erase(pcols.begin() + t); }
      mark.assign(P.p + 1, 0);
      for (int c : pcols) mark[c + 1] = 1;
      for (int c : cols) if (!mark[c + 1]) miss.push_back(c);
      if (static_cast<int>(miss.size()) > std::max(8, m / 4)) rebuild = true;
      else {
        if (!add_cols(miss)) rebuild = true;
        miss.clear();
      }
    }
    if (rebuild) { if (!fresh(cols, lam)) return false; miss.clear(); }
    const bool exact = rebuild || constant;   // the factor is this point's Hessian
    // positions of cols in the factor's order (-1: preconditioned by the diagonal)
    fpos.assign(m, -1);
    {
      std::vector<int> at(P.p + 1, -1);
      for (size_t k = 0; k < pcols.size(); ++k) at[pcols[k] + 1] = static_cast<int>(k);
      for (int t = 0; t < m; ++t) fpos[t] = at[cols[t] + 1];
    }
    mdiag.assign(m, 0.0);
    for (int t = 0; t < m; ++t) {
      if (fpos[t] >= 0) continue;
      const double* xc = xcol(cols[t]);
      double s = 0.0;
      if (const double* vc = vcol(cols[t])) s = vc[cols[t]];
      else if (dense_sq) s = penk::dot(xc, xc, n);
      else for (int i = 0; i < n; ++i) s += h[i] * xc[i] * xc[i];
      mdiag[t] = s + ridge(cols[t], lam);
      if (!(mdiag[t] > 0.0)) return false;
    }
    auto msolve = [&](const double* in, double* out) {        // out = M^{-1} in (problem order)
      xq.assign(pc.m, 0.0);
      for (int t = 0; t < m; ++t) if (fpos[t] >= 0) xq[fpos[t]] = in[t];
      pc.solve(xq.data());
      for (int t = 0; t < m; ++t) out[t] = fpos[t] >= 0 ? xq[fpos[t]] : in[t] / mdiag[t];
    };
    if (exact || approx) {
      msolve(rhs.data(), d.data());
      for (double v : d) if (!std::isfinite(v)) return false;
      return true;
    }
    // preconditioned conjugate gradients from the guess x0, or the preconditioned solution
    xr.resize(m); xz.resize(m); xp.resize(m);
    std::vector<double> hp(m);
    if (x0) std::copy(x0, x0 + m, d.begin());
    else msolve(rhs.data(), d.data());
    hprod(cols, d.data(), lam, hp.data());
    double bn = 0.0;
    for (int t = 0; t < m; ++t) { xr[t] = rhs[t] - hp[t]; bn = std::max(bn, std::fabs(rhs[t])); }
    msolve(xr.data(), xz.data());
    xp = xz;
    double rz = 0.0, r0 = 0.0;
    for (int t = 0; t < m; ++t) { rz += xr[t] * xz[t]; r0 = std::max(r0, std::fabs(xr[t])); }
    const double tol = std::max(rtol, 1e-15) * bn;
    for (int it = 0; it < 60; ++it) {
      double rn = 0.0;
      for (int t = 0; t < m; ++t) rn = std::max(rn, std::fabs(xr[t]));
      if (rn <= tol || rz == 0.0) {
        last_iters = it + 1;
        // slow contraction: the next solve starts from a fresh factor
        if (it >= 8) pvalid = false;
        return true;
      }
      hprod(cols, xp.data(), lam, hp.data());
      double php = 0.0;
      for (int t = 0; t < m; ++t) php += xp[t] * hp[t];
      if (!(php > 0.0)) break;
      const double al = rz / php;
      for (int t = 0; t < m; ++t) { d[t] += al * xp[t]; xr[t] -= al * hp[t]; }
      msolve(xr.data(), xz.data());
      double rz2 = 0.0;
      for (int t = 0; t < m; ++t) rz2 += xr[t] * xz[t];
      const double be = rz2 / rz;
      rz = rz2;
      for (int t = 0; t < m; ++t) xp[t] = xz[t] + be * xp[t];
    }
    // not converged: solve directly from a fresh factor at this point
    if (!fresh(cols, lam)) return false;
    fpos.assign(m, 0);
    for (int t = 0; t < m; ++t) fpos[t] = t;
    msolve(rhs.data(), d.data());
    for (double v : d) if (!std::isfinite(v)) return false;
    return true;
  }
};

// The path derivative as path_deriv, through the kept factor of the data's Hessian (dense data
// without the covariance cache); otherwise by path_deriv.
inline bool path_deriv_kept(const Settings& S, const std::vector<double>& b, double lam, bool icpt, DataGram& DG,
                            std::vector<double>& db, double& db0, const std::vector<double>* guess = nullptr,
                            double guess0 = 0.0) {
  if (DG.P.sparse) return path_deriv(S, b, lam, icpt, DG, db, db0);
  std::vector<int> F;
  for (size_t j = 0; j < b.size(); ++j) if (b[j] != 0.0) F.push_back(static_cast<int>(j));
  const int nf = static_cast<int>(F.size()), o = icpt ? 1 : 0;
  db.assign(b.size(), 0.0);
  db0 = 0.0;
  if (nf + o == 0) return true;
  std::vector<double> rhs(nf + o, 0.0), d;
  for (int t = 0; t < nf; ++t) {
    const int j = F[t];
    rhs[o + t] = -S.pf[j] * (S.alpha * (b[j] > 0 ? 1.0 : -1.0) + (1.0 - S.alpha) * b[j]);
  }
  std::vector<double> x0;
  if (guess) {
    x0.assign(nf + o, 0.0);
    if (icpt) x0[0] = guess0;
    for (int t = 0; t < nf; ++t) x0[o + t] = (*guess)[F[t]];
  }
  if (!DG.solve(F, icpt, lam, rhs, d, false, 1e-12, guess ? x0.data() : nullptr)) return false;
  if (icpt) db0 = d[0];
  for (int t = 0; t < nf; ++t) db[F[t]] = d[o + t];
  return true;
}

// The exact solution near a fit (b, b0) at penalty lam (a fit at the default threshold, or one
// predicted from nearby exact fits): Newton's method on the free set through the kept factor of the
// data's Hessian, with active-set corrections (a free coefficient whose sign changes leaves; a zero
// coefficient whose optimality condition fails enters), to rounding accuracy. False (fit unchanged) if this
// does not settle in a few rounds; the caller then keeps the fit as it is.
inline bool polish_fit(const Prob& P, const Settings& S, DataGram& DG, std::vector<double>& b, double& b0, double lam,
                       std::vector<double>& wk) {
  if (P.sparse) return false;
  const int n = P.n, p = P.p;
  const bool sq = S.family == GAUSS, icpt = S.intercept && !sq;
  const int o = icpt ? 1 : 0;
  std::vector<double> bb(b), sg(p, 0.0), Fv, d;
  std::vector<char> fr(p, 0);
  for (int j = 0; j < p; ++j) if (b[j] != 0.0) { fr[j] = 1; sg[j] = b[j] > 0 ? 1.0 : -1.0; }
  double c0 = b0;
  wk.resize(n);
  VLoss VL(S);
  std::vector<double> et(n), tm(n);
  std::vector<int> nzl;
  auto zc = [&](int j) { return P.Z.data() + static_cast<size_t>(j) * n; };
  auto residuals = [&]() {
    // wk = dl, the derivative of the loss in each linear predictor (four columns per pass)
    nzl.clear();
    for (int j = 0; j < p; ++j) if (bb[j] != 0.0) nzl.push_back(j);
    if (sq) for (int i = 0; i < n; ++i) et[i] = 0.0;
    else if (P.off.empty()) std::fill(et.begin(), et.end(), c0);
    else for (int i = 0; i < n; ++i) et[i] = c0 + P.off[i];
    size_t t = 0;
    double c4[4];
    for (; t + 4 <= nzl.size(); t += 4) {
      for (int q = 0; q < 4; ++q) c4[q] = bb[nzl[t + q]];
      penk::axpy4(et.data(), c4, zc(nzl[t]), zc(nzl[t + 1]), zc(nzl[t + 2]), zc(nzl[t + 3]), n);
    }
    for (; t < nzl.size(); ++t) penk::axpy(et.data(), bb[nzl[t]], zc(nzl[t]), n);
    // and DG.h, the curvature weights (used when the kept factor is rebuilt)
    DG.h.resize(n);
    if (sq) { for (int i = 0; i < n; ++i) wk[i] = et[i] - P.y[i]; DG.h = P.w; return; }
    if (S.family == BINOM) {
      for (int i = 0; i < n; ++i) tm[i] = -std::fabs(et[i]);
      penk::vexp(tm.data(), tm.data(), n);
      for (int i = 0; i < n; ++i) {
        const double e = tm[i], q = 1.0 / (1.0 + e);
        wk[i] = P.w[i] * ((et[i] >= 0 ? q : e * q) - P.y[i]);
        DG.h[i] = P.w[i] * e * q * q;
      }
      return;
    }
    if (S.family == POIS) {
      for (int i = 0; i < n; ++i) tm[i] = std::min(et[i], 700.0);
      penk::vexp(tm.data(), tm.data(), n);
      for (int i = 0; i < n; ++i) { wk[i] = P.w[i] * (tm[i] - P.y[i]); DG.h[i] = P.w[i] * tm[i]; }
      return;
    }
    for (int i = 0; i < n; ++i) { wk[i] = 0.5 * P.w[i] * VL.d1(P.y[i], et[i]); DG.h[i] = P.w[i] * VL.hw(P.y[i], et[i]); }
  };
  std::vector<double> gq;
  for (int round = 0; round < 6; ++round) {
    std::vector<int> F;
    for (int j = 0; j < p; ++j) if (fr[j]) F.push_back(j);
    const int nf = static_cast<int>(F.size());
    double scale = 1.0;
    for (int j : F) scale = std::max(scale, std::fabs(bb[j]));
    Fv.assign(nf + o, 0.0);
    bool done = nf + o == 0;
    // Simplified Newton steps through the kept factor M (x <- x - M^{-1} F(x)), with Anderson
    // acceleration (Walker and Ni 2011): each step combines the last few to cancel the error that
    // a factor from an earlier point leaves, at the cost of a few short vectors per step.
    const int depth = 3;
    std::vector<std::vector<double>> aX, aF;
    std::vector<double> xk, xlast, flast, gam;
    for (int it = 0; it < 30 && !done; ++it) {
      residuals();
      if (icpt) Fv[0] = penk::sum(wk.data(), n);
      block_grads(P, wk.data(), F, gq);
      for (int t = 0; t < nf; ++t) {
        const int j = F[t];
        Fv[o + t] = gq[t] + lam * S.pf[j] * (S.alpha * sg[j] + (1.0 - S.alpha) * bb[j]);
      }
      if (!DG.solve(F, icpt, lam, Fv, d, true)) return false;
      const int m = nf + o;
      double dn = 0.0;
      for (int t = 0; t < m; ++t) dn = std::max(dn, std::fabs(d[t]));
      xk.resize(m);
      if (icpt) xk[0] = c0;
      for (int t = 0; t < nf; ++t) xk[o + t] = bb[F[t]];
      if (it > 0) {
        std::vector<double> dx(m), df(m);
        for (int t = 0; t < m; ++t) { dx[t] = xk[t] - xlast[t]; df[t] = -d[t] - flast[t]; }
        aX.push_back(std::move(dx)); aF.push_back(std::move(df));
        if (static_cast<int>(aX.size()) > depth) { aX.erase(aX.begin()); aF.erase(aF.begin()); }
      }
      xlast = xk;
      flast.resize(m);
      for (int t = 0; t < m; ++t) flast[t] = -d[t];
      // gam = argmin || f - dF gam || (normal equations; at most depth columns)
      const int q = static_cast<int>(aX.size());
      bool use = q > 0;
      gam.assign(q, 0.0);
      if (use) {
        Eigen::MatrixXd G(q, q);
        Eigen::VectorXd rv(q);
        for (int a = 0; a < q; ++a) {
          for (int c = 0; c <= a; ++c) {
            double s = 0.0;
            for (int t = 0; t < m; ++t) s += aF[a][t] * aF[c][t];
            G(a, c) = G(c, a) = s;
          }
          double s = 0.0;
          for (int t = 0; t < m; ++t) s += aF[a][t] * flast[t];
          rv(a) = s;
          G(a, a) *= 1.0 + 1e-12;
        }
        Eigen::LDLT<Eigen::MatrixXd> ld(G);
        if (ld.info() != Eigen::Success) use = false;
        else {
          const Eigen::VectorXd gv = ld.solve(rv);
          if (!gv.allFinite()) use = false;
          else for (int a = 0; a < q; ++a) gam[a] = gv(a);
        }
      }
      // x <- x + f - (dX + dF) gam
      for (int t = 0; t < m; ++t) {
        double v = xk[t] + flast[t];
        if (use) for (int a = 0; a < q; ++a) v -= (aX[a][t] + aF[a][t]) * gam[a];
        if (t < o) c0 = v; else bb[F[t - o]] = v;
      }
      done = dn <= 1e-13 * scale;
    }
    if (!done) return false;
    // a free penalized coefficient of the wrong sign leaves (the one furthest past zero)
    int out = -1;
    double worst = 0.0;
    for (int j : F) if (S.pf[j] > 0.0 && sg[j] * bb[j] < worst) { worst = sg[j] * bb[j]; out = j; }
    if (out >= 0) { fr[out] = 0; sg[out] = 0.0; bb[out] = 0.0; continue; }
    // zero coefficients that fail their optimality condition enter. The gradients of the last full
    // check bound the current ones, |z_j'r| <= |z_j'r0| + |z_j| |r - r0| (r the loss derivatives),
    // so only coefficients that the bound cannot clear are computed; all of them are when that is
    // most of them, which renews the bound's reference.
    residuals();
    bool entered = false;
    std::vector<int> zs, open;
    for (int j = 0; j < p; ++j) if (P.use[j] && !fr[j]) zs.push_back(j);
    const bool screen = !sq && DG.kvalid && static_cast<int>(DG.kwk.size()) == n;
    if (screen) {
      double dr = 0.0;
      for (int i = 0; i < n; ++i) { const double e = wk[i] - DG.kwk[i]; dr += e * e; }
      dr = std::sqrt(dr);
      for (int j : zs) if (std::fabs(DG.kg[j]) + P.znorm[j] * dr >= lam * S.alpha * S.pf[j]) open.push_back(j);
    }
    const bool full = !screen || 2 * open.size() > zs.size();
    const std::vector<int>& chk = full ? zs : open;
    block_grads(P, wk.data(), chk, gq);
    if (full && !sq) {
      DG.kg.assign(p, std::numeric_limits<double>::infinity());
      for (size_t t = 0; t < chk.size(); ++t) DG.kg[chk[t]] = gq[t];
      DG.kwk = wk;
      DG.kvalid = true;
    }
    for (size_t t = 0; t < chk.size(); ++t) {
      const int j = chk[t];
      const double g = gq[t];
      if (std::fabs(g) > lam * S.alpha * S.pf[j] * (1.0 + 1e-10) + 1e-15) { fr[j] = 1; sg[j] = g > 0 ? -1.0 : 1.0; bb[j] = 0.0; entered = true; }
    }
    if (!entered) { b.swap(bb); b0 = c0; return true; }
  }
  return false;
}

// Original-scale derivatives (coefficients and intercept) from standardized ones.
inline void deriv_original(const Prob& P, const Settings& S, const std::vector<double>& db, double db0,
                           std::vector<double>& dbeta, double& da0) {
  dbeta.assign(P.p, 0.0);
  da0 = S.family == GAUSS ? 0.0 : db0;
  for (int j = 0; j < P.p; ++j) {
    if (db[j] == 0.0 || !P.use[j]) continue;
    dbeta[j] = db[j] / P.s[j];
    da0 -= dbeta[j] * P.c[j];
  }
  if (!S.intercept) da0 = 0.0;
}

// Squared error with covariance updates from fold-block cross-products (one partition). The
// weighted cross-products of each fold block are computed once per predictor that any fold
// needs; a training set's cross-products are the total minus its held-out block, and the
// validation loss of a fold comes from the block's sums. Dense predictors are centred by the
// full-data means first, to keep the subtractions accurate; sparse ones are used raw.
// Two folds on dense data (squared error): the full-data sums and cross-products, centred at the full-data
// means, shared by every partition of a call (and by the calls of one search, through BlockCache). A
// partition then computes the sums and cross-products of one fold only; the other fold's are the full
// ones minus these. Cross-product columns are computed once, when a partition first asks for them.
struct TwoFoldShared {
  const double* x = nullptr; const double* y = nullptr; const double* w = nullptr;
  int n = 0, p = 0;
  std::vector<double> mfull; double yfull = 0.0;
  double W = 0.0, Sy = 0.0, Syy = 0.0;
  std::vector<double> Sx, Sxy, Sxx;
  std::vector<std::vector<double>> G;
  std::vector<char> done;
  std::mutex mtx;
  void init(const penr::XIn& in, const double* y_, const double* w_, const std::vector<double>& m, double ym) {
    x = in.x; y = y_; w = w_; n = in.n; p = in.p; mfull = m; yfull = ym;
    W = Sy = Syy = 0.0;
    for (int i = 0; i < n; ++i) { const double yc = y[i] - yfull; W += w[i]; Sy += w[i] * yc; Syy += w[i] * yc * yc; }
    Sx.assign(p, 0.0); Sxy.assign(p, 0.0); Sxx.assign(p, 0.0);
    for (int j = 0; j < p; ++j) {
      const double* xj = x + static_cast<size_t>(j) * n; const double m = mfull[j];
      double a1 = 0.0, a2 = 0.0, a3 = 0.0;
      for (int i = 0; i < n; ++i) { const double v = xj[i] - m, wv = w[i] * v; a1 += wv; a2 += wv * (y[i] - yfull); a3 += wv * v; }
      Sx[j] = a1; Sxy[j] = a2; Sxx[j] = a3;
    }
    G.assign(p, std::vector<double>()); done.assign(p, 0);
  }
  bool matches(const penr::XIn& in, const double* y_, const double* w_) const {
    return x == in.x && y == y_ && w == w_ && n == in.n && p == in.p;
  }
  // column k of sum_i w_i (x_i - m)(x_i - m)'
  const double* col(int k) {
    std::lock_guard<std::mutex> lock(mtx);
    if (done[k]) return G[k].data();
    std::vector<double> t(n);
    const double* xk = x + static_cast<size_t>(k) * n; const double mk = mfull[k];
    for (int i = 0; i < n; ++i) t[i] = w[i] * (xk[i] - mk);
    G[k].assign(p, 0.0);
    std::vector<int> rows;
    for (int j = 0; j < p; ++j) { if (done[j]) G[k][j] = G[j][k]; else rows.push_back(j); }   // symmetry
    // four columns at a time, centred in chunks of rows (no centred copy of the data)
    const int CH = 2048;
    std::vector<double> buf(static_cast<size_t>(4) * CH);
    double o4[4];
    const int nr = static_cast<int>(rows.size());
    for (int a0 = 0; a0 < nr; a0 += 4) {
      const int nj = std::min(4, nr - a0);
      for (int i0 = 0; i0 < n; i0 += CH) {
        const int len = std::min(CH, n - i0);
        for (int q = 0; q < 4; ++q) {
          double* b = buf.data() + static_cast<size_t>(q) * CH;
          if (q < nj) { const int j = rows[a0 + q]; const double* xj = x + static_cast<size_t>(j) * n + i0; const double m = mfull[j]; for (int i = 0; i < len; ++i) b[i] = xj[i] - m; }
          else std::fill(b, b + len, 0.0);
        }
        penk::dot4(t.data() + i0, buf.data(), buf.data() + CH, buf.data() + 2 * CH, buf.data() + 3 * CH, len, o4);
        for (int q = 0; q < nj; ++q) G[k][rows[a0 + q]] += o4[q];
      }
    }
    done[k] = 1;
    return G[k].data();
  }
};

struct BlockCV {
  const penr::XIn& in;
  const Layout& Lo;
  const double* y;
  const double* w;
  const std::vector<double>& mfull;
  double yfull;
  int n, p, K;
  std::vector<double> Xc, yc, wc;
  std::vector<double> W, Sy, Syy;
  std::vector<double> sx, sxy, sxx, mn, mx;
  std::vector<std::vector<double>> B;
  std::vector<double> tmp;
  // two folds (dense): block 0 only is laid out (xa, rows ord0, weights wc); block 1 comes from the shared sums
  TwoFoldShared* sh = nullptr;
  const double* X0 = nullptr;                 // the data (in.x at construction; the same R matrix in later calls)
  std::vector<int> ord0;
  std::vector<double>* xa = nullptr;          // block 0, centred (n0 x p); a thread's scratch, null once released
  int n0 = 0;
  uint64_t key = 0;

  BlockCV(const penr::XIn& in_, const Layout& Lo_, const double* y_, const double* w_, TwoFoldShared& sh_,
          std::vector<double>& xa_)
      : in(in_), Lo(Lo_), y(y_), w(w_), mfull(sh_.mfull), yfull(sh_.yfull), n(in_.n), p(in_.p), K(2), B(in_.p), sh(&sh_), X0(in_.x), xa(&xa_) {
    n0 = Lo.start[1];
    ord0.assign(Lo.order.begin(), Lo.order.begin() + n0);
    W.assign(2, 0.0); Sy.assign(2, 0.0); Syy.assign(2, 0.0);
    sx.assign(static_cast<size_t>(2) * p, 0.0); sxy = sx; sxx = sx; mn = sx; mx = sx;
    yc.resize(n0); wc.resize(n0);
    for (int t = 0; t < n0; ++t) { yc[t] = y[ord0[t]] - yfull; wc[t] = w[ord0[t]]; W[0] += wc[t]; Sy[0] += wc[t] * yc[t]; Syy[0] += wc[t] * yc[t] * yc[t]; }
    W[1] = sh->W - W[0]; Sy[1] = sh->Sy - Sy[0]; Syy[1] = sh->Syy - Syy[0];
    xa->resize(static_cast<size_t>(n0) * p);
    for (int j = 0; j < p; ++j) {
      const double* xj = in.x + static_cast<size_t>(j) * n;
      double* dst = xa->data() + static_cast<size_t>(j) * n0;
      const double m = mfull[j];
      double a1 = 0.0, a2 = 0.0, a3 = 0.0, lo = std::numeric_limits<double>::infinity(), hi = -lo;
      for (int t = 0; t < n0; ++t) {
        const double v = xj[ord0[t]] - m, wv = wc[t] * v;
        dst[t] = v; a1 += wv; a2 += wv * yc[t]; a3 += wv * v; lo = std::min(lo, v); hi = std::max(hi, v);
      }
      double lo1 = std::numeric_limits<double>::infinity(), hi1 = -lo1;
      for (int t = n0; t < n; ++t) { const double v = xj[Lo.order[t]] - m; lo1 = std::min(lo1, v); hi1 = std::max(hi1, v); }
      sx[j] = a1; sxy[j] = a2; sxx[j] = a3; mn[j] = lo; mx[j] = hi;
      sx[p + j] = sh->Sx[j] - a1; sxy[p + j] = sh->Sxy[j] - a2; sxx[p + j] = sh->Sxx[j] - a3; mn[p + j] = lo1; mx[p + j] = hi1;
    }
  }
  // block sums kept for a later call of the same search: the laid-out block is dropped (later columns are read
  // through the row order)
  void release() { xa = nullptr; }

  BlockCV(const penr::XIn& in_, const Layout& Lo_, const double* y_, const double* w_,
          const std::vector<double>& mfull_, double yfull_)
      : in(in_), Lo(Lo_), y(y_), w(w_), mfull(mfull_), yfull(yfull_), n(in_.n), p(in_.p), K(Lo_.K), B(in_.p) {
    W.assign(K, 0.0); Sy.assign(K, 0.0); Syy.assign(K, 0.0);
    sx.assign(static_cast<size_t>(K) * p, 0.0); sxy = sx; sxx = sx; mn = sx; mx = sx;
    yc.resize(n); wc.resize(n);
    for (int t = 0; t < n; ++t) { yc[t] = y[Lo.order[t]] - yfull; wc[t] = w[Lo.order[t]]; }
    for (int b = 0; b < K; ++b)
      for (int t = Lo.start[b]; t < Lo.start[b + 1]; ++t) { W[b] += wc[t]; Sy[b] += wc[t] * yc[t]; Syy[b] += wc[t] * yc[t] * yc[t]; }
    if (!in.sparse) {
      Xc.resize(static_cast<size_t>(n) * p);
      for (int j = 0; j < p; ++j) {
        const double* xj = in.x + static_cast<size_t>(j) * n;
        double* dst = Xc.data() + static_cast<size_t>(j) * n;
        const double m = mfull[j];
        for (int t = 0; t < n; ++t) dst[t] = xj[Lo.order[t]] - m;
        for (int b = 0; b < K; ++b) {
          const int t0 = Lo.start[b], nb = Lo.start[b + 1] - t0;
          if (nb == 0) continue;
          double a1 = 0.0, a2 = 0.0, a3 = 0.0, lo = dst[t0], hi = dst[t0];
          for (int t = t0; t < t0 + nb; ++t) {
            const double v = dst[t], wv = wc[t] * v;
            a1 += wv; a2 += wv * yc[t]; a3 += wv * v;
            lo = std::min(lo, v); hi = std::max(hi, v);
          }
          const size_t o = static_cast<size_t>(b) * p + j;
          sx[o] = a1; sxy[o] = a2; sxx[o] = a3; mn[o] = lo; mx[o] = hi;
        }
      }
    } else {
      std::vector<int> cnt(K);
      for (int j = 0; j < p; ++j) {
        std::fill(cnt.begin(), cnt.end(), 0);
        for (int e = in.xp[j]; e < in.xp[j + 1]; ++e) {
          const double v = in.xx[e];
          if (v == 0.0) continue;
          const int t = Lo.pos[in.xi[e]];
          const int b = block_of(t);
          const size_t o = static_cast<size_t>(b) * p + j;
          const double wv = wc[t] * v;
          sx[o] += wv; sxy[o] += wv * yc[t]; sxx[o] += wv * v;
          if (cnt[b] == 0) { mn[o] = v; mx[o] = v; } else { mn[o] = std::min(mn[o], v); mx[o] = std::max(mx[o], v); }
          cnt[b]++;
        }
        for (int b = 0; b < K; ++b) {
          const size_t o = static_cast<size_t>(b) * p + j;
          if (cnt[b] < Lo.start[b + 1] - Lo.start[b]) { mn[o] = std::min(mn[o], 0.0); mx[o] = std::max(mx[o], 0.0); }
        }
      }
    }
  }
  int block_of(int t) const { return static_cast<int>(std::upper_bound(Lo.start.begin(), Lo.start.end(), t) - Lo.start.begin()) - 1; }
  void compute(const std::vector<int>& ks_all) {
    std::vector<int> ks;
    for (int k : ks_all) if (B[k].empty()) ks.push_back(k);
    if (ks.empty()) return;
    for (int k : ks) B[k].assign(static_cast<size_t>(K) * p, 0.0);
    if (sh) {                                      // two folds: block 0 here, block 1 = full minus block 0
      const int m = static_cast<int>(ks.size());
      tmp.resize(static_cast<size_t>(m) * n0);
      for (int c = 0; c < m; ++c) {
        double* tc = tmp.data() + static_cast<size_t>(c) * n0;
        if (xa) { const double* xk = xa->data() + static_cast<size_t>(ks[c]) * n0; for (int t = 0; t < n0; ++t) tc[t] = wc[t] * xk[t]; }
        else { const double* xk = X0 + static_cast<size_t>(ks[c]) * n; const double mk = mfull[ks[c]];
               for (int t = 0; t < n0; ++t) tc[t] = wc[t] * (xk[ord0[t]] - mk); }
      }
      if (xa) {
        // rows j of columns computed earlier come from symmetry (B[k][j] = B[j][k] in block 0)
        std::vector<char> isnew(p, 0);
        for (int k : ks) isnew[k] = 1;
        std::vector<int> rows;
        rows.reserve(p);
        for (int j = 0; j < p; ++j) {
          if (!isnew[j] && !B[j].empty()) { for (int k : ks) B[k][j] = B[j][k]; continue; }
          rows.push_back(j);
        }
        const int nr = static_cast<int>(rows.size());
        double t4[4];
        const int c4 = m - m % 4;
        if (c4 > 0)
          for (int j : rows) {
            const double* xj = xa->data() + static_cast<size_t>(j) * n0;
            for (int c = 0; c < c4; c += 4) {
              penk::dot4(xj, tmp.data() + static_cast<size_t>(c) * n0, tmp.data() + static_cast<size_t>(c + 1) * n0,
                         tmp.data() + static_cast<size_t>(c + 2) * n0, tmp.data() + static_cast<size_t>(c + 3) * n0, n0, t4);
              for (int q = 0; q < 4; ++q) B[ks[c + q]][j] = t4[q];
            }
          }
        for (int c = c4; c < m; ++c) {                 // the remaining columns: four rows of the cross-products at a time
          const double* tc = tmp.data() + static_cast<size_t>(c) * n0;
          int a = 0;
          for (; a + 4 <= nr; a += 4) {
            penk::dot4(tc, xa->data() + static_cast<size_t>(rows[a]) * n0, xa->data() + static_cast<size_t>(rows[a + 1]) * n0,
                       xa->data() + static_cast<size_t>(rows[a + 2]) * n0, xa->data() + static_cast<size_t>(rows[a + 3]) * n0, n0, t4);
            for (int q = 0; q < 4; ++q) B[ks[c]][rows[a + q]] = t4[q];
          }
          for (; a < nr; ++a) B[ks[c]][rows[a]] = penk::dot(xa->data() + static_cast<size_t>(rows[a]) * n0, tc, n0);
        }
      } else {
        std::vector<double> xg(n0);
        for (int j = 0; j < p; ++j) {
          const double* xj = X0 + static_cast<size_t>(j) * n; const double mj = mfull[j];
          for (int t = 0; t < n0; ++t) xg[t] = xj[ord0[t]] - mj;
          for (int c = 0; c < m; ++c) B[ks[c]][j] = penk::dot(xg.data(), tmp.data() + static_cast<size_t>(c) * n0, n0);
        }
      }
      for (int k : ks) { const double* g = sh->col(k); double* bk = B[k].data(); for (int j = 0; j < p; ++j) bk[p + j] = g[j] - bk[j]; }
      return;
    }
    if (!in.sparse) {
      double t4[4];
      for (int b = 0; b < K; ++b) {
        const int t0 = Lo.start[b], nb = Lo.start[b + 1] - t0;
        if (nb == 0) continue;
        const int m = static_cast<int>(ks.size());
        tmp.resize(static_cast<size_t>(m) * nb);
        for (int c = 0; c < m; ++c) {
          const double* xk = Xc.data() + static_cast<size_t>(ks[c]) * n + t0;
          double* tc = tmp.data() + static_cast<size_t>(c) * nb;
          for (int t = 0; t < nb; ++t) tc[t] = wc[t0 + t] * xk[t];
        }
        for (int j = 0; j < p; ++j) {
          const double* xj = Xc.data() + static_cast<size_t>(j) * n + t0;
          int c = 0;
          for (; c + 4 <= m; c += 4) {
            penk::dot4(xj, tmp.data() + static_cast<size_t>(c) * nb, tmp.data() + static_cast<size_t>(c + 1) * nb,
                       tmp.data() + static_cast<size_t>(c + 2) * nb, tmp.data() + static_cast<size_t>(c + 3) * nb, nb, t4);
            for (int q = 0; q < 4; ++q) B[ks[c + q]][static_cast<size_t>(b) * p + j] = t4[q];
          }
          for (; c < m; ++c) B[ks[c]][static_cast<size_t>(b) * p + j] = penk::dot(xj, tmp.data() + static_cast<size_t>(c) * nb, nb);
        }
      }
    } else {
      tmp.assign(n, 0.0);
      for (int k : ks) {
        for (int e = in.xp[k]; e < in.xp[k + 1]; ++e) tmp[in.xi[e]] = w[in.xi[e]] * in.xx[e];
        double* Bk = B[k].data();
        for (int j = 0; j < p; ++j)
          for (int e = in.xp[j]; e < in.xp[j + 1]; ++e) {
            const int i = in.xi[e];
            const double tv = tmp[i];
            if (tv == 0.0) continue;
            Bk[static_cast<size_t>(block_of(Lo.pos[i])) * p + j] += in.xx[e] * tv;
          }
        for (int e = in.xp[k]; e < in.xp[k + 1]; ++e) tmp[in.xi[e]] = 0.0;
      }
    }
  }
  double total(const std::vector<double>& v, int j) const { double s = 0.0; for (int b = 0; b < K; ++b) s += v[static_cast<size_t>(b) * p + j]; return s; }
  double bsum(int k, int j) const { double s = 0.0; for (int b = 0; b < K; ++b) s += B[k][static_cast<size_t>(b) * p + j]; return s; }
};

// Fold-block sums of the two-fold partitions of one search (the refinement rounds of O'Connell's procedure
// evaluate the same partitions at new penalties): kept between calls, with the cross-product columns already
// computed, so a later round reads no data unless a coefficient enters that no earlier round needed.
struct BlockCache {
  TwoFoldShared shared;
  bool ready = false;
  std::vector<std::unique_ptr<BlockCV>> parts;
  bool keep_parts = true;                     // false: only the full-data sums are shared (partitions seen once)
};
inline uint64_t fold_key(const int* f, int n) {
  uint64_t h = 1469598103934665603ULL;
  for (int i = 0; i < n; ++i) { h ^= static_cast<uint64_t>(f[i]); h *= 1099511628211ULL; }
  return h;
}

// ------------------------------------------------------------------------------------------------
// Exact status knots of the squared-error lasso. With the signs of the free coefficients fixed, the
// solution is affine in the penalty: G_AA b_A = Z_A'u - lam pf_A s_A, so along a stretch of the path
// b_A(lam) = b_A(lam0) + (lam - lam0) d_A with G_AA d_A = -pf_A s_A, and every gradient moves
// linearly, g_j(lam) = g_j(lam0) - (lam - lam0) z_j'Z_A d_A. The next knot is the largest penalty
// below lam0 at which a free penalized coefficient reaches zero or a gradient of a coefficient at
// zero reaches the bound; the free set then changes by one predictor and the Cholesky factor of
// G_AA is updated (Efron, Hastie, Johnstone and Tibshirani 2004; Osborne, Presnell and Turlach 2000).
// ------------------------------------------------------------------------------------------------
struct Knot { int var; double lam; int above, below; };

// The path state: free set A (with signs), the Cholesky factor of G_AA, coefficients and gradients
// at the penalty lam (standardized). Dense squared error, lasso, no limits.
struct LassoPath {
  const pen::Prob& P;
  const pen::Settings& S;
  int n, p;
  std::vector<double> b, g, c, v, d, gcol, q;
  std::vector<int> A;
  std::vector<char> fr;
  std::vector<double> sg;
  CholUp L;
  double lam = 0.0;
  // Gram mode (at least as many rows as predictors): the cross-products Z'z_k of every predictor that
  // has been free are kept, so that a step costs p times the free set instead of a pass over the data
  bool gram = false;
  std::vector<std::vector<double>> gc;
  std::vector<const double*> zp;
  LassoPath(const pen::Prob& P_, const pen::Settings& S_) : P(P_), S(S_), n(P_.n), p(P_.p), b(P_.p, 0.0), g(P_.p, 0.0), c(P_.p, 0.0), v(P_.n), q(P_.p, 0.0), fr(P_.p, 0), sg(P_.p, 0.0) {
    for (int j = 0; j < p; ++j) if (P.use[j]) q[j] = penk::dot(Zc(j), P.y.data(), n);
  }
  const double* Zc(int j) const { return P.Z.data() + static_cast<size_t>(j) * n; }
  void use_gram() {
    gram = true;
    gc.assign(p, std::vector<double>());
    zp.resize(p);
    for (int j = 0; j < p; ++j) zp[j] = Zc(j);
  }
  const double* gcol_of(int k) {
    if (gc[k].empty()) {
      gc[k].resize(p);
      const double* zk = Zc(k);
      penk::cross(zp.data(), p, &zk, 1, n, gc[k].data(), p);
    }
    return gc[k].data();
  }
  double cross_of(int j, int k) { return gram ? gcol_of(k)[j] : penk::dot(Zc(j), Zc(k), n); }
  // out = sum_t w_t (Z'z_{A_t}) over the free set
  void gram_times(const double* w, double* out) {
    std::fill(out, out + p, 0.0);
    const int m = static_cast<int>(A.size());
    int t = 0;
    for (; t + 4 <= m; t += 4) penk::axpy4(out, w + t, gcol_of(A[t]), gcol_of(A[t + 1]), gcol_of(A[t + 2]), gcol_of(A[t + 3]), p);
    for (; t < m; ++t) penk::axpy(out, w[t], gcol_of(A[t]), p);
  }
  // free set and signs from coefficients b0 at lam0, with a fresh factor
  bool start(const std::vector<double>& b0, double lam0) {
    A.clear(); std::fill(fr.begin(), fr.end(), 0); std::fill(sg.begin(), sg.end(), 0.0);
    for (int j = 0; j < p; ++j) {
      if (!P.use[j]) continue;
      if (b0[j] != 0.0 || S.pf[j] == 0.0) { A.push_back(j); fr[j] = 1; sg[j] = S.pf[j] == 0.0 ? 0.0 : (b0[j] > 0 ? 1.0 : -1.0); }
    }
    L = CholUp();
    L.reserve(std::max(8, static_cast<int>(A.size()) + 8));
    for (size_t t = 0; t < A.size(); ++t) {
      gcol.resize(t);
      for (size_t k = 0; k < t; ++k) gcol[k] = cross_of(A[k], A[t]);
      if (!L.add(gcol.data(), P.xv[A[t]])) return false;
    }
    lam = lam0;
    return polish();
  }
  // the exact solution for the current free set and signs at lam (b_A from G_AA b_A = Z_A'u -
  // lam pf_A s_A), with every gradient; false if a sign or an optimality condition fails
  bool polish() {
    const int m = static_cast<int>(A.size());
    d.resize(m);
    for (int t = 0; t < m; ++t) d[t] = q[A[t]] - lam * S.pf[A[t]] * sg[A[t]];
    L.solve(d.data());
    std::fill(b.begin(), b.end(), 0.0);
    for (int t = 0; t < m; ++t) {
      const int j = A[t];
      if (S.pf[j] > 0.0 && d[t] * sg[j] <= 0.0) return false;
      b[j] = d[t];
    }
    if (gram) {
      gram_times(d.data(), g.data());
      for (int j = 0; j < p; ++j) g[j] = q[j] - g[j];
    } else {
      std::copy(P.y.begin(), P.y.end(), v.begin());
      for (int t = 0; t < m; ++t) penk::axpy(v.data(), -d[t], Zc(A[t]), n);
    }
    for (int j = 0; j < p; ++j) {
      if (!P.use[j]) continue;
      if (!gram) g[j] = penk::dot(Zc(j), v.data(), n);
      if (!fr[j] && std::fabs(g[j]) > lam * S.pf[j] * (1.0 + 1e-9) + 1e-14) return false;
    }
    return true;
  }
  // follows the path down to lam1, adding the knots crossed (penalties on the original scale)
  bool follow(double lam1, double ysc, std::vector<Knot>& knots) {
    int last = -1;
    double lastlam = -1.0;
    const int cap = 20 * p + 100;
    for (int step = 0; step < cap; ++step) {
      const int m = static_cast<int>(A.size());
      d.assign(m, 0.0);
      for (int t = 0; t < m; ++t) d[t] = -S.pf[A[t]] * sg[A[t]];
      L.solve(d.data());
      if (gram) gram_times(d.data(), c.data());
      else {
        std::fill(v.begin(), v.end(), 0.0);
        for (int t = 0; t < m; ++t) penk::axpy(v.data(), d[t], Zc(A[t]), n);
      }
      double best = lam1;
      int who = -1, esign = 0;
      const double guard = lam * (1.0 - 1e-13);
      auto ok = [&](int j, double le) { return le < guard && le > best && !(j == last && le > lastlam * (1.0 - 1e-9)); };
      for (int t = 0; t < m; ++t) {
        const int j = A[t];
        if (S.pf[j] == 0.0 || d[t] == 0.0) continue;
        const double le = lam - b[j] / d[t];
        if (ok(j, le)) { best = le; who = j; esign = 0; }
      }
      for (int j = 0; j < p; ++j) {
        if (!P.use[j] || fr[j]) continue;
        const double a = gram ? c[j] : penk::dot(Zc(j), v.data(), n);
        c[j] = a;
        const double num = g[j] + lam * a;
        for (int sgn = -1; sgn <= 1; sgn += 2) {
          const double den = a + sgn * S.pf[j];
          if (den == 0.0) continue;
          const double le = num / den;
          if (ok(j, le)) { best = le; who = j; esign = sgn; }
        }
      }
      const double dl = best - lam;
      for (int t = 0; t < m; ++t) b[A[t]] += dl * d[t];
      for (int j = 0; j < p; ++j) if (P.use[j] && !fr[j]) g[j] -= dl * c[j];
      for (int t = 0; t < m; ++t) g[A[t]] = best * S.pf[A[t]] * sg[A[t]];
      lam = best;
      if (who < 0) return true;
      if (esign == 0) {
        const int t = static_cast<int>(std::find(A.begin(), A.end(), who) - A.begin());
        knots.push_back({who, lam * ysc, 1, 0});
        b[who] = 0.0; fr[who] = 0; sg[who] = 0.0;
        L.remove(t);
        A.erase(A.begin() + t);
      } else {
        knots.push_back({who, lam * ysc, 0, 1});
        gcol.resize(m);
        for (int t = 0; t < m; ++t) gcol[t] = cross_of(A[t], who);
        if (!L.add(gcol.data(), P.xv[who])) return false;
        A.push_back(who); fr[who] = 1; sg[who] = esign; b[who] = 0.0;
        g[who] = lam * S.pf[who] * esign;
      }
      if (who == last && lam > lastlam * (1.0 - 1e-12)) return false;   // a tie that keeps repeating
      last = who; lastlam = lam;
    }
    return false;
  }
};

// Result of a run over R partitions on a grid of L penalties and NS slope points.
struct CVResult {
  std::vector<double> cur;                  // R x L, row-major by partition
  std::vector<double> fcur, fw;             // per fold: R x Kmax x L losses (summed) and R x Kmax weights
  int Kmax = 0;
  std::vector<double> slo, sval;            // R x NS: exact right slopes and losses at the slope points
  std::vector<int> short_paths, maxit_hits;
  Path full;
  int L = 0;                                // grid length used
};

inline void check_interrupt_fn(void*) { R_CheckUserInterrupt(); }
inline bool interrupted() { return R_ToplevelExec(check_interrupt_fn, nullptr) == FALSE; }

// Repeated cross-validation. Each partition is one task, and the full-data path one more, started
// first; tasks run in nthreads threads (the main thread also works and checks for an interrupt).
// full_mode: 0 no full-data path, 1 on the grid, 2 the default sequence with early stopping (the
// grid is then the default sequence, and fold paths stop where the full-data path stopped).
inline void cv_run(const penr::XIn& in, const double* y, const double* w, const double* off, const Settings& S,
                   const std::vector<int>& fold, int R, const std::vector<double>& ulam, int nthreads, int full_mode,
                   int nlam, double ratio, CVResult& res, const std::vector<double>& spts = std::vector<double>(),
                   BlockCache* cache = nullptr) {
  if (S.family == GAUSS) off = nullptr;     // squared error: offsets are taken out of y in R
  const int n = in.n, p = in.p, L = static_cast<int>(ulam.size());
  const int NS = static_cast<int>(spts.size());
  if (NS > 0 && full_mode == 2) throw std::runtime_error("slope points need a supplied grid");
  const VLoss VL(S);
  // the penalties each fold path follows: grid and slope points, decreasing; kind 0 marks a grid
  // point (index into the grid), kind 1 a slope point (index into spts)
  std::vector<double> mlam;
  std::vector<int> mkind, midx;
  {
    std::vector<int> so(NS);
    for (int q = 0; q < NS; ++q) so[q] = q;
    std::sort(so.begin(), so.end(), [&](int a, int b) { return spts[a] > spts[b]; });
    int g = 0, q = 0;
    while (g < L || q < NS) {
      if (q >= NS || (g < L && ulam[g] >= spts[so[q]])) { mlam.push_back(ulam[g]); mkind.push_back(0); midx.push_back(g); ++g; }
      else { mlam.push_back(spts[so[q]]); mkind.push_back(1); midx.push_back(so[q]); ++q; }
    }
  }
  const int ML = static_cast<int>(mlam.size());
  std::vector<int> grid_reached(ML + 1, 0);
  for (int m = 0; m < ML; ++m) grid_reached[m + 1] = grid_reached[m] + (mkind[m] == 0);
  double wtot = 0.0;
  for (int i = 0; i < n; ++i) wtot += w[i];
  res.cur.assign(static_cast<size_t>(R) * L, 0.0);
  res.slo.assign(static_cast<size_t>(R) * NS, 0.0);
  res.sval.assign(static_cast<size_t>(R) * NS, 0.0);
  res.short_paths.assign(R, 0);
  res.maxit_hits.assign(R, 0);
  std::vector<std::vector<int>> fold_nfit(R);
  std::vector<int> slope_fail(R, 0);
  std::vector<char> stopped(R, 0);         // partitions whose fold paths stopped past the minimum (task_data_stop)
  const bool stop_ok = S.cv_stop > 0 && NS == 0 && !S.polish &&
                       (S.family == GAUSS || S.family == BINOM || S.family == POIS || S.family == GLM);
  std::atomic<int> Lstop(full_mode == 2 ? std::numeric_limits<int>::max() : L);
  std::atomic<int> next(0);
  std::atomic<bool> abort(false);
  std::mutex err_mutex;
  std::string err;

  int Kmax = 0;
  for (int v : fold) Kmax = std::max(Kmax, v);
  res.Kmax = Kmax;
  res.fcur.assign(static_cast<size_t>(R) * Kmax * L, 0.0);
  res.fw.assign(static_cast<size_t>(R) * Kmax, 0.0);
  // with two folds each training set is one block: nothing to share
  const bool block = S.family == GAUSS && S.covariance && S.penalty == ENET && Kmax >= 3 &&
                     static_cast<double>(Kmax) * p * p <= 1e7;
  // two folds on dense data, squared error, paths by coordinate descent (the exact homotopy, taken when slope
  // points cover much of the grid, needs the data): fold-block sums with the second fold's from the full data
  const bool homotopy_call = L > 1 && 2 * NS >= ML;
  const bool block2 = !block && !in.sparse && S.family == GAUSS && S.covariance && S.penalty == ENET && Kmax == 2 && !S.polish &&
                      !homotopy_call && static_cast<double>(p) * p <= 1e7;
  std::vector<double> mfull(p, 0.0);
  double yfull = 0.0;
  if ((block || block2) && !in.sparse) {
    for (int j = 0; j < p; ++j) mfull[j] = penk::dot(w, in.x + static_cast<size_t>(j) * n, n) / wtot;
    yfull = penk::dot(w, y, n) / wtot;
  }
  TwoFoldShared local_sh;
  TwoFoldShared* sh = nullptr;
  const bool keep = block2 && cache && cache->keep_parts && static_cast<double>(p) * R <= 2.5e5;   // partitions kept for the next round
  if (block2) {
    if (cache && cache->ready && cache->shared.matches(in, y, w)) sh = &cache->shared;
    else if (cache) { cache->parts.clear(); cache->shared.init(in, y, w, mfull, yfull); cache->ready = true; sh = &cache->shared; }
    else { local_sh.init(in, y, w, mfull, yfull); sh = &local_sh; }
    if (keep && cache->parts.size() < static_cast<size_t>(R)) cache->parts.resize(R);
  }
  // validation loss of a fold; for the canonical binomial and Poisson models the exponentials and
  // logarithms are computed over the fold at once, in scratch vectors that the calling task owns (no
  // thread_local: MinGW-w64 frees thread_local storage before running its destructors, which crashes
  // at the exit of each worker thread on Windows)
  auto loss = [&](const double* yv, const double* wv, const double* eta, int nv, std::vector<double>& ta,
                  std::vector<double>& tb) {
    double sl = 0.0;
    if (S.family == BINOM || S.family == POIS) {
      ta.resize(nv); tb.resize(nv);
      if (S.family == BINOM) {
        for (int t = 0; t < nv; ++t) ta[t] = -std::fabs(eta[t]);
        penk::vexp(ta.data(), ta.data(), nv);
        penk::vlog1p(ta.data(), tb.data(), nv);
        for (int t = 0; t < nv; ++t) {
          const double y = yv[t], e = eta[t];
          double ent = 0.0;
          if (y > 0 && y < 1) ent = y * std::log(y) + (1 - y) * std::log(1 - y);
          sl += wv[t] * 2.0 * (std::max(e, 0.0) + tb[t] - y * e + ent);
        }
      } else {
        for (int t = 0; t < nv; ++t) ta[t] = std::min(eta[t], 700.0);
        penk::vexp(ta.data(), ta.data(), nv);
        for (int t = 0; t < nv; ++t) { const double y = yv[t]; sl += wv[t] * 2.0 * ((y > 0 ? y * std::log(y) : 0.0) - y * eta[t] - y + ta[t]); }
      }
      return sl;
    }
    for (int t = 0; t < nv; ++t) sl += wv[t] * VL.unit(yv[t], eta[t]);
    return sl;
  };
  auto loss_slope = [&](const double* yv, const double* wv, const double* eta, const double* deta, int nv) {
    double d = 0.0;
    for (int t = 0; t < nv; ++t) d += wv[t] * VL.d1(yv[t], eta[t]) * deta[t];
    return d;
  };

  // squared error from fold-block sums
  auto task_block = [&](int r, const Layout& Lo, double* cr, double* sr, double* sv, std::vector<int>& nfits, std::vector<double>& xa) {
    std::unique_ptr<BlockCV> own;
    BlockCV* bcp = nullptr;
    uint64_t key = 0;
    if (block2) {
      key = fold_key(fold.data() + static_cast<size_t>(r) * n, n);
      if (keep && cache->parts[r] && cache->parts[r]->key == key) bcp = cache->parts[r].get();
      else { own.reset(new BlockCV(in, Lo, y, w, *sh, xa)); own->key = key; bcp = own.get(); }
    } else {
      own.reset(new BlockCV(in, Lo, y, w, mfull, yfull)); bcp = own.get();
    }
    BlockCV& BC = *bcp;
    const int K = Lo.K;
    const double dy = in.sparse ? 0.0 : yfull;
    std::vector<double> beta;
    for (int h = 0; h < K; ++h) {
      if (Lo.start[h + 1] == Lo.start[h]) continue;
      const size_t oh = static_cast<size_t>(h) * p;
      const double Wt = std::accumulate(BC.W.begin(), BC.W.end(), 0.0) - BC.W[h];
      if (!(Wt > 0)) throw std::runtime_error("a training set has zero total weight");
      const double Syt = std::accumulate(BC.Sy.begin(), BC.Sy.end(), 0.0) - BC.Sy[h];
      const double Syyt = std::accumulate(BC.Syy.begin(), BC.Syy.end(), 0.0) - BC.Syy[h];
      Prob P;
      P.n = n - (Lo.start[h + 1] - Lo.start[h]); P.p = p;
      P.use.assign(p, 1); P.c.assign(p, 0.0); P.s.assign(p, 1.0); P.xv.assign(p, 0.0); P.znorm.assign(p, 0.0);
      std::vector<double> mt(p), ct(p), g0(p, 0.0);
      const double my = Syt / Wt;
      const double cy = S.intercept ? my : -dy;
      const double ys2 = Syyt / Wt - 2.0 * cy * my + cy * cy;
      if (!(ys2 > 0)) throw std::runtime_error("the response is constant in a training set");
      P.ys = std::sqrt(ys2);
      P.ym = cy + dy;
      P.yv = 1.0;
      int nusable = 0;
      for (int j = 0; j < p; ++j) {
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (int b = 0; b < K; ++b) {
          if (b == h || Lo.start[b + 1] == Lo.start[b]) continue;
          lo = std::min(lo, BC.mn[static_cast<size_t>(b) * p + j]);
          hi = std::max(hi, BC.mx[static_cast<size_t>(b) * p + j]);
        }
        const double m = (BC.total(BC.sx, j) - BC.sx[oh + j]) / Wt;
        const double exx = (BC.total(BC.sxx, j) - BC.sxx[oh + j]) / Wt;
        const double var = exx - m * m;
        mt[j] = m;
        const double dj = in.sparse ? 0.0 : mfull[j];
        ct[j] = S.intercept ? m : -dj;
        if (S.excl[j] || !(hi > lo) || !(var > 0)) { P.use[j] = 0; continue; }
        ++nusable;
        const double sd = S.standardize ? std::sqrt(var) : 1.0;
        P.s[j] = sd;
        P.c[j] = ct[j] + dj;
        P.xv[j] = (exx - 2.0 * ct[j] * m + ct[j] * ct[j]) / (sd * sd);
        const double exy = (BC.total(BC.sxy, j) - BC.sxy[oh + j]) / Wt;
        g0[j] = (exy - ct[j] * my - cy * m + ct[j] * cy) / (sd * P.ys);
      }
      if (nusable == 0) throw std::runtime_error("no predictor varies in a training set");
      P.nusable = nusable;
      auto cross = [&](int j, int k) {
        if (j == k) return P.xv[j];
        const double sjk = (BC.bsum(k, j) - BC.B[k][oh + j]) / Wt;
        return (sjk - ct[j] * mt[k] - ct[k] * mt[j] + ct[j] * ct[k]) / (P.s[j] * P.s[k]);
      };
      auto fill = [&](const std::vector<int>& ks, const std::vector<double*>& outs, auto) {
        BC.compute(ks);
        for (size_t q = 0; q < ks.size(); ++q) {
          const int k = ks[q];
          double* o = outs[q];
          for (int j = 0; j < p; ++j) o[j] = P.use[j] ? cross(j, k) : 0.0;
        }
      };
      auto gram = [&](const std::vector<int>& F, bool, double* H) {
        BC.compute(F);
        const int nf = static_cast<int>(F.size());
        for (int a = 0; a < nf; ++a) for (int c = 0; c < nf; ++c) H[static_cast<size_t>(c) * nf + a] = cross(F[a], F[c]);
      };
      std::vector<int> nz;
      std::vector<double> db, dbeta;
      auto cb = [&](int m, const std::vector<double>& b, double b0) {
        double a0;
        beta.resize(p);
        to_original(P, S, b.data(), b0, P.ym, P.ys, beta.data(), a0);
        double alpha = a0 - dy;
        nz.clear();
        for (int j = 0; j < p; ++j) if (beta[j] != 0.0) { nz.push_back(j); if (!in.sparse) alpha += beta[j] * mfull[j]; }
        BC.compute(nz);
        double lin = 0.0, crs = 0.0, quad = 0.0;
        for (int j : nz) { lin += beta[j] * BC.sxy[oh + j]; crs += beta[j] * BC.sx[oh + j]; }
        for (int k : nz) {
          const double* Bk = BC.B[k].data() + oh;
          double s2 = 0.0;
          for (int j : nz) s2 += beta[j] * Bk[j];
          quad += beta[k] * s2;
        }
        const double sl = BC.Syy[h] - 2.0 * alpha * BC.Sy[h] - 2.0 * lin + alpha * alpha * BC.W[h] + 2.0 * alpha * crs + quad;
        if (mkind[m] == 0) {
          cr[midx[m]] += sl;
          res.fcur[(static_cast<size_t>(r) * Kmax + h) * L + midx[m]] = sl;
          return full_mode != 2 || midx[m] + 1 < Lstop.load(std::memory_order_relaxed);
        }
        // slope point: d loss / d lambda from the block sums
        double db0 = 0.0, da0;
        if (!path_deriv(S, b, mlam[m] / P.ys, false, gram, db, db0)) { slope_fail[r] = 1; return true; }
        deriv_original(P, S, db, 0.0, dbeta, da0);
        double dal = da0;
        if (!in.sparse) for (int j = 0; j < p; ++j) if (dbeta[j] != 0.0) dal += dbeta[j] * mfull[j];
        double res0 = BC.Sy[h] - alpha * BC.W[h];
        for (int j : nz) res0 -= beta[j] * BC.sx[oh + j];
        double d = dal * res0;
        for (int k = 0; k < p; ++k) {
          if (dbeta[k] == 0.0) continue;
          const double* Bk = BC.B[k].data() + oh;
          double rk = BC.sxy[oh + k] - alpha * BC.sx[oh + k];
          for (int j : nz) rk -= beta[j] * Bk[j];
          d += dbeta[k] * rk;
        }
        sv[midx[m]] += sl;
        sr[midx[m]] += -2.0 * d;
        return true;
      };
      res.fw[static_cast<size_t>(r) * Kmax + h] = BC.W[h];
      Path out;
      // a start near the solutions (the full-data fit), on this training set's scale
      Start st;
      const bool warm = S.warm.size() == static_cast<size_t>(p) + 1;
      if (warm) {
        st.b.assign(p, 0.0);
        for (int j = 0; j < p; ++j) if (P.use[j] && S.warm[j + 1] != 0.0) st.b[j] = S.warm[j + 1] * P.s[j] / P.ys;
        st.b0.assign(1, 0.0);
        st.lam = mlam[0] / P.ys;
      }
      gauss_cov(P, S, mlam, ML, 1.0, warm ? &st : nullptr, false, out, cb, g0, fill);
      if (out.err != 0) res.maxit_hits[r]++;
      nfits.push_back(out.nfit);
    }
    if (block2) {
      BC.release();
      if (keep && own) {
        size_t ncol = 0; for (auto& b : BC.B) ncol += !b.empty();
        if (ncol <= 64) cache->parts[r] = std::move(own);
      }
    }
  };

  // data-based partition: training rows as segments of the rows ordered by fold (dense) or through
  // a row map (sparse); validation rows read in place
  // per-thread buffers reused across partitions: the reordered data and the training problem are
  // overwritten in place, so no partition pays for allocating, zero-filling and faulting in n x p doubles
  struct Scratch { std::vector<double> Xr, yr, wr, orr, xa; Prob P; };
  auto task_data = [&](int r, const Layout& Lo, double* cr, double* sr, double* sv, std::vector<int>& nfits, Scratch& sc) {
    std::vector<double>& Xr = sc.Xr; std::vector<double>& yr = sc.yr; std::vector<double>& wr = sc.wr; std::vector<double>& orr = sc.orr;
    yr.resize(n); wr.resize(n); orr.resize(off ? n : 0);
    for (int t = 0; t < n; ++t) { yr[t] = y[Lo.order[t]]; wr[t] = w[Lo.order[t]]; if (off) orr[t] = off[Lo.order[t]]; }
    if (!in.sparse) {
      Xr.resize(static_cast<size_t>(n) * p);
      for (int j = 0; j < p; ++j) {
        const double* xj = in.x + static_cast<size_t>(j) * n;
        double* dst = Xr.data() + static_cast<size_t>(j) * n;
        for (int t = 0; t < n; ++t) dst[t] = xj[Lo.order[t]];
      }
    }
    std::vector<double> beta(p), prev, eta, db, dbeta, deta, ytr, wtr, otr, vx, pb, pwk, pbeta(p), peta, dsb, dsd, lta, ltb;
    double pb0 = 0.0, dsb0 = 0.0, dsd0 = 0.0, dslam = 0.0;
    bool exact_in = false, have_d = false, pre_d = false;
    std::vector<double> cur_d;
    double cur_d0 = 0.0;
    std::vector<int> rowmap(n), vp(p + 1), vi;
    for (int k = 0; k < Lo.K; ++k) {
      const int v0 = Lo.start[k], nv = Lo.start[k + 1] - v0;
      if (nv == 0) continue;
      Prob Psp;
      Prob& P = in.sparse ? Psp : sc.P;
      if (!in.sparse) {
        std::vector<Seg> seg;
        if (v0 > 0) seg.push_back({0, v0});
        if (v0 + nv < n) seg.push_back({v0 + nv, n - v0 - nv});
        prepare_dense(Xr.data(), n, p, seg, yr.data(), 1, wr.data(), off ? orr.data() : nullptr, 1, S, P);
      } else {
        for (int i = 0; i < n; ++i) { const int t = Lo.pos[i]; rowmap[i] = t < v0 ? t : (t >= v0 + nv ? t - nv : -1); }
        ytr.assign(yr.begin(), yr.begin() + v0); ytr.insert(ytr.end(), yr.begin() + v0 + nv, yr.end());
        wtr.assign(wr.begin(), wr.begin() + v0); wtr.insert(wtr.end(), wr.begin() + v0 + nv, wr.end());
        if (off) { otr.assign(orr.begin(), orr.begin() + v0); otr.insert(otr.end(), orr.begin() + v0 + nv, orr.end()); }
        prepare_sparse(in.xp.begin(), in.xi.begin(), in.xx.begin(), p, rowmap, n - nv, ytr.data(), 1, wtr.data(),
                       off ? otr.data() : nullptr, 1, S, P);
        vi.clear(); vx.clear(); vp[0] = 0;
        for (int j = 0; j < p; ++j) {
          for (int e = in.xp[j]; e < in.xp[j + 1]; ++e) {
            const int t = Lo.pos[in.xi[e]];
            if (t >= v0 && t < v0 + nv) { vi.push_back(t - v0); vx.push_back(in.xx[e]); }
          }
          vp[j + 1] = static_cast<int>(vi.size());
        }
      }
      eta.assign(nv, 0.0);
      if (off) std::copy(orr.begin() + v0, orr.begin() + v0 + nv, eta.begin());
      prev.assign(p, 0.0);
      double pa0 = 0.0;
      DataGram DG(P, S);
      CovView cview;
      DG.view = &cview;
      const double ysc = S.family == GAUSS ? P.ys : 1.0;
      auto axpy_col = [&](double* dst, double c, int j) {
        if (!in.sparse) penk::axpy(dst, c, Xr.data() + static_cast<size_t>(j) * n + v0, nv);
        else for (int e = vp[j]; e < vp[j + 1]; ++e) dst[vi[e]] += c * vx[e];
      };
      auto cb = [&](int m, const std::vector<double>& b, double b0) {
        double a0;
        to_original(P, S, b.data(), b0, P.ym, ysc, beta.data(), a0);
        for (int j = 0; j < p; ++j) {
          const double d = beta[j] - prev[j];
          if (d == 0.0) continue;
          axpy_col(eta.data(), d, j);
          prev[j] = beta[j];
        }
        const double da = a0 - pa0;
        if (da != 0.0) { for (int t = 0; t < nv; ++t) eta[t] += da; pa0 = a0; }
        const double lv = loss(yr.data() + v0, wr.data() + v0, eta.data(), nv, lta, ltb);
        if (mkind[m] == 0) {
          cr[midx[m]] += lv;
          res.fcur[(static_cast<size_t>(r) * Kmax + k) * L + midx[m]] = lv;
          return full_mode != 2 || midx[m] + 1 < Lstop.load(std::memory_order_relaxed);
        }
        double db0 = 0.0, da0;
        const std::vector<double>* bs = &b;
        double bs0 = b0, lvs = lv;
        const double* etas = eta.data();
        if (pre_d) {
          // the follow loop solved this fit exactly and took its path derivative
          deriv_original(P, S, cur_d, cur_d0, dbeta, da0);
          deta.assign(nv, da0);
          for (int j = 0; j < p; ++j) if (dbeta[j] != 0.0) axpy_col(deta.data(), dbeta[j], j);
          sv[midx[m]] += lv;
          sr[midx[m]] += loss_slope(yr.data() + v0, wr.data() + v0, eta.data(), deta.data(), nv);
          return true;
        }
        if (S.polish && !exact_in) {
          // the fit at this slope point to rounding accuracy: its validation loss from the exact fit
          pb = b; pb0 = b0;
          if (polish_fit(P, S, DG, pb, pb0, mlam[m] / ysc, pwk)) {
            double pa;
            to_original(P, S, pb.data(), pb0, P.ym, ysc, pbeta.data(), pa);
            peta = eta;
            for (int j = 0; j < p; ++j) { const double dd = pbeta[j] - beta[j]; if (dd != 0.0) axpy_col(peta.data(), dd, j); }
            if (pa != a0) for (int t = 0; t < nv; ++t) peta[t] += pa - a0;
            bs = &pb; bs0 = pb0; etas = peta.data();
            lvs = loss(yr.data() + v0, wr.data() + v0, etas, nv, lta, ltb);
          }
        }
        DG.at(*bs, bs0);
        const bool icpt = S.intercept && S.family != GAUSS;
        if (!path_deriv_kept(S, *bs, mlam[m] / ysc, icpt, DG, db, db0)) { slope_fail[r] = 1; have_d = false; return true; }
        // kept for predicting the fit at the next point
        dsb = *bs; dsb0 = bs0; dsd = db; dsd0 = db0; dslam = mlam[m] / ysc; have_d = true;
        deriv_original(P, S, db, db0, dbeta, da0);
        deta.assign(nv, da0);
        for (int j = 0; j < p; ++j) if (dbeta[j] != 0.0) axpy_col(deta.data(), dbeta[j], j);
        sv[midx[m]] += lvs;
        sr[midx[m]] += loss_slope(yr.data() + v0, wr.data() + v0, etas, deta.data(), nv);
        return true;
      };
      { double sw = 0.0; for (int t = v0; t < v0 + nv; ++t) sw += wr[t]; res.fw[static_cast<size_t>(r) * Kmax + k] = sw; }
      Path out;
      exact_in = false; have_d = false;
      Start st;
      const bool warm = S.warm.size() == static_cast<size_t>(p) + 1 && S.family != MULTI && S.family != MGAUSS && S.family != COX;
      if (warm) {
        // a start near the solutions (the full-data fit), on this training set's scale
        st.b.assign(p, 0.0);
        double c0 = S.warm[0];
        for (int j = 0; j < p; ++j) if (P.use[j] && S.warm[j + 1] != 0.0) { st.b[j] = S.warm[j + 1] * P.s[j] / ysc; c0 += S.warm[j + 1] * P.c[j]; }
        st.b0.assign(1, S.family == GAUSS ? 0.0 : c0);
        st.lam = mlam[0] / ysc;
      }
      const bool follow = (S.polish || NS > 0) && !in.sparse && (S.family == BINOM || S.family == POIS || S.family == GLM);
      // the squared-error lasso is followed exactly where that is cheaper than coordinate descent:
      // slope points along much of the grid, and as many training rows as predictors (each step then
      // costs p times the free set, through the kept cross-products)
      bool homotopy = L > 1 && 2 * NS >= ML && !in.sparse && S.family == GAUSS && S.penalty == ENET && S.alpha == 1.0 &&
                      P.n >= P.nusable && static_cast<double>(p) * p <= 1e7;
      if (homotopy) {
        std::vector<double> lo, hi;
        std_limits(P, S, lo, hi, ysc);
        for (int q = 0; q < p && homotopy; ++q) homotopy = std::isinf(lo[q]) && std::isinf(hi[q]);
      }
      if (follow) {
        // Each exact fit is predicted from the exact fits before it (their values and path
        // derivatives: the tangent, or the cubic through the last two on one free set) and solved
        // by Newton's method with active-set corrections; its path derivative is taken at once
        // (conjugate gradients from the derivative extrapolated likewise) for its slope and the
        // next prediction. A fit that this does not settle is solved by coordinate descent and
        // then refined. With polish off, only slope points are solved exactly; grid points are
        // fitted by coordinate descent from the fit before.
        const bool icpt = S.intercept && S.family != GAUSS;
        struct Pt { double lam = 0.0, b0 = 0.0, d0 = 0.0; std::vector<double> b, d; };
        Pt h1, h0;
        int nh = 0;
        std::vector<double> fb, gd;
        double fb0 = 0.0, flam = 0.0;
        bool have = false;
        int nfit = 0;
        auto same_support = [&](const std::vector<double>& u, const std::vector<double>& v) {
          for (int j = 0; j < p; ++j) if ((u[j] != 0.0) != (v[j] != 0.0)) return false;
          return true;
        };
        for (int m = 0; m < ML; ++m) {
          const double lm = mlam[m] / ysc;
          std::vector<double> bt;
          double bt0 = 0.0;
          bool exact = false;
          const bool want = S.polish || mkind[m] == 1;
          if (have && want) {
            bt = fb; bt0 = fb0;
            if (nh >= 1 && h1.lam == flam) {
              const double dl = lm - h1.lam, hh = h1.lam - h0.lam;
              if (nh >= 2 && hh != 0.0 && std::fabs(dl) <= 2.0 * std::fabs(hh) && same_support(h0.b, h1.b)) {
                // cubic Hermite through the last two exact fits, extrapolated
                const double t = (lm - h0.lam) / hh, t2 = t * t, t3 = t2 * t;
                const double a00 = 2 * t3 - 3 * t2 + 1, a10 = t3 - 2 * t2 + t, a01 = -2 * t3 + 3 * t2, a11 = t3 - t2;
                for (int j = 0; j < p; ++j)
                  if (h1.b[j] != 0.0) bt[j] = a00 * h0.b[j] + a10 * hh * h0.d[j] + a01 * h1.b[j] + a11 * hh * h1.d[j];
                bt0 = a00 * h0.b0 + a10 * hh * h0.d0 + a01 * h1.b0 + a11 * hh * h1.d0;
              } else {
                for (int j = 0; j < p; ++j) if (bt[j] != 0.0) bt[j] += dl * h1.d[j];
                bt0 += dl * h1.d0;
              }
            } else if (nh >= 1) {
              // the last fit was not exact: its value, the tangent of the last exact one
              const double dl = lm - flam;
              for (int j = 0; j < p; ++j) if (bt[j] != 0.0) bt[j] += dl * h1.d[j];
              bt0 += dl * h1.d0;
            }
            exact = polish_fit(P, S, DG, bt, bt0, lm, pwk);
          }
          if (!exact) {
            Path one;
            Start s1;
            if (have) { s1.b = fb; s1.b0.assign(1, fb0); s1.lam = flam; }
            auto take = [&](int, const std::vector<double>& b, double b0) { bt = b; bt0 = b0; return true; };
            const std::vector<double> ul(1, mlam[m]);
            penr::run_path(P, S, ul, 1, 1.0, have ? &s1 : (warm ? &st : nullptr), false, one, take, &cview);
            if (one.nfit < 1) { out.err = one.err; break; }
            if (one.err != 0) out.err = one.err;
            if (want) exact = polish_fit(P, S, DG, bt, bt0, lm, pwk);
          }
          exact_in = exact;
          pre_d = false;
          if (exact) {
            // the derivative here, from the extrapolated one
            const std::vector<double>* gp = nullptr;
            double g0 = 0.0;
            if (nh >= 1) {
              gd = h1.d; g0 = h1.d0;
              if (nh >= 2 && h1.lam != h0.lam) {
                const double s = (lm - h1.lam) / (h1.lam - h0.lam);
                for (int j = 0; j < p; ++j) gd[j] += s * (h1.d[j] - h0.d[j]);
                g0 += s * (h1.d0 - h0.d0);
              }
              gp = &gd;
            }
            if (path_deriv_kept(S, bt, lm, icpt, DG, cur_d, cur_d0, gp, g0)) {
              pre_d = true;
              h0.lam = h1.lam; h0.b.swap(h1.b); h0.b0 = h1.b0; h0.d.swap(h1.d); h0.d0 = h1.d0;
              h1.lam = lm; h1.b = bt; h1.b0 = bt0; h1.d = cur_d; h1.d0 = cur_d0;
              nh = std::min(nh + 1, 2);
            } else {
              nh = 0;
            }
          }
          ++nfit;
          if (!cb(m, bt, bt0)) break;
          fb = bt; fb0 = bt0; flam = lm; have = true;
        }
        out.nfit = nfit;
      } else if (homotopy) {
        // the squared-error lasso: the exact path, piece by affine piece, from a fit at the first
        // penalty solved to the strict threshold and checked; each point's fit and path derivative
        // are those of its piece. Where the homotopy cannot go on, coordinate descent takes over.
        Settings S1 = S;
        S1.thresh = std::min(S.thresh, 1e-14);
        std::vector<double> bt;
        double bt0 = 0.0;
        int m0 = 0, nfit = 0;
        {
          Path one;
          auto take = [&](int, const std::vector<double>& b, double b0) { bt = b; bt0 = b0; return true; };
          const std::vector<double> ul(1, mlam[0]);
          penr::run_path(P, S1, ul, 1, 1.0, warm ? &st : nullptr, false, one, take, &cview);
          if (one.err != 0) out.err = one.err;
          if (one.nfit < 1) bt.clear();
        }
        LassoPath LP(P, S);
        LP.use_gram();
        std::vector<Knot> kn;
        bool alive = !bt.empty() && LP.start(bt, mlam[0] / ysc);
        for (int m = 0; m < ML && alive; ++m) {
          if (m > 0) { kn.clear(); alive = LP.follow(mlam[m] / ysc, ysc, kn); if (!alive) break; }
          const int na = static_cast<int>(LP.A.size());
          std::vector<double> dd(na);
          for (int t = 0; t < na; ++t) dd[t] = -S.pf[LP.A[t]] * LP.sg[LP.A[t]];
          LP.L.solve(dd.data());
          cur_d.assign(p, 0.0);
          for (int t = 0; t < na; ++t) cur_d[LP.A[t]] = dd[t];
          cur_d0 = 0.0;
          exact_in = true; pre_d = true;
          ++nfit; m0 = m + 1;
          if (!cb(m, LP.b, 0.0)) { alive = false; m0 = ML; break; }
        }
        pre_d = false; exact_in = false;
        if (m0 < ML) {
          // coordinate descent for the rest, from the last exact fit
          Start s2;
          const bool from = m0 > 0;
          if (from) { s2.b = LP.b; s2.b0.assign(1, 0.0); s2.lam = mlam[m0 - 1] / ysc; }
          const std::vector<double> rest(mlam.begin() + m0, mlam.end());
          Path out2;
          auto cb2 = [&](int k, const std::vector<double>& b, double b0) { return cb(m0 + k, b, b0); };
          penr::run_path(P, S, rest, static_cast<int>(rest.size()), 1.0, from ? &s2 : (warm ? &st : nullptr), false, out2, cb2, &cview);
          if (out2.err != 0) out.err = out2.err;
          nfit += out2.nfit;
        }
        out.nfit = nfit;
      } else {
        penr::run_path(P, S, mlam, ML, 1.0, warm ? &st : nullptr, false, out, cb, &cview);
      }
      if (out.err != 0) res.maxit_hits[r]++;
      nfits.push_back(out.nfit);
    }
  };

  // Cross-validation that stops past the minimum (S.cv_stop = M > 0; no slope points, coordinate descent). The
  // folds of a partition are fitted in turn: the first until the minimum of its own validation loss lies M grid
  // points behind, the others to the same point. Then, while the partition's curve has its minimum fewer than M
  // points from the end of what was fitted, every fold continues from its last solution to 2 M points past the
  // curve's current minimum. The small-penalty end of the grid, where the fits are slowest, is fitted only when it
  // can hold the minimum; a path continued from its last solution agrees with an uninterrupted one to the
  // convergence threshold.
  auto task_data_stop = [&](int r, const Layout& Lo, double* cr, std::vector<int>& nfits, Scratch& sc) {
    std::vector<double>& Xr = sc.Xr; std::vector<double>& yr = sc.yr; std::vector<double>& wr = sc.wr; std::vector<double>& orr = sc.orr;
    yr.resize(n); wr.resize(n); orr.resize(off ? n : 0);
    for (int t = 0; t < n; ++t) { yr[t] = y[Lo.order[t]]; wr[t] = w[Lo.order[t]]; if (off) orr[t] = off[Lo.order[t]]; }
    if (!in.sparse) {
      Xr.resize(static_cast<size_t>(n) * p);
      for (int j = 0; j < p; ++j) {
        const double* xj = in.x + static_cast<size_t>(j) * n;
        double* dst = Xr.data() + static_cast<size_t>(j) * n;
        for (int t = 0; t < n; ++t) dst[t] = xj[Lo.order[t]];
      }
    }
    const int K = Lo.K, M = S.cv_stop;
    std::vector<std::vector<double>> lastb(K);
    std::vector<double> lastb0(K, 0.0);
    std::vector<int> reach(K, 0);
    std::vector<double> beta(p), prev, eta, ytr, wtr, otr, vx, lta, ltb;
    std::vector<int> rowmap(n), vp(p + 1), vi;
    // fold k on the grid points [m0, m1), from its last solution when m0 > 0; own: stop by the fold's own curve
    auto fit_fold = [&](int k, int m0, int m1, bool own) {
      const int v0 = Lo.start[k], nv = Lo.start[k + 1] - v0;
      Prob Psp;
      Prob& P = in.sparse ? Psp : sc.P;
      if (!in.sparse) {
        std::vector<Seg> seg;
        if (v0 > 0) seg.push_back({0, v0});
        if (v0 + nv < n) seg.push_back({v0 + nv, n - v0 - nv});
        prepare_dense(Xr.data(), n, p, seg, yr.data(), 1, wr.data(), off ? orr.data() : nullptr, 1, S, P);
      } else {
        for (int i = 0; i < n; ++i) { const int t = Lo.pos[i]; rowmap[i] = t < v0 ? t : (t >= v0 + nv ? t - nv : -1); }
        ytr.assign(yr.begin(), yr.begin() + v0); ytr.insert(ytr.end(), yr.begin() + v0 + nv, yr.end());
        wtr.assign(wr.begin(), wr.begin() + v0); wtr.insert(wtr.end(), wr.begin() + v0 + nv, wr.end());
        if (off) { otr.assign(orr.begin(), orr.begin() + v0); otr.insert(otr.end(), orr.begin() + v0 + nv, orr.end()); }
        prepare_sparse(in.xp.begin(), in.xi.begin(), in.xx.begin(), p, rowmap, n - nv, ytr.data(), 1, wtr.data(),
                       off ? otr.data() : nullptr, 1, S, P);
        vi.clear(); vx.clear(); vp[0] = 0;
        for (int j = 0; j < p; ++j) {
          for (int e = in.xp[j]; e < in.xp[j + 1]; ++e) {
            const int t = Lo.pos[in.xi[e]];
            if (t >= v0 && t < v0 + nv) { vi.push_back(t - v0); vx.push_back(in.xx[e]); }
          }
          vp[j + 1] = static_cast<int>(vi.size());
        }
      }
      if (m0 == 0) { double sw = 0.0; for (int t = v0; t < v0 + nv; ++t) sw += wr[t]; res.fw[static_cast<size_t>(r) * Kmax + k] = sw; }
      eta.assign(nv, 0.0);
      if (off) std::copy(orr.begin() + v0, orr.begin() + v0 + nv, eta.begin());
      prev.assign(p, 0.0);
      double pa0 = 0.0;
      CovView cview;
      const double ysc = S.family == GAUSS ? P.ys : 1.0;
      auto axpy_col = [&](double* dst, double c, int j) {
        if (!in.sparse) penk::axpy(dst, c, Xr.data() + static_cast<size_t>(j) * n + v0, nv);
        else for (int e = vp[j]; e < vp[j + 1]; ++e) dst[vi[e]] += c * vx[e];
      };
      Start st;
      const Start* stp = nullptr;
      if (m0 > 0) {
        // continue from the last solution; the validation predictions at it
        st.b = lastb[k]; st.b0.assign(1, lastb0[k]); st.lam = mlam[m0 - 1] / ysc; stp = &st;
        double a0;
        to_original(P, S, st.b.data(), lastb0[k], P.ym, ysc, beta.data(), a0);
        for (int j = 0; j < p; ++j) if (beta[j] != 0.0) { axpy_col(eta.data(), beta[j], j); prev[j] = beta[j]; }
        if (a0 != 0.0) { for (int t = 0; t < nv; ++t) eta[t] += a0; pa0 = a0; }
      } else if (S.warm.size() == static_cast<size_t>(p) + 1) {
        st.b.assign(p, 0.0);
        double c0 = S.warm[0];
        for (int j = 0; j < p; ++j) if (P.use[j] && S.warm[j + 1] != 0.0) { st.b[j] = S.warm[j + 1] * P.s[j] / ysc; c0 += S.warm[j + 1] * P.c[j]; }
        st.b0.assign(1, S.family == GAUSS ? 0.0 : c0);
        st.lam = mlam[0] / ysc; stp = &st;
      }
      double best = std::numeric_limits<double>::infinity();
      int ibest = -1;
      auto cb = [&](int q, const std::vector<double>& b, double b0) {
        const int m = m0 + q;
        double a0;
        to_original(P, S, b.data(), b0, P.ym, ysc, beta.data(), a0);
        for (int j = 0; j < p; ++j) {
          const double d = beta[j] - prev[j];
          if (d == 0.0) continue;
          axpy_col(eta.data(), d, j);
          prev[j] = beta[j];
        }
        const double da = a0 - pa0;
        if (da != 0.0) { for (int t = 0; t < nv; ++t) eta[t] += da; pa0 = a0; }
        const double lv = loss(yr.data() + v0, wr.data() + v0, eta.data(), nv, lta, ltb);
        cr[m] += lv;
        res.fcur[(static_cast<size_t>(r) * Kmax + k) * L + m] = lv;
        lastb[k] = b; lastb0[k] = b0; reach[k] = m + 1;
        if (own) {
          if (lv < best) { best = lv; ibest = m; }
          if (m - ibest >= M) return false;
        }
        return full_mode != 2 || m + 1 < Lstop.load(std::memory_order_relaxed);
      };
      const std::vector<double> sub(mlam.begin() + m0, mlam.begin() + m1);
      Path out;
      penr::run_path(P, S, sub, static_cast<int>(sub.size()), 1.0, stp, false, out, cb, &cview);
      if (out.err != 0) res.maxit_hits[r]++;
    };
    int first = -1;
    for (int k = 0; k < K; ++k) {
      if (Lo.start[k + 1] == Lo.start[k]) continue;
      if (first < 0) { first = k; fit_fold(k, 0, ML, true); }
      else fit_fold(k, 0, std::max(1, reach[first]), false);
    }
    if (first >= 0) {
      for (;;) {
        int common = ML;
        for (int k = 0; k < K; ++k) if (Lo.start[k + 1] > Lo.start[k]) common = std::min(common, reach[k]);
        if (common >= ML || common == 0) break;
        double best = std::numeric_limits<double>::infinity();
        int ib = 0;
        for (int m = 0; m < common; ++m) if (cr[m] < best) { best = cr[m]; ib = m; }
        if (common - 1 - ib >= M) break;
        const int nxt = std::min(ML, ib + 1 + 2 * M);
        bool moved = false;
        for (int k = 0; k < K; ++k) {
          if (Lo.start[k + 1] == Lo.start[k] || reach[k] >= nxt) continue;
          const int before = reach[k];
          fit_fold(k, reach[k], nxt, false);
          if (reach[k] > before) moved = true;
        }
        if (!moved) break;
      }
    }
    for (int k = 0; k < K; ++k) if (Lo.start[k + 1] > Lo.start[k]) nfits.push_back(reach[k]);
    stopped[r] = 1;
  };

  auto task = [&](int r, Scratch& sc) {
    Layout Lo;
    layout(fold.data() + static_cast<size_t>(r) * n, n, Lo);
    double* cr = res.cur.data() + static_cast<size_t>(r) * L;
    double* sr = res.slo.data() + static_cast<size_t>(r) * NS;
    double* sv = res.sval.data() + static_cast<size_t>(r) * NS;
    std::vector<int> nfits;
    if (block || block2) task_block(r, Lo, cr, sr, sv, nfits, sc.xa);
    else if (stop_ok) task_data_stop(r, Lo, cr, nfits, sc);
    else task_data(r, Lo, cr, sr, sv, nfits, sc);
    fold_nfit[r] = nfits;
  };
  const bool full = full_mode != 0;
  const int ntask = R + (full ? 1 : 0);
  auto run = [&](int t, Scratch& sc) {
    if (full && t == 0) {
      Prob P;
      std::vector<int> rows(n);
      std::iota(rows.begin(), rows.end(), 0);
      penr::prepare_rows(in, y, 1, w, off, rows, S, P);
      if (full_mode == 1) penr::run_path(P, S, ulam, L, 1.0, nullptr, true, res.full, penr::keep_going);
      else {
        penr::run_path(P, S, std::vector<double>(), nlam, ratio, nullptr, true, res.full, penr::keep_going);
        Lstop.store(std::max(1, res.full.nfit));
      }
    } else {
      task(t - (full ? 1 : 0), sc);
    }
  };
  auto attempt = [&](int t, Scratch& sc) {
    try { run(t, sc); }
    catch (std::exception& e) {
      std::lock_guard<std::mutex> lock(err_mutex);
      if (err.empty()) err = e.what();
      abort.store(true);
    }
  };
  const int nt = std::max(1, std::min(nthreads, ntask));
  std::vector<Scratch> scratch(nt);
  auto worker = [&](int id) {
    while (!abort.load()) {
      const int t = next.fetch_add(1);
      if (t >= ntask) break;
      attempt(t, scratch[id]);
    }
  };
  std::vector<std::thread> pool;
  for (int t = 1; t < nt; ++t) pool.emplace_back(worker, t);
  bool user_stop = false;
  while (!abort.load()) {
    const int t = next.fetch_add(1);
    if (t >= ntask) break;
    attempt(t, scratch[0]);
    if (interrupted()) { user_stop = true; abort.store(true); }
  }
  for (auto& th : pool) th.join();
  if (user_stop) throw Rcpp::internal::InterruptedException();
  if (!err.empty()) throw std::runtime_error(err);

  res.L = std::min(L, Lstop.load());
  for (int r = 0; r < R; ++r) {
    int mn = ML;
    for (int nf : fold_nfit[r]) mn = std::min(mn, nf);
    const int gmn = grid_reached[mn];
    if (!stopped[r]) for (int nf : fold_nfit[r]) if (grid_reached[nf] < res.L) res.short_paths[r]++;
    double* cr = res.cur.data() + static_cast<size_t>(r) * L;
    for (int m = 0; m < res.L; ++m) cr[m] = m < gmn ? cr[m] / wtot : NA_REAL;
    double* sr = res.slo.data() + static_cast<size_t>(r) * NS;
    double* sv = res.sval.data() + static_cast<size_t>(r) * NS;
    for (int m = 0; m < ML; ++m) {
      if (mkind[m] != 1) continue;
      const int q = midx[m];
      const bool ok = m < mn && !slope_fail[r];
      sr[q] = ok ? sr[q] / wtot : NA_REAL;
      sv[q] = m < mn ? sv[q] / wtot : NA_REAL;
    }
  }
}


// ------------------------------------------------------------------------------------------------
// Status knots of other dense problems (GLM families, and the squared-error elastic net) by path
// following (Park and Hastie 2007). On a fixed free set with fixed signs the optimality conditions
//   F(theta; lam) = [ sum_i dl_i ; z_j' dl + lam pf_j (alpha s_j + (1 - alpha) b_j) ] = 0,
// dl_i the derivative of the (weighted half-deviance) loss in eta_i, define a smooth path
// theta(lam) = (b0, b_A). Each point is solved by Newton's method with a Jacobian
// J = X_A' diag(h) X_A + diag(0, lam (1 - alpha) pf_A) that is refactored only when the iteration
// slows (and updated by one column when the free set changes), so the solutions are exact to
// rounding. Along the path every condition is tracked through f_j(lam): s_j b_j for a free
// coefficient and lam alpha pf_j - |z_j' dl| for one at zero, both nonnegative while the free set is
// optimal; a knot is the largest penalty below the current one where some f_j reaches zero. It is
// predicted from the path derivative -J^{-1} dF/dlam and located by safeguarded secant steps on the
// smooth continuation of the current piece.
// ------------------------------------------------------------------------------------------------
struct GlmFollow {
  const pen::Prob& P;
  const pen::Settings& S;
  VLoss VL;
  int n, p;
  bool sq, icpt;
  std::vector<double> wv, one;
  std::vector<int> A;                       // free predictors (theta = (b0 if icpt, b_A))
  std::vector<char> fr;
  std::vector<double> sg, b, eta, dl, hh, G, dth, gam, hf, th, tmp, F, rhs, colbuf, Cbuf;
  double b0 = 0.0, lam = 0.0, lamf = 0.0, scale = 1.0;
  CholUp J;
  int last = -1;
  double lastlam = -1.0;
  GlmFollow(const pen::Prob& P_, const pen::Settings& S_) : P(P_), S(S_), VL(S_), n(P_.n), p(P_.p),
      sq(S_.family == pen::GAUSS), icpt(S_.intercept && S_.family != pen::GAUSS),
      fr(P_.p, 0), sg(P_.p, 0.0), b(P_.p, 0.0), eta(P_.n), dl(P_.n), hh(P_.n), G(P_.p, 0.0), gam(P_.p, 0.0), tmp(P_.n) {
    wv = sq ? std::vector<double>(n, 1.0) : P.w;
    one.assign(n, 1.0);
  }
  int o() const { return icpt ? 1 : 0; }
  int m() const { return static_cast<int>(A.size()) + o(); }
  const double* Zc(int j) const { return P.Z.data() + static_cast<size_t>(j) * n; }
  const double* xcol(int t) const { return (icpt && t == 0) ? one.data() : Zc(A[t - o()]); }
  double ridge(int j, double l) const { return l * (1.0 - S.alpha) * S.pf[j]; }
  // eta, dl, h at the current coefficients
  void eval() {
    if (sq) std::fill(eta.begin(), eta.end(), 0.0);
    else {
      std::fill(eta.begin(), eta.end(), icpt ? b0 : 0.0);
      if (!P.off.empty()) for (int i = 0; i < n; ++i) eta[i] += P.off[i];
    }
    for (int j : A) if (b[j] != 0.0) penk::axpy(eta.data(), b[j], Zc(j), n);
    if (sq) { for (int i = 0; i < n; ++i) { dl[i] = eta[i] - P.y[i]; hh[i] = 1.0; } return; }
    if (S.family == pen::BINOM) {
      // mu = 1 / (1 + exp(-eta)) from e = exp(-|eta|), all rows at once
      for (int i = 0; i < n; ++i) tmp[i] = -std::fabs(eta[i]);
      penk::vexp(tmp.data(), tmp.data(), n);
      for (int i = 0; i < n; ++i) {
        const double e = tmp[i], q = 1.0 / (1.0 + e);
        const double mu = eta[i] >= 0 ? q : e * q;
        dl[i] = wv[i] * (mu - P.y[i]);
        hh[i] = wv[i] * e * q * q;
      }
      return;
    }
    if (S.family == pen::POIS) {
      for (int i = 0; i < n; ++i) tmp[i] = std::min(eta[i], 700.0);
      penk::vexp(tmp.data(), tmp.data(), n);
      for (int i = 0; i < n; ++i) { dl[i] = wv[i] * (tmp[i] - P.y[i]); hh[i] = wv[i] * tmp[i]; }
      return;
    }
    for (int i = 0; i < n; ++i) { dl[i] = 0.5 * wv[i] * VL.d1(P.y[i], eta[i]); hh[i] = wv[i] * VL.hw(P.y[i], eta[i]); }
  }
  bool refactor() {
    hf = hh; lamf = lam;
    J = CholUp();
    const int mm = m();
    J.reserve(std::max(8, mm + 8));
    // X' diag(h) X as C'C with C = sqrt(h) X (h >= 0 here), blocked
    bool nonneg = true;
    for (int i = 0; i < n && nonneg; ++i) nonneg = hf[i] >= 0.0;
    std::vector<double> H(static_cast<size_t>(mm) * mm);
    if (nonneg) {
      Cbuf.resize(static_cast<size_t>(n) * mm);
      for (int i = 0; i < n; ++i) tmp[i] = std::sqrt(hf[i]);
      for (int t = 0; t < mm; ++t) {
        const double* xt = xcol(t);
        double* c = Cbuf.data() + static_cast<size_t>(t) * n;
        for (int i = 0; i < n; ++i) c[i] = tmp[i] * xt[i];
      }
      penk::syrk(Cbuf.data(), n, mm, H.data());
    } else {
      for (int t = 0; t < mm; ++t) {
        const double* xt = xcol(t);
        for (int i = 0; i < n; ++i) tmp[i] = hf[i] * xt[i];
        for (int k = 0; k <= t; ++k) H[static_cast<size_t>(t) * mm + k] = H[static_cast<size_t>(k) * mm + t] = penk::dot(xcol(k), tmp.data(), n);
      }
    }
    for (int t = 0; t < mm; ++t) {
      const double dg = H[static_cast<size_t>(t) * mm + t] + (t >= o() ? ridge(A[t - o()], lamf) : 0.0);
      if (!J.add(H.data() + static_cast<size_t>(t) * mm, dg)) {
        return false;
      }
    }
    return true;
  }
  // a column for predictor j with the factorization's weights
  bool add_col(int j) {
    const double* zj = Zc(j);
    for (int i = 0; i < n; ++i) tmp[i] = hf[i] * zj[i];
    const int mm = m();
    colbuf.resize(mm);
    for (int k = 0; k < mm; ++k) colbuf[k] = penk::dot(xcol(k), tmp.data(), n);
    return J.add(colbuf.data(), penk::dot(zj, tmp.data(), n) + ridge(j, lamf));
  }
  void residual() {
    const int mm = m();
    F.assign(mm, 0.0);
    if (icpt) F[0] = penk::sum(dl.data(), n);
    for (size_t t = 0; t < A.size(); ++t) {
      const int j = A[t];
      F[o() + t] = penk::dot(Zc(j), dl.data(), n) + lam * S.pf[j] * (S.alpha * sg[j] + (1.0 - S.alpha) * b[j]);
    }
  }
  // Newton's method at penalty l from the current coefficients
  bool correct(double l) {
    lam = l;
    double prev = INFINITY;
    bool fresh = false;
    for (int it = 0; it < 80; ++it) {
      eval();
      residual();
      std::vector<double> d(F);
      J.solve(d.data());
      double dn = 0.0, bn = 1.0;
      for (double v : d) { if (!std::isfinite(v)) return false; dn = std::max(dn, std::fabs(v)); }
      if (icpt) bn = std::max(bn, std::fabs(b0));
      for (int j : A) bn = std::max(bn, std::fabs(b[j]));
      if (icpt) b0 -= d[0];
      for (size_t t = 0; t < A.size(); ++t) b[A[t]] -= d[o() + t];
      if (dn <= 1e-14 * bn || (it >= 2 && dn <= 1e-11 * bn && dn > 0.5 * prev)) { eval(); grads(); return true; }
      if (it >= 1 && dn > 0.05 * prev) {
        // slow (or diverging): refactor at the current point
        if (fresh && dn > prev) return false;
        eval();
        if (!refactor()) return false;
        fresh = true;
      }
      prev = dn;
    }
    return false;
  }
  void grads() { for (int j = 0; j < p; ++j) G[j] = P.use[j] ? penk::dot(Zc(j), dl.data(), n) : 0.0; }
  // f_j at the current solution (free: s_j b_j; at zero: lam alpha pf_j - |G_j|), relative scales
  double fval(int j) const { return fr[j] ? sg[j] * b[j] : lam * S.alpha * S.pf[j] - std::fabs(G[j]); }
  double ftol(int j) const { return fr[j] ? 1e-11 * scale : 1e-11 * lam * std::max(S.pf[j], 1e-300); }
  bool penalized_free(int j) const { return fr[j] && S.pf[j] > 0.0; }
  bool tracked(int j) const { return P.use[j] && (penalized_free(j) || (!fr[j] && S.pf[j] > 0.0)); }
  // violators of the current free set (f_j < -tol), the most negative relative to its tolerance first
  int worst(double& fw) const {
    int jw = -1; fw = 0.0;
    double best = -1.0;
    for (int j = 0; j < p; ++j) {
      if (!tracked(j)) continue;
      const double f = fval(j), tl = ftol(j);
      if (f < -tl && -f / tl > best) { best = -f / tl; jw = j; fw = f; }
    }
    return jw;
  }
  // path derivative and the derivatives of the tracked conditions
  void deriv() {
    const int mm = m();
    dth.assign(mm, 0.0);
    for (size_t t = 0; t < A.size(); ++t) { const int j = A[t]; dth[o() + t] = -S.pf[j] * (S.alpha * sg[j] + (1.0 - S.alpha) * b[j]); }
    J.solve(dth.data());
    std::fill(tmp.begin(), tmp.end(), icpt ? dth[0] : 0.0);
    for (size_t t = 0; t < A.size(); ++t) penk::axpy(tmp.data(), dth[o() + t], Zc(A[t]), n);
    for (int i = 0; i < n; ++i) tmp[i] *= hh[i];
    for (int j = 0; j < p; ++j) gam[j] = (P.use[j] && !fr[j]) ? penk::dot(Zc(j), tmp.data(), n) : 0.0;
  }
  double fder(int j) const {
    if (fr[j]) { const int t = static_cast<int>(std::find(A.begin(), A.end(), j) - A.begin()); return sg[j] * dth[o() + t]; }
    return S.alpha * S.pf[j] - (G[j] >= 0 ? 1.0 : -1.0) * gam[j];
  }
  struct State { std::vector<double> b, G, hh, dl; double b0, lam; };
  State save() const { return {b, G, hh, dl, b0, lam}; }
  State good;
  void restore(const State& s) { b = s.b; G = s.G; hh = s.hh; dl = s.dl; b0 = s.b0; lam = s.lam; }
  // move to penalty l on the current piece, starting from the linear prediction
  bool go(double l) {
    const double dlam = l - lam;
    if (icpt) b0 += dlam * dth[0];
    for (size_t t = 0; t < A.size(); ++t) b[A[t]] += dlam * dth[o() + t];
    return correct(l);
  }
  bool start(const std::vector<double>& b_in, double b0_in, double l) {
    A.clear(); std::fill(fr.begin(), fr.end(), 0); std::fill(sg.begin(), sg.end(), 0.0);
    b.assign(p, 0.0);
    for (int j = 0; j < p; ++j) {
      if (!P.use[j]) continue;
      if (b_in[j] != 0.0 || S.pf[j] == 0.0) { A.push_back(j); fr[j] = 1; sg[j] = S.pf[j] == 0.0 ? 0.0 : (b_in[j] > 0 ? 1.0 : -1.0); b[j] = b_in[j]; }
    }
    b0 = b0_in; lam = l; last = -1;
    eval();
    if (!refactor() || !correct(l)) return false;
    double fw;
    return worst(fw) < 0;
  }
  // follows the path down to l1, adding the knots crossed (penalties times ysc)
  // the Newton correction of f_j at the current point, f_j / f_j' (in penalty units)
  double newton_dl(int j) {
    const int mm = m();
    dth.assign(mm, 0.0);
    for (size_t t = 0; t < A.size(); ++t) { const int k = A[t]; dth[o() + t] = -S.pf[k] * (S.alpha * sg[k] + (1.0 - S.alpha) * b[k]); }
    J.solve(dth.data());
    double fd;
    if (fr[j]) {
      const int t = static_cast<int>(std::find(A.begin(), A.end(), j) - A.begin());
      fd = sg[j] * dth[o() + t];
    } else {
      std::fill(tmp.begin(), tmp.end(), icpt ? dth[0] : 0.0);
      for (size_t t = 0; t < A.size(); ++t) penk::axpy(tmp.data(), dth[o() + t], Zc(A[t]), n);
      double g = 0.0;
      const double* zj = Zc(j);
      for (int i = 0; i < n; ++i) g += zj[i] * hh[i] * tmp[i];
      fd = S.alpha * S.pf[j] - (G[j] >= 0 ? 1.0 : -1.0) * g;
    }
    return fd != 0.0 ? fval(j) / fd : INFINITY;
  }
  // the free set changes at the current point: predictor j leaves or enters
  bool change(int j, double ysc, std::vector<Knot>& knots) {
    const Knot k{j, lam * ysc, fr[j] ? 1 : 0, fr[j] ? 0 : 1};
    if (fr[j]) {
      const int t = static_cast<int>(std::find(A.begin(), A.end(), j) - A.begin());
      J.remove(o() + t);
      A.erase(A.begin() + t);
      fr[j] = 0; sg[j] = 0.0; b[j] = 0.0;
    } else {
      if (!add_col(j)) { if (!refactor()) return false; if (!add_col(j)) return false; }
      A.push_back(j); fr[j] = 1; sg[j] = G[j] > 0 ? -1.0 : 1.0; b[j] = 0.0;
    }
    if (j == last && lam > lastlam * (1.0 - 1e-12)) return false;   // a tie that keeps repeating
    last = j; lastlam = lam;
    if (!correct(lam)) return false;
    double fw;
    if (worst(fw) >= 0) return false;
    knots.push_back(k);
    return true;
  }
  // follows the path down to l1, adding the knots crossed (penalties times ysc); a knot is located
  // once the Newton correction of its condition is below 1e-11 of the penalty
  bool follow(double l1, double ysc, std::vector<Knot>& knots) {
    const double rt = 1e-11;
    for (int guard = 0; guard < 40 * p + 200; ++guard) {
      good = save();                           // optimal here; kept for the caller if a step fails
      scale = 1.0;
      for (int j : A) scale = std::max(scale, std::fabs(b[j]));
      deriv();
      // predicted next knot
      double target = l1;
      int jt = -1;
      for (int j = 0; j < p; ++j) {
        if (!tracked(j)) continue;
        const double f = fval(j), fd = fder(j);
        if (!(fd > 0.0)) continue;            // f_j falls with the penalty: it may reach zero
        const double le = lam - f / fd;
        if (le < lam * (1.0 - 1e-13) && le > target && !(j == last && le > lastlam * (1.0 - 1e-9))) { target = le; jt = j; }
      }
      const State v = save();
      if (!go(target)) return false;
      double fw;
      int jw = worst(fw);
      if (jw < 0) {
        if (jt < 0) return true;
        if (std::fabs(newton_dl(jt)) <= rt * lam) { if (!change(jt, ysc, knots)) return false; }
        continue;                              // otherwise predict again from here
      }
      if (std::fabs(newton_dl(jw)) <= rt * lam) { if (!change(jw, ysc, knots)) return false; continue; }
      // a knot between target (not optimal) and v.lam (optimal): secant steps on f_jw, safeguarded
      double lv = v.lam, li = target;
      State sv = v;
      double fi = fw, fvs = 1.0;
      int side = 0, jf = -1;
      for (int it = 0; it < 200 && jf < 0; ++it) {
        if (lv - li <= 1e-13 * lv) { restore(sv); jf = jw; break; }
        restore(sv);
        const double fv = fval(jw) * (side == -2 ? fvs : 1.0);
        double lt = (fv - fi != 0.0) ? lv - fv * (lv - li) / (fv - fi) : 0.5 * (lv + li);
        if (!(lt > li && lt < lv)) lt = 0.5 * (lv + li);
        deriv();
        if (!go(lt)) return false;
        double fw2;
        const int j2 = worst(fw2);
        if (j2 < 0) {
          if (std::fabs(newton_dl(jw)) <= rt * lam) { jf = jw; break; }
          sv = save(); lv = lt;
          if (side == 1) fi *= 0.5;            // Illinois: the other end has stayed twice
          side = 1; fvs = 1.0;
        } else {
          if (std::fabs(newton_dl(j2)) <= rt * lam) { jf = j2; break; }
          li = lt; jw = j2; fi = fw2;
          // Illinois: the optimal end has stayed twice; halve its weight
          if (side == -1 || side == -2) { side = -2; fvs *= 0.5; } else { side = -1; fvs = 1.0; }
        }
      }
      if (jf < 0) return false;
      if (!change(jf, ysc, knots)) return false;
    }
    return false;
  }
};

}  // namespace pencv

#endif

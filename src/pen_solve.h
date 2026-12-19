// Path solvers of the penalized engine: squared error by covariance updates, and squared error and
// GLMs by residual (naive) updates with IRLS. See pen_engine.h for the objective and references.
#ifndef OMNIREG_PEN_SOLVE_H
#define OMNIREG_PEN_SOLVE_H

#include "pen_engine.h"

namespace pen {

// Thresholds of one penalty: l1_j = lam alpha f_j, l2_j = lam (1 - alpha) f_j.
struct Thr {
  double lam = 0.0, alpha = 1.0;
  const std::vector<double>* pf = nullptr;
  double l1(int j) const { return lam * alpha * (*pf)[j]; }
  double l2(int j) const { return lam * (1.0 - alpha) * (*pf)[j]; }
};

// Records one fit on the original scale and calls the callback; false stops the path.
template <class CB>
inline bool record(const Prob& P, const Settings& S, const std::vector<double>& b, double b0, double lam_std,
                   double dr, bool keep, Path& out, CB& cb, int m) {
  const double ys = (S.family == GAUSS) ? P.ys : 1.0;
  int df = 0;
  for (int j = 0; j < P.p; ++j) df += b[j] != 0.0;
  if (keep) {
    const size_t o = out.beta.size();
    out.beta.resize(o + P.p);
    double a0;
    to_original(P, S, b.data(), b0, P.ym, ys, out.beta.data() + o, a0);
    out.a0.push_back(a0);
  }
  out.lambda.push_back(lam_std * ys);
  out.dev.push_back(dr);
  out.df.push_back(df);
  out.nfit++;
  return cb(m, b, b0);
}

// ------------------------------------------------------------------------------------------------
// Squared error, covariance updates. The gradients g_j = z_j' W (u - Z b) of every usable
// predictor are kept from cached cross-product columns. Inside the working set (strong set plus
// predictors ever nonzero) each change updates the working set's gradients; the rest are
// brought up to date in one pass before the optimality conditions are checked. Cross products
// enter only through fill(cols, out, cached), which writes columns z_k' W z_j (all k) of the
// requested predictors; this serves dense, sparse and fold-block data alike.
// ------------------------------------------------------------------------------------------------
// A view of the cached cross-product columns, for callers that need them during a callback (the
// Gram matrix of the active set): column j (if cached) is pool[slot[j] * p ...].
struct CovView {
  const std::vector<double>* pool = nullptr;
  const std::vector<int>* slot = nullptr;
  int p = 0;
  const double* col(int j) const { return (*slot)[j] < 0 ? nullptr : pool->data() + static_cast<size_t>((*slot)[j]) * p; }
};

template <class Fill, class CB>
void gauss_cov(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
               const Start* st, bool keep, Path& out, CB cb, const std::vector<double>& g0, Fill fill, CovView* view = nullptr) {
  const int p = P.p;
  std::vector<double> lo, hi;
  std::vector<double> b(p, 0.0), g(g0), bsync(p, 0.0);
  std::vector<double> pool;
  std::vector<int> slot(p, -1);
  if (view) { view->pool = &pool; view->slot = &slot; view->p = p; }
  struct ViewReset { CovView* v; ~ViewReset() { if (v) { v->pool = nullptr; v->slot = nullptr; } } } view_reset{view};   // the cache dies with this call
  int nslot = 0;
  std::vector<int> want;
  auto col = [&](int j) { return pool.data() + static_cast<size_t>(slot[j]) * p; };
  auto ensure = [&]() {
    if (want.empty()) return;
    const int first = nslot;
    for (int j : want) slot[j] = nslot++;
    pool.resize(static_cast<size_t>(nslot) * p);
    std::vector<double*> dst(want.size());
    for (size_t t = 0; t < want.size(); ++t) dst[t] = col(want[t]);
    auto cached = [&](int k) -> const double* { return (slot[k] >= 0 && slot[k] < first) ? col(k) : nullptr; };
    fill(want, dst, cached);
    want.clear();
  };
  std::vector<char> work(p, 0);
  const int kColBlock = 16;
  std::vector<int> W;                       // working set, in order of entry
  Ever E; E.init(p, S.pmax);
  // a predictor's cross-product column is computed when its coefficient first moves (predictors
  // of the working set that stay at zero need none: their gradients are kept from the columns of
  // the coefficients that move)
  auto enter = [&](int j) { if (!work[j]) { work[j] = 1; W.push_back(j); } };

  double lmax = 0.0;
  if (!st) lmax = lambda_max(P, S, [&](int j) { return g[j]; });
  const double scale = P.ys;
  std::vector<double> lam_std;
  Grid G = make_grid(ulam, nlam, ratio, lmax, scale);
  if (!G.user) out.lmax = lmax * scale;
  std_limits(P, S, lo, hi, scale);
  double rsq = 0.0;
  if (st) {
    for (int j = 0; j < p; ++j) if (st->b[j] != 0.0 && P.use[j]) { enter(j); if (slot[j] < 0) want.push_back(j); }
    ensure();
    for (int j : W) {
      b[j] = st->b[j];
      E.add(j);
      const double* cj = col(j);
      for (int k = 0; k < p; ++k) g[k] -= b[j] * cj[k];
    }
    for (int j : W) rsq += b[j] * (g0[j] + g[j]);
    bsync = b;
  }
  const double thr = 0.1 * S.thresh * P.yv;
  long npass = 0;
  Thr T; T.alpha = S.alpha; T.pf = &S.pf;
  double lprev = st ? st->lam : (G.user ? std::max(lmax, G.lam.empty() ? 0.0 : G.lam[0]) : G.lam[0]);
  if (st && !G.user) lprev = G.lam[0];

  // one coordinate update; ws: update the gradients of the working set (else of the list `only`)
  auto update = [&](int j, const std::vector<int>& targets, double& dmax) {
    const double bj = b[j];
    const double z = g[j] + P.xv[j] * bj;
    const double nb = solve1(z, P.xv[j], T.l1(j), T.l2(j), S.penalty, S.gamma, lo[j], hi[j]);
    if (nb == bj) return;
    const double d = nb - bj;
    b[j] = nb;
    if (nb != 0.0) E.add(j);
    rsq += d * (2.0 * g[j] - d * P.xv[j]);
    dmax = std::max(dmax, P.xv[j] * d * d);
    if (slot[j] < 0) {
      // columns are computed in blocks (one pass over the data serves several): j and the next
      // predictors of the working set that have none yet
      want.push_back(j);
      for (int k : W) {
        if (static_cast<int>(want.size()) >= kColBlock) break;
        if (k != j && slot[k] < 0 && (b[k] != 0.0 || std::fabs(g[k]) > 0.5 * T.l1(k))) want.push_back(k);
      }
      ensure();
    }
    const double* cj = col(j);
    for (int k : targets) g[k] -= d * cj[k];
  };
  std::vector<int> A, rest;
  std::vector<double> bA;
  for (int m = 0; m < static_cast<int>(G.lam.size()); ++m) {
    const double lam = G.lam[m];
    T.lam = lam;
    try {
      // strong rule
      const double cut = S.alpha * strong_cut(lam, lprev);
      for (int j = 0; j < p; ++j)
        if (P.use[j] && !work[j] && S.pf[j] >= 0 && std::fabs(g[j]) > cut * S.pf[j]) enter(j);
      ensure();
      while (true) {
        // coordinate descent on the working set, cycling on its nonzero coefficients in between
        while (true) {
          double dmax = 0.0;
          ++npass;
          for (int j : W) update(j, W, dmax);
          if (dmax < thr) break;
          A.clear();
          for (int j : W) if (b[j] != 0.0) A.push_back(j);
          bA.resize(A.size());
          for (size_t t = 0; t < A.size(); ++t) bA[t] = b[A[t]];
          while (true) {
            double da = 0.0;
            ++npass;
            for (int j : A) update(j, A, da);
            if (da < thr) break;
            if (npass > S.maxit) throw StopMaxit();
          }
          // bring the rest of the working set up to date
          rest.clear();
          for (int j : W) if (b[j] == 0.0 && std::find(A.begin(), A.end(), j) == A.end()) rest.push_back(j);
          for (size_t t = 0; t < A.size(); ++t) {
            const double d = b[A[t]] - bA[t];
            if (d == 0.0) continue;
            const double* cj = col(A[t]);
            for (int k : rest) g[k] -= d * cj[k];
          }
          if (npass > S.maxit) throw StopMaxit();
        }
        // gradients outside the working set, then the optimality conditions there
        for (int j : W) {
          const double d = b[j] - bsync[j];
          if (d == 0.0) continue;
          const double* cj = col(j);
          for (int k = 0; k < p; ++k) if (!work[k]) g[k] -= d * cj[k];
          bsync[j] = b[j];
        }
        bool viol = false;
        for (int j = 0; j < p; ++j)
          if (P.use[j] && !work[j] && std::fabs(g[j]) > T.l1(j)) { enter(j); viol = true; }
        if (!viol) break;
        ensure();
      }
    } catch (StopMaxit&) {
      out.err = -(m + 1); out.msg = "convergence not reached within maxit passes"; break;
    } catch (StopPmax&) {
      out.err = -(m + 1); out.msg = "more predictors entered than pmax"; break;
    }
    lprev = lam;
    int df = 0;
    for (int j : W) df += b[j] != 0.0;
    if (!record(P, S, b, 0.0, lam, rsq / P.yv, keep, out, cb, m)) break;
    if (stop_early(S, G, m, out.dev, df)) break;
  }
  out.npass = npass;
}

// Dense columns: cross products of the standardized (times sqrt w) matrix, four columns at a time,
// using symmetry with columns cached earlier.
// memo (optional): cross-product columns kept across calls on the same problem (repeated solves)
template <class CB>
void gauss_cov_dense(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
                     const Start* st, bool keep, Path& out, CB cb, CovView* view = nullptr,
                     std::vector<std::vector<double>>* memo = nullptr) {
  const int n = P.n, p = P.p;
  auto Zc = [&](int j) { return P.Z.data() + static_cast<size_t>(j) * n; };
  std::vector<double> g0(p, 0.0);
  for (int j = 0; j < p; ++j) if (P.use[j]) g0[j] = penk::dot(Zc(j), P.y.data(), n);
  std::vector<int> fresh;
  std::vector<double*> fdst;
  std::vector<const double*> Ar, Bc;
  std::vector<int> rows;
  std::vector<double> blk;
  auto fill_raw = [&](const std::vector<int>& cols, const std::vector<double*>& dst, auto cached) {
    const int m = static_cast<int>(cols.size());
    rows.clear(); Ar.clear(); Bc.clear();
    for (int k = 0; k < p; ++k) {
      if (!P.use[k]) { for (int c = 0; c < m; ++c) dst[c][k] = 0.0; continue; }
      if (const double* ck = cached(k)) { for (int c = 0; c < m; ++c) dst[c][k] = ck[cols[c]]; continue; }
      rows.push_back(k); Ar.push_back(Zc(k));
    }
    if (rows.empty()) return;
    for (int c = 0; c < m; ++c) Bc.push_back(Zc(cols[c]));
    const int nr = static_cast<int>(rows.size());
    blk.resize(static_cast<size_t>(nr) * m);
    penk::cross(Ar.data(), nr, Bc.data(), m, n, blk.data(), nr);
    for (int c = 0; c < m; ++c) {
      const double* bc = blk.data() + static_cast<size_t>(c) * nr;
      for (int t = 0; t < nr; ++t) dst[c][rows[t]] = bc[t];
    }
  };
  auto fill = [&](const std::vector<int>& cols, const std::vector<double*>& dst, auto cached) {
    if (!memo) { fill_raw(cols, dst, cached); return; }
    if (memo->size() != static_cast<size_t>(p)) memo->assign(p, std::vector<double>());
    fresh.clear(); fdst.clear();
    for (size_t t = 0; t < cols.size(); ++t) {
      std::vector<double>& mc = (*memo)[cols[t]];
      if (!mc.empty()) std::copy(mc.begin(), mc.end(), dst[t]);
      else { fresh.push_back(cols[t]); fdst.push_back(dst[t]); }
    }
    if (fresh.empty()) return;
    fill_raw(fresh, fdst, cached);
    for (size_t t = 0; t < fresh.size(); ++t) (*memo)[fresh[t]].assign(fdst[t], fdst[t] + p);
  };
  gauss_cov(P, S, ulam, nlam, ratio, st, keep, out, cb, g0, fill, view);
}

// Sparse columns: sum_i w_i x_ij x_ik by scattering column j, centred and scaled algebraically.
template <class CB>
void gauss_cov_sparse(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
                      const Start* st, bool keep, Path& out, CB cb, CovView* view = nullptr,
                      std::vector<std::vector<double>>* memo = nullptr) {
  const int n = P.n, p = P.p;
  double swu = 0.0;
  for (int i = 0; i < n; ++i) swu += P.w[i] * P.y[i];
  std::vector<double> g0(p, 0.0);
  for (int j = 0; j < p; ++j) {
    if (!P.use[j]) continue;
    double t = 0.0;
    for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) t += P.w[P.ri[e]] * P.cx[e] * P.y[P.ri[e]];
    g0[j] = (t - P.c[j] * swu) / P.s[j];
  }
  std::vector<double> sc(n, 0.0);
  auto fill = [&](const std::vector<int>& cols, const std::vector<double*>& dst, auto cached) {
    if (memo && memo->size() != static_cast<size_t>(p)) memo->assign(p, std::vector<double>());
    for (size_t t = 0; t < cols.size(); ++t) {
      const int j = cols[t];
      if (memo && !(*memo)[j].empty()) { std::copy((*memo)[j].begin(), (*memo)[j].end(), dst[t]); continue; }
      for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) sc[P.ri[e]] = P.w[P.ri[e]] * P.cx[e];
      double* o = dst[t];
      for (int k = 0; k < p; ++k) {
        if (!P.use[k]) { o[k] = 0.0; continue; }
        if (k == j) { o[k] = P.xv[k]; continue; }
        if (const double* ck = cached(k)) { o[k] = ck[j]; continue; }
        double s1 = 0.0;
        s1 = penk::sdot(P.cx.data(), P.ri.data(), sc.data(), P.cp[k], P.cp[k + 1]);
        o[k] = (s1 - P.c[j] * P.mw[k] - P.c[k] * P.mw[j] + P.c[j] * P.c[k]) / (P.s[j] * P.s[k]);
      }
      for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) sc[P.ri[e]] = 0.0;
      if (memo) (*memo)[j].assign(o, o + p);
    }
  };
  gauss_cov(P, S, ulam, nlam, ratio, st, keep, out, cb, g0, fill, view);
}

// ------------------------------------------------------------------------------------------------
// Residual operations. The weighted working residual r (r_i = v_i (working response - eta_i))
// and the working weights v are held by the ops; grad(j) = z_j' r, curv(j) = z_j' V z_j and
// move(j, d) applies b_j += d to r.
// ------------------------------------------------------------------------------------------------
// Inner products of several dense standardized columns with one vector, four at a time.
inline void block_grads(const Prob& P, const double* r, const std::vector<int>& js, std::vector<double>& g) {
  const int n = P.n;
  g.resize(js.size());
  size_t t = 0;
  auto z = [&](int j) { return P.Z.data() + static_cast<size_t>(j) * n; };
  for (; t + 4 <= js.size(); t += 4) penk::dot4(r, z(js[t]), z(js[t + 1]), z(js[t + 2]), z(js[t + 3]), n, &g[t]);
  for (; t < js.size(); ++t) g[t] = penk::dot(r, z(js[t]), n);
}

// Dense, squared error: the columns carry sqrt(w), so the weights are implicit (v = 1).
struct DenseSq {
  const Prob& P;
  std::vector<double> r;
  explicit DenseSq(const Prob& P_) : P(P_), r(P_.y) {}
  const double* z(int j) const { return P.Z.data() + static_cast<size_t>(j) * P.n; }
  double grad(int j) const { return penk::dot(z(j), r.data(), P.n); }
  void grads(const std::vector<int>& js, std::vector<double>& g) const { block_grads(P, r.data(), js, g); }
  double curv(int j) const { return P.xv[j]; }
  void move(int j, double d) { penk::axpy(r.data(), -d, z(j), P.n); }
  const double* resid() const { return r.data(); }
  const double* metric() const { return nullptr; }
};

// Dense GLM: standardized columns; weights change with each IRLS step. The sum of the residual
// is kept up to date from the weighted column sums, so the intercept step costs O(1).
struct DenseGlm {
  const Prob& P;
  std::vector<double> r, cv, vz;
  std::vector<int> cver;
  const double* v = nullptr;
  double vsum = 0.0, rs = 0.0;
  int ver = 0;
  explicit DenseGlm(const Prob& P_) : P(P_), r(P_.n, 0.0), cv(P_.p, 0.0), vz(P_.p, 0.0), cver(P_.p, -1) {}
  const double* z(int j) const { return P.Z.data() + static_cast<size_t>(j) * P.n; }
  void set_weights(const double* v_) { v = v_; vsum = penk::sum(v, P.n); rs = penk::sum(r.data(), P.n); ++ver; }
  double grad(int j) const { return penk::dot(z(j), r.data(), P.n); }
  void grads(const std::vector<int>& js, std::vector<double>& g) const { block_grads(P, r.data(), js, g); }
  DenseGlm* src = nullptr;                  // another problem with the same weights: share its sums
  void sums(int j) {
    if (cver[j] == ver) return;
    if (src) { src->sums(j); cv[j] = src->cv[j]; vz[j] = src->vz[j]; cver[j] = ver; return; }
    penk::wsums(v, z(j), P.n, vz[j], cv[j]); cver[j] = ver;
  }
  double curv(int j) { sums(j); return cv[j]; }
  void move(int j, double d) { sums(j); penk::axpy3(r.data(), -d, v, z(j), P.n); rs -= d * vz[j]; }
  void shift(double d0) { penk::axpy(r.data(), -d0, v, P.n); rs -= d0 * vsum; }
  double rsum() const { return rs; }
  void eta(const std::vector<double>& b, double b0, const std::vector<int>& nz, double* e) const {
    std::fill(e, e + P.n, b0);
    for (int j : nz) if (b[j] != 0.0) penk::axpy(e, b[j], z(j), P.n);
  }
  const double* resid() const { return r.data(); }
  const double* metric() const { return nullptr; }
};

// Sparse (squared error with v = w fixed, or GLM): the residual is kept as rt + o v, so that a
// coefficient change touches only the nonzero rows of its column.
struct SparseOps {
  const Prob& P;
  std::vector<double> rt, buf, sv, sv2, vx;
  std::vector<int> sver;
  const double* v = nullptr;
  double o = 0.0, rtsum = 0.0, vsum = 0.0;
  int ver = 0;
  bool flatv = false;                       // equal weights: no per-entry weighted values needed
  explicit SparseOps(const Prob& P_) : P(P_), rt(P_.n, 0.0), buf(P_.n), sv(P_.p, 0.0), sv2(P_.p, 0.0), sver(P_.p, -1) {}
  void set_weights(const double* v_) {
    v = v_; vsum = penk::sum(v, P.n); ++ver; o = 0.0; rtsum = penk::sum(rt.data(), P.n);
    flatv = (v == P.w.data() && P.flat);
    if (!flatv && vx.size() != P.cx.size()) vx.resize(P.cx.size());
  }
  SparseOps* src = nullptr;                 // another problem with the same weights: share its sums
  // the weighted sums of column j and, with unequal weights, its entries times the weights
  void sums(int j) {
    if (sver[j] == ver) return;
    if (src) { src->sums(j); sv[j] = src->sv[j]; sv2[j] = src->sv2[j]; sver[j] = ver; return; }
    double a = 0.0, c = 0.0;
    if (flatv) {
      penk::ssums(P.cx.data(), P.cp[j], P.cp[j + 1], a, c);
      a *= v[0]; c *= v[0];
    } else {
      for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) { const double t = v[P.ri[e]] * P.cx[e]; vx[e] = t; a += t; c += t * P.cx[e]; }
    }
    sv[j] = a; sv2[j] = c; sver[j] = ver;
  }
  const double* wx() const { return src ? src->vx.data() : vx.data(); }
  double grad(int j) {
    double s1 = 0.0;
    s1 = penk::sdot(P.cx.data(), P.ri.data(), rt.data(), P.cp[j], P.cp[j + 1]);
    if (o != 0.0) { sums(j); s1 += o * sv[j]; }
    return (s1 - P.c[j] * (rtsum + o * vsum)) / P.s[j];
  }
  void grads(const std::vector<int>& js, std::vector<double>& g) { g.resize(js.size()); for (size_t t = 0; t < js.size(); ++t) g[t] = grad(js[t]); }
  double curv(int j) {
    sums(j);
    const double c = P.c[j];
    return (sv2[j] - 2.0 * c * sv[j] + c * c * vsum) / (P.s[j] * P.s[j]);
  }
  void move(int j, double d) {
    sums(j);
    const double ds = d / P.s[j];
    const int e0 = P.cp[j], e1 = P.cp[j + 1];
    const int* ri = P.ri.data();
    if (flatv) {
      const double c = ds * v[0];
      const double* cx = P.cx.data();
      for (int e = e0; e < e1; ++e) rt[ri[e]] -= c * cx[e];
    } else {
      const double* t = wx();
      for (int e = e0; e < e1; ++e) rt[ri[e]] -= ds * t[e];
    }
    rtsum -= ds * sv[j];
    o += ds * P.c[j];
  }
  void shift(double d0) { o -= d0; }
  double rsum() const { return rtsum + o * vsum; }
  void eta(const std::vector<double>& b, double b0, const std::vector<int>& nz, double* e) const {
    double base = b0;
    for (int j : nz) if (b[j] != 0.0) base -= b[j] * P.c[j] / P.s[j];
    std::fill(e, e + P.n, base);
    for (int j : nz) {
      if (b[j] == 0.0) continue;
      const double bs = b[j] / P.s[j];
      for (int t = P.cp[j]; t < P.cp[j + 1]; ++t) e[P.ri[t]] += bs * P.cx[t];
    }
  }
  const double* resid() {
    if (o == 0.0) return rt.data();
    for (int i = 0; i < P.n; ++i) buf[i] = rt[i] + o * v[i];
    return buf.data();
  }
  const double* metric() const { return nullptr; }
};

// z_j' r for a vector r of length n (rs = sum of r, used for sparse centring).
inline double zdot(const Prob& P, int j, const double* r, double rs) {
  if (!P.sparse) return penk::dot(P.Z.data() + static_cast<size_t>(j) * P.n, r, P.n);
  double s1 = 0.0;
  s1 = penk::sdot(P.cx.data(), P.ri.data(), r, P.cp[j], P.cp[j + 1]);
  return (s1 - P.c[j] * rs) / P.s[j];
}

inline double* resid_store(DenseGlm& o) { return o.r.data(); }
inline double* resid_store(SparseOps& o) { return o.rt.data(); }

// Strong rule with bounds: a predictor whose bound on |z_j' r| at the previous solution is below
// the cut is discarded without an inner product; the others are checked exactly. When the bounds
// are too loose to be useful, every inner product is recomputed (which also tightens later bounds).
template <class Gr>
inline void strong_set(Screen& K, const double* r, const Prob& P, const Settings& S, double cut,
                       std::vector<char>& work, Gr grad, const std::function<void(int)>& enter) {
  double dr = K.drift(r);
  int outside = 0, flagged = 0;
  for (int j = 0; j < P.p; ++j) {
    if (!P.use[j] || work[j]) continue;
    ++outside;
    if (K.g0[j] + (*K.nrm)[j] * dr > cut * S.pf[j]) ++flagged;
  }
  if (dr > 0 && 4 * flagged > outside) { K.reset(r, work, P.use, grad); dr = 0.0; }
  for (int j = 0; j < P.p; ++j) {
    if (!P.use[j] || work[j]) continue;
    const double t = cut * S.pf[j];
    if (K.g0[j] + (*K.nrm)[j] * dr <= t) continue;
    if (dr == 0.0 || std::fabs(grad(j)) > t) enter(j);
  }
}

// ------------------------------------------------------------------------------------------------
// Squared error by residual updates (many predictors).
// ------------------------------------------------------------------------------------------------
template <class Ops, class CB>
void gauss_naive(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
                 const Start* st, bool keep, Path& out, CB cb, Ops& ops) {
  const int p = P.p;
  std::vector<double> lo, hi, b(p, 0.0);
  std::vector<char> work(p, 0);
  std::vector<int> W;
  Ever E; E.init(p, S.pmax);
  auto enter = [&](int j) { if (!work[j]) { work[j] = 1; W.push_back(j); } };
  const double scale = P.ys;
  double rsq = 0.0;
  if (st) for (int j = 0; j < p; ++j) if (st->b[j] != 0.0 && P.use[j]) { enter(j); E.add(j); b[j] = st->b[j]; ops.move(j, b[j]); }
  if (st) {
    const double* r = ops.resid();
    double ss = 0.0;
    if (P.sparse) for (int i = 0; i < P.n; ++i) ss += P.w[i] * (r[i] / P.w[i]) * (r[i] / P.w[i]);
    else for (int i = 0; i < P.n; ++i) ss += r[i] * r[i];
    rsq = P.yv - ss;
  }
  Screen K;
  K.init(P.znorm, P.n, ops.metric());
  auto grad = [&](int j) { return ops.grad(j); };
  K.reset(ops.resid(), work, P.use, grad);
  double lmax = st ? 0.0 : lambda_max(P, S, [&](int j) { return K.g0[j]; });
  Grid G = make_grid(ulam, nlam, ratio, lmax, scale);
  if (!G.user) out.lmax = lmax * scale;
  std_limits(P, S, lo, hi, scale);
  Thr T; T.alpha = S.alpha; T.pf = &S.pf;
  const double thr = 0.1 * S.thresh * P.yv;
  long npass = 0;
  double lprev = st ? st->lam : (G.user ? std::max(lmax, G.lam.empty() ? 0.0 : G.lam[0]) : G.lam[0]);
  if (st && !G.user) lprev = G.lam[0];
  auto update = [&](int j, double& dmax) {
    const double gj = ops.grad(j);
    const double bj = b[j];
    if (bj == 0.0 && std::fabs(gj) <= T.l1(j) && lo[j] <= 0 && hi[j] >= 0) return;
    const double a = ops.curv(j);
    const double nb = solve1(gj + a * bj, a, T.l1(j), T.l2(j), S.penalty, S.gamma, lo[j], hi[j]);
    if (nb == bj) return;
    const double d = nb - bj;
    b[j] = nb;
    if (nb != 0.0) E.add(j);
    rsq += d * (2.0 * gj - d * a);
    dmax = std::max(dmax, a * d * d);
    ops.move(j, d);
  };
  std::vector<int> A, zer;
  std::vector<double> gz;
  for (int m = 0; m < static_cast<int>(G.lam.size()); ++m) {
    const double lam = G.lam[m];
    T.lam = lam;
    try {
      const double cut = S.alpha * strong_cut(lam, lprev);
      strong_set(K, ops.resid(), P, S, cut, work, grad, enter);
      while (true) {
        while (true) {
          double dmax = 0.0;
          ++npass;
          zer.clear();
          for (int j : W) { if (b[j] != 0.0 || !(lo[j] <= 0 && hi[j] >= 0)) update(j, dmax); else zer.push_back(j); }
          if (!zer.empty()) {
            ops.grads(zer, gz);
            for (size_t t = 0; t < zer.size(); ++t) if (std::fabs(gz[t]) > T.l1(zer[t])) update(zer[t], dmax);
          }
          if (dmax < thr) break;
          A.clear();
          for (int j : W) if (b[j] != 0.0) A.push_back(j);
          while (true) {
            double da = 0.0;
            ++npass;
            for (int j : A) update(j, da);
            if (da < thr) break;
            if (npass > S.maxit) throw StopMaxit();
          }
          if (npass > S.maxit) throw StopMaxit();
        }
        std::vector<char> before(work);
        const bool found = K.check(ops.resid(), work, P.use, grad, [&](int j) { return T.l1(j); });
        if (!found) break;
        for (int j = 0; j < p; ++j) if (work[j] && !before[j]) W.push_back(j);
      }
    } catch (StopMaxit&) {
      out.err = -(m + 1); out.msg = "convergence not reached within maxit passes"; break;
    } catch (StopPmax&) {
      out.err = -(m + 1); out.msg = "more predictors entered than pmax"; break;
    }
    lprev = lam;
    int df = 0;
    for (int j : W) df += b[j] != 0.0;
    if (!record(P, S, b, 0.0, lam, rsq / P.yv, keep, out, cb, m)) break;
    if (stop_early(S, G, m, out.dev, df)) break;
  }
  out.npass = npass;
}

// ------------------------------------------------------------------------------------------------
// GLMs: an IRLS step forms the quadratic approximation of the log likelihood at the current fit,
// with weights v_i = w_i mu'(eta_i)^2 / V(mu_i) and weighted working residual
// r_i = w_i mu'(eta_i) (y_i - mu_i) / V(mu_i); coordinate descent minimizes the penalized
// approximation; the weights are then recomputed. A step that raises the penalized objective
// is halved. Converged when an IRLS step moves no coefficient by more than the threshold
// (relative to the null deviance) and the optimality conditions hold outside the working set.
// ------------------------------------------------------------------------------------------------
// The log-likelihood part of a GLM fit: the null intercept, and at a linear predictor the
// deviance and (full = true) the working weights and the weighted working residual, in one pass
// (one exponential and one logarithm per observation for the canonical binomial and Poisson).
struct GlmLik {
  static constexpr bool intercept = true;
  const Prob& P;
  const Settings& S;
  Fam F;
  int kind;
  double sat = 0.0;                         // saturated part of the deviance
  std::vector<double> mu, tA, tB;
  GlmLik(const Prob& P_, const Settings& S_) : P(P_), S(S_), F(make_fam(S_)), mu(P_.n) {
    kind = (S.family == BINOM) ? 1 : (S.family == POIS ? 2 : 0);
    const double* y = P.y.data();
    const double* w = P.w.data();
    for (int i = 0; i < P.n; ++i) {
      if (kind == 1) { if (y[i] > 0 && y[i] < 1) sat += w[i] * (y[i] * std::log(y[i]) + (1 - y[i]) * std::log(1 - y[i])); }
      else if (kind == 2) { if (y[i] > 0) sat += w[i] * y[i] * (std::log(y[i]) - 1.0); }
    }
  }
  // null model: intercept by Newton steps (closed form for canonical links without offsets)
  void init_null(bool intr, double& b0) {
    const int n = P.n;
    const double* y = P.y.data();
    const double* w = P.w.data();
    const bool hasoff = !P.off.empty();
    double ybar = 0.0;
    for (int i = 0; i < n; ++i) ybar += w[i] * y[i];
    if (F.var == VBIN && (ybar <= S.pmin || ybar >= 1.0 - S.pmin)) throw std::runtime_error("a training set has only one class");
    if (F.var != VCONST && F.var != VBIN && !(ybar > 0)) throw std::runtime_error("all responses are zero in a training set");
    b0 = 0.0;
    if (!intr) return;
    b0 = F.linkfun(ybar);
    if (hasoff || !F.canonical()) {
      for (int it = 0; it < 100; ++it) {
        double sg = 0.0, sh = 0.0;
        for (int i = 0; i < n; ++i) {
          const double et = b0 + (hasoff ? P.off[i] : 0.0), m = F.mu(et), dm = F.dmu(et), vv = F.variance(m);
          sg += w[i] * dm * (y[i] - m) / vv; sh += w[i] * dm * dm / vv;
        }
        const double d = sg / sh;
        b0 += d;
        if (std::fabs(d) < 1e-13 * (1.0 + std::fabs(b0))) break;
      }
    }
  }
  double eval(const double* eta, bool full, double* v, double* r) {
    const int n = P.n;
    const double* y = P.y.data();
    const double* w = P.w.data();
    double d = 0.0;
    if (kind == 1) {
      const double lo_p = S.pmin, hi_p = 1.0 - S.pmin;
      tA.resize(n); tB.resize(n);
      for (int i = 0; i < n; ++i) tA[i] = -std::fabs(eta[i]);
      penk::vexp(tA.data(), tA.data(), n);                 // e = exp(-|eta|)
      penk::vlog1p(tA.data(), tB.data(), n);               // log(1 + e)
      for (int i = 0; i < n; ++i) {
        const double et = eta[i];
        const double e = tA[i], l1e = tB[i];
        const double m = et >= 0 ? 1.0 / (1.0 + e) : e / (1.0 + e);
        const double lmu = et >= 0 ? -l1e : et - l1e, l1mu = et >= 0 ? -et - l1e : -l1e;
        d -= w[i] * (y[i] * lmu + (1.0 - y[i]) * l1mu);
        const double mc = std::min(std::max(m, lo_p), hi_p);
        mu[i] = mc;
        if (full) { v[i] = w[i] * mc * (1.0 - mc); r[i] = w[i] * (y[i] - mc); }
      }
      return 2.0 * (d + sat);
    }
    if (kind == 2) {
      tA.resize(n);
      for (int i = 0; i < n; ++i) tA[i] = std::min(eta[i], 700.0);
      penk::vexp(tA.data(), tA.data(), n);
      for (int i = 0; i < n; ++i) {
        const double et = std::min(eta[i], 700.0);
        const double m = tA[i];
        d += w[i] * (m - y[i] * et);
        mu[i] = m;
        if (full) { v[i] = std::max(w[i] * m, 1e-300 * w[i]); r[i] = w[i] * (y[i] - m); }
      }
      return 2.0 * (d + sat);
    }
    for (int i = 0; i < n; ++i) {
      const double m = F.mu(eta[i]);
      mu[i] = m;
      d += w[i] * F.dev(y[i], m);
      if (full) {
        const double dm = F.dmu(eta[i]), vv = F.variance(m);
        v[i] = std::max(w[i] * dm * dm / vv, 1e-300 * w[i]);
        r[i] = w[i] * dm * (y[i] - m) / vv;
      }
    }
    return d;
  }
  // the working weights and weighted residual at the linear predictor of the last evaluation
  // (its mu is kept), without evaluating the likelihood again
  void weights(const double* eta, double* v, double* r) const {
    const int n = P.n;
    const double* y = P.y.data();
    const double* w = P.w.data();
    if (kind == 1) { for (int i = 0; i < n; ++i) { const double m = mu[i]; v[i] = w[i] * m * (1.0 - m); r[i] = w[i] * (y[i] - m); } return; }
    if (kind == 2) { for (int i = 0; i < n; ++i) { const double m = mu[i]; v[i] = std::max(w[i] * m, 1e-300 * w[i]); r[i] = w[i] * (y[i] - m); } return; }
    for (int i = 0; i < n; ++i) {
      const double m = mu[i], dm = F.dmu(eta[i]), vv = F.variance(m);
      v[i] = std::max(w[i] * dm * dm / vv, 1e-300 * w[i]);
      r[i] = w[i] * dm * (y[i] - m) / vv;
    }
  }
  // squared error with the identity link: one weighted least squares problem
  bool quadratic() const { return kind == 0 && F.link == IDENT && F.var == VCONST; }
  // fitted binomial probabilities at their bounds
  bool saturated() const {
    if (F.var != VBIN) return false;
    for (int i = 0; i < P.n; ++i) if (mu[i] <= S.pmin || mu[i] >= 1 - S.pmin) return true;
    return false;
  }
};

// The penalized path of a smooth likelihood by IRLS: each step a penalized weighted least
// squares problem solved by coordinate descent, with step halving on the penalized objective.
template <class Ops, class Lik, class CB>
void glm_path(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
              const Start* st, bool keep, Path& out, CB cb, Ops& ops, Lik& L) {
  const int n = P.n, p = P.p;
  const bool intr = S.intercept && Lik::intercept;
  std::vector<double> lo, hi, b(p, 0.0), bold(p, 0.0);
  std::vector<double> eta(n), v(n), e0(n), eold(n);
  std::vector<char> work(p, 0);
  std::vector<int> W;
  Ever E; E.init(p, S.pmax);
  auto enter = [&](int j) { if (!work[j]) { work[j] = 1; W.push_back(j); } };
  const bool hasoff = !P.off.empty();
  auto offi = [&](int i) { return hasoff ? P.off[i] : 0.0; };
  double b0 = 0.0;
  L.init_null(intr, b0);
  for (int i = 0; i < n; ++i) eta[i] = b0 + offi(i);
  const double dev0 = L.eval(eta.data(), false, nullptr, nullptr);
  out.nulldev = dev0;
  // with a start, the fit begins there
  if (st) {
    b0 = (st->b0.empty() || !intr) ? b0 : st->b0[0];
    for (int j = 0; j < p; ++j) if (st->b[j] != 0.0 && P.use[j]) { enter(j); E.add(j); b[j] = st->b[j]; }
  }
  std::vector<int> nzl;
  // linear predictor from the coefficients
  auto refresh_eta = [&]() {
    nzl.clear();
    for (int j : W) if (b[j] != 0.0) nzl.push_back(j);
    ops.eta(b, b0, nzl, e0.data());
    for (int i = 0; i < n; ++i) eta[i] = e0[i] + offi(i);
  };
  double dev_cur = 0.0;
  auto evaluate = [&](bool full) {
    double* r = full ? resid_store(ops) : nullptr;
    const double d = L.eval(eta.data(), full, v.data(), r);
    if (full) ops.set_weights(v.data());
    dev_cur = d;
    return d;
  };
  refresh_eta();
  evaluate(true);
  Screen K;
  K.init(P.znorm, n, nullptr);
  auto grad = [&](int j) { return ops.grad(j); };
  K.reset(ops.resid(), work, P.use, grad);
  const double lmax = st ? 0.0 : lambda_max(P, S, [&](int j) { return K.g0[j]; });
  Grid G = make_grid(ulam, nlam, ratio, lmax, 1.0);
  if (!G.user) out.lmax = lmax;
  std_limits(P, S, lo, hi);
  Thr T; T.alpha = S.alpha; T.pf = &S.pf;
  const double thr = 0.1 * S.thresh * dev0;
  long npass = 0;
  double lprev = st ? st->lam : (G.user ? std::max(lmax, G.lam.empty() ? 0.0 : G.lam[0]) : G.lam[0]);
  if (st && !G.user) lprev = G.lam[0];
  auto penalty_value = [&]() {
    double s = 0.0;
    for (int j : W) if (b[j] != 0.0) s += pen_value(b[j], T.l1(j), S.penalty, S.gamma) + 0.5 * T.l2(j) * b[j] * b[j];
    return s;
  };
  auto update = [&](int j, double& dmax) {
    const double gj = ops.grad(j);
    const double bj = b[j];
    if (bj == 0.0 && std::fabs(gj) <= T.l1(j) && lo[j] <= 0 && hi[j] >= 0) return;
    const double a = ops.curv(j);
    const double nb = solve1(gj + a * bj, a, T.l1(j), T.l2(j), S.penalty, S.gamma, lo[j], hi[j]);
    if (nb == bj) return;
    const double d = nb - bj;
    b[j] = nb;
    if (nb != 0.0) E.add(j);
    dmax = std::max(dmax, a * d * d);
    ops.move(j, d);
  };
  // A pass over a set: nonzero coefficients first; the gradients of the zero ones are then
  // computed together (four columns per read of the residual), and only those that violate
  // their condition are updated. Convergence needs a pass without changes, at which point these
  // gradients are exact.
  std::vector<int> zer;
  std::vector<double> gz;
  auto sweep = [&](const std::vector<int>& set) {
    double dmax = 0.0;
    ++npass;
    zer.clear();
    for (int j : set) { if (b[j] != 0.0 || !(lo[j] <= 0 && hi[j] >= 0)) update(j, dmax); else zer.push_back(j); }
    if (!zer.empty()) {
      ops.grads(zer, gz);
      for (size_t t = 0; t < zer.size(); ++t) if (std::fabs(gz[t]) > T.l1(zer[t])) update(zer[t], dmax);
    }
    if (intr) {
      const double d = ops.rsum() / ops.vsum;
      if (d != 0.0) { b0 += d; dmax = std::max(dmax, ops.vsum * d * d); ops.shift(d); }
    }
    return dmax;
  };
  std::vector<int> A;
  bool saturated = false, sat_stop = false;
  for (int m = 0; m < static_cast<int>(G.lam.size()); ++m) {
    const double lam = G.lam[m];
    T.lam = lam;
    try {
      const double cut = S.alpha * strong_cut(lam, lprev);
      strong_set(K, ops.resid(), P, S, cut, work, grad, enter);
      double fobj = 0.5 * dev_cur + penalty_value();
      while (true) {
        // one IRLS step: penalized weighted least squares by coordinate descent
        const double b0old = b0;
        for (int j : W) bold[j] = b[j];
        eold = eta;
        while (sweep(W) >= thr) {
          A.clear();
          for (int j : W) if (b[j] != 0.0) A.push_back(j);
          while (sweep(A) >= thr) if (npass > S.maxit) throw StopMaxit();
          if (npass > S.maxit) throw StopMaxit();
        }
        refresh_eta();
        // step halving if the penalized objective rose (eta is linear in the coefficients)
        double fnew = 0.5 * evaluate(false) + penalty_value();
        bool halved = false;
        for (int h = 0; h < 30 && fnew > fobj + 1e-12 * std::fabs(fobj); ++h) {
          b0 = 0.5 * (b0 + b0old);
          for (int j : W) b[j] = 0.5 * (b[j] + bold[j]);
          for (int i = 0; i < n; ++i) eta[i] = 0.5 * (eta[i] + eold[i]);
          fnew = 0.5 * evaluate(false) + penalty_value();
          halved = true;
        }
        fobj = fnew;
        double step = 0.0;
        L.weights(eta.data(), v.data(), resid_store(ops));     // at the eta just evaluated
        ops.set_weights(v.data());
        // curvature-weighted change of the step
        {
          double ds = (b0 - b0old) * (b0 - b0old) * ops.vsum;
          for (int j : W) { const double d = b[j] - bold[j]; if (d != 0.0) ds = std::max(ds, ops.curv(j) * d * d); }
          step = ds;
        }
        if (L.saturated()) saturated = true;
        if (npass > S.maxit) throw StopMaxit();
        (void)halved;
        // with a nonconvex penalty a GLM can run to separation (the penalty is flat past gamma
        // lambda): the path stops where the deviance ratio passes 0.99 (as ncvreg)
        if (S.penalty != ENET && S.family != GAUSS && 1.0 - dev_cur / dev0 > std::min(0.99, S.devmax)) { sat_stop = true; break; }

        if (step >= thr) continue;
        std::vector<char> before(work);
        const bool found = K.check(ops.resid(), work, P.use, grad, [&](int j) { return T.l1(j); });
        if (!found) break;
        for (int j = 0; j < p; ++j) if (work[j] && !before[j]) W.push_back(j);
      }
    } catch (StopMaxit&) {
      out.err = -(m + 1); out.msg = "convergence not reached within maxit passes"; break;
    } catch (StopPmax&) {
      out.err = -(m + 1); out.msg = "more predictors entered than pmax"; break;
    }
    if (sat_stop) {
      out.msg = "the fit saturates (deviance ratio above 0.99) below the last penalty reported";
      break;
    }
    lprev = lam;
    const double dr = 1.0 - dev_cur / dev0;
    int df = 0;
    for (int j : W) df += b[j] != 0.0;
    if (!record(P, S, b, b0, lam, dr, keep, out, cb, m)) break;
    if (stop_early(S, G, m, out.dev, df)) break;
    if (saturated && !G.user && m + 1 >= S.mnlam) break;
  }
  out.npass = npass;
}

}  // namespace pen

#endif

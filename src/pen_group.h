// Group penalties for the penalized-regression engine: group lasso, group MCP and group SCAD on
// groups orthonormalized with respect to the observation weights (Yuan and Lin 2006; Breheny and
// Huang 2015), and the sparse group lasso (Simon, Friedman, Hastie and Tibshirani 2013) on the
// standardized columns. Written from the papers.
//
// Each IRLS step is a penalized weighted least squares problem, solved by block coordinate
// descent. A group's block of the weighted Gram matrix is bounded by its largest eigenvalue L_g,
// which gives a closed-form block step (exact for squared error on orthonormal groups, where the
// block is the identity); steps that raise the objective are halved, as in the ungrouped path.
#ifndef OMNIREG_PEN_GROUP_H
#define OMNIREG_PEN_GROUP_H

#include <RcppEigen.h>
#include "pen_solve.h"

namespace pen {

struct GroupSpec {
  std::vector<int> gid;               // group of each column, 0..G-1
  std::vector<double> mult;           // penalty multiplier of each group (0: unpenalized)
  bool ortho = true;                  // orthonormalize the groups (not for the sparse group lasso)
  double tau = 0.0;                   // sparse group lasso: share of the l1 part
};

// The design the path works on: each group's usable columns, transformed to orthonormal ones
// (Z_g T_g with Z_g' W Z_g T_g = T_g^{-T}), as contiguous blocks.
struct GroupDesign {
  int G = 0;
  std::vector<int> gs, ge;            // block of each group
  std::vector<std::vector<int>> cols; // original columns of each group
  std::vector<Eigen::MatrixXd> T;     // standardized coefficients = T_g theta_g
  std::vector<double> fro;            // Frobenius norm of each block (plain inner product)
  std::vector<double> mult;
};

inline void group_design(const Prob& P, const Settings& S, const GroupSpec& GS, Prob& Q, GroupDesign& D) {
  const int n = P.n, p = P.p;
  int G = 0;
  for (int j = 0; j < p; ++j) G = std::max(G, GS.gid[j] + 1);
  D.G = G;
  D.cols.assign(G, {});
  for (int j = 0; j < p; ++j) if (P.use[j]) D.cols[GS.gid[j]].push_back(j);
  D.mult = GS.mult;
  // standardized column j as a dense vector
  std::vector<double> tmp(n);
  auto column = [&](int j, double* out) {
    if (!P.sparse) { const double* z = P.Z.data() + static_cast<size_t>(j) * n; std::copy(z, z + n, out); return; }
    std::fill(out, out + n, -P.c[j] / P.s[j]);
    for (int e = P.cp[j]; e < P.cp[j + 1]; ++e) out[P.ri[e]] += P.cx[e] / P.s[j];
  };
  std::vector<double> Zt;
  D.gs.assign(G, 0); D.ge.assign(G, 0); D.T.assign(G, Eigen::MatrixXd());
  int q = 0;
  for (int g = 0; g < G; ++g) {
    const int k = static_cast<int>(D.cols[g].size());
    D.gs[g] = q;
    if (k == 0) { D.ge[g] = q; continue; }
    Eigen::MatrixXd Zg(n, k);
    for (int t = 0; t < k; ++t) column(D.cols[g][t], Zg.col(t).data());
    Eigen::MatrixXd Tg;
    if (GS.ortho) {
      Eigen::MatrixXd Wz = Zg;
      for (int i = 0; i < n; ++i) Wz.row(i) *= P.w[i];
      Eigen::MatrixXd Gm = Zg.transpose() * Wz;
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Gm);
      const Eigen::VectorXd ev = es.eigenvalues();
      const double emax = ev.maxCoeff();
      int r = 0;
      for (int t = 0; t < k; ++t) if (ev[t] > 1e-10 * emax && ev[t] > 0) ++r;
      Tg.resize(k, r);
      int c = 0;
      for (int t = 0; t < k; ++t) if (ev[t] > 1e-10 * emax && ev[t] > 0) { Tg.col(c) = es.eigenvectors().col(t) / std::sqrt(ev[t]); ++c; }
    } else {
      Tg = Eigen::MatrixXd::Identity(k, k);
    }
    Eigen::MatrixXd Zn = Zg * Tg;
    const int r = static_cast<int>(Tg.cols());
    Zt.insert(Zt.end(), Zn.data(), Zn.data() + static_cast<size_t>(n) * r);
    D.T[g] = Tg;
    q += r;
    D.ge[g] = q;
  }
  if (q == 0) throw std::runtime_error("no predictor varies in a training set");
  Q = Prob();
  Q.n = n; Q.p = q; Q.sparse = false; Q.q = 1;
  Q.Z = std::move(Zt);
  Q.w = P.w; Q.flat = P.flat; Q.y = P.y; Q.off = P.off;
  Q.c.assign(q, 0.0); Q.s.assign(q, 1.0); Q.use.assign(q, 1); Q.xv.assign(q, 0.0); Q.znorm.assign(q, 0.0);
  Q.nusable = q;
  Q.tstop = P.tstop; Q.tstart = P.tstart; Q.status = P.status; Q.strata = P.strata; Q.counting = P.counting; Q.ties = P.ties;
  for (int j = 0; j < q; ++j) {
    const double* z = Q.Z.data() + static_cast<size_t>(j) * n;
    Q.xv[j] = penk::dot3(Q.w.data(), z, z, n);
    Q.znorm[j] = std::sqrt(penk::dot(z, z, n));
  }
  D.fro.assign(G, 0.0);
  for (int g = 0; g < G; ++g) {
    double f = 0.0;
    for (int j = D.gs[g]; j < D.ge[g]; ++j) f += Q.znorm[j] * Q.znorm[j];
    D.fro[g] = std::sqrt(f);
  }
  (void)S;
}

// lambda at which a sparse-group-lasso group with gradient g leaves zero:
// || soft(g, lam tau pf) || = lam (1 - tau) m
inline double sgl_entry(const double* g, const double* pf, int k, double tau, double m) {
  double gm = 0.0;
  for (int t = 0; t < k; ++t) gm = std::max(gm, std::fabs(g[t]) / std::max(pf[t] * tau, 1e-300));
  auto f = [&](double lam) {
    double s = 0.0;
    for (int t = 0; t < k; ++t) { const double v = soft(g[t], lam * tau * pf[t]); s += v * v; }
    return std::sqrt(s) - lam * (1.0 - tau) * m;
  };
  double lo = 0.0, hi = 1.0;
  while (f(hi) > 0 && hi < 1e300) hi *= 2.0;
  if (tau > 0) hi = std::min(hi, gm);
  for (int it = 0; it < 200 && hi - lo > 1e-15 * hi; ++it) { const double mid = 0.5 * (lo + hi); if (f(mid) > 0) lo = mid; else hi = mid; }
  return hi;
}

template <class Ops, class Lik, class CB>
void group_path(const Prob& P0, const Prob& Q, const GroupDesign& D, const GroupSpec& GS, const Settings& S,
                const std::vector<double>& ulam, int nlam, double ratio, bool keep, Path& out, CB cb, Ops& ops, Lik& L) {
  const int n = Q.n, q = Q.p, G = D.G, p0 = P0.p;
  const bool intr = S.intercept && Lik::intercept;
  const bool sgl = !GS.ortho;
  const double tau = GS.tau;
  std::vector<double> th(q, 0.0), thold(q, 0.0), eta(n), v(n), e0(n), eold(n);
  std::vector<char> work(G, 0);
  std::vector<int> W;
  auto enter = [&](int g) { if (!work[g]) { work[g] = 1; W.push_back(g); } };
  for (int g = 0; g < G; ++g) if (D.ge[g] > D.gs[g] && !(D.mult[g] > 0)) enter(g);   // unpenalized groups
  const bool hasoff = !Q.off.empty();
  auto offi = [&](int i) { return hasoff ? Q.off[i] : 0.0; };
  double b0 = 0.0;
  L.init_null(intr, b0);
  for (int i = 0; i < n; ++i) eta[i] = b0 + offi(i);
  const double dev0 = L.eval(eta.data(), false, nullptr, nullptr);
  out.nulldev = dev0;
  std::vector<int> nzl;
  auto refresh_eta = [&]() {
    nzl.clear();
    for (int g : W) for (int j = D.gs[g]; j < D.ge[g]; ++j) if (th[j] != 0.0) nzl.push_back(j);
    ops.eta(th, b0, nzl, e0.data());
    for (int i = 0; i < n; ++i) eta[i] = e0[i] + offi(i);
  };
  double dev_cur = 0.0;
  int wver = 0;
  auto evaluate = [&](bool full) {
    double* r = full ? resid_store(ops) : nullptr;
    const double d = L.eval(eta.data(), full, v.data(), r);
    if (full) { ops.set_weights(v.data()); ++wver; }
    dev_cur = d;
    return d;
  };
  // the bound L_g: the largest eigenvalue of the group's block of Z' V Z, per weight version
  std::vector<double> Lg(G, 1.0);
  std::vector<int> lver(G, -1);
  auto bound = [&](int g) {
    if (lver[g] == wver) return Lg[g];
    const int a = D.gs[g], k = D.ge[g] - a;
    if (k == 1) Lg[g] = ops.curv(a);
    else {
      Eigen::MatrixXd H(k, k);
      for (int s = 0; s < k; ++s) {
        H(s, s) = ops.curv(a + s);
        const double* zs = Q.Z.data() + static_cast<size_t>(a + s) * n;
        for (int t = s + 1; t < k; ++t) H(s, t) = H(t, s) = penk::dot3(v.data(), zs, Q.Z.data() + static_cast<size_t>(a + t) * n, n);
      }
      Lg[g] = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(H, Eigen::EigenvaluesOnly).eigenvalues().maxCoeff();
    }
    Lg[g] = std::max(Lg[g], 1e-300);
    lver[g] = wver;
    return Lg[g];
  };
  refresh_eta();
  evaluate(true);
  // gradients of a group
  std::vector<double> gg(q);
  auto ggrad = [&](int g) { for (int j = D.gs[g]; j < D.ge[g]; ++j) gg[j] = ops.grad(j); };
  // the norm that decides whether a zero group stays zero, at penalty level lam1 (the l1 part)
  auto znorm_g = [&](int g, double lam1) {
    double s = 0.0;
    for (int j = D.gs[g]; j < D.ge[g]; ++j) { const double t = sgl ? soft(gg[j], lam1 * tau * S.pf[D.cols[g][j - D.gs[g]]]) : gg[j]; s += t * t; }
    return std::sqrt(s);
  };
  // largest penalty: every penalized group zero
  double lmax = 0.0;
  for (int g = 0; g < G; ++g) {
    if (D.ge[g] == D.gs[g] || !(D.mult[g] > 0)) continue;
    ggrad(g);
    if (sgl) {
      std::vector<double> pfg;
      for (int c : D.cols[g]) pfg.push_back(S.pf[c]);
      lmax = std::max(lmax, sgl_entry(gg.data() + D.gs[g], pfg.data(), D.ge[g] - D.gs[g], tau, D.mult[g]));
    } else {
      lmax = std::max(lmax, znorm_g(g, 0.0) / (D.mult[g] * std::max(S.alpha, 1e-3)));
    }
  }
  Grid Gd = make_grid(ulam, nlam, ratio, lmax, 1.0);
  if (!Gd.user) out.lmax = lmax;
  const double thr = 0.1 * S.thresh * dev0;
  long npass = 0;
  double lam = 0.0, lprev = Gd.user ? std::max(lmax, Gd.lam.empty() ? 0.0 : Gd.lam[0]) : Gd.lam[0];
  // penalty of group g at level lam
  auto gl1 = [&](int g) { return sgl ? lam * (1.0 - tau) * D.mult[g] : lam * S.alpha * D.mult[g]; };
  auto gl2 = [&](int g) { return sgl ? 0.0 : lam * (1.0 - S.alpha) * D.mult[g]; };
  auto penalty_value = [&]() {
    double s = 0.0;
    for (int g : W) {
      double sq = 0.0, a1 = 0.0;
      for (int j = D.gs[g]; j < D.ge[g]; ++j) { sq += th[j] * th[j]; if (sgl) a1 += S.pf[D.cols[g][j - D.gs[g]]] * std::fabs(th[j]); }
      if (sq == 0.0) continue;
      const double nr = std::sqrt(sq);
      s += pen_value(nr, gl1(g), sgl ? ENET : S.penalty, S.gamma) + 0.5 * gl2(g) * sq;
      if (sgl) s += lam * tau * a1;
    }
    return s;
  };
  std::vector<double> u(q);
  auto update = [&](int g, double& dmax) {
    const int a = D.gs[g], e = D.ge[g];
    ggrad(g);
    bool allzero = true;
    for (int j = a; j < e; ++j) allzero = allzero && th[j] == 0.0;
    const double l1 = gl1(g), l2 = gl2(g);
    if (allzero && D.mult[g] > 0 && znorm_g(g, lam) <= l1) return;
    const double Lb = bound(g);
    double nu = 0.0;
    for (int j = a; j < e; ++j) {
      u[j] = gg[j] + Lb * th[j];
      if (sgl) u[j] = soft(u[j], lam * tau * S.pf[D.cols[g][j - a]]);
      nu += u[j] * u[j];
    }
    nu = std::sqrt(nu);
    double f = 0.0;                         // new coefficients: f * u
    if (nu > 0) {
      if (sgl) f = nu > l1 ? (1.0 - l1 / nu) / Lb : 0.0;
      else f = solve1(nu, Lb, l1, l2, S.penalty, S.gamma, -INF, INF) / nu;
    }
    for (int j = a; j < e; ++j) {
      const double nb = f * u[j], d = nb - th[j];
      if (d == 0.0) continue;
      th[j] = nb;
      dmax = std::max(dmax, Lb * d * d);
      ops.move(j, d);
    }
  };
  auto sweep = [&](const std::vector<int>& set) {
    double dmax = 0.0;
    ++npass;
    for (int g : set) update(g, dmax);
    if (intr) {
      const double d0 = ops.rsum() / ops.vsum;
      if (d0 != 0.0) { b0 += d0; dmax = std::max(dmax, ops.vsum * d0 * d0); ops.shift(d0); }
    }
    return dmax;
  };
  // screening outside the working set with bounds on the gradient drift: reference gradients G0
  // (raw, so that the sparse group lasso's thresholded norm can be taken at any level)
  std::vector<double> G0(q, 0.0), r0(n);
  bool have_ref = false;
  auto drift = [&]() {
    const double* r = ops.resid();
    double s2 = 0.0;
    for (int i = 0; i < n; ++i) { const double d = r[i] - r0[i]; s2 += d * d; }
    return std::sqrt(s2);
  };
  auto reset_ref = [&]() {
    const double* r = ops.resid();
    std::copy(r, r + n, r0.begin());
    for (int g = 0; g < G; ++g) if (!work[g] && D.ge[g] > D.gs[g]) { ggrad(g); for (int j = D.gs[g]; j < D.ge[g]; ++j) G0[j] = gg[j]; }
    have_ref = true;
  };
  auto ref_norm = [&](int g, double lam1) {
    double s2 = 0.0;
    for (int j = D.gs[g]; j < D.ge[g]; ++j) { const double t = sgl ? soft(G0[j], lam1 * tau * S.pf[D.cols[g][j - D.gs[g]]]) : G0[j]; s2 += t * t; }
    return std::sqrt(s2);
  };
  // enters the groups whose condition fails at level lamc; returns whether any did
  auto screen = [&](double lamc) {
    double dr = have_ref ? drift() : INF;
    int cand = 0, open = 0;
    for (int g = 0; g < G; ++g) {
      if (work[g] || D.ge[g] == D.gs[g]) continue;
      ++cand;
      const double t = sgl ? lamc * (1.0 - tau) * D.mult[g] : lamc * S.alpha * D.mult[g];
      if (!(dr < INF) || ref_norm(g, lamc) + D.fro[g] * dr > t) ++open;
    }
    if (4 * open > cand || !(dr < INF)) { reset_ref(); dr = 0.0; }
    bool found = false;
    for (int g = 0; g < G; ++g) {
      if (work[g] || D.ge[g] == D.gs[g]) continue;
      const double t = sgl ? lamc * (1.0 - tau) * D.mult[g] : lamc * S.alpha * D.mult[g];
      if (dr > 0 && ref_norm(g, lamc) + D.fro[g] * dr <= t) continue;
      double zn;
      if (dr == 0.0) { for (int j = D.gs[g]; j < D.ge[g]; ++j) gg[j] = G0[j]; zn = ref_norm(g, lamc); }
      else { ggrad(g); zn = znorm_g(g, lamc); }
      if (zn > t) { enter(g); found = true; }
    }
    return found;
  };
  std::vector<int> A;
  bool saturated = false;
  for (int m = 0; m < static_cast<int>(Gd.lam.size()); ++m) {
    lam = Gd.lam[m];
    try {
      screen(strong_cut(lam, lprev));
      double fobj = 0.5 * dev_cur + penalty_value();
      while (true) {
        const double b0old = b0;
        for (int g : W) for (int j = D.gs[g]; j < D.ge[g]; ++j) thold[j] = th[j];
        eold = eta;
        while (sweep(W) >= thr) {
          A.clear();
          for (int g : W) { bool nz = false; for (int j = D.gs[g]; j < D.ge[g]; ++j) nz = nz || th[j] != 0.0; if (nz || !(D.mult[g] > 0)) A.push_back(g); }
          while (sweep(A) >= thr) if (npass > S.maxit) throw StopMaxit();
          if (npass > S.maxit) throw StopMaxit();
        }
        if (L.quadratic()) {
          // squared error: the coordinate descent residual is exact; the deviance follows from it
          const double* r = ops.resid();
          double d = 0.0;
          for (int i = 0; i < n; ++i) if (Q.w[i] > 0) d += r[i] * r[i] / Q.w[i];
          dev_cur = d;
          if (!screen(lam)) break;
          continue;
        }
        refresh_eta();
        double fnew = 0.5 * evaluate(false) + penalty_value();
        for (int h = 0; h < 30 && fnew > fobj + 1e-12 * std::fabs(fobj); ++h) {
          b0 = 0.5 * (b0 + b0old);
          for (int g : W) for (int j = D.gs[g]; j < D.ge[g]; ++j) th[j] = 0.5 * (th[j] + thold[j]);
          for (int i = 0; i < n; ++i) eta[i] = 0.5 * (eta[i] + eold[i]);
          fnew = 0.5 * evaluate(false) + penalty_value();
        }
        fobj = fnew;
        L.weights(eta.data(), v.data(), resid_store(ops));
        ops.set_weights(v.data()); ++wver;
        double step = (b0 - b0old) * (b0 - b0old) * ops.vsum;
        for (int g : W) {
          double d2 = 0.0;
          for (int j = D.gs[g]; j < D.ge[g]; ++j) { const double d = th[j] - thold[j]; d2 += d * d; }
          if (d2 > 0) step = std::max(step, bound(g) * d2);
        }
        if (L.saturated()) saturated = true;
        if (npass > S.maxit) throw StopMaxit();
        if (step >= thr) continue;
        if (!screen(lam)) break;
      }
    } catch (StopMaxit&) {
      out.err = -(m + 1); out.msg = "convergence not reached within maxit passes"; break;
    }
    lprev = lam;
    // back to the standardized columns, then the original scale
    std::vector<double> b(p0, 0.0);
    for (int g = 0; g < G; ++g) {
      const int a = D.gs[g], k = D.ge[g] - a;
      if (k == 0) continue;
      bool nz = false;
      for (int j = a; j < a + k; ++j) nz = nz || th[j] != 0.0;
      if (!nz) continue;
      Eigen::Map<const Eigen::VectorXd> tg(th.data() + a, k);
      Eigen::VectorXd bg = D.T[g] * tg;
      for (size_t t = 0; t < D.cols[g].size(); ++t) b[D.cols[g][t]] = bg[t];
    }
    const double dr = 1.0 - dev_cur / dev0;
    int df = 0;
    for (int j = 0; j < p0; ++j) df += b[j] != 0.0;
    if (keep) {
      const size_t o = out.beta.size();
      out.beta.resize(o + p0);
      double a0;
      to_original(P0, S, b.data(), b0, 0.0, 1.0, out.beta.data() + o, a0);
      out.a0.push_back(a0);
    }
    out.lambda.push_back(lam);
    out.dev.push_back(dr);
    out.df.push_back(df);
    out.nfit++;
    if (!cb(m, b, b0)) break;
    if (stop_early(S, Gd, m, out.dev, df)) break;
    if (saturated && !Gd.user && m + 1 >= S.mnlam) break;
  }
  out.npass = npass;
}

}  // namespace pen

#endif

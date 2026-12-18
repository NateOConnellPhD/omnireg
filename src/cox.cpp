// Cox proportional hazards: partial likelihood with Breslow or Efron ties, strata, counting-process
// (start, stop] data, case weights and offsets; random effects b = Lambda u enter the linear predictor
// through a sparse design, and the mode of the penalized partial likelihood PL(beta, Lambda u) - u'u / 2
// is found by Newton's method (the Laplace approximation of coxme).
#include <RcppEigen.h>
#include <algorithm>
#include <numeric>
#include <cmath>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;
typedef Eigen::SparseMatrix<double> SpMat;

struct CoxData {
  int n = 0, p = 0, q = 0;
  bool efron = true;
  std::vector<double> start, stop, wt, off;
  std::vector<int> ev, strat;
  Mat X;                                    // n x p
  std::vector<int> zp, zi;                  // CSR rows of Z (n + 1 pointers), column indices
  std::vector<double> zx;
  std::vector<int> sb, ord1, ord2;          // stratum boundaries; by stop desc; by start desc
};

// one sweep over the risk sets. eta: linear predictor (offset included). Outputs filled when requested.
struct CoxOut {
  double ll = 0, shift = 0;
  Vec g;                                    // gradient, p + q
  Mat H;                                    // information (negative Hessian), p + q
  std::vector<double> c;                    // per-observation cumulative hazard over its time at risk (Efron-adjusted)
  // baseline-hazard and residual pieces (details mode)
  std::vector<double> et, eh, eh2, es0;     // event times, hazard increments, sum_k mw / d2^2, S0 (shifted scale)
  std::vector<int> estr, end;               // stratum of each event time, number of deaths
  Mat eabar;                                // event times x p: sum_k mw abar_k / d2_k (for curve variances)
  Mat score;                                // n x p score residuals
  Mat schoen;                               // deaths x p Schoenfeld residuals
  std::vector<int> schoen_row;              // observation of each Schoenfeld row
  Vec zu; Mat zI;                           // proportional-hazards test: score of x g(t) and the 2p information
};

static void sweep(const CoxData& d, const Vec& eta, bool derivs, bool details, CoxOut& o, const std::vector<double>* gobs = nullptr) {
  const int n = d.n, p = d.p, q = d.q, m = p + q;
  double cmax = -INFINITY;
  for (int i = 0; i < n; ++i) cmax = std::max(cmax, eta[i]);
  if (!std::isfinite(cmax)) cmax = 0;
  o.shift = cmax;
  std::vector<double> r(n);
  for (int i = 0; i < n; ++i) r[i] = std::exp(eta[i] - cmax);
  o.ll = 0;
  o.g = Vec::Zero(m);
  if (derivs) o.H = Mat::Zero(m, m);
  o.c.assign(n, 0.0);
  std::vector<double> Hadd(n, 0.0), dadj(n, 0.0);
  Vec S1 = Vec::Zero(m), dS1 = Vec::Zero(m), abar(m);
  std::vector<int> touched; touched.reserve(64);
  // buffered rows of A (A'A is the second part of the information)
  const int BS = 128;
  Mat Abuf; int nb = 0;
  if (derivs) Abuf.resize(BS, m);
  auto flush = [&]() {
    if (nb == 0) return;
    o.H.selfadjointView<Eigen::Lower>().rankUpdate(Abuf.topRows(nb).transpose(), -1.0);
    nb = 0;
  };
  // details
  Mat Madd, Mrun_mat; Vec Mrun, Mt;
  std::vector<int> deaths_of;                // scratch
  if (details) {
    o.et.clear(); o.eh.clear(); o.eh2.clear(); o.es0.clear(); o.estr.clear(); o.end.clear();
    o.score = Mat::Zero(n, p); Madd = Mat::Zero(n, p); Mrun = Vec::Zero(p); Mt = Vec::Zero(p);
    o.schoen.resize(0, p); o.schoen_row.clear();
  }
  std::vector<std::vector<double>> eab_rows, sch_rows;
  std::vector<double> dMadj_store;           // per death: sum_k mw frac abar_k / d2 (p values each)
  std::vector<int> D; D.reserve(64);
  const bool zph = gobs != nullptr;
  Mat S2, dS2;
  if (zph) { S2 = Mat::Zero(p, p); dS2 = Mat::Zero(p, p); o.zu = Vec::Zero(p); o.zI = Mat::Zero(2 * p, 2 * p); }
  const int ns = (int)d.sb.size() - 1;
  for (int s = 0; s < ns; ++s) {
    const int lo = d.sb[s], hi = d.sb[s + 1];
    int p1 = lo, p2 = lo;
    double S0 = 0, Hrun = 0;
    S1.setZero();
    if (zph) S2.setZero();
    if (details) Mrun.setZero();
    // distinct event times, descending: walk ord1
    int k1 = lo;
    while (true) {
      // next event time: the largest stop with an event among the not-yet-added observations
      double t = -INFINITY;
      for (int j = k1; j < hi; ++j) { int i = d.ord1[j]; if (d.ev[i]) { t = d.stop[i]; break; } }
      if (!std::isfinite(t)) break;
      // add observations with stop >= t
      D.clear();
      while (p1 < hi && d.stop[d.ord1[p1]] >= t) {
        int i = d.ord1[p1++];
        double wr = d.wt[i] * r[i];
        S0 += wr; Hadd[i] = Hrun;
        if (zph) S2.noalias() += wr * d.X.row(i).transpose() * d.X.row(i);
        for (int j = 0; j < p; ++j) S1[j] += wr * d.X(i, j);
        for (int k = d.zp[i]; k < d.zp[i + 1]; ++k) S1[p + d.zi[k]] += wr * d.zx[k];
        if (details) Madd.row(i) = Mrun.transpose();
        if (d.ev[i] && d.stop[i] == t) D.push_back(i);
      }
      k1 = p1;
      // remove observations with start >= t (not at risk at t)
      while (p2 < hi && d.start[d.ord2[p2]] >= t) {
        int i = d.ord2[p2++];
        double wr = d.wt[i] * r[i];
        S0 -= wr; o.c[i] = Hrun - Hadd[i];
        if (zph) S2.noalias() -= wr * d.X.row(i).transpose() * d.X.row(i);
        for (int j = 0; j < p; ++j) S1[j] -= wr * d.X(i, j);
        for (int k = d.zp[i]; k < d.zp[i + 1]; ++k) S1[p + d.zi[k]] -= wr * d.zx[k];
        if (details) { Vec dm = Mrun - Madd.row(i).transpose();
          for (int j = 0; j < p; ++j) o.score(i, j) -= r[i] * (o.c[i] * d.X(i, j) - dm[j]); }
        Hadd[i] = NAN;                              // marks removal
      }
      const int nd = (int)D.size();
      double dw = 0, dS0 = 0;
      if (zph) dS2.setZero();
      dS1.head(p).setZero(); for (int ix : touched) dS1[ix] = 0; touched.clear();
      for (int i : D) {
        double wr = d.wt[i] * r[i];
        dw += d.wt[i]; dS0 += wr;
        o.ll += d.wt[i] * (eta[i] - cmax);
        if (zph) dS2.noalias() += wr * d.X.row(i).transpose() * d.X.row(i);
        for (int j = 0; j < p; ++j) { dS1[j] += wr * d.X(i, j); o.g[j] += d.wt[i] * d.X(i, j); }
        for (int k = d.zp[i]; k < d.zp[i + 1]; ++k) { int ix = p + d.zi[k]; if (dS1[ix] == 0) touched.push_back(ix);
          dS1[ix] += wr * d.zx[k]; o.g[ix] += d.wt[i] * d.zx[k]; }
      }
      const int K = d.efron ? nd : 1;
      const double mw = d.efron ? dw / nd : dw;
      double h = 0, gadj = 0, h2 = 0;
      if (details) { Mt.setZero(); }
      Vec abarsum, Madjv;
      if (details) { abarsum = Vec::Zero(p); Madjv = Vec::Zero(p); }
      for (int k = 0; k < K; ++k) {
        const double frac = d.efron ? (double)k / nd : 0.0;
        const double d2 = S0 - frac * dS0;
        o.ll -= mw * std::log(d2);
        h += mw / d2; gadj += mw * frac / d2; h2 += mw / (d2 * d2);
        abar = (S1 - frac * dS1) / d2;
        o.g -= mw * abar;
        if (derivs) {
          Abuf.row(nb++) = std::sqrt(mw) * abar.transpose();
          if (nb == BS) flush();
        }
        if (zph) {
          const double gt = (*gobs)[D[0]];
          Vec ab = abar.head(p);
          Mat C = mw * ((S2 - frac * dS2) / d2 - ab * ab.transpose());
          o.zI.topLeftCorner(p, p) += C; o.zI.topRightCorner(p, p) += gt * C; o.zI.bottomRightCorner(p, p) += gt * gt * C;
          o.zu -= mw * gt * ab;
        }
        if (details) {
          Vec ab = abar.head(p);
          Mt += (mw / d2) * ab; Madjv += (mw * frac / d2) * ab; abarsum += ab / K;
        }
      }
      for (int i : D) dadj[i] = gadj;
      if (zph) for (int i : D) for (int j = 0; j < p; ++j) o.zu[j] += d.wt[i] * (*gobs)[i] * d.X(i, j);
      if (details) {
        o.et.push_back(t); o.eh.push_back(h); o.eh2.push_back(h2); o.es0.push_back(S0); o.estr.push_back(s); o.end.push_back(nd);
        eab_rows.emplace_back(Mt.data(), Mt.data() + p);
        for (int i : D) {
          std::vector<double> row(p);
          for (int j = 0; j < p; ++j) { row[j] = d.X(i, j) - abarsum[j]; o.score(i, j) += row[j] + r[i] * (gadj * d.X(i, j) - Madjv[j]); }
          sch_rows.push_back(row); o.schoen_row.push_back(i);
        }
        Mrun += Mt;
      }
      Hrun += h;
    }
    // observations still in the risk set at the end of the stratum
    for (int j = lo; j < p1; ++j) {
      int i = d.ord1[j];
      if (std::isnan(Hadd[i])) continue;
      o.c[i] = Hrun - Hadd[i];
      if (details) { Vec dm = Mrun - Madd.row(i).transpose();
        for (int jj = 0; jj < p; ++jj) o.score(i, jj) -= r[i] * (o.c[i] * d.X(i, jj) - dm[jj]); }
    }
  }
  for (int i = 0; i < n; ++i) o.c[i] -= dadj[i];
  if (derivs) {
    flush();
    // first part of the information: sum_i w r c a a'
    Vec coef(n);
    for (int i = 0; i < n; ++i) coef[i] = d.wt[i] * r[i] * o.c[i];
    if (p) o.H.topLeftCorner(p, p) += d.X.transpose() * coef.asDiagonal() * d.X;
    for (int i = 0; i < n; ++i) {
      if (coef[i] == 0) continue;
      for (int k = d.zp[i]; k < d.zp[i + 1]; ++k) {
        const int a = p + d.zi[k]; const double va = coef[i] * d.zx[k];
        for (int j = 0; j < p; ++j) o.H(a, j) += va * d.X(i, j);
        for (int k2 = d.zp[i]; k2 < d.zp[i + 1]; ++k2) { const int b = p + d.zi[k2]; if (b <= a) o.H(a, b) += va * d.zx[k2]; }
      }
    }
    o.H.triangularView<Eigen::StrictlyUpper>() = o.H.transpose();
  }
  if (zph) o.zI.bottomLeftCorner(p, p) = o.zI.topRightCorner(p, p).transpose();
  if (details) {
    o.eabar.resize((int)eab_rows.size(), p);
    for (int i = 0; i < (int)eab_rows.size(); ++i) for (int j = 0; j < p; ++j) o.eabar(i, j) = eab_rows[i][j];
    o.schoen.resize((int)sch_rows.size(), p);
    for (int i = 0; i < (int)sch_rows.size(); ++i) for (int j = 0; j < p; ++j) o.schoen(i, j) = sch_rows[i][j];
  }
}

// [[Rcpp::export]]
SEXP cox_new(NumericVector start, NumericVector stop, IntegerVector event, IntegerVector strata, NumericVector weights,
             NumericVector offset, NumericMatrix X, List zterms, int q, bool efron) {
  CoxData* d = new CoxData();
  d->n = stop.size(); d->p = X.ncol(); d->q = q; d->efron = efron;
  d->start.assign(start.begin(), start.end()); d->stop.assign(stop.begin(), stop.end());
  d->ev.assign(event.begin(), event.end()); d->strat.assign(strata.begin(), strata.end());
  d->wt.assign(weights.begin(), weights.end()); d->off.assign(offset.begin(), offset.end());
  d->X = Eigen::Map<Mat>(X.begin(), X.nrow(), X.ncol());
  const int n = d->n;
  // Z in CSR: each term gives (codes, Xt, offset into b, k)
  std::vector<std::vector<std::pair<int, double>>> rows(n);
  for (int t = 0; t < zterms.size(); ++t) {
    List zt = zterms[t];
    IntegerVector codes = zt["codes"]; NumericMatrix Xt = zt["Xt"]; int boff = zt["off"]; int k = Xt.ncol();
    for (int i = 0; i < n; ++i) for (int c = 0; c < k; ++c) {
      double v = Xt(i, c); if (v != 0) rows[i].emplace_back(boff + codes[i] * k + c, v);
    }
  }
  d->zp.assign(n + 1, 0);
  for (int i = 0; i < n; ++i) d->zp[i + 1] = d->zp[i] + (int)rows[i].size();
  d->zi.resize(d->zp[n]); d->zx.resize(d->zp[n]);
  for (int i = 0; i < n; ++i) for (size_t k = 0; k < rows[i].size(); ++k) { d->zi[d->zp[i] + k] = rows[i][k].first; d->zx[d->zp[i] + k] = rows[i][k].second; }
  // orderings: by stratum, then stop descending (events first at ties) / start descending
  std::vector<int> idx(n); std::iota(idx.begin(), idx.end(), 0);
  d->ord1 = idx; d->ord2 = idx;
  std::sort(d->ord1.begin(), d->ord1.end(), [&](int a, int b) {
    if (d->strat[a] != d->strat[b]) return d->strat[a] < d->strat[b];
    if (d->stop[a] != d->stop[b]) return d->stop[a] > d->stop[b];
    return d->ev[a] > d->ev[b]; });
  std::sort(d->ord2.begin(), d->ord2.end(), [&](int a, int b) {
    if (d->strat[a] != d->strat[b]) return d->strat[a] < d->strat[b];
    return d->start[a] > d->start[b]; });
  d->sb.clear(); d->sb.push_back(0);
  for (int j = 1; j < n; ++j) if (d->strat[d->ord1[j]] != d->strat[d->ord1[j - 1]]) d->sb.push_back(j);
  d->sb.push_back(n);
  XPtr<CoxData> ptr(d, true);
  return ptr;
}

static Vec cox_eta(const CoxData& d, const Vec& beta, const Vec& b) {
  Vec eta(d.n);
  for (int i = 0; i < d.n; ++i) {
    double e = d.off[i];
    for (int j = 0; j < d.p; ++j) e += d.X(i, j) * beta[j];
    for (int k = d.zp[i]; k < d.zp[i + 1]; ++k) e += d.zx[k] * b[d.zi[k]];
    eta[i] = e;
  }
  return eta;
}

// log partial likelihood, gradient and information at (beta, b)
// [[Rcpp::export]]
List cox_eval(SEXP ptr, NumericVector beta, NumericVector b, bool derivs = true) {
  XPtr<CoxData> d(ptr);
  Vec be = as<Vec>(beta), bb = d->q ? as<Vec>(b) : Vec::Zero(0);
  CoxOut o; sweep(*d, cox_eta(*d, be, bb), derivs, false, o);
  if (!derivs) return List::create(_["loglik"] = o.ll);
  return List::create(_["loglik"] = o.ll, _["gradient"] = o.g, _["info"] = o.H);
}

// Newton's method for the mode of PL(beta, Lambda u) - u'u / 2 over (beta, u)
// [[Rcpp::export]]
List cox_mode(SEXP ptr, NumericVector beta0, NumericVector u0, Eigen::SparseMatrix<double> Lam, int maxit = 50,
              double tol = 1e-10, IntegerVector fixed = IntegerVector(0)) {
  XPtr<CoxData> dp(ptr); const CoxData& d = *dp;
  const int p = d.p, q = d.q, m = p + q;
  Vec beta = as<Vec>(beta0), u = q ? as<Vec>(u0) : Vec::Zero(0);
  std::vector<char> isfix(p, 0); for (int j : fixed) isfix[j - 1] = 1;
  SpMat L = Lam;
  auto evalAt = [&](const Vec& be, const Vec& uu, bool derivs, CoxOut& o, Vec& G, Mat& I) -> double {
    Vec bb = q ? Vec(L * uu) : Vec::Zero(0);
    sweep(d, cox_eta(d, be, bb), derivs, false, o);
    double ppl = o.ll - 0.5 * uu.squaredNorm();
    if (derivs) {
      G.resize(m); I.resize(m, m);
      G.head(p) = o.g.head(p);
      if (q) {
        G.tail(q) = L.transpose() * o.g.tail(q) - uu;
        I.topLeftCorner(p, p) = o.H.topLeftCorner(p, p);
        Mat HbL = o.H.bottomRightCorner(q, q) * L;                // q x q
        I.bottomRightCorner(q, q) = L.transpose() * HbL;
        I.bottomRightCorner(q, q).diagonal().array() += 1.0;
        Mat Hxb = o.H.bottomLeftCorner(q, p);                     // q x p
        I.bottomLeftCorner(q, p) = L.transpose() * Hxb;
        I.topRightCorner(p, q) = I.bottomLeftCorner(q, p).transpose();
      } else I = o.H;
      for (int j = 0; j < p; ++j) if (isfix[j]) { G[j] = 0; I.row(j).setZero(); I.col(j).setZero(); I(j, j) = 1; }
    }
    return ppl;
  };
  CoxOut o; Vec G; Mat I;
  double ppl = evalAt(beta, u, true, o, G, I);
  int it = 0; bool conv = false; int halvings = 0;
  for (it = 1; it <= maxit; ++it) {
    Eigen::LLT<Mat> llt(I);
    Vec step;
    if (llt.info() == Eigen::Success) step = llt.solve(G);
    else { Mat I2 = I; I2.diagonal().array() += 1e-8 * (1 + I.diagonal().array().abs()); step = I2.ldlt().solve(G); }
    double a = 1.0, pn = -INFINITY; Vec bn, un;
    for (int h = 0; h < 30; ++h) {
      bn = beta + a * step.head(p); un = u + a * step.tail(q);
      CoxOut o2; Vec G2; Mat I2;
      pn = evalAt(bn, un, false, o2, G2, I2);
      if (std::isfinite(pn) && pn >= ppl - 1e-12 * (1 + std::fabs(ppl))) break;
      a *= 0.5; ++halvings;
    }
    if (!std::isfinite(pn)) break;
    const double dec = pn - ppl;
    beta = bn; u = un;
    ppl = evalAt(beta, u, true, o, G, I);
    if (std::fabs(dec) < tol * (1 + std::fabs(ppl)) && step.cwiseAbs().maxCoeff() * a < 1e-6) { conv = true; break; }
  }
  // log det of the u block of the information
  double ldu = 0;
  if (q) {
    Eigen::LLT<Mat> lu(I.bottomRightCorner(q, q));
    if (lu.info() != Eigen::Success) ldu = NAN;
    else { const Mat& Lm = lu.matrixLLT(); for (int j = 0; j < q; ++j) ldu += 2 * std::log(Lm(j, j)); }
  }
  return List::create(_["beta"] = beta, _["u"] = u, _["b"] = q ? Vec(L * u) : Vec::Zero(0), _["loglik"] = o.ll, _["ppl"] = ppl,
                      _["logdet"] = ldu, _["info"] = I, _["gradient"] = G, _["iterations"] = it, _["converged"] = conv,
                      _["info_b"] = o.H, _["shift"] = o.shift);
}

// residual and baseline-hazard pieces at (beta, b)
// [[Rcpp::export]]
List cox_details(SEXP ptr, NumericVector beta, NumericVector b) {
  XPtr<CoxData> d(ptr);
  Vec be = as<Vec>(beta), bb = d->q ? as<Vec>(b) : Vec::Zero(0);
  CoxOut o; Vec eta = cox_eta(*d, be, bb);
  sweep(*d, eta, false, true, o);
  return List::create(_["eta"] = eta, _["shift"] = o.shift, _["cumhaz"] = o.c, _["time"] = o.et, _["hazard"] = o.eh,
                      _["hazard2"] = o.eh2, _["S0"] = o.es0, _["stratum"] = o.estr, _["ndeath"] = o.end, _["xbar_h"] = o.eabar,
                      _["score"] = o.score, _["schoenfeld"] = o.schoen, _["schoenfeld_row"] = o.schoen_row);
}

// Harrell's concordance: pairs comparable when the shorter time is an event (within strata);
// returns concordant, discordant, tied on the predictor, tied on time (both events). O(n log n) with a Fenwick tree.
// [[Rcpp::export]]
NumericVector cox_concordance(NumericVector start, NumericVector time, IntegerVector event, NumericVector pred, IntegerVector strata, NumericVector weights) {
  const int n = time.size();
  std::vector<int> o2(n); std::iota(o2.begin(), o2.end(), 0);
  std::sort(o2.begin(), o2.end(), [&](int a, int b) {
    if (strata[a] != strata[b]) return strata[a] < strata[b];
    return start[a] > start[b]; });
  std::vector<int> o(n); std::iota(o.begin(), o.end(), 0);
  std::sort(o.begin(), o.end(), [&](int a, int b) {
    if (strata[a] != strata[b]) return strata[a] < strata[b];
    if (time[a] != time[b]) return time[a] > time[b];
    return event[a] < event[b]; });            // at tied times censored first, so they enter the risk set before the events
  // ranks of the predictor
  std::vector<double> ps(pred.begin(), pred.end()); std::sort(ps.begin(), ps.end());
  ps.erase(std::unique(ps.begin(), ps.end()), ps.end());
  const int R = ps.size();
  std::vector<double> tree(R + 1, 0.0);
  auto add = [&](int i, double w) { for (++i; i <= R; i += i & -i) tree[i] += w; };
  auto sum = [&](int i) { double s = 0; for (; i > 0; i -= i & -i) s += tree[i]; return s; };   // sum over ranks < i
  double conc = 0, disc = 0, tx = 0, ty = 0;
  int s0 = 0, r0 = 0;
  std::vector<char> in(n, 0);
  while (s0 < n) {
    int s1 = s0; while (s1 < n && strata[o[s1]] == strata[o[s0]]) ++s1;
    std::fill(tree.begin(), tree.end(), 0.0);
    double total = 0;
    while (r0 < n && strata[o2[r0]] < strata[o[s0]]) ++r0;
    int j = s0;
    while (j < s1) {
      int k = j; while (k < s1 && time[o[k]] == time[o[j]]) ++k;    // tied block [j, k)
      // counting-process data: observations entering at or after this time are not at risk
      while (r0 < n && strata[o2[r0]] == strata[o[s0]] && start[o2[r0]] >= time[o[j]]) {
        int i = o2[r0++];
        if (in[i]) { int rk = std::lower_bound(ps.begin(), ps.end(), pred[i]) - ps.begin(); add(rk, -weights[i]); total -= weights[i]; in[i] = 0; }
      }
      // add censored members of the block first: they are at risk beyond events at this time
      for (int a = j; a < k; ++a) if (!event[o[a]]) { int rk = std::lower_bound(ps.begin(), ps.end(), pred[o[a]]) - ps.begin(); add(rk, weights[o[a]]); total += weights[o[a]]; in[o[a]] = 1; }
      for (int a = j; a < k; ++a) if (event[o[a]]) {
        int i = o[a]; int rk = std::lower_bound(ps.begin(), ps.end(), pred[i]) - ps.begin();
        double below = sum(rk), atrk = sum(rk + 1) - below, above = total - below - atrk;
        // the event subject i failed first; a higher predictor (risk) for i is concordant
        conc += weights[i] * below; disc += weights[i] * above; tx += weights[i] * atrk;
      }
      // tied event pairs at this time
      double we = 0, we2 = 0; for (int a = j; a < k; ++a) if (event[o[a]]) { we += weights[o[a]]; we2 += weights[o[a]] * weights[o[a]]; }
      ty += (we * we - we2) / 2;
      for (int a = j; a < k; ++a) if (event[o[a]]) { int rk = std::lower_bound(ps.begin(), ps.end(), pred[o[a]]) - ps.begin(); add(rk, weights[o[a]]); total += weights[o[a]]; in[o[a]] = 1; }
      j = k;
    }
    s0 = s1;
  }
  return NumericVector::create(_["concordant"] = conc, _["discordant"] = disc, _["tied.x"] = tx, _["tied.y"] = ty);
}

// score test of proportional hazards (Grambsch and Therneau; survival's cox.zph): score of x g(t) at (beta, 0)
// and the information of the expanded model. g: transformed time of each observation (used at its event time).
// [[Rcpp::export]]
List cox_zph(SEXP ptr, NumericVector beta, NumericVector b, NumericVector g) {
  XPtr<CoxData> d(ptr);
  Vec be = as<Vec>(beta), bb = d->q ? as<Vec>(b) : Vec::Zero(0);
  std::vector<double> gv(g.begin(), g.end());
  CoxOut o; sweep(*d, cox_eta(*d, be, bb), false, false, o, &gv);
  return List::create(_["u"] = o.zu, _["imat"] = o.zI);
}

// log partial likelihood and its gradient in (beta, b), without the information matrix
// [[Rcpp::export]]
List cox_lg(SEXP ptr, NumericVector beta, NumericVector b) {
  XPtr<CoxData> d(ptr);
  Vec be = as<Vec>(beta), bb = d->q ? as<Vec>(b) : Vec::Zero(0);
  CoxOut o; sweep(*d, cox_eta(*d, be, bb), false, false, o);
  return List::create(_["loglik"] = o.ll, _["gradient"] = o.g);
}

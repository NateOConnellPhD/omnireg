// Further families of the penalized engine (multinomial, multi-response squared error, Cox) and
// shared helpers of the R interface.
#ifndef OMNIREG_PEN_MORE_H
#define OMNIREG_PEN_MORE_H

#include <Rcpp.h>
#include "pen_solve.h"

namespace pen {

// A starting solution given on the original scale.
inline Start start_from_original(const Prob& P, const Settings& S, const double* beta, const double* a0, double lam) {
  const int p = P.p;
  const int nlp = (S.family == MULTI || S.family == MGAUSS) ? S.nclass : 1;
  Start st;
  st.b.assign(static_cast<size_t>(p) * nlp, 0.0);
  st.b0.assign(nlp, 0.0);
  const bool sq = S.family == GAUSS || S.family == MGAUSS;
  for (int k = 0; k < nlp; ++k) {
    const double ys = sq ? P.ysv[k] : 1.0;
    double s0 = a0[k];
    for (int j = 0; j < p; ++j) {
      if (!P.use[j]) continue;
      const double bj = beta[static_cast<size_t>(k) * p + j];
      st.b[static_cast<size_t>(k) * p + j] = bj * P.s[j] / ys;
      s0 += bj * P.c[j];
    }
    st.b0[k] = S.intercept ? s0 : 0.0;
  }
  st.lam = sq ? lam / P.ys : lam;
  return st;
}

// Family-specific data from R (Cox: status, entry times, strata as codes 0..S-1, ties).
// rows: the source rows of the training set, in training order.
inline void attach_extra(Prob& P, const Settings& S, const Rcpp::List& extra, const std::vector<int>& rows) {
  if (S.family != COX) return;
  const int n = P.n;
  P.tstop.assign(P.y.begin(), P.y.begin() + n);
  std::vector<double> st = Rcpp::as<std::vector<double>>(extra["status"]);
  P.status.resize(n);
  for (int i = 0; i < n; ++i) P.status[i] = st[rows[i]];
  P.counting = extra.containsElementNamed("start") && !Rf_isNull(extra["start"]);
  if (P.counting) {
    std::vector<double> t0 = Rcpp::as<std::vector<double>>(extra["start"]);
    P.tstart.resize(n);
    for (int i = 0; i < n; ++i) P.tstart[i] = t0[rows[i]];
  } else P.tstart.clear();
  P.strata.assign(n, 0);
  if (extra.containsElementNamed("strata") && !Rf_isNull(extra["strata"])) {
    std::vector<int> sg = Rcpp::as<std::vector<int>>(extra["strata"]);
    for (int i = 0; i < n; ++i) P.strata[i] = sg[rows[i]];
  }
  P.ties = extra.containsElementNamed("ties") ? Rcpp::as<int>(extra["ties"]) : 1;
}

// Cox training rows in the order the likelihood wants: by stratum, then exit time.
inline std::vector<int> cox_rows(const std::vector<int>& rows, const double* stop, const Rcpp::List& extra) {
  std::vector<int> sg;
  if (extra.containsElementNamed("strata") && !Rf_isNull(extra["strata"])) sg = Rcpp::as<std::vector<int>>(extra["strata"]);
  std::vector<int> o(rows);
  std::stable_sort(o.begin(), o.end(), [&](int i, int j) {
    const int si = sg.empty() ? 0 : sg[i], sj = sg.empty() ? 0 : sg[j];
    if (si != sj) return si < sj;
    return stop[i] < stop[j];
  });
  return o;
}

// ------------------------------------------------------------------------------------------------
// Cox partial likelihood (Breslow or Efron ties; strata; entry times), as the likelihood part of
// the IRLS path (Simon, Friedman, Hastie and Tibshirani 2011): the score and the diagonal of the
// negative Hessian with respect to the linear predictor. Each observation is at risk for a
// contiguous range [a_i, b_i) of its stratum's event times, so the risk-set sums are suffix sums
// over event times and each observation's sums over its risk times are differences of prefix
// sums: O(n + number of event times) per evaluation after one sort.
// ------------------------------------------------------------------------------------------------
struct CoxLik {
  static constexpr bool intercept = false;
  const Prob& P;
  const Settings& S;
  int n = 0, K = 0;
  bool efron = false;
  std::vector<int> a, b, death;             // risk range and event index of a death (else -1)
  std::vector<int> blk;                     // event-index boundaries of the strata
  std::vector<double> d, md;                // weighted deaths per event; d / m
  std::vector<int> m;                       // number of deaths per event
  std::vector<double> ew, SB, SA, S0, Ek, A, A2, B, B2, C2, cA, cA2;
  std::vector<int> ain;                     // a_i - 1 when the entry falls after the stratum's first event, else -1
  std::vector<int> rblk;                    // sorted layout: row boundaries of the strata
  bool fast = false;
  // the Hessian in use (a snapshot, refreshed when the linear predictor has moved by more than
  // tau anywhere since it was taken: a stale Hessian still gives descent steps with the exact
  // gradient, so the solution is unchanged; only the step lengths differ)
  std::vector<double> hew, hh1, hA2, hB2, hC2, etaH;
  bool have_h = false;
  double drift = INF, tau = 0.5;
  std::vector<double> h1, TB, TA, TD, CQ;   // first part of the Hessian diagonal; scratch of hz()
  double wd = 0.0;                          // total weight of deaths
  double sat = 0.0;
  CoxLik(const Prob& P_, const Settings& S_) : P(P_), S(S_) {
    n = P.n;
    efron = P.ties == 1;
    const double* w = P.w.data();
    int ns = 0;
    for (int i = 0; i < n; ++i) ns = std::max(ns, P.strata[i] + 1);
    // event times by stratum
    std::vector<std::vector<double>> times(ns);
    for (int i = 0; i < n; ++i) {
      if (P.counting && !(P.tstart[i] < P.tstop[i])) throw std::runtime_error("entry times must be before exit times");
      if (P.status[i] != 0.0 && w[i] > 0) times[P.strata[i]].push_back(P.tstop[i]);
    }
    blk.assign(ns + 1, 0);
    for (int s = 0; s < ns; ++s) {
      std::sort(times[s].begin(), times[s].end());
      times[s].erase(std::unique(times[s].begin(), times[s].end()), times[s].end());
      blk[s + 1] = blk[s] + static_cast<int>(times[s].size());
    }
    K = blk[ns];
    if (K == 0) throw std::runtime_error("a training set has no events");
    a.resize(n); b.resize(n); death.assign(n, -1);
    d.assign(K, 0.0); m.assign(K, 0);
    for (int i = 0; i < n; ++i) {
      const int s = P.strata[i];
      const std::vector<double>& t = times[s];
      b[i] = blk[s] + static_cast<int>(std::upper_bound(t.begin(), t.end(), P.tstop[i]) - t.begin());
      a[i] = blk[s] + (P.counting ? static_cast<int>(std::upper_bound(t.begin(), t.end(), P.tstart[i]) - t.begin()) : 0);
      if (P.status[i] != 0.0 && w[i] > 0) { death[i] = b[i] - 1; d[b[i] - 1] += w[i]; m[b[i] - 1] += 1; wd += w[i]; }
    }
    md.resize(K);
    for (int k = 0; k < K; ++k) {
      md[k] = d[k] / m[k];
      sat -= d[k] * std::log(d[k]);
      if (efron) for (int l = 1; l < m[k]; ++l) sat -= md[k] * std::log(static_cast<double>(m[k] - l) / m[k]);
    }
    ain.resize(n);
    for (int i = 0; i < n; ++i) ain[i] = (b[i] > a[i] && a[i] > blk[P.strata[i]]) ? a[i] - 1 : -1;
    // rows sorted by stratum and exit time (the layout the R interface builds): sequential sums
    fast = !P.counting;
    {
      std::vector<char> seen(ns, 0);
      rblk.assign(ns + 1, 0);
      for (int i = 0; i < n && fast; ++i) {
        const int sg = P.strata[i];
        if (i == 0 || sg != P.strata[i - 1]) { if (seen[sg]) fast = false; seen[sg] = 1; }
        else if (b[i] < b[i - 1]) fast = false;
      }
      if (fast) {
        for (int sg = 0; sg < ns; ++sg) rblk[sg + 1] = 0;
        for (int i = 0; i < n; ++i) rblk[P.strata[i] + 1]++;
        // strata appear in increasing code order only if their first rows do; require it
        int prev = -1;
        for (int i = 0; i < n && fast; ++i) if (i == 0 || P.strata[i] != P.strata[i - 1]) { if (P.strata[i] < prev) fast = false; prev = P.strata[i]; }
        for (int sg = 0; sg < ns; ++sg) rblk[sg + 1] += rblk[sg];
      }
    }
    h1.resize(n); TB.resize(K); TA.resize(K); TD.resize(K); CQ.resize(K + 1);
    ew.resize(n); SB.resize(K + 1); SA.resize(K + 1); S0.resize(K); Ek.resize(K);
    A.resize(K); A2.resize(K); B.resize(K); B2.resize(K); C2.resize(K); cA.resize(K + 1); cA2.resize(K + 1);
  }
  void init_null(bool, double& b0) { b0 = 0.0; }
  double eval(const double* eta, bool full, double* v, double* r) {
    const double* w = P.w.data();
    double emax = -INF;
    for (int i = 0; i < n; ++i) emax = std::max(emax, eta[i]);
    double ll = 0.0;
    std::fill(SB.begin(), SB.end(), 0.0);
    std::fill(SA.begin(), SA.end(), 0.0);
    std::fill(Ek.begin(), Ek.end(), 0.0);
    for (int i = 0; i < n; ++i) ew[i] = eta[i] - emax;
    penk::vexp(ew.data(), ew.data(), n);
    for (int i = 0; i < n; ++i) {
      const double e = w[i] * ew[i];
      ew[i] = e;
      if (b[i] > a[i]) { SB[b[i] - 1] += e; if (ain[i] >= 0) SA[ain[i]] += e; }
      if (death[i] >= 0) { Ek[death[i]] += e; ll += w[i] * (eta[i] - emax); }
    }
    // suffix sums within each stratum: risk-set totals
    const int ns = static_cast<int>(blk.size()) - 1;
    for (int s = 0; s < ns; ++s) {
      double tb = 0.0, ta = 0.0;
      for (int k = blk[s + 1] - 1; k >= blk[s]; --k) {
        tb += SB[k]; ta += SA[k];
        S0[k] = std::max(tb - ta, Ek[k]);
      }
    }
    for (int k = 0; k < K; ++k) {
      if (!efron || m[k] == 1) {
        const double s0 = S0[k];
        ll -= d[k] * std::log(s0);
        if (full) { const double q = d[k] / s0; A[k] = q; A2[k] = q / s0; B[k] = B2[k] = C2[k] = 0.0; }
      } else {
        double sa = 0.0, sa2 = 0.0, sb = 0.0, sb2 = 0.0, sc2 = 0.0;
        for (int l = 0; l < m[k]; ++l) {
          const double f = static_cast<double>(l) / m[k];
          const double den = S0[k] - f * Ek[k];
          ll -= md[k] * std::log(den);
          if (full) {
            const double q = md[k] / den, q2 = q / den;
            sa += q; sa2 += q2; sb += f * q; sb2 += f * q2; sc2 += f * f * q2;
          }
        }
        if (full) { A[k] = sa; A2[k] = sa2; B[k] = sb; B2[k] = sb2; C2[k] = sc2; }
      }
    }
    if (full) {
      if (have_h) { drift = 0.0; for (int i = 0; i < n; ++i) drift = std::max(drift, std::fabs(eta[i] - etaH[i])); }
      etaN.assign(eta, eta + n);
      cA[0] = cA2[0] = 0.0;
      for (int k = 0; k < K; ++k) { cA[k + 1] = cA[k] + A[k]; cA2[k + 1] = cA2[k] + A2[k]; }
      for (int i = 0; i < n; ++i) {
        const double e = ew[i];
        double s1 = cA[b[i]] - cA[a[i]], s2 = cA2[b[i]] - cA2[a[i]];
        double g = -e * s1;
        if (death[i] >= 0) {
          const int k = death[i];
          g += w[i] + e * B[k];
          s1 -= B[k];
          s2 -= 2.0 * B2[k] - C2[k];
        }
        r[i] = g;
        h1[i] = e * s1;
        v[i] = std::max(e * s1 - e * e * s2, 1e-300);
      }
    }
    return 2.0 * (sat - ll);
  }
  // out = H z, the negative Hessian of the log partial likelihood (with respect to the linear
  // predictor, at the last full evaluation) times a vector: the diagonal part plus the risk-set
  // terms, by the same suffix and prefix sums as the likelihood. O(n + K).
  std::vector<double> etaN;                 // linear predictor of the last full evaluation
  bool refresh_due() const { return !have_h || drift > tau; }
  void freeze() {
    hew = ew; hh1 = h1; hA2 = A2; hB2 = B2; hC2 = C2; etaH = etaN;
    have_h = true; drift = 0.0;
  }
  double hz(const double* z, double* out) {
    if (fast) return hz_sorted(z, out);
    const std::vector<double>& ew = hew; const std::vector<double>& h1 = hh1;
    const std::vector<double>& A2 = hA2; const std::vector<double>& B2 = hB2; const std::vector<double>& C2 = hC2;
    std::fill(TB.begin(), TB.end(), 0.0);
    std::fill(TD.begin(), TD.end(), 0.0);
    if (P.counting) std::fill(TA.begin(), TA.end(), 0.0);
    for (int i = 0; i < n; ++i) {
      if (b[i] <= a[i]) continue;
      const double e = ew[i] * z[i];
      TB[b[i] - 1] += e;
      if (ain[i] >= 0) TA[ain[i]] += e;
      if (death[i] >= 0) TD[death[i]] += e;
    }
    const int ns = static_cast<int>(blk.size()) - 1;
    // T_k (risk-set sums) overwrite TB
    for (int s = 0; s < ns; ++s) {
      double tb = 0.0, ta = 0.0;
      for (int k = blk[s + 1] - 1; k >= blk[s]; --k) {
        tb += TB[k];
        if (P.counting) ta += TA[k];
        TB[k] = tb - ta;
      }
    }
    CQ[0] = 0.0;
    for (int k = 0; k < K; ++k) {
      const double q = TB[k] * A2[k] - TD[k] * B2[k];
      CQ[k + 1] = CQ[k] + q;
      if (efron) TD[k] = TB[k] * B2[k] - TD[k] * C2[k];   // the deaths' correction, kept in TD
    }
    double cv = 0.0;
    for (int i = 0; i < n; ++i) {
      double s2 = CQ[b[i]] - CQ[a[i]];
      if (efron && death[i] >= 0) s2 -= TD[death[i]];
      out[i] = z[i] * h1[i] - ew[i] * s2;
      cv += z[i] * out[i];
    }
    return cv;
  }
  // rows sorted by stratum and exit time, no entry times: one backward pass builds the risk-set
  // sums event by event, one forward pass applies them
  double hz_sorted(const double* z, double* out) {
    const std::vector<double>& ew = hew; const std::vector<double>& h1 = hh1;
    const std::vector<double>& A2 = hA2; const std::vector<double>& B2 = hB2; const std::vector<double>& C2 = hC2;
    const int ns = static_cast<int>(blk.size()) - 1;
    for (int s = 0; s < ns; ++s) {
      double t = 0.0;
      int i = rblk[s + 1] - 1;
      const int r0 = rblk[s];
      for (int k = blk[s + 1] - 1; k >= blk[s]; --k) {
        double td = 0.0;
        for (; i >= r0 && b[i] > k; --i) {
          const double e = ew[i] * z[i];
          t += e;
          if (death[i] >= 0) td += e;
        }
        TB[k] = t * A2[k] - td * B2[k];
        if (efron) TD[k] = t * B2[k] - td * C2[k];
      }
    }
    CQ[0] = 0.0;
    for (int k = 0; k < K; ++k) CQ[k + 1] = CQ[k] + TB[k];
    double cv = 0.0;
    for (int s = 0; s < ns; ++s) {
      const double base = CQ[blk[s]];
      for (int i = rblk[s]; i < rblk[s + 1]; ++i) {
        double s2 = CQ[b[i]] - base;
        if (efron && death[i] >= 0) s2 -= TD[death[i]];
        const double o = z[i] * h1[i] - ew[i] * s2;
        out[i] = o;
        cv += z[i] * o;
      }
    }
    return cv;
  }
  bool saturated() const { return false; }
  bool quadratic() const { return false; }
  void weights(const double* eta, double* v, double* r) { eval(eta, true, v, r); }
};

// Coefficient of the canonical shift for one predictor of a model whose likelihood is unchanged
// by adding a constant to the predictor's coefficients in every class: the constant minimizing
// the penalty sum_k { alpha |b_k - c| + (1 - alpha) (b_k - c)^2 / 2 } (group penalty: the mean).
inline double best_shift(const std::vector<double>& b, double alpha, bool grouped) {
  const int K = static_cast<int>(b.size());
  double mean = 0.0;
  for (double v : b) mean += v;
  mean /= K;
  if (grouped || alpha <= 0.0) return mean;
  std::vector<double> s(b);
  std::sort(s.begin(), s.end());
  if (alpha >= 1.0) return 0.5 * (s[(K - 1) / 2] + s[K / 2]);   // a median (the middle of the median interval)
  // the derivative alpha * (#below - #above) + (1 - alpha) * (K c - sum b) is increasing in c;
  // find its zero piece by piece
  auto deriv = [&](double c, bool right) {
    int below = 0, above = 0;
    for (double v : s) { if (right ? v <= c : v < c) ++below; else ++above; }
    return alpha * (below - above) + (1.0 - alpha) * (K * c - K * mean);
  };
  double lo = s.front() - 1.0, hi = s.back() + 1.0;
  for (int it = 0; it < 200 && hi - lo > 1e-15 * (1.0 + std::fabs(hi)); ++it) {
    const double mid = 0.5 * (lo + hi);
    if (deriv(mid, true) < 0) lo = mid; else if (deriv(mid, false) > 0) hi = mid; else return mid;
  }
  return 0.5 * (lo + hi);
}

// ------------------------------------------------------------------------------------------------
// Multinomial (symmetric parameterization, K classes; Friedman, Hastie and Tibshirani 2010, sec. 4).
// Ungrouped penalty: each class in turn takes a Newton step of its own coefficients (weights
// w p_k (1 - p_k)), solved by coordinate descent, with step halving on the penalized objective.
// Grouped penalty (an l2 norm over the K coefficients of a predictor): every class shares the
// weights w max_k p_k, which bound the Hessian blocks diag(p) - p p', so that a predictor's K
// coefficients have a closed-form block update; steps that raise the objective are halved.
// exp(eta - c) is kept per row (c a row shift), so that a step of one class costs one exponential
// and one logarithm per row. The optimality conditions outside the working sets are checked with
// bounds on how far each gradient can have moved since it was last computed. Intercepts are
// unpenalized; after each fit the intercepts are centred and each predictor's coefficients shifted
// to the representative of smallest penalty (the likelihood does not change).
// ------------------------------------------------------------------------------------------------
template <class Ops, class CB>
void multinom_path(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
                   const Start* st, bool keep, Path& out, CB cb, std::vector<Ops>& ops) {
  const int n = P.n, p = P.p, K = S.nclass;
  const bool grp = S.grouped, intr = S.intercept;
  const double* w = P.w.data();
  const size_t nK = static_cast<size_t>(n) * K;
  // responses: class codes 0..K-1 in P.y (or proportions, n x K, when P.q == K)
  std::vector<double> Y(nK, 0.0);
  if (P.q == K) Y = P.y;
  else for (int i = 0; i < n; ++i) Y[static_cast<size_t>(static_cast<int>(P.y[i] + 0.5)) * n + i] = 1.0;
  auto at = [n](int k, int i) { return static_cast<size_t>(k) * n + i; };
  const bool hasoff = !P.off.empty();
  auto offk = [&](int k, int i) { return hasoff ? P.off[at(k, i)] : 0.0; };
  std::vector<double> ysum(n, 0.0);
  double sat = 0.0;
  for (int k = 0; k < K; ++k) for (int i = 0; i < n; ++i) {
    const double y = Y[at(k, i)];
    ysum[i] += y;
    if (y > 0) sat += w[i] * y * std::log(y);
  }
  std::vector<std::vector<double>> B(K, std::vector<double>(p, 0.0)), Bold(K, std::vector<double>(p, 0.0));
  std::vector<double> b0(K, 0.0), b0old(K, 0.0);
  std::vector<double> E(nK), Eold(nK), X(nK), c(n), den(n), Xn(n), dn(n), e0(n), SR(nK);
  std::vector<std::vector<double>> V(K, std::vector<double>(n, 0.0));
  std::vector<double> lo, hi;
  std_limits(P, S, lo, hi);
  std::vector<double> pk(K, 0.0);
  for (int k = 0; k < K; ++k) for (int i = 0; i < n; ++i) pk[k] += w[i] * Y[at(k, i)];
  for (int k = 0; k < K; ++k) if (!(pk[k] > 0)) throw std::runtime_error("a training set has no observations in some class");
  // exp(E - c) for every class with c the row maximum, and the row sums
  auto rebuild = [&]() {
    for (int i = 0; i < n; ++i) { double m = -INF; for (int k = 0; k < K; ++k) m = std::max(m, E[at(k, i)]); c[i] = m; den[i] = 0.0; }
    for (int k = 0; k < K; ++k) {
      const double* e = E.data() + at(k, 0);
      double* x = X.data() + at(k, 0);
      for (int i = 0; i < n; ++i) x[i] = e[i] - c[i];
      penk::vexp(x, x, n);
      for (int i = 0; i < n; ++i) den[i] += x[i];
    }
  };
  // deviance from E, c and den
  auto deviance = [&]() {
    double ll = 0.0;
    for (int i = 0; i < n; ++i) {
      double ye = 0.0;
      for (int k = 0; k < K; ++k) ye += Y[at(k, i)] * E[at(k, i)];
      ll += w[i] * (ye - ysum[i] * (c[i] + std::log(den[i])));
    }
    return 2.0 * (sat - ll);
  };
  // null intercepts
  if (intr) {
    double lm = 0.0;
    for (int k = 0; k < K; ++k) { b0[k] = std::log(pk[k]); lm += b0[k]; }
    for (int k = 0; k < K; ++k) b0[k] -= lm / K;
  }
  for (int k = 0; k < K; ++k) for (int i = 0; i < n; ++i) E[at(k, i)] = b0[k] + offk(k, i);
  rebuild();
  if (intr && hasoff) {                     // with offsets: Newton on each intercept in turn
    for (int it = 0; it < 200; ++it) {
      double mx = 0.0;
      for (int k = 0; k < K; ++k) {
        double g = 0.0, h = 0.0;
        for (int i = 0; i < n; ++i) { const double pr = X[at(k, i)] / den[i]; g += w[i] * (Y[at(k, i)] - pr * ysum[i]); h += w[i] * ysum[i] * pr * (1 - pr); }
        const double d = g / std::max(h, 1e-12);
        b0[k] += d; mx = std::max(mx, std::fabs(d));
        for (int i = 0; i < n; ++i) E[at(k, i)] += d;
        rebuild();
      }
      if (mx < 1e-12) break;
    }
  }
  const double dev0 = deviance();
  out.nulldev = dev0;
  std::vector<std::vector<char>> work(K, std::vector<char>(p, 0));
  std::vector<std::vector<int>> Wk(K);
  std::vector<char> wany(p, 0);
  std::vector<int> Wg;                      // grouped: working predictors
  Ever Ev; Ev.init(p, S.pmax);
  auto enter_k = [&](int k, int j) { if (!work[k][j]) { work[k][j] = 1; Wk[k].push_back(j); } };
  auto enter_g = [&](int j) { if (!wany[j]) { wany[j] = 1; Wg.push_back(j); } };
  if (st) {
    for (int k = 0; k < K; ++k) {
      if (!st->b0.empty() && intr) b0[k] = st->b0[k];
      for (int j = 0; j < p; ++j) {
        const double v = st->b[static_cast<size_t>(k) * p + j];
        if (v != 0.0 && P.use[j]) { B[k][j] = v; enter_k(k, j); enter_g(j); Ev.add(j); }
      }
    }
  }
  std::vector<int> nz;
  auto eta_of = [&](int k, double* dst) {
    nz.clear();
    for (int j : (grp ? Wg : Wk[k])) if (B[k][j] != 0.0) nz.push_back(j);
    ops[k].eta(B[k], b0[k], nz, e0.data());
    for (int i = 0; i < n; ++i) dst[i] = e0[i] + offk(k, i);
  };
  for (int k = 0; k < K; ++k) eta_of(k, E.data() + at(k, 0));
  rebuild();
  double dev = deviance();
  // score residuals w (y_k - p_k ysum), in SR, with their sums
  std::vector<double> srs(K);
  auto scores = [&]() {
    for (int k = 0; k < K; ++k) {
      double t = 0.0;
      for (int i = 0; i < n; ++i) { const double v = w[i] * (Y[at(k, i)] - ysum[i] * X[at(k, i)] / den[i]); SR[at(k, i)] = v; t += v; }
      srs[k] = t;
    }
  };
  auto gk = [&](int k, int j) { return zdot(P, j, SR.data() + at(k, 0), srs[k]); };
  // reference gradients for the bound checks: G0 (p x K), with the score residuals they came from
  std::vector<double> G0(static_cast<size_t>(p) * K, 0.0), R0(nK, 0.0);
  auto ref_reset = [&]() {
    R0 = SR;
    for (int k = 0; k < K; ++k) for (int j = 0; j < p; ++j) if (P.use[j]) G0[static_cast<size_t>(k) * p + j] = gk(k, j);
  };
  std::vector<double> drk(K);
  auto drifts = [&]() {
    for (int k = 0; k < K; ++k) {
      double s2 = 0.0;
      const double* a = SR.data() + at(k, 0); const double* b = R0.data() + at(k, 0);
      for (int i = 0; i < n; ++i) { const double d = a[i] - b[i]; s2 += d * d; }
      drk[k] = std::sqrt(s2);
    }
  };
  auto g0norm = [&](int j) {
    double m = 0.0;
    if (grp) { for (int k = 0; k < K; ++k) m += G0[static_cast<size_t>(k) * p + j] * G0[static_cast<size_t>(k) * p + j]; return std::sqrt(m); }
    for (int k = 0; k < K; ++k) m = std::max(m, std::fabs(G0[static_cast<size_t>(k) * p + j]));
    return m;
  };
  scores();
  ref_reset();
  const double lmax = st ? 0.0 : lambda_max(P, S, g0norm);
  Grid Gd = make_grid(ulam, nlam, ratio, lmax, 1.0);
  if (!Gd.user) out.lmax = lmax;
  Thr T; T.alpha = S.alpha; T.pf = &S.pf;
  const double thr = 0.1 * S.thresh * dev0;
  long npass = 0;
  double lprev = st ? st->lam : (Gd.user ? std::max(lmax, Gd.lam.empty() ? 0.0 : Gd.lam[0]) : Gd.lam[0]);
  if (st && !Gd.user) lprev = Gd.lam[0];
  auto pen_class = [&](int k) {
    double s = 0.0;
    for (int j : Wk[k]) { const double bj = B[k][j]; if (bj != 0.0) s += T.l1(j) * std::fabs(bj) + 0.5 * T.l2(j) * bj * bj; }
    return s;
  };
  auto pen_all = [&]() {
    double s = 0.0;
    if (!grp) { for (int k = 0; k < K; ++k) s += pen_class(k); return s; }
    for (int j : Wg) {
      double sq = 0.0;
      for (int k = 0; k < K; ++k) sq += B[k][j] * B[k][j];
      if (sq > 0) s += T.l1(j) * std::sqrt(sq) + 0.5 * T.l2(j) * sq;
    }
    return s;
  };
  // check outside the working sets: with cut (strong rule) or the exact conditions (cut = lam);
  // returns whether a predictor entered
  auto screen = [&](double cutv) {
    drifts();
    bool found = false;
    if (!grp) {
      for (int k = 0; k < K; ++k) {
        int open = 0, cand = 0;
        for (int j = 0; j < p; ++j) {
          if (!P.use[j] || work[k][j]) continue;
          ++cand;
          if (std::fabs(G0[static_cast<size_t>(k) * p + j]) + P.znorm[j] * drk[k] > cutv * S.pf[j]) ++open;
        }
        const bool full = 4 * open > cand;
        if (full) {
          std::copy(SR.begin() + at(k, 0), SR.begin() + at(k + 1, 0), R0.begin() + at(k, 0));
          drk[k] = 0.0;
        }
        for (int j = 0; j < p; ++j) {
          if (!P.use[j] || work[k][j]) continue;
          double& g0 = G0[static_cast<size_t>(k) * p + j];
          if (full) g0 = gk(k, j);
          else if (std::fabs(g0) + P.znorm[j] * drk[k] <= cutv * S.pf[j]) continue;
          const double g = full ? g0 : gk(k, j);
          if (std::fabs(g) > cutv * S.pf[j]) { enter_k(k, j); found = true; }
        }
      }
      return found;
    }
    double dall = 0.0;
    for (int k = 0; k < K; ++k) dall += drk[k] * drk[k];
    dall = std::sqrt(dall);
    int open = 0, cand = 0;
    for (int j = 0; j < p; ++j) {
      if (!P.use[j] || wany[j]) continue;
      ++cand;
      if (g0norm(j) + P.znorm[j] * dall > cutv * S.pf[j]) ++open;
    }
    if (4 * open > cand) { ref_reset(); dall = 0.0; }
    for (int j = 0; j < p; ++j) {
      if (!P.use[j] || wany[j]) continue;
      if (g0norm(j) + P.znorm[j] * dall <= cutv * S.pf[j]) continue;
      double m = 0.0;
      for (int k = 0; k < K; ++k) { const double g = gk(k, j); m += g * g; }
      if (std::sqrt(m) > cutv * S.pf[j]) { enter_g(j); found = true; }
    }
    return found;
  };
  // ungrouped: one coordinate of class k
  auto upd1 = [&](int k, int j, double& dmax) {
    const double gj = ops[k].grad(j), bj = B[k][j];
    if (bj == 0.0 && std::fabs(gj) <= T.l1(j) && lo[j] <= 0 && hi[j] >= 0) return;
    const double a = ops[k].curv(j);
    const double nb = solve1(gj + a * bj, a, T.l1(j), T.l2(j), ENET, 3.0, lo[j], hi[j]);
    if (nb == bj) return;
    const double d = nb - bj;
    B[k][j] = nb;
    if (nb != 0.0) Ev.add(j);
    dmax = std::max(dmax, a * d * d);
    ops[k].move(j, d);
  };
  // grouped: the K coefficients of predictor j. With class weights w p_k (the diagonal bound
  // diag(p) >= diag(p) - p p' of each row's Hessian block) the block problem
  //   min_x sum_k (a_k x_k^2 / 2 - u_k x_k) + l1 ||x|| + l2 ||x||^2 / 2
  // has x_k = u_k t / ((a_k + l2) t + l1) with t = ||x|| the root of
  //   sum_k u_k^2 / ((a_k + l2) t + l1)^2 = 1,
  // found by Newton's method from t = 0 (the function is convex and decreasing, so the iterates
  // increase to the root). With limits the classes share the bound w max_k p_k instead.
  bool aniso = grp;
  for (int j = 0; j < p && aniso; ++j) if (lo[j] != -INF || hi[j] != INF) aniso = false;
  std::vector<double> u(K), ak(K);
  auto updg = [&](int j, double& dmax) {
    double nrm = 0.0;
    bool allzero = true;
    for (int k = 0; k < K; ++k) {
      ak[k] = aniso ? ops[k].curv(j) : (k == 0 ? ops[0].curv(j) : ak[0]);
      u[k] = ops[k].grad(j) + ak[k] * B[k][j];
      nrm += u[k] * u[k];
      allzero = allzero && B[k][j] == 0.0;
    }
    nrm = std::sqrt(nrm);
    const double l1 = T.l1(j), l2 = T.l2(j);
    if (allzero && nrm <= l1) return;
    bool any = false;
    if (nrm <= l1) {
      for (int k = 0; k < K; ++k) {
        const double d = -B[k][j];
        if (d == 0.0) continue;
        B[k][j] = 0.0; dmax = std::max(dmax, ak[k] * d * d); ops[k].move(j, d);
      }
      return;
    }
    if (!aniso) {
      const double f = (1.0 - l1 / nrm) / (ak[0] + l2);
      for (int k = 0; k < K; ++k) {
        const double nb = std::min(hi[j], std::max(lo[j], f * u[k]));
        const double d = nb - B[k][j];
        if (nb != 0.0) any = true;
        if (d == 0.0) continue;
        B[k][j] = nb; dmax = std::max(dmax, ak[k] * d * d); ops[k].move(j, d);
      }
    } else {
      double t = 0.0;
      if (l1 > 0) {
        for (int it = 0; it < 200; ++it) {
          double ps = 0.0, dps = 0.0;
          for (int k = 0; k < K; ++k) {
            const double ck = ak[k] + l2, q = 1.0 / (ck * t + l1);
            const double uq = u[k] * q;
            ps += uq * uq; dps += 2.0 * uq * uq * ck * q;
          }
          const double tn = t + (ps - 1.0) / dps;
          if (!(tn > t)) break;
          const bool done = tn - t <= 1e-15 * tn;
          t = tn;
          if (done) break;
        }
      }
      for (int k = 0; k < K; ++k) {
        const double ck = ak[k] + l2;
        const double nb = l1 > 0 ? u[k] * t / (ck * t + l1) : u[k] / ck;
        const double d = nb - B[k][j];
        if (nb != 0.0) any = true;
        if (d == 0.0) continue;
        B[k][j] = nb; dmax = std::max(dmax, ak[k] * d * d); ops[k].move(j, d);
      }
    }
    if (any) Ev.add(j);
  };
  auto icpt = [&](int k, double& dmax) {
    if (!intr) return;
    const double d = ops[k].rsum() / ops[k].vsum;
    if (d != 0.0) { b0[k] += d; dmax = std::max(dmax, ops[k].vsum * d * d); ops[k].shift(d); }
  };
  if (grp && !aniso) for (int k = 1; k < K; ++k) ops[k].src = &ops[0];
  std::vector<double> penk_(K, 0.0);
  std::vector<int> A;
  for (int m = 0; m < static_cast<int>(Gd.lam.size()); ++m) {
    const double lam = Gd.lam[m];
    T.lam = lam;
    try {
      screen(S.alpha * strong_cut(lam, lprev));
      double fobj = 0.5 * dev + pen_all();
      if (!grp) for (int k = 0; k < K; ++k) penk_[k] = pen_class(k);
      while (true) {
        double step = 0.0;
        if (!grp) {
          rebuild();
          for (int k = 0; k < K; ++k) {
            // Newton step of class k at the current probabilities
            {
              double* r = resid_store(ops[k]);
              const double* x = X.data() + at(k, 0);
              const double* y = Y.data() + at(k, 0);
              for (int i = 0; i < n; ++i) {
                const double pr = x[i] / den[i];
                V[k][i] = std::max(w[i] * ysum[i] * pr * (1.0 - pr), w[i] * S.pmin);
                r[i] = w[i] * (y[i] - ysum[i] * pr);
              }
              ops[k].set_weights(V[k].data());
            }
            const double b0o = b0[k];
            for (int j : Wk[k]) Bold[k][j] = B[k][j];
            while (true) {
              double dmax = 0.0; ++npass;
              for (int j : Wk[k]) upd1(k, j, dmax);
              icpt(k, dmax);
              if (dmax < thr) break;
              A.clear();
              for (int j : Wk[k]) if (B[k][j] != 0.0) A.push_back(j);
              while (true) {
                double da = 0.0; ++npass;
                for (int j : A) upd1(k, j, da);
                icpt(k, da);
                if (da < thr) break;
                if (npass > S.maxit) throw StopMaxit();
              }
              if (npass > S.maxit) throw StopMaxit();
            }
            // new linear predictor of class k; accept the step if the objective did not rise
            double* ek = E.data() + at(k, 0);
            std::copy(ek, ek + n, Eold.begin() + at(k, 0));
            eta_of(k, ek);
            double* xk = X.data() + at(k, 0);
            const double pold = penk_[k];
            for (int h = 0; h < 30; ++h) {
              bool wide = false;
              for (int i = 0; i < n; ++i) { const double t = ek[i] - c[i]; if (t > 600.0) { wide = true; break; } }
              double ll = 0.0;
              if (wide) {
                // recentre all rows (rare): rebuild with the new class k
                rebuild();
                for (int i = 0; i < n; ++i) { Xn[i] = xk[i]; dn[i] = den[i]; }
              } else {
                for (int i = 0; i < n; ++i) Xn[i] = ek[i] - c[i];
                penk::vexp(Xn.data(), Xn.data(), n);
                for (int i = 0; i < n; ++i) dn[i] = std::max(den[i] - xk[i] + Xn[i], 1e-300);
              }
              for (int i = 0; i < n; ++i) {
                double ye = 0.0;
                for (int kk = 0; kk < K; ++kk) ye += Y[at(kk, i)] * E[at(kk, i)];
                ll += w[i] * (ye - ysum[i] * (c[i] + std::log(dn[i])));
              }
              const double dnew = 2.0 * (sat - ll);
              const double pnew = pen_class(k);
              const double fnew = fobj - pold + pnew - 0.5 * dev + 0.5 * dnew;
              if (fnew <= fobj + 1e-12 * std::fabs(fobj) || h == 29) {
                for (int i = 0; i < n; ++i) xk[i] = Xn[i];
                den = dn;
                dev = dnew; fobj = fnew; penk_[k] = pnew;
                break;
              }
              b0[k] = 0.5 * (b0[k] + b0o);
              for (int j : Wk[k]) B[k][j] = 0.5 * (B[k][j] + Bold[k][j]);
              for (int i = 0; i < n; ++i) ek[i] = 0.5 * (ek[i] + Eold[at(k, i)]);
            }
            step = std::max(step, ops[k].vsum * (b0[k] - b0o) * (b0[k] - b0o));
            for (int j : Wk[k]) { const double d = B[k][j] - Bold[k][j]; if (d != 0.0) step = std::max(step, ops[k].curv(j) * d * d); }
          }
        } else {
          rebuild();
          // bound weights (per class, or shared under limits) and the score residuals
          if (!aniso) for (int i = 0; i < n; ++i) {
            double mx = 0.0;
            for (int k = 0; k < K; ++k) mx = std::max(mx, X[at(k, i)] / den[i]);
            V[0][i] = std::max(w[i] * ysum[i] * mx, w[i] * S.pmin);
          }
          for (int k = 0; k < K; ++k) {
            double* r = resid_store(ops[k]);
            for (int i = 0; i < n; ++i) {
              const double pr = X[at(k, i)] / den[i];
              r[i] = w[i] * (Y[at(k, i)] - ysum[i] * pr);
              if (aniso) V[k][i] = std::max(w[i] * ysum[i] * pr, w[i] * S.pmin);
            }
            ops[k].set_weights(aniso ? V[k].data() : V[0].data());
          }
          b0old = b0;
          for (int k = 0; k < K; ++k) for (int j : Wg) Bold[k][j] = B[k][j];
          Eold = E;
          while (true) {
            double dmax = 0.0; ++npass;
            for (int j : Wg) updg(j, dmax);
            for (int k = 0; k < K; ++k) icpt(k, dmax);
            if (dmax < thr) break;
            A.clear();
            for (int j : Wg) { bool nzj = false; for (int k = 0; k < K; ++k) nzj = nzj || B[k][j] != 0.0; if (nzj) A.push_back(j); }
            while (true) {
              double da = 0.0; ++npass;
              for (int j : A) updg(j, da);
              for (int k = 0; k < K; ++k) icpt(k, da);
              if (da < thr) break;
              if (npass > S.maxit) throw StopMaxit();
            }
            if (npass > S.maxit) throw StopMaxit();
          }
          for (int k = 0; k < K; ++k) eta_of(k, E.data() + at(k, 0));
          rebuild();
          dev = deviance();
          double fnew = 0.5 * dev + pen_all();
          for (int h = 0; h < 30 && fnew > fobj + 1e-12 * std::fabs(fobj); ++h) {
            for (int k = 0; k < K; ++k) { b0[k] = 0.5 * (b0[k] + b0old[k]); for (int j : Wg) B[k][j] = 0.5 * (B[k][j] + Bold[k][j]); }
            for (size_t t = 0; t < nK; ++t) E[t] = 0.5 * (E[t] + Eold[t]);
            rebuild();
            dev = deviance();
            fnew = 0.5 * dev + pen_all();
          }
          fobj = fnew;
          for (int k = 0; k < K; ++k) {
            step = std::max(step, ops[k].vsum * (b0[k] - b0old[k]) * (b0[k] - b0old[k]));
            for (int j : Wg) { const double d = B[k][j] - Bold[k][j]; if (d != 0.0) step = std::max(step, ops[aniso ? k : 0].curv(j) * d * d); }
          }
        }
        if (npass > S.maxit) throw StopMaxit();
        if (step >= thr) continue;
        // optimality conditions outside the working sets
        scores();
        if (!screen(lam)) break;
      }
    } catch (StopMaxit&) {
      out.err = -(m + 1); out.msg = "convergence not reached within maxit passes"; break;
    } catch (StopPmax&) {
      out.err = -(m + 1); out.msg = "more predictors entered than pmax"; break;
    }
    lprev = lam;
    // canonical representative: centred intercepts, each predictor's coefficients shifted to the
    // smallest penalty (only when no limits constrain the shift)
    std::vector<double> Bc(static_cast<size_t>(p) * K), b0c(b0);
    {
      std::vector<double> col(K);
      for (int j = 0; j < p; ++j) {
        for (int k = 0; k < K; ++k) col[k] = B[k][j];
        double cs = 0.0;
        if (S.lo.empty() || (lo[j] == -INF && hi[j] == INF)) cs = best_shift(col, S.alpha, grp);
        for (int k = 0; k < K; ++k) Bc[static_cast<size_t>(k) * p + j] = col[k] == 0.0 && cs == 0.0 ? 0.0 : col[k] - cs;
      }
      if (intr) { double mb = 0.0; for (int k = 0; k < K; ++k) mb += b0[k]; for (int k = 0; k < K; ++k) b0c[k] -= mb / K; }
    }
    const double dr = 1.0 - dev / dev0;
    int df = 0;
    for (int j = 0; j < p; ++j) { bool any = false; for (int k = 0; k < K; ++k) any = any || Bc[static_cast<size_t>(k) * p + j] != 0.0; df += any; }
    if (keep) {
      std::vector<double> a0v(K);
      for (int k = 0; k < K; ++k) {
        const size_t o = out.beta.size();
        out.beta.resize(o + p);
        to_original(P, S, Bc.data() + static_cast<size_t>(k) * p, b0c[k], 0.0, 1.0, out.beta.data() + o, a0v[k]);
      }
      // intercepts centred on the original scale
      if (intr) { double ma = 0.0; for (double v : a0v) ma += v; for (double& v : a0v) v -= ma / K; }
      out.a0.insert(out.a0.end(), a0v.begin(), a0v.end());
    }
    out.lambda.push_back(lam);
    out.dev.push_back(dr);
    out.df.push_back(df);
    out.nfit++;
    std::vector<double> packed(Bc);
    packed.insert(packed.end(), b0c.begin(), b0c.end());
    if (!cb(m, packed, 0.0)) break;
    if (stop_early(S, Gd, m, out.dev, df)) break;
  }
  out.npass = npass;
}

// ------------------------------------------------------------------------------------------------
// Several responses with squared error and a group penalty across responses (each predictor's q
// coefficients share an l2 norm). Block coordinate descent with the closed-form group update on
// the standardized responses.
// ------------------------------------------------------------------------------------------------
template <class Ops, class CB>
void mgauss_path(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
                 const Start* st, bool keep, Path& out, CB cb, std::vector<Ops>& ops, double yscale) {
  const int p = P.p, q = S.nclass;
  std::vector<std::vector<double>> B(q, std::vector<double>(p, 0.0));
  std::vector<double> lo, hi;
  std_limits(P, S, lo, hi, yscale);
  std::vector<char> work(p, 0);
  std::vector<int> W;
  Ever Ev; Ev.init(p, S.pmax);
  double rss = 0.0;                         // fraction of the total sum of squares left
  double tss = 0.0;
  for (int k = 0; k < q; ++k) { const double sk = P.ysv[k] / yscale; tss += sk * sk; }
  auto grad_norm = [&](int j) {
    double s = 0.0;
    for (int k = 0; k < q; ++k) { const double g = ops[k].grad(j); s += g * g; }
    return std::sqrt(s);
  };
  if (st) {
    for (int j = 0; j < p; ++j) {
      bool any = false;
      for (int k = 0; k < q; ++k) { const double v = st->b[static_cast<size_t>(k) * p + j]; if (v != 0.0) { B[k][j] = v; ops[k].move(j, v); any = true; } }
      if (any && P.use[j]) { work[j] = 1; W.push_back(j); Ev.add(j); }
    }
  }
  std::vector<double> gn(p, 0.0);
  for (int j = 0; j < p; ++j) if (P.use[j]) gn[j] = grad_norm(j);
  const double lmax = st ? 0.0 : lambda_max(P, S, [&](int j) { return gn[j]; });
  Grid Gd = make_grid(ulam, nlam, ratio, lmax, yscale);
  if (!Gd.user) out.lmax = lmax * yscale;
  Thr T; T.alpha = S.alpha; T.pf = &S.pf;
  const double thr = 0.1 * S.thresh * tss;
  long npass = 0;
  double lprev = st ? st->lam : (Gd.user ? std::max(lmax, Gd.lam.empty() ? 0.0 : Gd.lam[0]) : Gd.lam[0]);
  if (st && !Gd.user) lprev = Gd.lam[0];
  std::vector<double> u(q);
  auto upd = [&](int j, double& dmax) {
    const double a = P.xv[j];
    double nrm = 0.0;
    bool allzero = true;
    for (int k = 0; k < q; ++k) { u[k] = ops[k].grad(j) + a * B[k][j]; nrm += u[k] * u[k]; allzero = allzero && B[k][j] == 0.0; }
    nrm = std::sqrt(nrm);
    if (allzero && nrm <= T.l1(j)) return;
    const double f = nrm > T.l1(j) ? (1.0 - T.l1(j) / nrm) / (a + T.l2(j)) : 0.0;
    for (int k = 0; k < q; ++k) {
      const double nb = std::min(hi[j], std::max(lo[j], f * u[k]));
      const double d = nb - B[k][j];
      if (d == 0.0) continue;
      const double g = u[k] - a * B[k][j];
      rss -= d * (2.0 * g - d * a);
      B[k][j] = nb;
      dmax = std::max(dmax, a * d * d);
      ops[k].move(j, d);
    }
    if (f > 0) Ev.add(j);
  };
  rss = 0.0;
  {
    for (int k = 0; k < q; ++k) {
      const double* r = ops[k].resid();
      if (P.sparse) for (int i = 0; i < P.n; ++i) rss += r[i] * r[i] / P.w[i];
      else for (int i = 0; i < P.n; ++i) rss += r[i] * r[i];
    }
  }
  std::vector<int> A;
  for (int m = 0; m < static_cast<int>(Gd.lam.size()); ++m) {
    const double lam = Gd.lam[m];
    T.lam = lam;
    try {
      const double cut = S.alpha * strong_cut(lam, lprev);
      for (int j = 0; j < p; ++j) if (P.use[j] && !work[j] && gn[j] > cut * S.pf[j]) { work[j] = 1; W.push_back(j); }
      while (true) {
        while (true) {
          double dmax = 0.0; ++npass;
          for (int j : W) upd(j, dmax);
          if (dmax < thr) break;
          A.clear();
          for (int j : W) { bool nzj = false; for (int k = 0; k < q; ++k) nzj = nzj || B[k][j] != 0.0; if (nzj) A.push_back(j); }
          while (true) {
            double da = 0.0; ++npass;
            for (int j : A) upd(j, da);
            if (da < thr) break;
            if (npass > S.maxit) throw StopMaxit();
          }
          if (npass > S.maxit) throw StopMaxit();
        }
        bool viol = false;
        for (int j = 0; j < p; ++j) {
          if (!P.use[j]) continue;
          gn[j] = grad_norm(j);
          if (!work[j] && gn[j] > T.l1(j)) { work[j] = 1; W.push_back(j); viol = true; }
        }
        if (!viol) break;
      }
    } catch (StopMaxit&) {
      out.err = -(m + 1); out.msg = "convergence not reached within maxit passes"; break;
    } catch (StopPmax&) {
      out.err = -(m + 1); out.msg = "more predictors entered than pmax"; break;
    }
    lprev = lam;
    const double dr = 1.0 - rss / tss;
    int df = 0;
    for (int j : W) { bool any = false; for (int k = 0; k < q; ++k) any = any || B[k][j] != 0.0; df += any; }
    if (keep) {
      for (int k = 0; k < q; ++k) {
        const size_t o = out.beta.size();
        out.beta.resize(o + p);
        double a0;
        to_original(P, S, B[k].data(), 0.0, P.ymv[k], yscale, out.beta.data() + o, a0);
        out.a0.push_back(a0);
      }
    }
    out.lambda.push_back(lam * yscale);
    out.dev.push_back(dr);
    out.df.push_back(df);
    out.nfit++;
    std::vector<double> packed;
    for (int k = 0; k < q; ++k) packed.insert(packed.end(), B[k].begin(), B[k].end());
    if (!cb(m, packed, 0.0)) break;
    if (stop_early(S, Gd, m, out.dev, df)) break;
  }
  out.npass = npass;
}

// Dense Cox with the exact Hessian of the partial likelihood in each IRLS step (a proximal
// Newton step solved by coordinate descent): rho = g - H (eta - eta0) is the gradient of the
// quadratic model; a coefficient change d of column j moves it by -d H z_j. H z_j is computed once
// per column and IRLS step (O(n + K)) and kept, so an update costs one dot and one axpy, as with
// the diagonal approximation, while the outer iteration converges like Newton's method.
struct DenseCox {
  const Prob& P;
  CoxLik& L;
  std::vector<double> r, cv, pool, tmp;
  std::vector<long> slot;
  std::vector<int> cver;
  double vsum = 0.0;
  int ver = 0;
  long cap;
  DenseCox(const Prob& P_, CoxLik& L_) : P(P_), L(L_), r(P_.n, 0.0), cv(P_.p, 0.0), tmp(P_.n), slot(P_.p, -1), cver(P_.p, -1) {
    cap = std::max<long>(1, (1L << 25) / std::max(1, P_.n));   // columns of H z kept (256 MB at most)
  }
  const double* z(int j) const { return P.Z.data() + static_cast<size_t>(j) * P.n; }
  void set_weights(const double*) { if (L.refresh_due()) { L.freeze(); ++ver; } }
  double grad(int j) const { return penk::dot(z(j), r.data(), P.n); }
  void grads(const std::vector<int>& js, std::vector<double>& g) const { block_grads(P, r.data(), js, g); }
  double* hcol(int j) {
    double* h;
    if (slot[j] >= 0) h = pool.data() + static_cast<size_t>(slot[j]) * P.n;
    else if (static_cast<long>(pool.size() / P.n) < cap) {
      slot[j] = static_cast<long>(pool.size() / P.n);
      pool.resize(pool.size() + P.n);
      h = pool.data() + static_cast<size_t>(slot[j]) * P.n;
    } else h = nullptr;
    if (cver[j] == ver && h) return h;
    double* o = h ? h : tmp.data();
    cv[j] = std::max(L.hz(z(j), o), 1e-300);
    cver[j] = ver;
    return o;
  }
  double curv(int j) { if (cver[j] != ver) hcol(j); return cv[j]; }
  void move(int j, double d) { const double* h = hcol(j); penk::axpy(r.data(), -d, h, P.n); }
  void shift(double) {}
  double rsum() const { return 0.0; }
  void eta(const std::vector<double>& b, double b0, const std::vector<int>& nz, double* e) const {
    std::fill(e, e + P.n, b0);
    for (int j : nz) if (b[j] != 0.0) penk::axpy(e, b[j], z(j), P.n);
  }
  const double* resid() const { return r.data(); }
  const double* metric() const { return nullptr; }
};
inline double* resid_store(DenseCox& o) { return o.r.data(); }

template <class CB>
void run_more(const Prob& P, const Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
              const Start* st, bool keep, Path& out, CB cb) {
  if (S.family == MULTI) {
    if (P.sparse) { std::vector<SparseOps> ops; ops.reserve(S.nclass); for (int k = 0; k < S.nclass; ++k) ops.emplace_back(P); multinom_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops); }
    else { std::vector<DenseGlm> ops; ops.reserve(S.nclass); for (int k = 0; k < S.nclass; ++k) ops.emplace_back(P); multinom_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops); }
    return;
  }
  if (S.family == MGAUSS) {
    // responses on a common scale: each standardized, then multiplied back by its share of the
    // overall scale (the penalty acts on coefficients of responses in their own units)
    const int q = S.nclass;
    double ys = 0.0;
    for (int k = 0; k < q; ++k) ys += P.ysv[k] * P.ysv[k];
    ys = std::sqrt(ys);
    Prob& Pm = const_cast<Prob&>(P);
    for (int k = 0; k < q; ++k) {
      const double f = P.ysv[k] / ys;
      double* yk = Pm.y.data() + static_cast<size_t>(k) * P.n;
      for (int i = 0; i < P.n; ++i) yk[i] *= f;
    }
    if (P.sparse) {
      std::vector<SparseOps> ops; ops.reserve(q);
      for (int k = 0; k < q; ++k) {
        ops.emplace_back(P);
        for (int i = 0; i < P.n; ++i) ops[k].rt[i] = P.w[i] * P.y[static_cast<size_t>(k) * P.n + i];
        ops[k].set_weights(P.w.data());
      }
      mgauss_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, ys);
    } else {
      std::vector<DenseSq> ops; ops.reserve(q);
      for (int k = 0; k < q; ++k) { ops.emplace_back(P); std::copy(P.y.begin() + static_cast<size_t>(k) * P.n, P.y.begin() + static_cast<size_t>(k + 1) * P.n, ops[k].r.begin()); }
      mgauss_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, ys);
    }
    return;
  }
  if (S.family == COX) {
    CoxLik L(P, S);
    if (P.sparse) { SparseOps ops(P); glm_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, L); }
    else if (S.cox_hess == 0) { DenseGlm ops(P); glm_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, L); }
    else { DenseCox ops(P, L); glm_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, L); }
    return;
  }
  throw std::runtime_error("family not implemented yet: " + std::to_string(S.family));
}

}  // namespace pen

using pen::attach_extra;
using pen::start_from_original;
using pen::run_more;

#endif

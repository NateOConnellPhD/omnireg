// g-computation of survival curves and restricted mean survival time from a Cox model, with influence
// functions (Breslow baseline, coefficients through dfbeta), O(n * K) for K grid times.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// index of the last element <= x in sorted v (-1 if none)
static inline int last_le(const NumericVector& v, double x) {
  return int(std::upper_bound(v.begin(), v.end(), x) - v.begin()) - 1;
}
// index of the first element >= x in sorted v (size if none)
static inline int first_ge(const NumericVector& v, double x) {
  return int(std::lower_bound(v.begin(), v.end(), x) - v.begin());
}

// base: list over strata of list(time, dH, jump, dC2, dC2d, h (m x p)), times sorted: hazard increments, the
// jump of a death's own martingale term, compensator increments for subjects at risk (dC2) and for the deaths
// at their own time (dC2d; differs from dC2 under Efron's tie correction), and h, the cumulative derivative of
// the baseline in the coefficients (sign flipped)
// grid: sorted evaluation times (targets, or the union grid for RMST)
// wts: weights of the grid points for an integral (RMST); length 0 for pointwise output
// [[Rcpp::export]]
List cox_gcomp_cpp(NumericVector eta_a, NumericMatrix Xa, IntegerVector strat, List base,
                   NumericVector eta_f, NumericVector start, NumericVector stop, NumericVector status,
                   NumericMatrix dfb, NumericVector grid, NumericVector wts, int nthreads = 1) {
  const int n = eta_a.size(), p = Xa.ncol(), K = grid.size(), S = base.size();
  const bool integ = wts.size() > 0;
  // per stratum: H, C2 and h on the grid
  std::vector<NumericVector> tm(S), dH(S), jp(S), dC2(S), dC2d(S), C2c(S);
  std::vector<NumericMatrix> hh(S);
  NumericMatrix Hg(S, K), C2g(S, K);
  std::vector<NumericMatrix> hg(S);
  for (int s = 0; s < S; ++s) {
    List b = base[s];
    tm[s] = b["time"]; dH[s] = b["dH"]; jp[s] = b["jump"]; dC2[s] = b["dC2"]; dC2d[s] = b["dC2d"]; hh[s] = as<NumericMatrix>(b["h"]);
    const int m = tm[s].size();
    NumericVector cumH(m), cumC2(m);
    double a = 0, c = 0;
    for (int k = 0; k < m; ++k) { a += dH[s][k]; c += dC2[s][k]; cumH[k] = a; cumC2[k] = c; }
    C2c[s] = cumC2;
    hg[s] = NumericMatrix(K, p);
    for (int k = 0; k < K; ++k) {
      int i = last_le(tm[s], grid[k]);
      Hg(s, k) = i >= 0 ? cumH[i] : 0.0; C2g(s, k) = i >= 0 ? cumC2[i] : 0.0;
      for (int l = 0; l < p; ++l) hg[s](k, l) = i >= 0 ? hh[s](i, l) : 0.0;
    }
  }
  std::vector<double> ea(n);
  for (int i = 0; i < n; ++i) ea[i] = std::exp(eta_a[i]);
  // one pass over subjects and grid times (threads over subjects, private accumulators merged at the end):
  // Sbar and m_s on the grid; for the pointwise case also M1_s on the grid; for an integral, per subject
  // sum_k w_k S_i(t_k) and sum_k w_k H(t_k) S_i(t_k) (enough for the coefficient term)
  NumericVector Sbar(K);
  NumericMatrix msk(S, K);
  std::vector<NumericMatrix> M1(S);
  if (!integ) for (int s = 0; s < S; ++s) M1[s] = NumericMatrix(K, p);
  std::vector<double> aw(n, 0.0), bw(n, 0.0);
  const double* Hp = REAL(Hg); const double* wp = wts.size() ? REAL(wts) : nullptr; const double* Xp = REAL(Xa);
  const int* sp = INTEGER(strat);
  std::vector<double> Sb_all(K, 0.0), ms_all((size_t)S * K, 0.0), M1_all(integ ? 0 : (size_t)S * K * p, 0.0);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> Sb(K, 0.0), ms((size_t)S * K, 0.0), M1l(integ ? 0 : (size_t)S * K * p, 0.0);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      const int s = sp[i];
      double a = 0, b = 0;
      for (int k = 0; k < K; ++k) {
        const double H = Hp[s + (size_t)S * k], Si = std::exp(-H * ea[i]), se = Si * ea[i];
        Sb[k] += Si; ms[s + (size_t)S * k] += se;
        if (integ) { a += wp[k] * Si; b += wp[k] * H * Si; }
        else for (int l = 0; l < p; ++l) M1l[((size_t)s * K + k) * p + l] += se * Xp[i + (size_t)n * l];
      }
      aw[i] = a; bw[i] = b;
    }
#ifdef _OPENMP
#pragma omp critical
#endif
    {
      for (int k = 0; k < K; ++k) Sb_all[k] += Sb[k];
      for (size_t q = 0; q < ms.size(); ++q) ms_all[q] += ms[q];
      for (size_t q = 0; q < M1l.size(); ++q) M1_all[q] += M1l[q];
    }
  }
  for (int k = 0; k < K; ++k) Sbar[k] = Sb_all[k] / n;
  for (int s = 0; s < S; ++s) for (int k = 0; k < K; ++k) msk(s, k) = ms_all[s + (size_t)S * k] / n;
  if (!integ) for (int s = 0; s < S; ++s) for (int k = 0; k < K; ++k) for (int l = 0; l < p; ++l) M1[s](k, l) = M1_all[((size_t)s * K + k) * p + l];

  if (!integ) {
    for (int s = 0; s < S; ++s) for (int k = 0; k < K; ++k) for (int l = 0; l < p; ++l) M1[s](k, l) /= n;
    // G(t) = sum_s [ m_s(t) h_s(t) - H_s(t) M1_s(t) ]
    NumericMatrix G(K, p);
    for (int s = 0; s < S; ++s) for (int k = 0; k < K; ++k) for (int l = 0; l < p; ++l)
      G(k, l) += msk(s, k) * hg[s](k, l) - Hg(s, k) * M1[s](k, l);
    // pointwise influence functions psi_j(t_k)
    NumericMatrix IF(n, K);
    double* IFp = REAL(IF); const double* Gp = REAL(G); const double* dp = REAL(dfb); const double* C2p = REAL(C2g); const double* gp = REAL(grid);
    std::vector<const double*> tmp(S), C2cp(S), jpp(S), dC2p(S), dC2dp(S); std::vector<int> ms_(S);
    for (int s = 0; s < S; ++s) { tmp[s] = REAL(tm[s]); C2cp[s] = REAL(C2c[s]); jpp[s] = REAL(jp[s]); dC2p[s] = REAL(dC2[s]); dC2dp[s] = REAL(dC2d[s]); ms_[s] = tm[s].size(); }
    const double* mskp = REAL(msk); const double* Sbp = REAL(Sbar); const double* stp = REAL(stop); const double* sap = REAL(start);
    const double* efp = REAL(eta_f); const double* stsp = REAL(status);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
    for (int j = 0; j < n; ++j) {
      const int s = sp[j];
      const double ef = std::exp(efp[j]);
      const int ist = int(std::upper_bound(tmp[s], tmp[s] + ms_[s], stp[j]) - tmp[s]) - 1;
      const int ia = int(std::upper_bound(tmp[s], tmp[s] + ms_[s], sap[j]) - tmp[s]) - 1;
      const double C2stop = ist >= 0 ? C2cp[s][ist] : 0.0, C2start = ia >= 0 ? C2cp[s][ia] : 0.0;
      const double jump = (stsp[j] > 0 && ist >= 0 && tmp[s][ist] == stp[j]) ? jpp[s][ist] + ef * (dC2p[s][ist] - dC2dp[s][ist]) : 0.0;
      for (int k = 0; k < K; ++k) {
        const double t = gp[k];
        const double Sj = std::exp(-Hp[s + (size_t)S * k] * ea[j]);
        const double c2k = C2p[s + (size_t)S * k];
        double phi = (stp[j] <= t ? jump : 0.0) - ef * ((stp[j] <= t ? C2stop : c2k) - (sap[j] <= t ? C2start : c2k));
        double gb = 0; for (int l = 0; l < p; ++l) gb += Gp[k + (size_t)K * l] * dp[j + (size_t)n * l];
        IFp[j + (size_t)n * k] = (Sj - Sbp[k]) / n - mskp[s + (size_t)S * k] * phi + gb;
      }
    }
    return List::create(_["surv"] = Sbar, _["IF"] = IF);
  }
  // integral sum_k wts_k Sbar(t_k) and its influence function
  double est = 0; for (int k = 0; k < K; ++k) est += wts[k] * Sbar[k];
  // Gw = sum_k w_k G(t_k) = sum_s sum_k w_k m_s(t_k) h_s(t_k) - (1/n) sum_i x_i exp(eta_i) sum_k w_k H(t_k) S_i(t_k)
  NumericVector Gw(p);
  for (int s = 0; s < S; ++s) for (int k = 0; k < K; ++k) for (int l = 0; l < p; ++l) Gw[l] += wts[k] * msk(s, k) * hg[s](k, l);
  for (int i = 0; i < n; ++i) { const double c = ea[i] * bw[i] / n; for (int l = 0; l < p; ++l) Gw[l] -= c * Xa(i, l); }
  // per stratum prefix / suffix sums over the grid of a_k = w_k m_s(t_k)
  std::vector<NumericVector> SA(S), PC(S);
  for (int s = 0; s < S; ++s) {
    NumericVector sa(K + 1), pc(K + 1);
    for (int k = K - 1; k >= 0; --k) sa[k] = sa[k + 1] + wts[k] * msk(s, k);
    for (int k = 0; k < K; ++k) pc[k + 1] = pc[k] + wts[k] * msk(s, k) * C2g(s, k);
    SA[s] = sa; PC[s] = pc;
  }
  NumericVector IF(n);
  for (int j = 0; j < n; ++j) {
    const int s = strat[j];
    const double a1 = (aw[j] - est) / n;
    const double ef = std::exp(eta_f[j]);
    const int ist = last_le(tm[s], stop[j]), ia = last_le(tm[s], start[j]);
    const double C2stop = ist >= 0 ? C2c[s][ist] : 0.0, C2start = ia >= 0 ? C2c[s][ia] : 0.0;
    const double jump = (status[j] > 0 && ist >= 0 && tm[s][ist] == stop[j]) ? jp[s][ist] + ef * (dC2[s][ist] - dC2d[s][ist]) : 0.0;
    // sum_k a_k phi_j(t_k)
    const int ks = first_ge(grid, stop[j]), ka = first_ge(grid, start[j]);
    const double Fstop = PC[s][ks] + C2stop * SA[s][ks];       // sum_k a_k C2(min(stop, t_k))
    const double Fstart = PC[s][ka] + C2start * SA[s][ka];
    const double part2 = jump * SA[s][ks] - ef * (Fstop - Fstart);
    double gb = 0; for (int l = 0; l < p; ++l) gb += Gw[l] * dfb(j, l);
    IF[j] = a1 - part2 + gb;
  }
  return List::create(_["value"] = est, _["IF"] = IF);
}

// ---- Competing risks: Gray's (1988) K-sample test and the cumulative incidence with Aalen's variance ----
//
// Notation, one stratum, groups r = 1..K, distinct failure times u. Y_r(u) is the number at risk, m1_r(u) and
// m2_r(u) the failures from the cause tested and from any other cause, S_r the all-cause Kaplan-Meier curve,
// F_r the group's cumulative incidence of the cause tested, h_r = Y_r / S_r(u-), H = sum_r h_r, and F0 the
// pooled cumulative incidence under H0, dF0 = m1_.(u) / H. With G0 = 1 - F0 and weight W(u) = G0(u-)^rho,
// the score is z_k = sum_u W [m1_k - m1_. R_k / R_.] with R_k = h_k (1 - F_k(u-)) (Gray 1988, eq. 2.3).
// Its covariance (Gray 1988, Theorem 1 and Section 2), with the H0 estimate R_k / G0 ~ h_k:
//   d_kr(u) = W h_k (1{k = r} - h_r / H),   dGamma0(u) = m1_.(u) / (H G0(u-)),
//   rest_kr(u) = sum_{v > u} d_kr(v) dGamma0(v),
//   a_kr(u) = d_kr(u) + (1 - G0(u) / S_r(u)) rest_kr(u),   b_kr(u) = -(G0(u) / S_r(u)) rest_kr(u),
//   sigma_kk' = sum_r sum_u a_kr a_k'r (S_r(u-) / Y_r) dF0  +  sum_r sum_u b_kr b_k'r (S_r(u-) / Y_r) dF2_r,
// dF2_r = S_r(u-) m2_r / Y_r. Tied failures get the binomial correction (N - m) / (N - 1) for m failures among
// N at risk, with N = H S_r(u-) (the pooled risk set on group r's scale) in the first sum and N = Y_r in the
// second. The rest terms need the whole path, so the data are scanned twice: once for the score and the totals
// C_kr = sum_u d_kr dGamma0, once more for the covariance with rest_kr(u) = C_kr - (running sum through u).
namespace {
inline double tie_fac(double m, double N) { return m > 1 ? (N - m) / (N - 1) : 1.0; }

// walks time-sorted data, stopping at each time with a failure; at a stop, Y holds the risk sets at that time
// and Sp, S, Fp, F the curves just before and at it
struct CrScan {
  const double* t; const int* cz; const int* g; int n, K, pos = 0;
  std::vector<double> Y, m1, m2, gone, Sp, S, Fp, F, h;
  double H = 0, F0p = 0, F0 = 0, M1 = 0;
  CrScan(const NumericVector& time, const IntegerVector& cause, const IntegerVector& grp, int K_)
    : t(time.begin()), cz(cause.begin()), g(grp.begin()), n(time.size()), K(K_), Y(K_, 0.0), m1(K_), m2(K_), gone(K_, 0.0),
      Sp(K_, 1.0), S(K_, 1.0), Fp(K_, 0.0), F(K_, 0.0), h(K_, 0.0) {
    for (int i = 0; i < n; ++i) Y[g[i]] += 1;
  }
  bool next() {
    while (pos < n) {
      for (int r = 0; r < K; ++r) { Y[r] -= gone[r]; gone[r] = 0; m1[r] = 0; m2[r] = 0; }
      const double tt = t[pos];
      for (; pos < n && t[pos] == tt; ++pos) {
        const int r = g[pos]; gone[r] += 1;
        if (cz[pos] == 1) m1[r] += 1; else if (cz[pos] == 2) m2[r] += 1;
      }
      double any = 0; M1 = 0; H = 0;
      for (int r = 0; r < K; ++r) { any += m1[r] + m2[r]; M1 += m1[r]; }
      if (any == 0) continue;
      for (int r = 0; r < K; ++r) {
        Sp[r] = S[r]; Fp[r] = F[r];
        if (Y[r] > 0) { h[r] = Y[r] / Sp[r]; S[r] = Sp[r] * (1 - (m1[r] + m2[r]) / Y[r]); F[r] = Fp[r] + Sp[r] * m1[r] / Y[r]; }
        else h[r] = 0;
        H += h[r];
      }
      F0p = F0; F0 += M1 / H;
      return true;
    }
    return false;
  }
};
}

// Gray's test, one stratum: time-sorted data, cause codes (0 censored, 1 the cause tested, 2 any other),
// groups 0..ng-1. Returns the score of the first ng-1 groups and its covariance.
// [[Rcpp::export]]
List gray_test_cpp(NumericVector time, IntegerVector cause, IntegerVector grp, int ng, double rho) {
  const int K = ng, m = ng - 1;
  NumericVector z(m);
  std::vector<double> C((size_t)m * K, 0.0), d((size_t)m * K);
  auto fill_d = [&](const CrScan& sc, double W) {
    for (int k = 0; k < m; ++k) for (int r = 0; r < K; ++r)
      d[(size_t)k * K + r] = W * sc.h[k] * ((k == r ? 1.0 : 0.0) - sc.h[r] / sc.H);
  };
  {
    CrScan sc(time, cause, grp, K);
    while (sc.next()) {
      if (sc.M1 == 0) continue;
      const double W = std::pow(1 - sc.F0p, rho), dGam = sc.M1 / (sc.H * (1 - sc.F0p));
      double Rdot = 0; for (int r = 0; r < K; ++r) Rdot += sc.h[r] * (1 - sc.Fp[r]);
      for (int k = 0; k < m; ++k) if (sc.Y[k] > 0) z[k] += W * (sc.m1[k] - sc.M1 * sc.h[k] * (1 - sc.Fp[k]) / Rdot);
      fill_d(sc, W);
      for (size_t i = 0; i < C.size(); ++i) C[i] += d[i] * dGam;
    }
  }
  NumericMatrix V(m, m);
  std::vector<double> rest = C, a(m);
  auto add_outer = [&](double w) { for (int i = 0; i < m; ++i) for (int j = 0; j <= i; ++j) V(i, j) += w * a[i] * a[j]; };
  CrScan sc(time, cause, grp, K);
  while (sc.next()) {
    const double G0 = 1 - sc.F0;
    if (sc.M1 > 0) {
      const double W = std::pow(1 - sc.F0p, rho), dGam = sc.M1 / (sc.H * (1 - sc.F0p));
      fill_d(sc, W);
      for (size_t i = 0; i < rest.size(); ++i) rest[i] -= d[i] * dGam;
      for (int r = 0; r < K; ++r) {
        if (sc.Y[r] <= 0) continue;
        const double tau = sc.S[r] > 0 ? 1 - G0 / sc.S[r] : 0.0;
        for (int k = 0; k < m; ++k) a[k] = d[(size_t)k * K + r] + tau * rest[(size_t)k * K + r];
        add_outer(tie_fac(sc.M1, sc.H * sc.Sp[r]) * sc.Sp[r] * sc.M1 / (sc.H * sc.Y[r]));
      }
    }
    for (int r = 0; r < K; ++r) {
      if (sc.m2[r] <= 0 || sc.S[r] <= 0) continue;
      const double q = G0 / sc.S[r];
      for (int k = 0; k < m; ++k) a[k] = q * rest[(size_t)k * K + r];
      add_outer(tie_fac(sc.m2[r], sc.Y[r]) * sc.Sp[r] * sc.Sp[r] * sc.m2[r] / (sc.Y[r] * sc.Y[r]));
    }
  }
  for (int i = 0; i < m; ++i) for (int j = 0; j < i; ++j) V(j, i) = V(i, j);
  return List::create(_["score"] = z, _["var"] = V);
}

// Cumulative incidence of causes 1..K (Kalbfleisch and Prentice 1980), F_k(t) = sum_{u <= t} S(u-) m_k(u) / Y(u),
// with Aalen's (1978) variance. Writing q_u = 1 / (Y - m) = S(u-) / (Y S(u)) and D = F_k(t) - F_k(u),
//   Var F_k(t) = sum_{u <= t} [ m_k c_k (S(u-) / Y - q_u D)^2 + m_o c_o (q_u D)^2 ],
// m_o the competing failures at u and c_k, c_o the binomial tie factors (Y - m) / (Y - 1) of each count. As a
// quadratic in F_k(t) it is A - 2 F_k(t) B + F_k(t)^2 Q with running sums A, B, Q, so one pass gives every point.
// Time-sorted data; cause 0 censored. Returns per cause the estimate and variance at that cause's event times.
// [[Rcpp::export]]
List cif_cpp(NumericVector time, IntegerVector cause, int K) {
  const int n = time.size();
  std::vector<std::vector<double>> T(K), E(K), V(K);
  std::vector<double> F(K, 0.0), A(K, 0.0), B(K, 0.0), Q(K, 0.0), mk(K);
  double S = 1.0;
  int pos = 0;
  while (pos < n) {
    const double tt = time[pos], Y = n - pos;
    std::fill(mk.begin(), mk.end(), 0.0);
    for (; pos < n && time[pos] == tt; ++pos) if (cause[pos] > 0) mk[cause[pos] - 1] += 1;
    double mtot = 0; for (int k = 0; k < K; ++k) mtot += mk[k];
    if (mtot == 0) continue;
    const double Sp = S; S = Sp * (1 - mtot / Y);
    const double q = Y > mtot ? 1 / (Y - mtot) : 0.0, p = Sp / Y;
    for (int k = 0; k < K; ++k) {
      const double own = mk[k], oth = mtot - own;
      if (own > 0) F[k] += p * own;
      if (oth > 0 && q > 0) {
        const double w = oth * tie_fac(oth, Y), al = q * F[k];
        A[k] += w * al * al; B[k] += w * al * q; Q[k] += w * q * q;
      }
      if (own > 0) {
        const double w = own * tie_fac(own, Y), al = p + q * F[k];
        A[k] += w * al * al; B[k] += w * al * q; Q[k] += w * q * q;
        T[k].push_back(tt); E[k].push_back(F[k]);
        V[k].push_back(std::max(0.0, A[k] - 2 * F[k] * B[k] + F[k] * F[k] * Q[k]));
      }
    }
  }
  List out(K);
  for (int k = 0; k < K; ++k) out[k] = List::create(_["time"] = wrap(T[k]), _["est"] = wrap(E[k]), _["var"] = wrap(V[k]));
  return out;
}

// Exact conditional likelihood of matched sets (conditional logistic regression, and the exact partial
// likelihood of a Cox model with one event time per stratum): per stratum, sum of the cases' eta minus
// log e_d(exp(eta)), the elementary symmetric polynomial of degree d (d = cases), with gradient and Hessian by
// the same recursion. Rows grouped by stratum (strat sorted). Rescaled at each step to avoid overflow.
// [[Rcpp::export]]
List clogit_exact_cpp(NumericVector eta, NumericMatrix X, IntegerVector strat, IntegerVector status) {
  const int n = eta.size(), p = X.ncol();
  double ll = 0;
  NumericVector grad(p); NumericMatrix hess(p, p);
  int a = 0;
  while (a < n) {
    int b = a; while (b + 1 < n && strat[b + 1] == strat[a]) ++b;
    int d = 0; double emax = -1e300;
    for (int i = a; i <= b; ++i) { d += status[i]; emax = std::max(emax, eta[i]); }
    if (d > 0 && d < b - a + 1) {
      // E[k], D[k] (p), H[k] (p x p) for k = 0..d, over the subjects processed so far (scaled)
      std::vector<double> E(d + 1, 0.0), D((size_t)(d + 1) * p, 0.0), H((size_t)(d + 1) * p * p, 0.0);
      E[0] = 1.0; double logscale = 0;
      for (int i = a; i <= b; ++i) {
        const double r = std::exp(eta[i] - emax);
        const int kmax = std::min(d, i - a + 1);
        for (int k = kmax; k >= 1; --k) {
          const double Ek1 = E[k - 1];
          double* Dk = &D[(size_t)k * p]; const double* Dk1 = &D[(size_t)(k - 1) * p];
          double* Hk = &H[(size_t)k * p * p]; const double* Hk1 = &H[(size_t)(k - 1) * p * p];
          for (int u = 0; u < p; ++u) {
            const double xu = X(i, u);
            for (int v = 0; v < p; ++v) Hk[u * p + v] += r * (Hk1[u * p + v] + xu * Dk1[v] + Dk1[u] * X(i, v) + xu * X(i, v) * Ek1);
          }
          for (int u = 0; u < p; ++u) Dk[u] += r * (Dk1[u] + X(i, u) * Ek1);
          E[k] += r * Ek1;
        }
        // rescale so that E[d] stays near 1
        double sc = 0; for (int k = 0; k <= d; ++k) sc = std::max(sc, E[k]);
        if (sc > 1e100 || (sc < 1e-100 && sc > 0)) {
          for (int k = 0; k <= d; ++k) E[k] /= sc;
          for (auto& z : D) z /= sc; for (auto& z : H) z /= sc;
          logscale += std::log(sc);
        }
      }
      const double Ed = E[d];
      const double* Dd = &D[(size_t)d * p]; const double* Hd = &H[(size_t)d * p * p];
      double se = 0; std::vector<double> sx(p, 0.0);
      for (int i = a; i <= b; ++i) if (status[i]) { se += eta[i]; for (int u = 0; u < p; ++u) sx[u] += X(i, u); }
      ll += se - (std::log(Ed) + logscale + d * emax);
      for (int u = 0; u < p; ++u) grad[u] += sx[u] - Dd[u] / Ed;
      for (int u = 0; u < p; ++u) for (int v = 0; v < p; ++v) hess(u, v) -= Hd[u * p + v] / Ed - (Dd[u] / Ed) * (Dd[v] / Ed);
    }
    a = b + 1;
  }
  return List::create(_["loglik"] = ll, _["gradient"] = grad, _["hessian"] = hess);
}

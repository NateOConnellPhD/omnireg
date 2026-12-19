// g-computation of survival curves and restricted mean survival time from a Cox model, with influence
// functions (Breslow baseline, coefficients through dfbeta), O(n * K) for K grid times.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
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

// Exact conditional likelihood of one set of rows with d cases: the cases' eta minus log e_d(exp(eta)), e_d the
// elementary symmetric polynomial of degree d over the set, with its gradient and Hessian by the same recursion
// (adding one row at a time: e_k += r e_{k-1}, and likewise for the derivatives). Rescaled to avoid overflow.
static void esp_set(const std::vector<int>& idx, const std::vector<char>& cs, int d, const NumericVector& eta, const NumericMatrix& X,
                    double& ll, NumericVector& grad, NumericMatrix& hess) {
  const int p = X.ncol();
  double emax = -1e300; for (int i : idx) emax = std::max(emax, eta[i]);
  std::vector<double> E(d + 1, 0.0), D((size_t)(d + 1) * p, 0.0), H((size_t)(d + 1) * p * p, 0.0);
  E[0] = 1.0; double logscale = 0; int seen = 0;
  for (int i : idx) {
    const double r = std::exp(eta[i] - emax);
    ++seen;
    const int kmax = std::min(d, seen);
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
    if ((seen & 63) != 0) continue;                // the largest coefficient at most doubles per row (r <= 1)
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
  for (size_t q = 0; q < idx.size(); ++q) if (cs[q]) { const int i = idx[q]; se += eta[i]; for (int u = 0; u < p; ++u) sx[u] += X(i, u); }
  ll += se - (std::log(Ed) + logscale + d * emax);
  for (int u = 0; u < p; ++u) grad[u] += sx[u] - Dd[u] / Ed;
  for (int u = 0; u < p; ++u) for (int v = 0; v < p; ++v) hess(u, v) -= Hd[u * p + v] / Ed - (Dd[u] / Ed) * (Dd[v] / Ed);
}

// Exact conditional likelihood of matched sets (conditional logistic regression): rows grouped by stratum
// (strat sorted), each stratum one set
// [[Rcpp::export]]
List clogit_exact_cpp(NumericVector eta, NumericMatrix X, IntegerVector strat, IntegerVector status) {
  const int n = eta.size(), p = X.ncol();
  double ll = 0;
  NumericVector grad(p); NumericMatrix hess(p, p);
  int a = 0;
  std::vector<int> idx; std::vector<char> cs;
  while (a < n) {
    int b = a; while (b + 1 < n && strat[b + 1] == strat[a]) ++b;
    int d = 0; for (int i = a; i <= b; ++i) d += status[i];
    if (d > 0 && d < b - a + 1) {
      idx.clear(); cs.clear();
      for (int i = a; i <= b; ++i) { idx.push_back(i); cs.push_back(status[i] ? 1 : 0); }
      esp_set(idx, cs, d, eta, X, ll, grad, hess);
    }
    a = b + 1;
  }
  return List::create(_["loglik"] = ll, _["gradient"] = grad, _["hessian"] = hess);
}

// Exact partial likelihood of a Cox model with tied event times (Kalbfleisch and Prentice's discrete-time
// likelihood, coxph's ties = "exact"): at each event time the d events against the risk set form one matched set,
// the term being the events' eta minus log e_d, e_d the elementary symmetric polynomial of degree d of exp(eta)
// over the risk set. Without delayed entry the risk sets are nested, so one sweep down the event times builds the
// polynomial and its derivatives incrementally (each subject added once: e_k += r e_{k-1} for k up to the largest
// d of the stratum) and every event time reads its degree: O(n d_max p^2) in all. Each degree carries its own
// scale (log factor), since e_k over a large risk set spans hundreds of orders of magnitude across k. With
// delayed entry the risk sets are not nested and each tied time runs the recursion over its own risk set.
// [[Rcpp::export]]
List cox_exact_cpp(NumericVector start, NumericVector stop, IntegerVector status, IntegerVector strat, NumericVector eta, NumericMatrix X) {
  const int n = eta.size(), p = X.ncol(), pt = p * (p + 1) / 2;
  double ll = 0;
  NumericVector grad(p); NumericMatrix hess(p, p);
  int ns = 0; for (int i = 0; i < n; ++i) ns = std::max(ns, strat[i] + 1);
  std::vector<std::vector<int>> rows(ns); for (int i = 0; i < n; ++i) rows[strat[i]].push_back(i);
  std::vector<int> idx; std::vector<char> cs;
  std::vector<double> xi(p);
  for (int s = 0; s < ns; ++s) {
    std::vector<int>& r = rows[s]; if (r.empty()) continue;
    std::vector<int> bystop = r;
    std::sort(bystop.begin(), bystop.end(), [&](int a, int b) { return stop[a] > stop[b]; });
    double c = -1e300; for (int i : r) c = std::max(c, eta[i]);
    // event times (descending) with their counts; nested risk sets when no entry time reaches an event time
    std::vector<std::pair<size_t, size_t>> blocks; int dmax = 0; double tmin = 1e300;
    for (size_t q = 0; q < bystop.size();) {
      const double t = stop[bystop[q]]; size_t q2 = q; int dd = 0;
      while (q2 < bystop.size() && stop[bystop[q2]] == t) { dd += status[bystop[q2]]; ++q2; }
      blocks.emplace_back(q, q2); if (dd > 0) { dmax = std::max(dmax, dd); tmin = std::min(tmin, t); }
      q = q2;
    }
    if (dmax == 0) continue;
    bool nested = true; for (int i : r) if (start[i] >= tmin) { nested = false; break; }
    if (nested) {
      const int L = dmax + 1, B = 1 + p + pt;                 // per degree: e, D (p), H (lower triangle)
      std::vector<double> A((size_t)L * B, 0.0), sc(L, 0.0), g(L, 1.0);
      A[0] = 1.0; int added = 0;
      for (auto& bl : blocks) {
        for (size_t q = bl.first; q < bl.second; ++q) {
          const int i = bystop[q]; const double ri = std::exp(eta[i] - c);
          for (int u = 0; u < p; ++u) xi[u] = X(i, u);
          ++added; const int kmax = std::min(dmax, added);
          for (int k = kmax; k >= 1; --k) {
            double* Ak = &A[(size_t)k * B]; const double* A1 = &A[(size_t)(k - 1) * B];
            if (Ak[0] == 0.0 && k == added) { sc[k] = sc[k - 1]; g[k] = 1.0; }   // first touch: the scale of degree k - 1
            const double f = ri * g[k], e1 = A1[0];
            const double* D1 = A1 + 1; const double* H1 = A1 + 1 + p;
            double* Dk = Ak + 1; double* Hk = Ak + 1 + p;
            int t2 = 0;
            for (int u = 0; u < p; ++u) for (int v = 0; v <= u; ++v, ++t2) Hk[t2] += f * (H1[t2] + xi[u] * D1[v] + D1[u] * xi[v] + xi[u] * xi[v] * e1);
            for (int u = 0; u < p; ++u) Dk[u] += f * (D1[u] + xi[u] * e1);
            Ak[0] += f * e1;
          }
          // per-degree rescaling keeps every e_k near 1
          for (int k = 1; k <= kmax; ++k) {
            double* Ak = &A[(size_t)k * B]; const double ek = Ak[0];
            if (ek > 1e50 || (ek < 1e-50 && ek > 0)) {
              for (int j = 0; j < B; ++j) Ak[j] /= ek;
              sc[k] += std::log(ek);
              g[k] = std::exp(sc[k - 1] - sc[k]); if (k + 1 < L) g[k + 1] = std::exp(sc[k] - sc[k + 1]);
            }
          }
        }
        int dd = 0; for (size_t q = bl.first; q < bl.second; ++q) dd += status[bystop[q]];
        if (dd == 0) continue;
        const double* Ad = &A[(size_t)dd * B]; const double ed = Ad[0];
        double se = 0; std::vector<double> sx(p, 0.0);
        for (size_t q = bl.first; q < bl.second; ++q) if (status[bystop[q]]) { const int i = bystop[q]; se += eta[i]; for (int u = 0; u < p; ++u) sx[u] += X(i, u); }
        ll += se - (std::log(ed) + sc[dd] + dd * c);
        const double* Dd = Ad + 1; const double* Hd = Ad + 1 + p;
        for (int u = 0; u < p; ++u) grad[u] += sx[u] - Dd[u] / ed;
        int t2 = 0;
        for (int u = 0; u < p; ++u) for (int v = 0; v <= u; ++v, ++t2) { const double h = Hd[t2] / ed - (Dd[u] / ed) * (Dd[v] / ed); hess(u, v) -= h; if (v != u) hess(v, u) -= h; }
      }
      continue;
    }
    // delayed entry: running sums for single events, the recursion over the risk set at tied times
    std::vector<int> bystart = r;
    std::sort(bystart.begin(), bystart.end(), [&](int a, int b) { return start[a] > start[b]; });
    double S0 = 0; std::vector<double> S1(p, 0.0), S2((size_t)p * p, 0.0);
    auto upd = [&](int i, double sg) {
      const double ri = sg * std::exp(eta[i] - c); S0 += ri;
      for (int u = 0; u < p; ++u) { const double xu = X(i, u); S1[u] += ri * xu; for (int v = 0; v <= u; ++v) S2[(size_t)u * p + v] += ri * xu * X(i, v); }
    };
    size_t pa = 0, pr = 0;
    for (auto& bl : blocks) {
      const size_t q = bl.first, q2 = bl.second; const double t = stop[bystop[q]];
      int dd = 0; for (size_t k = q; k < q2; ++k) dd += status[bystop[k]];
      while (pa < q2) upd(bystop[pa++], 1.0);
      while (pr < bystart.size() && start[bystart[pr]] >= t) upd(bystart[pr++], -1.0);
      if (dd == 1) {
        int e = -1; for (size_t k = q; k < q2; ++k) if (status[bystop[k]]) e = bystop[k];
        ll += eta[e] - c - std::log(S0);
        for (int u = 0; u < p; ++u) grad[u] += X(e, u) - S1[u] / S0;
        for (int u = 0; u < p; ++u) for (int v = 0; v <= u; ++v) { const double h = S2[(size_t)u * p + v] / S0 - (S1[u] / S0) * (S1[v] / S0); hess(u, v) -= h; if (v != u) hess(v, u) -= h; }
      } else if (dd > 1) {
        idx.clear(); cs.clear();
        for (size_t k = 0; k < q2; ++k) { const int i = bystop[k]; if (start[i] < t) { idx.push_back(i); cs.push_back(stop[i] == t && status[i] ? 1 : 0); } }
        esp_set(idx, cs, dd, eta, X, ll, grad, hess);
      }
    }
  }
  return List::create(_["loglik"] = ll, _["gradient"] = grad, _["hessian"] = hess);
}

// weighted log-rank tests (Fleming-Harrington G(rho, gamma): w(t) = S(t-)^rho (1 - S(t-))^gamma, S the pooled
// Kaplan-Meier within the stratum; rho = gamma = 0 is the log-rank test, rho = 1 Peto-Peto's). Rows sorted by
// stratum then exit time; delayed entry (counting-process data) through entry times; case weights. One pass over
// the event times per stratum, risk sets updated incrementally: O(n log n + m K^2) for m event times, K groups.
// [[Rcpp::export]]
List logrank_cpp(NumericVector start, NumericVector stop, IntegerVector status, IntegerVector grp, IntegerVector strat,
                 NumericVector w, int K, double rho, double gam) {
  const int n = stop.size();
  NumericVector O(K), E(K); NumericMatrix V(K, K);
  int nstrat = 0;
  for (int i = 0; i < n; ++i) {
    if (strat[i] < 0 || grp[i] < 0 || grp[i] >= K || IntegerVector::is_na(strat[i]) || IntegerVector::is_na(grp[i])) stop("logrank: invalid group or stratum code");
    nstrat = std::max(nstrat, strat[i] + 1);
  }
  std::vector<std::vector<int>> rows(nstrat);
  for (int i = 0; i < n; ++i) rows[strat[i]].push_back(i);
  for (int s = 0; s < nstrat; ++s) {
    std::vector<int>& r = rows[s]; if (r.empty()) continue;
    // sort (key, row) pairs: contiguous keys sort much faster than indirect comparisons
    auto sorted_by = [&](const NumericVector& key) {
      std::vector<std::pair<double, int>> kv(r.size());
      for (size_t q = 0; q < r.size(); ++q) kv[q] = std::make_pair(key[r[q]], r[q]);
      std::sort(kv.begin(), kv.end());
      std::vector<int> o(r.size()); for (size_t q = 0; q < r.size(); ++q) o[q] = kv[q].second;
      return o;
    };
    bool delayed = false; for (int i : r) if (std::isfinite(start[i])) { delayed = true; break; }
    std::vector<int> byexit = sorted_by(stop), byentry;
    if (delayed) byentry = sorted_by(start); else byentry = r;    // right-censored: everyone is at risk from the start
    // distinct event times
    std::vector<double> et; for (int i : byexit) if (status[i] == 1 && (et.empty() || stop[i] != et.back())) et.push_back(stop[i]);
    std::vector<double> nk(K, 0.0), dk(K, 0.0);
    size_t pe = 0, px = 0;                       // pointers: entries with start < t added; exits with stop < t removed
    double S = 1.0;
    for (double t : et) {
      while (pe < byentry.size() && start[byentry[pe]] < t) { int i = byentry[pe++]; nk[grp[i]] += w[i]; }
      while (px < byexit.size() && stop[byexit[px]] < t) { int i = byexit[px++]; nk[grp[i]] -= w[i]; }
      std::fill(dk.begin(), dk.end(), 0.0);
      for (size_t q = px; q < byexit.size() && stop[byexit[q]] == t; ++q) { int i = byexit[q]; if (status[i] == 1) dk[grp[i]] += w[i]; }
      double N = 0, D = 0; for (int k = 0; k < K; ++k) { N += nk[k]; D += dk[k]; }
      if (N <= 0 || D <= 0) continue;
      const double wt = std::pow(S, rho) * std::pow(1.0 - S, gam);
      const double cf = (N > 1) ? D * (N - D) / (N - 1) : 0.0;
      for (int k = 0; k < K; ++k) {
        const double ek = D * nk[k] / N;
        O[k] += wt * dk[k]; E[k] += wt * ek;
        for (int l = 0; l < K; ++l) V(k, l) += wt * wt * cf * (nk[k] / N) * ((k == l ? 1.0 : 0.0) - nk[l] / N);
      }
      S *= 1.0 - D / N;
    }
  }
  return List::create(Named("obs") = O, Named("exp") = E, Named("var") = V);
}

// Jackknife (leave-one-out) Kaplan-Meier: S_{-i}(t) at the requested times and the restricted mean
// int_0^tau S_{-i} for every subject in O(n log n) in all. Removing subject i lowers the risk set by one at the
// event times before its time (and the deaths by delta_i at its own time); after its time nothing changes. So
// log S_{-i} = L1 (the risk set minus one) up to the time, one special factor there, then the ordinary factors;
// the restricted means use prefix sums of the L1 curve and suffix recursions of the ordinary one, products of
// factors throughout (no division by a survival that can reach zero). Right-censored data; ties: deaths before
// censorings.
// [[Rcpp::export]]
List km_jackknife_cpp(NumericVector time, IntegerVector status, NumericVector times, double tau) {
  const int n = time.size();
  std::vector<int> o(n); for (int i = 0; i < n; ++i) o[i] = i;
  std::sort(o.begin(), o.end(), [&](int a, int b) { return time[a] < time[b]; });
  // distinct event times, deaths and risk sets
  std::vector<double> tk; std::vector<double> dk, rk;
  for (int q = 0; q < n;) {
    const double t = time[o[q]]; int q2 = q; int d = 0;
    while (q2 < n && time[o[q2]] == t) { d += status[o[q2]]; ++q2; }
    if (d > 0) { tk.push_back(t); dk.push_back(d); rk.push_back(n - q); }
    q = q2;
  }
  const int K = tk.size();
  // ordinary and risk-set-minus-one factors
  std::vector<double> f0(K), f1(K);
  for (int k = 0; k < K; ++k) { f0[k] = 1 - dk[k] / rk[k]; f1[k] = rk[k] > 1 ? 1 - dk[k] / (rk[k] - 1) : 1.0; if (f1[k] < 0) f1[k] = 0; }
  std::vector<double> S1(K + 1, 1.0), S0(K + 1, 1.0);      // S1[k] = prod_{j<k} f1, S0 likewise (S at t_{k-1})
  for (int k = 0; k < K; ++k) { S1[k + 1] = S1[k] * f1[k]; S0[k + 1] = S0[k] * f0[k]; }
  const int m = times.size();
  NumericMatrix Sj(n, m); NumericVector full(m);
  // index of the last event time <= t
  auto last_le = [&](double t) { return (int)(std::upper_bound(tk.begin(), tk.end(), t) - tk.begin()) - 1; };
  std::vector<int> kt(m); for (int j = 0; j < m; ++j) { kt[j] = last_le(times[j]); full[j] = S0[kt[j] + 1]; }
  // restricted mean pieces: event times before tau, widths
  int Kt = (int)(std::lower_bound(tk.begin(), tk.end(), tau) - tk.begin());   // event times < tau
  std::vector<double> wd(Kt);
  for (int k = 0; k < Kt; ++k) wd[k] = (k + 1 < Kt ? tk[k + 1] : tau) - tk[k];
  const double w0 = Kt > 0 ? tk[0] : tau;                    // time before the first event (S = 1)
  std::vector<double> P1(Kt + 1, 0.0);                       // P1[a] = sum_{k<a} S1[k+1] wd[k]
  for (int k = 0; k < Kt; ++k) P1[k + 1] = P1[k] + S1[k + 1] * wd[k];
  std::vector<double> T0(Kt + 2, 0.0);                       // T0[a] = sum_{k>=a} (prod_{a<j<=k} f0[j]) wd[k]
  for (int k = Kt - 1; k >= 0; --k) T0[k] = wd[k] + (k + 1 < Kt ? f0[k + 1] * T0[k + 1] : 0.0);
  double rmst_full = w0; for (int k = 0; k < Kt; ++k) rmst_full += S0[k + 1] * wd[k];
  NumericVector Rj(n);
  for (int i = 0; i < n; ++i) {
    const double y = time[i];
    const int a = (int)(std::lower_bound(tk.begin(), tk.end(), y) - tk.begin());   // event times < y
    const bool eq = a < K && tk[a] == y;
    const double ci = eq ? (rk[a] > 1 ? std::max(0.0, 1 - (dk[a] - status[i]) / (rk[a] - 1)) : 1.0) : 1.0;
    for (int j = 0; j < m; ++j) {
      const int k = kt[j];
      double s;
      // products of ordinary factors over a range as ratios of S0 (positive wherever a later event time exists)
      if (k < a) s = S1[k + 1];
      else if (eq) s = S1[a] * ci * (k > a ? S0[k + 1] / S0[a + 1] : 1.0);
      else s = S1[a] * S0[k + 1] / S0[a];
      Sj(i, j) = s;
    }
    if (a >= Kt) Rj[i] = w0 + P1[Kt];
    else if (eq) Rj[i] = w0 + P1[a] + S1[a] * ci * (wd[a] + (a + 1 < Kt ? f0[a + 1] * T0[a + 1] : 0.0));
    else Rj[i] = w0 + P1[a] + S1[a] * f0[a] * T0[a];
  }
  return List::create(_["surv"] = Sj, _["surv_full"] = full, _["rmst"] = Rj, _["rmst_full"] = rmst_full);
}

// Lin and Ying (1994) additive hazards model lambda(t | Z) = lambda0(t) + beta'Z, in closed form: with
// S0, S1, S2 the at-risk sums of 1, Z, ZZ' (constant between consecutive entry and exit times),
// A = int (S2 - S1 S1' / S0) dt, b = sum over events of (Z_i - Zbar(t_i)), beta = A^-1 b; the baseline
// dLambda0 = (dN - beta'S1 dt) / S0. Each subject's estimating-function residual
// W_i = int (Z_i - Zbar) (dN_i - Y_i (dLambda0 + beta'Z_i dt)) comes from cumulative integrals of Zbar dLambda0
// and Zbar dt read at its entry and exit, for the robust (sandwich) covariance; the model-based middle is the sum
// over events of (Z_i - Zbar)^2. One sweep over the sorted times: O(n log n + n p^2).
// [[Rcpp::export]]
List lin_ying_cpp(NumericVector entry, NumericVector exit, IntegerVector status, NumericMatrix X) {
  const int n = exit.size(), p = X.ncol();
  std::vector<std::pair<double, int>> ev; ev.reserve(2 * n);     // (time, i+1 entry / -(i+1) exit)
  for (int i = 0; i < n; ++i) { ev.emplace_back(entry[i], i + 1); ev.emplace_back(exit[i], -(i + 1)); }
  std::sort(ev.begin(), ev.end(), [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
    return a.first < b.first || (a.first == b.first && a.second < b.second); });
  std::vector<double> tt, L0; std::vector<Eigen::VectorXd> C1, D1, Zb;
  Eigen::MatrixXd A(p, p), Bm(p, p); Eigen::VectorXd bvec(p);
  auto sweep = [&](const Eigen::VectorXd* beta) {
    double S0 = 0; Eigen::VectorXd S1 = Eigen::VectorXd::Zero(p); Eigen::MatrixXd S2 = Eigen::MatrixXd::Zero(p, p);
    A.setZero(); bvec.setZero(); Bm.setZero();
    double tprev = ev.empty() ? 0 : ev[0].first, L = 0; Eigen::VectorXd c1 = Eigen::VectorXd::Zero(p), d1 = Eigen::VectorXd::Zero(p);
    tt.clear(); L0.clear(); C1.clear(); D1.clear(); Zb.clear();
    size_t q = 0;
    while (q < ev.size()) {
      const double t = ev[q].first;
      Eigen::VectorXd zb = S0 > 0 ? Eigen::VectorXd(S1 / S0) : Eigen::VectorXd::Zero(p);
      if (S0 > 0 && t > tprev) {                                // the interval (tprev, t] with the current risk set
        const double dt = t - tprev;
        A.noalias() += (S2 - S1 * S1.transpose() / S0) * dt;
        d1 += zb * dt;
        if (beta) { const double bs = beta->dot(S1) / S0; L -= bs * dt; c1 -= zb * (bs * dt); }
      }
      size_t q2 = q; int dn = 0; Eigen::VectorXd zs = Eigen::VectorXd::Zero(p);
      while (q2 < ev.size() && ev[q2].first == t) { const int c = ev[q2].second; if (c < 0 && status[-c - 1]) { ++dn; for (int u = 0; u < p; ++u) zs[u] += X(-c - 1, u); } ++q2; }
      if (dn > 0 && S0 > 0) {                                   // events at t, against the same risk set
        bvec += zs - dn * zb;
        for (size_t k = q; k < q2; ++k) { const int c = ev[k].second; if (c < 0 && status[-c - 1]) { Eigen::VectorXd r(p); for (int u = 0; u < p; ++u) r[u] = X(-c - 1, u) - zb[u]; Bm.noalias() += r * r.transpose(); } }
        L += dn / S0; c1 += zb * (dn / S0);
      }
      tt.push_back(t); L0.push_back(L); C1.push_back(c1); D1.push_back(d1); Zb.push_back(zb);
      for (size_t k = q; k < q2; ++k) {                         // exits (sorted first) then entries at t
        const int c = ev[k].second; const int i = c > 0 ? c - 1 : -c - 1; const double sg = c > 0 ? 1.0 : -1.0;
        S0 += sg; for (int u = 0; u < p; ++u) { S1[u] += sg * X(i, u); for (int v = 0; v < p; ++v) S2(u, v) += sg * X(i, u) * X(i, v); }
      }
      tprev = t; q = q2;
    }
  };
  sweep(nullptr);
  Eigen::VectorXd beta = A.ldlt().solve(bvec);
  sweep(&beta);
  auto at = [&](double t) { return (int)(std::upper_bound(tt.begin(), tt.end(), t) - tt.begin()) - 1; };
  Eigen::MatrixXd W(n, p);
  for (int i = 0; i < n; ++i) {
    const int ke = at(entry[i]), kx = at(exit[i]);
    Eigen::VectorXd z(p); for (int u = 0; u < p; ++u) z[u] = X(i, u);
    Eigen::VectorXd w = -z * (L0[kx] - L0[ke]) + (C1[kx] - C1[ke]) - z.dot(beta) * (z * (exit[i] - entry[i]) - (D1[kx] - D1[ke]));
    if (status[i]) w += z - Zb[kx];
    W.row(i) = w.transpose();
  }
  return List::create(_["beta"] = beta, _["A"] = A, _["B"] = Bm, _["W"] = W, _["time"] = tt, _["cumhaz"] = L0);
}

// Leave-one-out Aalen-Johansen cumulative incidence of one cause, at times and integrated to tau (restricted mean
// time lost), in O(n log n): with S1 the all-cause survival over risk sets less one and S0 the ordinary one, a subject's
// removal changes the terms before its time (risk sets less one: prefix sums P1), its own time (its death removed) and
// rescales everything after (ratios of S0), so CIF_{-i}(t_k) = A_i + B_i C0(t_k) after its time, C0 the full prefix sums.
// [[Rcpp::export]]
List aj_jackknife_cpp(NumericVector time, IntegerVector state, int cause, NumericVector times, double tau) {
  const int n = time.size();
  std::vector<int> o(n); for (int i = 0; i < n; ++i) o[i] = i;
  std::sort(o.begin(), o.end(), [&](int a, int b) { return time[a] < time[b]; });
  std::vector<double> tk, dk, ck, rk;
  for (int q = 0; q < n;) {
    const double t = time[o[q]]; int q2 = q; double d = 0, c = 0;
    while (q2 < n && time[o[q2]] == t) { d += state[o[q2]] > 0; c += state[o[q2]] == cause; ++q2; }
    if (d > 0) { tk.push_back(t); dk.push_back(d); ck.push_back(c); rk.push_back(n - q); }
    q = q2;
  }
  const int K = tk.size();
  std::vector<double> S0(K + 1, 1.0), S1(K + 1, 1.0), C0(K + 1, 0.0), P1(K + 1, 0.0);
  for (int k = 0; k < K; ++k) {
    const double f0 = 1 - dk[k] / rk[k], f1 = rk[k] > 1 ? std::max(0.0, 1 - dk[k] / (rk[k] - 1)) : 0.0;
    C0[k + 1] = C0[k] + S0[k] * ck[k] / rk[k];
    P1[k + 1] = P1[k] + (rk[k] > 1 ? S1[k] * ck[k] / (rk[k] - 1) : 0.0);
    S0[k + 1] = S0[k] * f0; S1[k + 1] = S1[k] * f1;
  }
  auto last_le = [&](double t) { return (int)(std::upper_bound(tk.begin(), tk.end(), t) - tk.begin()) - 1; };
  const int m = times.size();
  std::vector<int> kt(m); NumericVector full(m);
  for (int j = 0; j < m; ++j) { kt[j] = last_le(times[j]); full[j] = C0[kt[j] + 1]; }
  // integration to tau: event times before tau, interval widths, prefix sums of P1 w, w, C0 w
  const int Kt = (int)(std::lower_bound(tk.begin(), tk.end(), tau) - tk.begin());
  std::vector<double> wd(Kt), QP(Kt + 1, 0.0), QW(Kt + 1, 0.0), QC(Kt + 1, 0.0);
  for (int k = 0; k < Kt; ++k) { wd[k] = (k + 1 < Kt ? tk[k + 1] : tau) - tk[k];
    QP[k + 1] = QP[k] + P1[k + 1] * wd[k]; QW[k + 1] = QW[k] + wd[k]; QC[k + 1] = QC[k] + C0[k + 1] * wd[k]; }
  const double rmtl_full = QC[Kt];
  NumericMatrix Cj(n, m); NumericVector Rj(n);
  for (int i = 0; i < n; ++i) {
    const double y = time[i]; const int si = state[i];
    const int a = (int)(std::lower_bound(tk.begin(), tk.end(), y) - tk.begin());
    const bool eq = a < K && tk[a] == y;
    double A, B, base;          // CIF_{-i}(t_k) = A + B C0[k+1] for event indices k >= a; base = value at k = a (eq)
    if (eq) {
      const double r1 = rk[a] - 1;
      const double own = r1 > 0 ? S1[a] * (ck[a] - (si == cause)) / r1 : 0.0;
      const double ci = r1 > 0 ? std::max(0.0, 1 - (dk[a] - (si > 0)) / r1) : 0.0;
      B = S0[a + 1] > 0 ? S1[a] * ci / S0[a + 1] : 0.0; base = P1[a] + own; A = base - B * C0[a + 1];
    } else { B = S0[a] > 0 ? S1[a] / S0[a] : 0.0; A = P1[a] - B * C0[a]; base = 0; }
    for (int j = 0; j < m; ++j) { const int k = kt[j]; Cj(i, j) = k < a ? P1[k + 1] : A + B * C0[k + 1]; }
    const int b = std::min(a, Kt);
    Rj[i] = QP[b] + (Kt > b ? A * (QW[Kt] - QW[b]) + B * (QC[Kt] - QC[b]) : 0.0);
    (void)base;
  }
  return List::create(_["cif"] = Cj, _["cif_full"] = full, _["rmtl"] = Rj, _["rmtl_full"] = rmtl_full);
}

// Aalen's nonparametric additive hazards model, lambda_i(t) = X_i' b(t): cumulative coefficients
// B(t) = sum over event times of (X'Y X)^-1 X' dN, with the model-based variance sum (X^-) diag(dN) (X^-)' and the
// robust variance sum_i W_i W_i', W_i(t) = sum (X'Y X)^-1 X_i (dN_i - Y_i X_i' dB) (Aalen 1989; timereg's aalen()).
// Risk sets by one sweep over entry and exit times; time-fixed covariates.
// [[Rcpp::export]]
List aalen_np_cpp(NumericVector entry, NumericVector exit, IntegerVector status, const Eigen::Map<Eigen::MatrixXd> X,
                  IntegerVector cluster, int ncl) {
  const int n = X.rows(), p = X.cols();
  std::vector<int> oe(n), ox(n); for (int i = 0; i < n; ++i) { oe[i] = i; ox[i] = i; }
  std::sort(oe.begin(), oe.end(), [&](int a, int b) { return entry[a] < entry[b]; });
  std::sort(ox.begin(), ox.end(), [&](int a, int b) { return exit[a] < exit[b]; });
  std::vector<double> et; for (int i = 0; i < n; ++i) if (status[i]) et.push_back(exit[i]);
  std::sort(et.begin(), et.end()); et.erase(std::unique(et.begin(), et.end()), et.end());
  const int K = et.size();
  Eigen::MatrixXd S = Eigen::MatrixXd::Zero(p, p), Vm = Eigen::MatrixXd::Zero(p, p), Vr = Eigen::MatrixXd::Zero(p, p);
  Eigen::MatrixXd W = Eigen::MatrixXd::Zero(p, ncl);          // martingale-residual processes, by cluster (subject)
  std::vector<int> risk; std::vector<int> pos(n, -1);
  NumericMatrix B(K, p), VB(K, p), RB(K, p); Eigen::VectorXd Bc = Eigen::VectorXd::Zero(p);
  int qe = 0, qx = 0, kmax = K;
  for (int k = 0; k < K; ++k) {
    const double t = et[k];
    while (qe < n && entry[oe[qe]] < t) { const int i = oe[qe++]; S.noalias() += X.row(i).transpose() * X.row(i); pos[i] = risk.size(); risk.push_back(i); }
    while (qx < n && exit[ox[qx]] < t) { const int i = ox[qx++]; if (pos[i] >= 0) { S.noalias() -= X.row(i).transpose() * X.row(i);
        const int j = pos[i], last = risk.back(); risk[j] = last; pos[last] = j; risk.pop_back(); pos[i] = -1; } }
    Eigen::LDLT<Eigen::MatrixXd> f(S);
    if (f.info() != Eigen::Success || f.rcond() < 1e-12) { kmax = k; break; }
    Eigen::VectorXd xd = Eigen::VectorXd::Zero(p);
    for (int i : risk) if (exit[i] == t && status[i]) xd += X.row(i).transpose();
    const Eigen::VectorXd dB = f.solve(xd); Bc += dB;
    // per cluster: the increments of its rows at risk summed, then the robust variance updated once per cluster
    std::vector<int> touched;
    Eigen::MatrixXd DW = Eigen::MatrixXd::Zero(p, 0);
    std::vector<int> slot_of;
    if ((int)slot_of.size() < ncl) slot_of.assign(ncl, -1);
    for (int i : risk) {
      const Eigen::VectorXd ai = f.solve(X.row(i).transpose());
      const double dn = (exit[i] == t && status[i]) ? 1.0 : 0.0;
      if (dn) Vm.noalias() += ai * ai.transpose();
      const int c = cluster[i];
      if (slot_of[c] < 0) { slot_of[c] = touched.size(); touched.push_back(c); DW.conservativeResize(p, touched.size()); DW.col(touched.size() - 1).setZero(); }
      DW.col(slot_of[c]) += ai * (dn - X.row(i).dot(dB));
    }
    for (size_t a = 0; a < touched.size(); ++a) { const int c = touched[a]; const Eigen::VectorXd dw = DW.col(a), wi = W.col(c);
      Vr.noalias() += dw * dw.transpose() + wi * dw.transpose() + dw * wi.transpose(); W.col(c) += dw; slot_of[c] = -1; }
    for (int j = 0; j < p; ++j) { B(k, j) = Bc[j]; VB(k, j) = Vm(j, j); RB(k, j) = Vr(j, j); }
  }
  NumericVector tt(et.begin(), et.begin() + kmax);
  return List::create(_["time"] = tt, _["B"] = B(Range(0, std::max(kmax, 1) - 1), _), _["var"] = VB(Range(0, std::max(kmax, 1) - 1), _),
                      _["robvar"] = RB(Range(0, std::max(kmax, 1) - 1), _), _["kmax"] = kmax);
}

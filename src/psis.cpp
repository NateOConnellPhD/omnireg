// Pareto-smoothed importance sampling leave-one-out cross-validation (Vehtari, Gelman and Gabry 2017; Vehtari,
// Simpson, Gelman, Yao and Gabry 2024, JMLR). For each observation the importance ratios of its leave-one-out
// posterior are 1 / p(y_i | theta_s); the largest M of them (M = ceil(min(0.2 S, 3 sqrt(S / r_eff)))) are replaced by
// the expected order statistics of a generalized Pareto distribution fitted to their excess over the next largest
// (Zhang and Stephens 2009, with the weakly informative prior on k of Vehtari et al.), the weights are truncated at
// the largest raw weight, and elpd_loo,i = log sum_s w_s p(y_i | theta_s) / sum_s w_s. The relative efficiency r_eff
// is the effective sample size of p(y_i | theta) over the draws (split chains, multi-chain autocorrelations with
// Geyer's initial monotone sequence, as Stan's) divided by S. Observations in parallel threads.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
using namespace Rcpp;
int omni_threads_get();

namespace {
double lse(const double* v, int n) { double m = -INFINITY; for (int i = 0; i < n; ++i) m = std::max(m, v[i]);
  if (!std::isfinite(m)) return m; double s = 0; for (int i = 0; i < n; ++i) s += std::exp(v[i] - m); return m + std::log(s); }

// effective sample size of x (chains of length nc, stacked), Geyer's initial monotone sequence on the combined
// autocorrelations rho_t = 1 - (W - mean acov_t) / var+
double ess(const double* x, int nch, int nc) {
  if (nc < 4) return (double)nch * nc;
  std::vector<double> mean(nch, 0), acov0(nch, 0);
  for (int c = 0; c < nch; ++c) { double m = 0; for (int i = 0; i < nc; ++i) m += x[c * nc + i]; mean[c] = m / nc; }
  auto acov = [&](int c, int t) { const double* v = x + (size_t)c * nc; double s = 0; const double m = mean[c];
    for (int i = 0; i + t < nc; ++i) s += (v[i] - m) * (v[i + t] - m); return s / nc; };
  double W = 0; for (int c = 0; c < nch; ++c) { acov0[c] = acov(c, 0); W += acov0[c] * nc / (nc - 1.0); } W /= nch;
  double gm = 0; for (int c = 0; c < nch; ++c) gm += mean[c]; gm /= nch;
  double B = 0; if (nch > 1) { for (int c = 0; c < nch; ++c) B += (mean[c] - gm) * (mean[c] - gm); B = B / (nch - 1.0); }
  const double varp = W * (nc - 1.0) / nc + B;
  if (!(varp > 0)) return (double)nch * nc;
  auto rho = [&](int t) { double a = 0; for (int c = 0; c < nch; ++c) a += acov(c, t); a /= nch; return 1.0 - (W - a) / varp; };
  // Stan's estimator: pairs (even, odd) of autocorrelations while their sum is positive, Geyer's initial monotone
  // sequence, and the improved estimate tau = -1 + 2 sum_{t < max_t} rho_t + rho_{max_t}
  std::vector<double> rt(nc + 2, 0.0);
  int t = 0; double re = 1.0, ro = rho(1);
  rt[0] = re; rt[1] = ro;
  while (t < nc - 5 && std::isfinite(re + ro) && re + ro > 0) {
    t += 2; re = rho(t); ro = rho(t + 1);
    if (re + ro >= 0) { rt[t] = re; rt[t + 1] = ro; }
  }
  const int maxt = t;
  if (re > 0) rt[maxt] = re;
  t = 0;
  while (t <= maxt - 4) { t += 2;
    if (rt[t] + rt[t + 1] > rt[t - 2] + rt[t - 1]) { rt[t] = (rt[t - 2] + rt[t - 1]) / 2; rt[t + 1] = rt[t]; } }
  double sum = 0; for (int i = 0; i < maxt; ++i) sum += rt[i];
  const double tau = -1.0 + 2.0 * sum + rt[maxt];
  return (double)nch * nc / std::max(tau, 1.0 / std::log10((double)nch * nc));
}

// Zhang and Stephens (2009) estimate of the generalized Pareto (k, sigma) for sorted excesses x, then the
// weakly informative prior on k (n k + 10 x 0.5) / (n + 10)
void gpdfit(const std::vector<double>& x, double& k, double& sigma) {
  const int N = x.size(); const double prior = 3; const int M = 30 + (int)std::floor(std::sqrt((double)N));
  const double xstar = x[(int)std::floor(N / 4.0 + 0.5) - 1];
  std::vector<double> theta(M), lt(M);
  for (int j = 0; j < M; ++j) {
    theta[j] = 1.0 / x[N - 1] + (1.0 - std::sqrt(M / (j + 0.5))) / prior / xstar;
    double kk = 0; for (int i = 0; i < N; ++i) kk += std::log1p(-theta[j] * x[i]); kk /= N;
    lt[j] = N * (std::log(-theta[j] / kk) - kk - 1.0);
  }
  const double l = lse(lt.data(), M); double th = 0;
  for (int j = 0; j < M; ++j) th += theta[j] * std::exp(lt[j] - l);
  double kk = 0; for (int i = 0; i < N; ++i) kk += std::log1p(-th * x[i]); kk /= N;
  sigma = -kk / th; k = (N * kk + 10 * 0.5) / (N + 10.0);
}
}

// [[Rcpp::export]]
List psis_loo_cpp(NumericMatrix ll, int nchains) {
  const int S = ll.nrow(), n = ll.ncol(), nc = S / nchains;
  NumericVector elpd(n), lpd(n), khat(n), reff(n), neff(n), mcse(n);
  const int nth = std::max(1, omni_threads_get()); (void)nth;
  const double* L = ll.begin();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic, 16)
#endif
  for (int i = 0; i < n; ++i) {
    const double* li = L + (size_t)i * S;
    std::vector<double> lik(S); for (int s = 0; s < S; ++s) lik[s] = std::exp(li[s]);
    // effective sample size on split chains (each chain's halves as two chains; an odd middle draw left out)
    const int half = nc / 2; std::vector<double> sp((size_t)2 * nchains * half);
    for (int c = 0; c < nchains; ++c) for (int j = 0; j < half; ++j) {
      sp[(size_t)(2 * c) * half + j] = lik[(size_t)c * nc + j]; sp[(size_t)(2 * c + 1) * half + j] = lik[(size_t)c * nc + nc - half + j]; }
    const double re = (half >= 4 ? ess(sp.data(), 2 * nchains, half) : ess(lik.data(), nchains, nc)) / S; reff[i] = re;
    std::vector<double> lr(S); double mx = -INFINITY; for (int s = 0; s < S; ++s) { lr[s] = -li[s]; mx = std::max(mx, lr[s]); }
    std::vector<double> lw(S); for (int s = 0; s < S; ++s) lw[s] = lr[s] - mx;
    const int M = (int)std::ceil(std::min(0.2 * S, 3.0 * std::sqrt(S / re)));
    double kh = INFINITY;
    if (M >= 5) {
      std::vector<int> ord(S); std::iota(ord.begin(), ord.end(), 0);
      std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return lw[a] < lw[b]; });
      const double cutoff = lw[ord[S - M - 1]], ec = std::exp(cutoff);
      std::vector<double> ex(M); for (int j = 0; j < M; ++j) ex[j] = std::exp(lw[ord[S - M + j]]) - ec;
      if (std::fabs(lw[ord[S - 1]] - lw[ord[S - M]]) >= 2.220446e-16 / 100) {
        double k, sig; gpdfit(ex, k, sig);
        if (std::isfinite(k)) {
          for (int j = 0; j < M; ++j) { const double p = (j + 0.5) / M;
            const double q = std::fabs(k) > 1e-300 ? sig * std::expm1(-k * std::log1p(-p)) / k : -sig * std::log1p(-p);
            lw[ord[S - M + j]] = std::log(q + ec); }
        }
        kh = k;
      }
    }
    for (int s = 0; s < S; ++s) if (lw[s] > 0) lw[s] = 0;
    const double nl = lse(lw.data(), S);
    std::vector<double> tmp(S); double sw2 = 0;
    for (int s = 0; s < S; ++s) { const double w = lw[s] - nl; tmp[s] = w + li[s]; sw2 += std::exp(2 * w); }
    elpd[i] = lse(tmp.data(), S);
    lpd[i] = lse(li, S) - std::log((double)S);
    khat[i] = kh; neff[i] = re / sw2;
    // Monte Carlo SE of elpd_loo,i (delta method on log E_w[p]): var of w p over the effective draws
    double Ep = std::exp(elpd[i]), v = 0;
    for (int s = 0; s < S; ++s) { const double w = std::exp(lw[s] - nl); const double d = lik[s] - Ep; v += w * w * d * d; }
    mcse[i] = std::sqrt(v / re) / Ep;
  }
  return List::create(_["elpd_loo"] = elpd, _["lpd"] = lpd, _["pareto_k"] = khat, _["r_eff"] = reff, _["n_eff"] = neff, _["mcse_elpd_loo"] = mcse);
}

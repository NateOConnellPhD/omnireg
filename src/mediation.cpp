// Mediation formula: per-row expectations of the outcome mean h(A + B M) over the mediator's distribution under a
// treatment value (Gaussian by Gauss-Hermite nodes, Bernoulli exactly, Poisson and NB2 by summing the pmf), with the
// derivative pieces for the delta method; and the same means over many parameter draws for quasi-Bayesian intervals.
#include <RcppEigen.h>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;

static inline void hlink(int link, double eta, double &h, double &d) {
  switch (link) {
  case 0: h = eta; d = 1.0; break;
  case 1: { if (eta >= 0) { double e = std::exp(-eta); h = 1.0 / (1.0 + e); } else { double e = std::exp(eta); h = e / (1.0 + e); } d = h * (1.0 - h); break; }
  case 2: h = 0.5 * std::erfc(-eta / M_SQRT2); d = std::exp(-0.5 * eta * eta) / std::sqrt(2.0 * M_PI); break;
  case 3: { double e = std::exp(eta); h = -std::expm1(-e); d = std::exp(eta - e); break; }
  case 4: h = std::exp(eta); d = h; break;
  default: h = 1.0 / eta; d = -h * h; break;
  }
}

// one row: E[h(A + B M)] and dE/dA, dE/dB, dE/dmu, dE/d(sd or size)
static inline void row_expect(int mtype, int link, double A, double B, double mu, double sd, double size,
                              const double *z, const double *wz, int K, double *out) {
  double E = 0, gA = 0, gB = 0, gm = 0, gs = 0, h, d;
  if (mtype == 0) {                                     // Gaussian mediator
    if (link == 0) { E = A + B * mu; gA = 1; gB = mu; gm = B; gs = 0; }
    else for (int k = 0; k < K; ++k) {
      double m = mu + sd * z[k]; hlink(link, A + B * m, h, d);
      E += wz[k] * h; gA += wz[k] * d; gB += wz[k] * d * m; gm += wz[k] * d * B; gs += wz[k] * d * B * z[k];
    }
  } else if (mtype == 1) {                              // Bernoulli mediator, mu = P(M = 1)
    double h0, d0, h1, d1; hlink(link, A, h0, d0); hlink(link, A + B, h1, d1);
    E = (1 - mu) * h0 + mu * h1; gA = (1 - mu) * d0 + mu * d1; gB = mu * d1; gm = h1 - h0;
  } else {                                              // Poisson (2) or NB2 (3) mediator with mean mu
    if (link == 0) { E = A + B * mu; gA = 1; gB = mu; gm = B; gs = 0; }
    else {
      double p = (mtype == 2) ? std::exp(-mu) : std::exp(size * (std::log(size) - std::log(size + mu)));
      double cum = 0, dgs = 0; const double lk = std::log(size / (size + mu));
      double psi_mk = 0;                                 // digamma(m + k) - digamma(k), built up recursively
      for (int m = 0; m < 10000000; ++m) {
        hlink(link, A + B * m, h, d);
        E += p * h; gA += p * d; gB += p * d * m;
        if (mtype == 2) gm += h * p * (m / mu - 1.0);
        else { gm += h * p * (m / mu - (m + size) / (size + mu)); gs += h * p * (psi_mk + lk + (mu - m) / (size + mu)); psi_mk += 1.0 / (m + size); }
        cum += p;
        if (cum > 1 - 1e-14 && m > mu) break;
        p *= (mtype == 2) ? mu / (m + 1.0) : (m + size) / (m + 1.0) * mu / (size + mu);
      }
      (void)dgs;
    }
  }
  out[0] = E; out[1] = gA; out[2] = gB; out[3] = gm; out[4] = gs;
}

// [[Rcpp::export]]
NumericMatrix med_core_cpp(NumericVector A, NumericVector B, NumericVector mu, NumericVector sd, double size, int mtype, int link,
                           NumericVector z, NumericVector wz, int nthreads) {
  int n = A.size(), K = z.size(); NumericMatrix out(n, 5);
  const double *pA = A.begin(), *pB = B.begin(), *pm = mu.begin(), *ps = sd.begin(), *pz = z.begin(), *pw = wz.begin();
  double *po = out.begin(); bool sdv = sd.size() == n;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static) if (n > 2000)
#endif
  for (int i = 0; i < n; ++i) {
    double r[5]; row_expect(mtype, link, pA[i], pB[i], pm[i], sdv ? ps[i] : ps[0], size, pz, pw, K, r);
    for (int j = 0; j < 5; ++j) po[i + (size_t)j * n] = r[j];
  }
  return out;
}

// weighted means over rows of E[h(A_s + B_s M)] for each parameter draw s (columns); sd and size per draw
// [[Rcpp::export]]
NumericVector med_sims_cpp(NumericMatrix A, NumericMatrix B, NumericMatrix MU, NumericVector sd, NumericVector size, NumericVector w,
                           int mtype, int link, NumericVector z, NumericVector wz, int nthreads) {
  int n = A.nrow(), S = A.ncol(), K = z.size(); NumericVector out(S);
  const double *pA = A.begin(), *pB = B.begin(), *pm = MU.begin(), *pz = z.begin(), *pw = wz.begin(), *ww = w.begin();
  double sw = 0; for (int i = 0; i < n; ++i) sw += ww[i];
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
  for (int s = 0; s < S; ++s) {
    double acc = 0, r[5]; size_t o = (size_t)s * n;
    for (int i = 0; i < n; ++i) { row_expect(mtype, link, pA[o + i], pB[o + i], pm[o + i], sd[s], size[s], pz, pw, K, r); acc += ww[i] * r[0]; }
    out[s] = acc / sw;
  }
  return out;
}

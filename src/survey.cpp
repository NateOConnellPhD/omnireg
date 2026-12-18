// Design-based (Taylor linearization) variance of an estimated total under a stratified multistage design
// (Sarndal, Swensson and Wretman 1992, Result 4.3.1; Wolter 2007, ch. 2). The rows of x are already weighted by
// the full sampling weights. With z_hi the total of x over sampling unit i of stratum h, n_h units sampled out
// of N_h and f_h = n_h / N_h, the stage-k term is, within each unit of stage k-1,
//   sum_h (1 - f_h) n_h / (n_h - 1) sum_i (z_hi - zbar_h)(z_hi - zbar_h)',
// multiplied by the sampling fractions f of the stages above (the 1 / pi_I factor of the second-stage term:
// x carries 1 / pi_I^2). Without population sizes only the first stage is used (with-replacement
// approximation). A stratum with a single unit contributes by `lonely`: 0 fail, 1 adjust (centre at the
// mean unit total of the enclosing unit), 2 average (scale the enclosing unit's sum by strata / strata used),
// 3 remove and 4 certainty (nothing).
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix svy_var_cpp(NumericMatrix x, IntegerMatrix cl, IntegerMatrix st, NumericMatrix nPSU, NumericMatrix pop, int lonely) {
  const int n = x.nrow(), p = x.ncol(), S = cl.ncol();
  const bool hasPop = pop.nrow() == n && pop.ncol() >= S;
  std::vector<double> V((size_t)p * p, 0.0), mult(n, 1.0);
  for (int k = 0; k < S; ++k) {
    if (k > 0) {
      if (!hasPop) break;
      bool any = false;
      for (int i = 0; i < n; ++i) {
        const double N = pop(i, k - 1);
        mult[i] *= std::isinf(N) ? 0.0 : nPSU(i, k - 1) / N;
        any = any || mult[i] > 0;
      }
      if (!any) break;
    }
    int nC = 0, nH = 0, nP = 1;
    for (int i = 0; i < n; ++i) { nC = std::max(nC, cl(i, k) + 1); nH = std::max(nH, st(i, k) + 1); if (k > 0) nP = std::max(nP, cl(i, k - 1) + 1); }
    std::vector<double> Z((size_t)nC * p, 0.0), Hs((size_t)nH * p, 0.0), Ps((size_t)nP * p, 0.0);
    std::vector<int> cH(nC, -1), hPar(nH, -1), hSeen(nH, 0);
    std::vector<double> hn(nH), hf(nH), hm(nH), pN(nP, 0.0), pStr(nP, 0.0), pOk(nP, 0.0);
    for (int i = 0; i < n; ++i) {
      const int c = cl(i, k), h = st(i, k), par = k > 0 ? cl(i, k - 1) : 0;
      for (int j = 0; j < p; ++j) { const double v = x(i, j); Z[(size_t)c * p + j] += v; Hs[(size_t)h * p + j] += v; Ps[(size_t)par * p + j] += v; }
      if (cH[c] < 0) { cH[c] = h; hSeen[h] += 1; }
      if (hPar[h] < 0) {
        hPar[h] = par; hn[h] = nPSU(i, k); hm[h] = mult[i];
        const double N = hasPop ? pop(i, k) : R_PosInf;
        hf[h] = std::isinf(N) ? 1.0 : (N - hn[h]) / N;
        pStr[par] += 1; pN[par] += hn[h];
      }
    }
    // which strata count, and how each is centred and scaled
    std::vector<double> w(nH, 0.0);
    std::vector<int> grand(nH, 0);
    for (int h = 0; h < nH; ++h) {
      if (hPar[h] < 0) continue;
      if (hf[h] < 1e-7) { pOk[hPar[h]] += 1; continue; }             // every unit sampled: no variance
      if (hn[h] > 1) { w[h] = hf[h] * hn[h] / (hn[h] - 1); pOk[hPar[h]] += 1; }
      else switch (lonely) {
        case 0: stop("a stratum has only one PSU (set svy_design(lonely_psu = ))");
        case 1: w[h] = hf[h]; pOk[hPar[h]] += 1; break;
        case 2: break;
        default: pOk[hPar[h]] += 1; break;                                // remove / certainty: zero contribution
      }
      grand[h] = lonely == 1 && hSeen[h] == 1;
    }
    for (int h = 0; h < nH; ++h) if (w[h] > 0) { const int par = hPar[h]; w[h] *= hm[h] * pStr[par] / std::max(pOk[par], 1.0); }
    std::vector<double> ctr(p), dev(p);
    auto centre = [&](int h) {
      const int par = hPar[h];
      for (int j = 0; j < p; ++j) ctr[j] = grand[h] ? Ps[(size_t)par * p + j] / pN[par] : Hs[(size_t)h * p + j] / hn[h];
    };
    auto add = [&](double wt) { for (int a = 0; a < p; ++a) for (int b = 0; b <= a; ++b) V[(size_t)a * p + b] += wt * dev[a] * dev[b]; };
    for (int c = 0; c < nC; ++c) {
      const int h = cH[c]; if (h < 0 || w[h] == 0 || hm[h] == 0) continue;
      centre(h);
      for (int j = 0; j < p; ++j) dev[j] = Z[(size_t)c * p + j] - ctr[j];
      add(w[h]);
    }
    for (int h = 0; h < nH; ++h) {                                       // sampled units with no rows: zero totals
      if (w[h] == 0 || hm[h] == 0 || hSeen[h] >= hn[h]) continue;
      centre(h); for (int j = 0; j < p; ++j) dev[j] = -ctr[j];
      add(w[h] * (hn[h] - hSeen[h]));
    }
  }
  NumericMatrix out(p, p);
  for (int a = 0; a < p; ++a) for (int b = 0; b <= a; ++b) { out(a, b) = V[(size_t)a * p + b]; out(b, a) = out(a, b); }
  return out;
}

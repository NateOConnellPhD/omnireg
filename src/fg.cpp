// Data for the Fine-Gray model as a weighted Cox model (Fine and Gray 1999; Geskus 2011), with left truncation.
// A subject who fails from a competing cause at T stays in the risk set of the cause of interest after T with
// weight r(t) / r(T), r(t) = Y(t) / S(t-): Y the (weighted) number under observation at t (entry < t <= exit), S
// the all-cause product-limit survival with delayed entry. Without truncation r(t) = n G(t-), G the censoring
// distribution's product-limit estimate (events before censorings at a time), so the weights are the usual
// G(t-) / G(T-); with truncation r also carries the truncation distribution (Geskus 2011), and the weights make the
// weighted product-limit estimate of the subdistribution equal to the Aalen-Johansen cumulative incidence. The
// weight factors into r(t) times 1 / r(T): each competing subject needs one extra row after T with case weight
// 1 / r(T), and the Cox engine multiplies those rows by r(t) at each event time. O(n log n).
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
using namespace Rcpp;

// entry (-Inf: from t0), exit, status (0 censored, 1 the cause of interest, 2 another cause), w case weights
// [[Rcpp::export]]
List fg_weights_cpp(NumericVector entry, NumericVector exit, IntegerVector status, NumericVector w, double t0) {
  const int n = exit.size();
  // distinct exit times with all-cause events and the weighted number under observation
  std::vector<int> oe(n), on(n); std::iota(oe.begin(), oe.end(), 0); std::iota(on.begin(), on.end(), 0);
  std::sort(oe.begin(), oe.end(), [&](int a, int b) { return exit[a] < exit[b]; });
  std::vector<double> ent(n); for (int i = 0; i < n; ++i) ent[i] = std::isfinite(entry[i]) ? entry[i] : t0;
  std::sort(on.begin(), on.end(), [&](int a, int b) { return ent[a] < ent[b]; });
  // suffix sums: weight exiting at or after t, weight entering at or after t
  std::vector<double> ex_t, ex_suf, en_t, en_suf;
  for (int k = 0; k < n; ++k) ex_t.push_back(exit[oe[k]]);
  ex_suf.assign(n + 1, 0.0); for (int k = n - 1; k >= 0; --k) ex_suf[k] = ex_suf[k + 1] + w[oe[k]];
  for (int k = 0; k < n; ++k) en_t.push_back(ent[on[k]]);
  en_suf.assign(n + 1, 0.0); for (int k = n - 1; k >= 0; --k) en_suf[k] = en_suf[k + 1] + w[on[k]];
  auto Y = [&](double t) {   // weight with entry < t <= exit
    const size_t a = std::lower_bound(ex_t.begin(), ex_t.end(), t) - ex_t.begin();
    const size_t b = std::lower_bound(en_t.begin(), en_t.end(), t) - en_t.begin();
    return ex_suf[a] - en_suf[b];
  };
  // all-cause product-limit S(t-) at each distinct exit time
  std::vector<double> ut, Sm, dall, dint;
  for (int k = 0; k < n;) {
    const double t = exit[oe[k]]; double da = 0, di = 0; int j = k;
    while (j < n && exit[oe[j]] == t) { const int i = oe[j]; if (status[i] != 0) da += w[i]; if (status[i] == 1) di += w[i]; ++j; }
    ut.push_back(t); dall.push_back(da); dint.push_back(di); k = j;
  }
  const int m = ut.size(); Sm.assign(m, 1.0);
  double S = 1;
  for (int k = 0; k < m; ++k) { Sm[k] = S; const double y = Y(ut[k]); if (dall[k] > 0 && y > 0) S *= 1 - dall[k] / y; }
  std::vector<double> r(m); for (int k = 0; k < m; ++k) r[k] = Sm[k] > 0 ? Y(ut[k]) / Sm[k] : 0;
  // event times of the cause of interest with r there, and r(T) for each competing-cause subject
  std::vector<double> et, re; for (int k = 0; k < m; ++k) if (dint[k] > 0) { et.push_back(ut[k]); re.push_back(r[k]); }
  NumericVector rT(n, NA_REAL);
  for (int i = 0; i < n; ++i) if (status[i] == 2) { const int kT = std::lower_bound(ut.begin(), ut.end(), exit[i]) - ut.begin(); rT[i] = r[kT]; }
  return List::create(_["times"] = et, _["r"] = re, _["rT"] = rT);
}

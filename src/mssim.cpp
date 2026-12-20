// Sample paths through a multi-state model from its cumulative transition hazards (step functions), as Fiocco,
// Putter and van Houwelingen (2008) and mstate's mssample(): from the current state, the next transition time is the
// first jump of the state's discrete hazard (the product-limit law: stay with probability 1 - sum_k dA_k at each jump,
// so the simulated state occupation has the Aalen-Johansen estimator as its mean in a Markov model), on calendar time
// (clock forward) or on the duration in the state (clock reset: semi-Markov); the transition is k with probability
// dA_k / sum dA. Optional effects of the times earlier states were entered (beta_state, as mssample) multiply the
// transition hazards. Without such effects the stay probabilities are cumulated once per state and the next jump is
// found by binary search on the log survival (O(log G) per sojourn); with them each sojourn walks the grid. Each path
// has its own generator (splitmix64 started at a hash of the seed and the path number), so results do not depend on the threads.
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {
inline uint64_t mix64(uint64_t z) { z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { uint64_t s; explicit Rng(uint64_t seed) : s(seed) {}
  uint64_t next() { uint64_t z = (s += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
  double unif() { return ((next() >> 11) + 0.5) * (1.0 / 9007199254740992.0); } };
struct StateGrid { std::vector<double> u; std::vector<int> trans; std::vector<double> dA; std::vector<int> start; std::vector<double> logS; };
}

// [[Rcpp::export]]
List ms_simulate_cpp(NumericVector U, NumericMatrix dA, IntegerVector from, IntegerVector to, int nstates,
                     IntegerVector state0, NumericVector time0, bool reset, NumericVector tvec, int M,
                     Nullable<NumericMatrix> beta_state, Nullable<NumericVector> tstate0, double seed, bool keep_paths, int nthreads) {
  const int G = U.size(), K = dA.ncol(), T = tvec.size();
  const bool bs = beta_state.isNotNull();
  NumericMatrix B = bs ? NumericMatrix(beta_state) : NumericMatrix(0, 0);
  NumericVector ts0 = tstate0.isNotNull() ? NumericVector(tstate0) : NumericVector(nstates, 0.0);
  // per state: the jump times of its outgoing transitions and their increments, cumulated log stay probabilities
  std::vector<StateGrid> SG(nstates);
  std::vector<std::vector<int>> outk(nstates);
  for (int k = 0; k < K; ++k) outk[from[k] - 1].push_back(k);
  for (int s = 0; s < nstates; ++s) {
    StateGrid& g = SG[s]; double ls = 0;
    for (int i = 0; i < G; ++i) {
      double h = 0; bool any = false;
      for (int k : outk[s]) if (dA(i, k) > 0) { any = true; h += dA(i, k); }
      if (!any) continue;
      g.u.push_back(U[i]); g.start.push_back(g.trans.size());
      for (int k : outk[s]) if (dA(i, k) > 0) { g.trans.push_back(k); g.dA.push_back(dA(i, k)); }
      ls += h >= 1 ? -INFINITY : std::log1p(-h); g.logS.push_back(ls);
    }
    g.start.push_back(g.trans.size());
  }
  const double tmax = *std::max_element(tvec.begin(), tvec.end());
  std::vector<double> occ((size_t)T * nstates, 0.0);
  std::vector<std::vector<int>> pstates(keep_paths ? M : 0); std::vector<std::vector<double>> ptimes(keep_paths ? M : 0);
  std::vector<std::vector<int>> ptrans(keep_paths ? M : 0);
  const uint64_t sd = (uint64_t)std::llround(std::fabs(seed) * 1000003.0) ^ 0xA5A5A5A55A5A5A5AULL;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> occl((size_t)T * nstates, 0.0);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int m = 0; m < M; ++m) {
      Rng rng(mix64(mix64(sd) ^ mix64((uint64_t)m + 0x632BE59BD9B4E019ULL)));   // a well-mixed start per path
      int s = state0[m % state0.size()] - 1; double t = time0[m % time0.size()];
      std::vector<double> tst(ts0.begin(), ts0.end());
      std::vector<int> st{ s }; std::vector<double> et{ t }; std::vector<int> tk{ -1 };
      while (true) {
        const StateGrid& g = SG[s]; if (g.u.empty()) break;
        const double origin = reset ? t : 0.0, cur = reset ? 0.0 : t;
        int i0 = std::upper_bound(g.u.begin(), g.u.end(), cur) - g.u.begin();
        if (i0 >= (int)g.u.size()) break;
        int ev = -1;
        if (!bs) {
          const double base = i0 > 0 ? g.logS[i0 - 1] : 0.0, lu = std::log(rng.unif());
          // first index with logS - base < log U (logS is non-increasing)
          int lo = i0, hi = (int)g.u.size();
          while (lo < hi) { const int mid = (lo + hi) / 2; if (g.logS[mid] - base < lu) hi = mid; else lo = mid + 1; }
          if (lo < (int)g.u.size()) ev = lo;
        } else {
          for (int i = i0; i < (int)g.u.size(); ++i) {
            if (origin + g.u[i] > tmax) break;
            double h = 0; for (int j = g.start[i]; j < g.start[i + 1]; ++j) { double e = 0; for (int r = 0; r < nstates; ++r) e += B(r, g.trans[j]) * tst[r]; h += g.dA[j] * std::exp(e); }
            if (rng.unif() < std::min(h, 1.0)) { ev = i; break; }
          }
        }
        if (ev < 0) break;
        const double tnew = origin + g.u[ev];
        if (tnew > tmax && !keep_paths) break;
        // which transition: proportional to its (multiplied) increment
        double tot = 0; std::vector<double> w;
        for (int j = g.start[ev]; j < g.start[ev + 1]; ++j) { double e = 0; if (bs) for (int r = 0; r < nstates; ++r) e += B(r, g.trans[j]) * tst[r];
          w.push_back(g.dA[j] * std::exp(e)); tot += w.back(); }
        double v = rng.unif() * tot; int jj = g.start[ev];
        for (size_t q = 0; q < w.size(); ++q) { if (v <= w[q] || q + 1 == w.size()) { jj = g.start[ev] + q; break; } v -= w[q]; }
        const int k = g.trans[jj]; s = to[k] - 1; t = tnew; tst[s] = t;
        st.push_back(s); et.push_back(t); tk.push_back(k);
        if (t > tmax && !keep_paths) break;
      }
      for (int a = 0; a < T; ++a) { int cs = -1; for (size_t q = 0; q < st.size(); ++q) if (et[q] <= tvec[a]) cs = st[q]; if (cs >= 0) occl[(size_t)a * nstates + cs] += 1; }
      if (keep_paths) { pstates[m] = st; ptimes[m] = et; ptrans[m] = tk; }
    }
#ifdef _OPENMP
#pragma omp critical
#endif
    for (size_t q = 0; q < occ.size(); ++q) occ[q] += occl[q];
  }
  NumericMatrix P(T, nstates);
  for (int a = 0; a < T; ++a) for (int s = 0; s < nstates; ++s) P(a, s) = occ[(size_t)a * nstates + s] / M;
  List out = List::create(_["P"] = P);
  if (keep_paths) {
    int nr = 0; for (int m = 0; m < M; ++m) nr += pstates[m].size();
    IntegerVector id(nr), state(nr), tr(nr); NumericVector tt(nr); int r = 0;
    for (int m = 0; m < M; ++m) for (size_t q = 0; q < pstates[m].size(); ++q) { id[r] = m + 1; state[r] = pstates[m][q] + 1; tt[r] = ptimes[m][q]; tr[r] = ptrans[m][q] + 1; ++r; }
    out["paths"] = DataFrame::create(_["id"] = id, _["state"] = state, _["time"] = tt, _["trans"] = tr);
  }
  return out;
}

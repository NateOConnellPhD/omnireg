// General mediation-formula kernel: the mean potential outcome E[Y(a, M_1(a_1), ..., M_K(a_K))] for each row, with
// mediators in causal order (each may depend on earlier ones), integrated exactly: Gaussian mediators by Gauss-Hermite
// rules, binary and ordinal mediators by their categories, Poisson and negative binomial mediators by their
// probabilities to a tail below 1e-15. A model's random effects either enter its linear predictor (conditional) or are
// integrated out: per row they add a normal term of variance v_i (Gaussian mediators: added to the variance; other
// models: one more Gauss-Hermite layer).
//
// Each model's linear predictor is multilinear in its numeric mediator parents and indexed by the levels of its factor
// parents: eta = sum_S c_{f,S} prod_{l in S} m_l, f the mixed-radix index of the factor parents' levels, S a subset of
// the numeric parents; the R side supplies the coefficient columns c (design rows times coefficients, built from the
// corner designs) for the treatment values of the potential outcome. Derivatives of each row's value in its
// coefficient columns and in the global parameters (scales, thresholds, baseline hazard) are central differences of
// the row's exact value (relative step 1e-5; error about 1e-10).
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct MM {
  int type = 0, link = 0;                 // mediators: 0 gaussian, 1 bernoulli, 2 poisson, 3 negbin, 4 ordinal (cumulative)
                                          // outcome: 10 mean, 11 ordinal P(Y >= level), 12 Cox S(t), 13 AFT S(t), 14 AFT E log T
  std::vector<int> facpar, faclev, numpar; int ncol = 1, nnum = 0;
  const double* coef = nullptr; const double* rev = nullptr; int n = 0;
  int gscale = -1;                        // index of log scale (gaussian sigma, negbin size, AFT sigma) in glob
  std::vector<int> gthr;                  // indices of thresholds in glob (ordinal)
  bool isfac = false; std::vector<double> scores;   // discrete mediators: value of each level as a numeric parent
  int level = 0; double logt = 0; int aftdist = 0; const double* lam0 = nullptr;
  bool affine = false;                    // no products of mediators in the predictor (only subsets of size <= 1)
};

inline double invlink(int link, double e) {
  switch (link) {
    case 0: return e;
    case 1: return 1 / (1 + std::exp(-e));
    case 2: return R::pnorm(e, 0, 1, 1, 0);
    case 3: return -std::expm1(-std::exp(e));
    case 4: return std::exp(e);
    case 5: return 1 / e;
  }
  return NAN;
}

struct Eval {
  const std::vector<MM>& M; int K; const std::vector<double>& z; const std::vector<double>& wz;
  std::vector<double> mv; std::vector<int> fl; std::vector<double> glob; std::vector<std::vector<double>> c; double lam0 = 0;
  Eval(const std::vector<MM>& M_, const std::vector<double>& z_, const std::vector<double>& w_, const std::vector<double>& g)
    : M(M_), K((int)M_.size() - 1), z(z_), wz(w_), mv(M_.size(), 0.0), fl(M_.size(), 0), glob(g), c(M_.size()) {}
  void load(int i) { for (size_t r = 0; r < M.size(); ++r) { c[r].resize(M[r].ncol); for (int k = 0; k < M[r].ncol; ++k) c[r][k] = M[r].coef[(size_t)k * M[r].n + i]; }
    lam0 = M[K].lam0 ? M[K].lam0[i] : 0; }
  double eta(int r) const {
    const MM& m = M[r]; int f = 0;
    for (size_t a = 0; a < m.facpar.size(); ++a) f = f * m.faclev[a] + fl[m.facpar[a]];
    const int base = f << m.nnum; double e = 0;
    for (int S = 0; S < (1 << m.nnum); ++S) { double t = c[r][base + S]; for (int b = 0; b < m.nnum; ++b) if (S >> b & 1) t *= mv[m.numpar[b]]; e += t; }
    return e;
  }
  double outcome(double e) const {
    const MM& m = M[K];
    switch (m.type) {
      case 10: return invlink(m.link, e);
      case 11: return 1 - invlink(m.link, glob[m.gthr[m.level - 1]] - e);
      case 12: return std::exp(-lam0 * std::exp(e));
      case 13: { const double s = std::exp(glob[m.gscale]); const double u = (m.logt - e) / s;
        return m.aftdist == 0 ? std::exp(-std::exp(u)) : m.aftdist == 1 ? R::pnorm(u, 0, 1, 0, 0) : 1 / (1 + std::exp(u)); }
      case 14: { const double s = std::exp(glob[m.gscale]); return e + s * (m.aftdist == 0 ? -0.5772156649015329 : 0.0); }
    }
    return NAN;
  }
  // value given eta (after any random-effect layer) for model r
  double node(int r, double e, int i) {
    const MM& m = M[r];
    if (r == K) return outcome(e);
    const int t = m.type; double acc = 0;
    if (t == 0) { const double v = std::exp(2 * glob[m.gscale]) + (m.rev ? m.rev[i] : 0.0), sd = std::sqrt(v);
      for (size_t k = 0; k < z.size(); ++k) { mv[r] = e + sd * z[k]; acc += wz[k] * rec(r + 1, i); } return acc; }
    if (t == 1) { const double p = invlink(m.link, e);
      if (m.isfac) { fl[r] = 0; acc += (1 - p) * rec(r + 1, i); fl[r] = 1; acc += p * rec(r + 1, i); }
      else { mv[r] = 0; acc += (1 - p) * rec(r + 1, i); mv[r] = 1; acc += p * rec(r + 1, i); }
      return acc; }
    if (t == 2 || t == 3) {
      const double mu = std::exp(e), sz = t == 3 ? std::exp(glob[m.gscale]) : 0;
      const double var = t == 3 ? mu + mu * mu / sz : mu;
      const int kmax = (int)std::ceil(mu + 14 * std::sqrt(var) + 30);
      double p = t == 2 ? std::exp(-mu) : std::exp(sz * (std::log(sz) - std::log(sz + mu))), tot = 0;
      for (int k = 0; k <= kmax; ++k) { mv[r] = k; acc += p * rec(r + 1, i); tot += p;
        p *= t == 2 ? mu / (k + 1) : (k + sz) / (k + 1) * mu / (mu + sz); if (k > mu && p < 1e-17 * tot) break; }
      return acc; }
    if (t == 4) { const int L = (int)m.gthr.size() + 1; double prev = 0;
      for (int k = 0; k < L; ++k) { const double cu = k < L - 1 ? invlink(m.link, glob[m.gthr[k]] - e) : 1.0; const double p = cu - prev; prev = cu;
        if (m.isfac) fl[r] = k; else mv[r] = m.scores[k];
        acc += p * rec(r + 1, i); }
      return acc; }
    return NAN;
  }
  // Gaussian mediators that are affine in one another and an outcome affine in them: the outcome's linear predictor is
  // normal given the covariates, so the K-dimensional integral is one Gauss-Hermite sum over its distribution
  bool fast = false;
  double lingauss(int i) {
    std::vector<double> mu(K), Lm((size_t)K * K, 0.0);
    for (int j = 0; j < K; ++j) { const MM& m = M[j]; double u = c[j][0]; double* Lj = &Lm[(size_t)j * K];
      for (int b = 0; b < m.nnum; ++b) { const double cb = c[j][1 << b]; const int p = m.numpar[b]; u += cb * mu[p];
        for (int k = 0; k < K; ++k) Lj[k] += cb * Lm[(size_t)p * K + k]; }
      mu[j] = u; Lj[j] += std::sqrt(std::exp(2 * glob[m.gscale]) + (m.rev ? m.rev[i] : 0.0)); }
    const MM& y = M[K]; double e = c[K][0]; std::vector<double> s(K, 0.0);
    for (int b = 0; b < y.nnum; ++b) { const double cb = c[K][1 << b]; const int p = y.numpar[b]; e += cb * mu[p];
      for (int k = 0; k < K; ++k) s[k] += cb * Lm[(size_t)p * K + k]; }
    double v = y.rev ? y.rev[i] : 0.0; for (int k = 0; k < K; ++k) v += s[k] * s[k];
    if ((y.type == 10 && y.link == 0) || y.type == 14) return outcome(e);
    const double sd = std::sqrt(v); double acc = 0;
    for (size_t k = 0; k < z.size(); ++k) acc += wz[k] * outcome(e + sd * z[k]);
    return acc;
  }
  double rec(int r, int i) {
    if (r == 0 && fast) return lingauss(i);
    const double e = eta(r); const MM& m = M[r];
    const double v = m.rev ? m.rev[i] : 0.0;
    const bool layer = v > 0 && m.type != 0 && !(r == K && ((m.type == 10 && m.link == 0) || m.type == 14));
    if (!layer) return node(r, e, i);
    const double sd = std::sqrt(v); double acc = 0;
    for (size_t k = 0; k < z.size(); ++k) acc += wz[k] * node(r, e + sd * z[k], i);
    return acc;
  }
};

} // namespace

// [[Rcpp::export]]
Rcpp::List med_kernel_cpp(Rcpp::List models, Rcpp::NumericVector glob, Rcpp::NumericVector z, Rcpp::NumericVector wz,
                          int n, bool deriv, int nthreads) {
  const int R = models.size(); std::vector<MM> M(R);
  for (int r = 0; r < R; ++r) {
    Rcpp::List L = models[r]; MM& m = M[r];
    m.type = Rcpp::as<int>(L["type"]); m.link = Rcpp::as<int>(L["link"]);
    m.facpar = Rcpp::as<std::vector<int>>(L["facpar"]); m.faclev = Rcpp::as<std::vector<int>>(L["faclev"]);
    m.numpar = Rcpp::as<std::vector<int>>(L["numpar"]); m.nnum = m.numpar.size();
    Rcpp::NumericMatrix C = L["coef"]; m.coef = C.begin(); m.ncol = C.ncol(); m.n = C.nrow();
    int nf = 1; for (int l : m.faclev) nf *= l; if (m.ncol != nf << m.nnum) Rcpp::stop("med_kernel: model %d has %d columns, expected %d", r, m.ncol, nf << m.nnum);
    if (L.containsElementNamed("rev") && !Rf_isNull(L["rev"])) { Rcpp::NumericVector v = L["rev"]; m.rev = v.begin(); }
    m.gscale = L.containsElementNamed("gscale") ? Rcpp::as<int>(L["gscale"]) : -1;
    if (L.containsElementNamed("gthr")) m.gthr = Rcpp::as<std::vector<int>>(L["gthr"]);
    if (L.containsElementNamed("isfac")) m.isfac = Rcpp::as<bool>(L["isfac"]);
    if (L.containsElementNamed("scores")) m.scores = Rcpp::as<std::vector<double>>(L["scores"]);
    if (L.containsElementNamed("level")) m.level = Rcpp::as<int>(L["level"]);
    if (L.containsElementNamed("logt")) m.logt = Rcpp::as<double>(L["logt"]);
    if (L.containsElementNamed("aftdist")) m.aftdist = Rcpp::as<int>(L["aftdist"]);
    if (L.containsElementNamed("lam0") && !Rf_isNull(L["lam0"])) { Rcpp::NumericVector v = L["lam0"]; m.lam0 = v.begin(); }
    if (L.containsElementNamed("affine")) m.affine = Rcpp::as<bool>(L["affine"]);
  }
  bool fast = R > 1;
  for (int r = 0; r < R; ++r) { const MM& m = M[r]; if (!m.affine || !m.facpar.empty() || (r < R - 1 && (m.type != 0 || m.isfac))) fast = false; }
  std::vector<double> zz(z.begin(), z.end()), ww(wz.begin(), wz.end()), g0(glob.begin(), glob.end());
  const int G = g0.size();
  Rcpp::NumericVector th(n);
  std::vector<Rcpp::NumericMatrix> dc; if (deriv) for (int r = 0; r < R; ++r) dc.push_back(Rcpp::NumericMatrix(n, M[r].ncol));
  Rcpp::NumericMatrix dg(n, deriv ? G : 0); Rcpp::NumericVector dl(deriv ? n : 0);
  std::vector<double*> dcp; for (auto& x : dc) dcp.push_back(x.begin());
  double* thp = th.begin(); double* dgp = dg.begin(); double* dlp = dl.begin();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 16)
#endif
  for (int i = 0; i < n; ++i) {
    Eval E(M, zz, ww, g0); E.fast = fast; E.load(i);
    thp[i] = E.rec(0, i);
    if (!deriv) continue;
    auto cd = [&](double& x) { const double x0 = x, h = 1e-5 * std::max(1.0, std::fabs(x0));
      x = x0 + h; const double up = E.rec(0, i); x = x0 - h; const double dn = E.rec(0, i); x = x0; return (up - dn) / (2 * h); };
    for (int r = 0; r < R; ++r) for (int k = 0; k < M[r].ncol; ++k) dcp[r][(size_t)k * n + i] = cd(E.c[r][k]);
    for (int k = 0; k < G; ++k) dgp[(size_t)k * n + i] = cd(E.glob[k]);
    if (M[R - 1].lam0) dlp[i] = cd(E.lam0);
  }
  Rcpp::List dcl(R); if (deriv) for (int r = 0; r < R; ++r) dcl[r] = dc[r];
  return Rcpp::List::create(Rcpp::Named("theta") = th, Rcpp::Named("dcoef") = dcl, Rcpp::Named("dglob") = dg, Rcpp::Named("dlam0") = dl);
}

// Semiparametric proportional hazards for interval-censored data (any mix of exact, left, right and
// interval-censored times), with left truncation, strata, case weights, offsets and a normal random intercept
// (log-normal frailty). The baseline is the nonparametric MLE: the cumulative hazard P on the right ends of the
// Turnbull intervals, a nondecreasing step function.
//
// Without frailty the baseline takes iterative convex minorant steps (Groeneboom and Wellner 1992; Jongbloed
// 1998): a diagonal-Newton step in P projected onto the monotone cone by weighted pool-adjacent-violators, with a
// line search, alternating with Newton steps for the coefficients. With a random intercept the coefficients and
// log SD take Newton steps on the profile likelihood (gradient by the Fisher identity at the profiled baseline,
// Hessian by difference quotients of that gradient), the baseline at each profile point by the same convex-minorant
// steps on the adaptive Gauss-Hermite marginal likelihood.
//
// Index layout (0-based positions of P): subject i is at risk over [xlo, xhi) (entry to the end of follow-up:
// the right end R when finite, else the left end L), and when R is finite its event lies in [elo, ehi) = the
// intervals inside (L, R]; then xhi = ehi. Positions are grouped in blocks (bs[k] marks a block start, where P
// restarts at 0): strata, and any break no subject's range crosses, are separate blocks, so the projection works
// on each block alone (the monotone constraint never couples them).
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <Eigen/Sparse>
#include <chrono>
#include <cmath>
#include <vector>
#include <algorithm>

using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {

struct ICData {
  int n, p, K, nc, nq;
  MatrixXd X; VectorXd off, w;
  std::vector<int> xlo, xhi, elo, ehi; std::vector<char> fin, ex;   // fin: finite right end; ex: exact time
  std::vector<char> bs;                      // bs[k], k = 0..K: position k starts a block (P = 0 there)
  std::vector<int> cl;                       // cluster code (-1: none)
  std::vector<std::vector<int>> members;     // subjects of each cluster
  std::vector<double> gx, gw;                // Gauss-Hermite nodes and weights (physicists')
};

ICData make_data(const Eigen::MatrixXd& X, const Eigen::VectorXd& off, const Eigen::VectorXd& w,
                 const Rcpp::IntegerVector& xlo, const Rcpp::IntegerVector& xhi, const Rcpp::IntegerVector& elo, const Rcpp::IntegerVector& ehi,
                 const Rcpp::IntegerVector& ty, int K, const Rcpp::LogicalVector& bs, const Rcpp::IntegerVector& cl, int nc,
                 const Rcpp::NumericVector& gx, const Rcpp::NumericVector& gw) {
  ICData d; d.n = X.rows(); d.p = X.cols(); d.K = K; d.nc = nc; d.nq = gx.size();
  d.X = X; d.off = off; d.w = w;
  d.xlo.assign(xlo.begin(), xlo.end()); d.xhi.assign(xhi.begin(), xhi.end()); d.elo.assign(elo.begin(), elo.end()); d.ehi.assign(ehi.begin(), ehi.end());
  d.fin.resize(d.n); d.ex.resize(d.n); for (int i = 0; i < d.n; ++i) { d.fin[i] = ty[i] > 0; d.ex[i] = ty[i] == 2; }
  d.bs.assign(K + 1, 0); d.bs[0] = 1;
  if (bs.size() == K + 1) for (int k = 0; k <= K; ++k) d.bs[k] = bs[k] ? 1 : 0;
  d.cl.assign(cl.begin(), cl.end()); if ((int)d.cl.size() != d.n) d.cl.assign(d.n, -1);
  d.members.assign(nc, {});
  for (int i = 0; i < d.n; ++i) if (d.cl[i] >= 0) d.members[d.cl[i]].push_back(i);
  d.gx.assign(gx.begin(), gx.end()); d.gw.assign(gw.begin(), gw.end());
  return d;
}

// cumulative hazard from masses (restarting at each block) and back
std::vector<double> cumP(const ICData& d, const VectorXd& lam) {
  std::vector<double> P(d.K + 1, 0.0);
  for (int k = 0; k < d.K; ++k) P[k + 1] = d.bs[k + 1] ? 0.0 : P[k] + std::max(lam[k], 0.0);
  return P;
}
VectorXd lam_of(const ICData& d, const std::vector<double>& P) {
  VectorXd l(d.K); for (int k = 0; k < d.K; ++k) l[k] = d.bs[k + 1] ? 0.0 : std::max(P[k + 1] - P[k], 0.0);
  return l;
}

inline double em1mx(double x) {                 // expm1(x) - x without cancellation
  if (std::abs(x) < 0.5) { double t = x * x / 2, s = t; for (int k = 3; k < 40; ++k) { t *= x / k; s += t; if (std::abs(t) < 1e-17 * std::abs(s)) break; } return s; }
  return std::expm1(x) - x;
}
inline double xcoth2m2(double x) {              // x coth(x / 2) - 2, x > 0
  if (x < 1e-2) { const double x2 = x * x; return x2 / 6 - x2 * x2 / 360; }
  if (x > 40) return x - 2;
  return x * (std::exp(x) + 1) / std::expm1(x) - 2;
}

// one subject at linear predictor eta: log-likelihood and its eta-derivatives 1..3; the derivative in P at the
// subject's three positions (xlo, elo, ehi) with its first two eta-derivatives; q = curvature on the (elo, ehi) edge.
// Interval-censored: log(S(L) - S(R)) relative to entry; right-censored: log S(L); exact: the hazard jump times
// survival through it, log(dLambda(t) e^eta) - e^eta Lambda(t) (the Breslow likelihood, so exact and
// right-censored data alone give the Cox partial-likelihood estimate)
struct SD { double f, f1, f2, f3, q; double gx[3], ge[3], gh[3]; };

inline void subj_d(const ICData& d, int i, const std::vector<double>& P, double eta, SD& D) {
  const double u = std::exp(eta);
  const double a = P[d.elo[i]] - P[d.xlo[i]];
  D.gx[0] = D.gx[1] = D.gx[2] = u;
  if (!d.fin[i]) {
    D.f = D.f1 = D.f2 = D.f3 = -u * a; D.q = 0;
    D.ge[0] = D.ge[1] = D.ge[2] = -u; D.gh[0] = D.gh[1] = D.gh[2] = 0; return;
  }
  const double A = P[d.ehi[i]] - P[d.elo[i]], x = u * A;
  if (d.ex[i]) {
    if (!(A > 0)) { D.f = -INFINITY; D.f1 = D.f2 = D.f3 = D.q = 0; for (int o = 0; o < 3; ++o) D.ge[o] = D.gh[o] = 0; return; }
    const double c = a + A;
    D.f = eta + std::log(A) - u * c; D.f1 = 1 - u * c; D.f2 = D.f3 = -u * c; D.q = 1 / (A * A);
    D.ge[0] = -1 / A; D.ge[1] = D.ge[2] = 0; D.gh[0] = 1 / A - u; D.gh[1] = D.gh[2] = -u; return;
  }
  if (!(x > 0)) { D.f = -INFINITY; D.f1 = D.f2 = D.f3 = D.q = 0; for (int o = 0; o < 3; ++o) D.ge[o] = D.gh[o] = 0; return; }
  double h, q, hq, dq;                           // h = u / (e^x - 1), q = h (h + u), hq = h - A q, dq = d q / d eta
  if (x > 700) { h = q = hq = dq = 0; }
  else {
    const double E1 = std::expm1(x);
    h = u / E1; q = h * (h + u);
    hq = x < 1 ? u * (em1mx(x) - x * E1) / (E1 * E1) : h - A * q;
    dq = -q * xcoth2m2(x);
  }
  const double hq2 = hq - A * dq;
  D.f = -u * a + std::log(-std::expm1(-x));
  D.f1 = -u * a + A * h; D.f2 = -u * a + A * hq; D.f3 = -u * a + A * hq2; D.q = q;
  D.gh[0] = h; D.gh[1] = hq; D.gh[2] = hq2;
  D.ge[0] = -u - h; D.ge[1] = -u - hq; D.ge[2] = -u - hq2;
}

// log-likelihood contribution of one subject and its first two derivatives in eta
inline void subj_ll(const ICData& d, int i, const std::vector<double>& P, double eta, double& f, double& f1, double& f2) {
  SD D; subj_d(d, i, P, eta, D); f = D.f; f1 = D.f1; f2 = D.f2;
}

// a cluster's log posterior of its intercept b (up to a constant) with its first two derivatives in b
double cluster_lpost(const ICData& d, int c, const std::vector<double>& P, const VectorXd& eta, double s2, double b, double& g1, double& g2) {
  double tot = -0.5 * b * b / s2; g1 = -b / s2; g2 = -1.0 / s2;
  for (int i : d.members[c]) { double f, f1, f2; subj_ll(d, i, P, eta[i] + b, f, f1, f2); tot += d.w[i] * f; g1 += d.w[i] * f1; g2 += d.w[i] * f2; }
  return tot;
}

// posterior mode (Newton with step halving from the warm start, or from 0 if that is better) and curvature
void cluster_mode(const ICData& d, int c, const std::vector<double>& P, const VectorXd& eta, double s2, double& b, double& g2) {
  double g1, cur = cluster_lpost(d, c, P, eta, s2, b, g1, g2);
  if (b != 0.0) { double h1, h2; const double c0 = cluster_lpost(d, c, P, eta, s2, 0.0, h1, h2); if (!(cur >= c0)) { b = 0.0; cur = c0; g1 = h1; g2 = h2; } }
  for (int it = 0; it < 200; ++it) {
    if (std::abs(g1) < 1e-11 * (1.0 + std::abs(cur))) break;
    const double step = -g1 / (g2 < 0 ? g2 : -1.0 / s2);
    double t = 1.0, nb = b, ng1 = g1, ng2 = g2, nv = cur; bool ok = false;
    for (int h = 0; h < 60; ++h) { nb = b + t * step; nv = cluster_lpost(d, c, P, eta, s2, nb, ng1, ng2); if (std::isfinite(nv) && nv >= cur) { ok = true; break; } t *= 0.5; }
    if (!ok) break;
    const bool small = std::abs(nb - b) < 1e-13 * (1 + std::abs(b));
    b = nb; cur = nv; g1 = ng1; g2 = ng2;
    if (small) break;
  }
}

// marginal log-likelihood: the random intercept integrated by adaptive Gauss-Hermite quadrature at each
// cluster's posterior mode (nodes mu + sqrt(2) s x_q, s = (-l''(mu))^(-1/2)); modes are warm-started from *mode
double loglik(const ICData& d, const VectorXd& beta, const std::vector<double>& P, double sigma, std::vector<double>* mode = nullptr) {
  VectorXd eta = d.X * beta + d.off;
  double ll = 0;
  for (int i = 0; i < d.n; ++i) if (d.cl[i] < 0) { double f, f1, f2; subj_ll(d, i, P, eta[i], f, f1, f2); ll += d.w[i] * f; }
  if (d.nc == 0) return ll;
  const double s2 = sigma * sigma;
  std::vector<double> lv(d.nq);
  for (int c = 0; c < d.nc; ++c) {
    double b = mode ? (*mode)[c] : 0.0, g2;
    cluster_mode(d, c, P, eta, s2, b, g2);
    if (mode) (*mode)[c] = b;
    const double sd = 1.0 / std::sqrt(std::max(-g2, 1e-300));
    double mx = -INFINITY;
    for (int q = 0; q < d.nq; ++q) {
      double t1, t2; lv[q] = cluster_lpost(d, c, P, eta, s2, b + std::sqrt(2.0) * sd * d.gx[q], t1, t2) + std::log(d.gw[q]) + d.gx[q] * d.gx[q];
      mx = std::max(mx, lv[q]);
    }
    if (!std::isfinite(mx)) return -INFINITY;
    double sm = 0; for (int q = 0; q < d.nq; ++q) sm += std::exp(lv[q] - mx);
    ll += mx + std::log(sm) + std::log(std::sqrt(2.0) * sd) - 0.5 * std::log(2 * M_PI * s2);
  }
  return ll;
}

}  // namespace

// marginal log-likelihood at given parameters
// [[Rcpp::export]]
double ic_ll_cpp(const Eigen::MatrixXd& X, const Eigen::VectorXd& off, const Eigen::VectorXd& w,
                 Rcpp::IntegerVector xlo, Rcpp::IntegerVector xhi, Rcpp::IntegerVector elo, Rcpp::IntegerVector ehi,
                 Rcpp::IntegerVector ty, int K, Rcpp::LogicalVector bs, Eigen::VectorXd beta, Eigen::VectorXd lam,
                 Rcpp::IntegerVector cl, int nc, double sigma, Rcpp::NumericVector gx, Rcpp::NumericVector gw) {
  ICData d = make_data(X, off, w, xlo, xhi, elo, ehi, ty, K, bs, cl, nc, gx, gw);
  std::vector<double> mode(nc, 0.0);
  return loglik(d, beta, cumP(d, lam), sigma, &mode);
}

// ---- iterative convex minorant (Groeneboom and Wellner 1992; Jongbloed 1998, with a line search) for the
// model without frailty: the baseline is the cumulative hazard at the right ends of the Turnbull intervals,
// a nondecreasing vector; each step projects a diagonal-Newton step on it onto the monotone cone (weighted
// pool-adjacent-violators), then the coefficients take a Newton step at the new baseline.
namespace {

// weighted isotonic (nondecreasing) regression with a lower bound 0 at the start: PAVA, O(K)
void pava(std::vector<double>& y, const std::vector<double>& wt) {
  const int K = y.size();
  std::vector<double> val; std::vector<double> ws; std::vector<int> len;
  val.reserve(K); ws.reserve(K); len.reserve(K);
  for (int k = 0; k < K; ++k) {
    val.push_back(y[k]); ws.push_back(wt[k]); len.push_back(1);
    while (val.size() > 1 && val[val.size() - 2] > val.back()) {
      const double W = ws[ws.size() - 2] + ws.back();
      const double v = (ws[ws.size() - 2] * val[val.size() - 2] + ws.back() * val.back()) / W;
      const int L = len[len.size() - 2] + len.back();
      val.pop_back(); ws.pop_back(); len.pop_back();
      val.back() = v; ws.back() = W; len.back() = L;
    }
  }
  int k = 0;
  for (size_t b = 0; b < val.size(); ++b) { const double v = std::max(val[b], 0.0); for (int j = 0; j < len[b]; ++j) y[k++] = v; }
}

double ll_P(const ICData& d, const std::vector<double>& P, const VectorXd& eta) {
  double ll = 0;
  for (int i = 0; i < d.n; ++i) { double f, f1, f2; subj_ll(d, i, P, eta[i], f, f1, f2); ll += d.w[i] * f; }
  return ll;
}

// the convex-minorant target: in each block the diagonal-Newton point P + g / h projected onto the
// nondecreasing vectors that start at 0 (weighted PAVA, then the bound)
void icm_target(const ICData& d, const std::vector<double>& P, const std::vector<double>& g, const std::vector<double>& hd, std::vector<double>& Pn) {
  const int K = d.K;
  Pn.assign(K + 1, 0.0);
  std::vector<double> y, wt;
  int s = 0;
  while (s <= K) {
    int e = s + 1; while (e <= K && !d.bs[e]) ++e;          // block: positions s (fixed at 0) .. e - 1
    const int m = e - 1 - s;
    if (m > 0) {
      double hmax = 0; for (int k = s + 1; k < e; ++k) hmax = std::max(hmax, hd[k]);
      y.resize(m); wt.resize(m);
      for (int j = 0; j < m; ++j) { const int k = s + 1 + j; wt[j] = std::max(hd[k], 1e-8 * std::max(hmax, 1e-300)); y[j] = P[k] + g[k] / wt[j]; }
      pava(y, wt);
      for (int j = 0; j < m; ++j) Pn[s + 1 + j] = y[j];
    }
    s = e;
  }
}

}  // namespace


// ---- constrained Newton (the CNM of Wang 2008, here jointly with theta = (beta, log sigma)). Each iteration
// maximizes the quadratic model of the likelihood subject to lambda >= 0 exactly, by a primal active-set method
// in the cumulative hazard P: the masses held at zero tie the positions of P into groups, and in the group
// values the Hessian in P is a weighted graph Laplacian (one edge per finite event range, between its ends), so
// each subproblem is a sparse system (sparse LDL' with a fill-reducing order, or conjugate gradients with an
// incomplete-Cholesky preconditioner when the factor would be large) with a dense Schur complement for theta.
// Steps that would make a mass negative stop at the boundary and tie its groups; tied masses whose model
// gradient is positive are released at the peaks of that gradient (vertex-direction moves), so the support
// grows and shrinks inside the subproblem. A line search on the likelihood along the segment to the subproblem's
// solution (feasible throughout) follows. With a random intercept the gradient is that of the adaptive-quadrature
// likelihood exactly, node movement included (the mode and curvature depend on the parameters through implicit
// differentiation); the Newton matrix is the posterior-expected complete-data information minus the posterior
// covariance of the scores (Louis 1982), the latter a low-rank term handled by preconditioned conjugate gradients.
namespace {

// everything the Newton step needs, at the positions of P (theta: beta then log sigma)
struct Eval {
  double ll;
  std::vector<double> GP; VectorXd Gt;           // gradient in P positions and in theta
  std::vector<int> ea, eb; std::vector<double> ew; // Laplacian edges
  MatrixXd MPt; MatrixXd Mtt;                    // complete-data information: P x theta, theta x theta
  std::vector<double> hd;                        // diagonal curvature in P (for the convex-minorant fallback)
  // posterior score deviations per cluster and node: positions, then sqrt(pi) (s_q - s_bar) over [positions, theta]
  std::vector<std::vector<int>> cpos; std::vector<MatrixXd> cU;
};

void evaluate(const ICData& d, const VectorXd& beta, const std::vector<double>& P, double sigma, std::vector<double>& mode, Eval& E) {
  const int n = d.n, p = d.p, K = d.K, nt = p + (d.nc > 0 ? 1 : 0);
  VectorXd eta = d.X * beta + d.off;
  E.ll = 0; E.GP.assign(K + 1, 0.0); E.Gt = VectorXd::Zero(nt); E.hd.assign(K + 1, 0.0);
  E.ea.clear(); E.eb.clear(); E.ew.clear();
  E.MPt = MatrixXd::Zero(K + 1, nt); E.Mtt = MatrixXd::Zero(nt, nt);
  E.cpos.assign(d.nc, {}); E.cU.assign(d.nc, MatrixXd());
  SD D;
  auto edge = [&](int a, int b, double wq) { E.ea.push_back(a); E.eb.push_back(b); E.ew.push_back(wq); E.hd[a] += wq; E.hd[b] += wq; };
  for (int i = 0; i < n; ++i) {
    if (d.cl[i] >= 0) continue;
    subj_d(d, i, P, eta[i], D);
    const double wi = d.w[i];
    E.ll += wi * D.f;
    E.GP[d.xlo[i]] += wi * D.gx[0]; E.GP[d.elo[i]] += wi * D.ge[0]; if (d.fin[i]) E.GP[d.ehi[i]] += wi * D.gh[0];
    if (p) {
      const auto xi = d.X.row(i);
      E.Gt.head(p) += wi * D.f1 * xi.transpose();
      E.Mtt.topLeftCorner(p, p).noalias() -= wi * D.f2 * xi.transpose() * xi;
      E.MPt.row(d.xlo[i]).head(p) -= wi * D.gx[1] * xi; E.MPt.row(d.elo[i]).head(p) -= wi * D.ge[1] * xi;
      if (d.fin[i]) E.MPt.row(d.ehi[i]).head(p) -= wi * D.gh[1] * xi;
    }
    if (d.fin[i]) edge(d.elo[i], d.ehi[i], wi * D.q);
  }
  if (d.nc == 0) return;
  const double s2 = sigma * sigma, r2 = std::sqrt(2.0);
  std::vector<int> loc(K + 1, -1);
  std::vector<double> lv(d.nq), pi(d.nq), bq(d.nq);
  for (int c = 0; c < d.nc; ++c) {
    const std::vector<int>& m = d.members[c];
    double mu = mode[c], g2;
    cluster_mode(d, c, P, eta, s2, mu, g2);
    mode[c] = mu;
    const double s = 1.0 / std::sqrt(std::max(-g2, 1e-300));
    double mx = -INFINITY;
    for (int q = 0; q < d.nq; ++q) {
      bq[q] = mu + r2 * s * d.gx[q]; double t1, t2;
      lv[q] = cluster_lpost(d, c, P, eta, s2, bq[q], t1, t2) + std::log(d.gw[q]) + d.gx[q] * d.gx[q];
      mx = std::max(mx, lv[q]);
    }
    if (!std::isfinite(mx)) { E.ll = -INFINITY; return; }
    double sm = 0; for (int q = 0; q < d.nq; ++q) { pi[q] = std::exp(lv[q] - mx); sm += pi[q]; }
    for (int q = 0; q < d.nq; ++q) pi[q] /= sm;
    E.ll += mx + std::log(sm) + std::log(r2 * s) - 0.5 * std::log(2 * M_PI * s2);
    // the cluster's positions
    std::vector<int>& pos = E.cpos[c];
    auto addp = [&](int k) { if (loc[k] < 0) { loc[k] = pos.size(); pos.push_back(k); } };
    for (int i : m) { addp(d.xlo[i]); addp(d.elo[i]); if (d.fin[i]) addp(d.ehi[i]); }
    const int np = pos.size(), dim = np + nt;
    // derivatives at the mode: g_b theta and g_bb theta, g_bbb
    VectorXd gb = VectorXd::Zero(dim), gbb = VectorXd::Zero(dim); double gbbb = 0;
    for (int i : m) {
      subj_d(d, i, P, eta[i] + mu, D); const double wi = d.w[i];
      gb[loc[d.xlo[i]]] += wi * D.gx[1]; gbb[loc[d.xlo[i]]] += wi * D.gx[2];
      gb[loc[d.elo[i]]] += wi * D.ge[1]; gbb[loc[d.elo[i]]] += wi * D.ge[2];
      if (d.fin[i]) { gb[loc[d.ehi[i]]] += wi * D.gh[1]; gbb[loc[d.ehi[i]]] += wi * D.gh[2]; }
      if (p) { gb.segment(np, p) += wi * D.f2 * d.X.row(i).transpose(); gbb.segment(np, p) += wi * D.f3 * d.X.row(i).transpose(); }
      gbbb += wi * D.f3;
    }
    gb[np + p] = 2 * mu / s2; gbb[np + p] = 2 / s2;
    // node scores, posterior-expected complete-data information
    MatrixXd S = MatrixXd::Zero(dim, d.nq);
    double A1 = 0, A2 = 0;
    for (int q = 0; q < d.nq; ++q) {
      double gbq = -bq[q] / s2;
      for (int i : m) {
        subj_d(d, i, P, eta[i] + bq[q], D); const double wi = d.w[i], wp = wi * pi[q];
        S(loc[d.xlo[i]], q) += wi * D.gx[0]; S(loc[d.elo[i]], q) += wi * D.ge[0]; if (d.fin[i]) S(loc[d.ehi[i]], q) += wi * D.gh[0];
        if (p) {
          const auto xi = d.X.row(i);
          S.col(q).segment(np, p) += wi * D.f1 * xi.transpose();
          E.Mtt.topLeftCorner(p, p).noalias() -= wp * D.f2 * xi.transpose() * xi;
          E.MPt.row(d.xlo[i]).head(p) -= wp * D.gx[1] * xi; E.MPt.row(d.elo[i]).head(p) -= wp * D.ge[1] * xi;
          if (d.fin[i]) E.MPt.row(d.ehi[i]).head(p) -= wp * D.gh[1] * xi;
        }
        if (d.fin[i]) edge(d.elo[i], d.ehi[i], wp * D.q);
        gbq += wi * D.f1;
      }
      S(np + p, q) = bq[q] * bq[q] / s2;
      E.Mtt(p, p) += pi[q] * 2 * bq[q] * bq[q] / s2;
      A1 += pi[q] * gbq; A2 += pi[q] * gbq * r2 * d.gx[q];
    }
    VectorXd sbar = S * Eigen::Map<VectorXd>(pi.data(), d.nq);
    // exact gradient of the quadrature likelihood: E_pi[g_theta] + C1 g_b theta(mu) + C2 g_bb theta(mu)
    const double B = A2 + 1.0 / s, C2 = 0.5 * B * s * s * s, C1 = s * s * (A1 + C2 * gbbb);
    VectorXd gr = sbar + C1 * gb + C2 * gbb; gr[np + p] -= 1.0;
    for (int j = 0; j < np; ++j) E.GP[pos[j]] += gr[j];
    E.Gt += gr.tail(nt);
    MatrixXd& U = E.cU[c]; U.resize(dim, d.nq);
    for (int q = 0; q < d.nq; ++q) U.col(q) = std::sqrt(pi[q]) * (S.col(q) - sbar);
    for (int k : pos) loc[k] = -1;
  }
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List ic_fit_cpp(const Eigen::MatrixXd& X, const Eigen::VectorXd& off, const Eigen::VectorXd& w,
                      Rcpp::IntegerVector xlo, Rcpp::IntegerVector xhi, Rcpp::IntegerVector elo, Rcpp::IntegerVector ehi,
                      Rcpp::IntegerVector ty, int K, Rcpp::LogicalVector bs, Eigen::VectorXd beta, Eigen::VectorXd lam,
                      Rcpp::IntegerVector cl, int nc, double sigma, Rcpp::NumericVector gx, Rcpp::NumericVector gw,
                      bool fix_beta = false, bool cold = true, int maxit = 500, double tol = 1e-15, bool trace = false) {
  ICData d = make_data(X, off, w, xlo, xhi, elo, ehi, ty, K, bs, cl, nc, gx, gw);
  typedef Eigen::SparseMatrix<double> SpMat;
  const int p = d.p;
  std::vector<int> tix; if (!fix_beta) for (int j = 0; j < p; ++j) tix.push_back(j); if (nc > 0) tix.push_back(p);
  const int nt = tix.size();
  const double lsmin = std::log(1e-6), lsmax = std::log(1e4);
  for (int k = 0; k < K; ++k) lam[k] = d.bs[k + 1] ? 0.0 : std::max(lam[k], 0.0);
  if (cold) {
    // cold start on a small support: the fewest masses that meet every finite event range (greedy interval
    // stabbing: ranges by right end, each unmet range gets a mass on its last interval), each range's weight
    // spread over the chosen masses inside it and divided by the weight at risk there
    std::vector<int> ord; for (int i = 0; i < d.n; ++i) if (d.fin[i]) ord.push_back(i);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return d.ehi[a] < d.ehi[b] || (d.ehi[a] == d.ehi[b] && d.elo[a] > d.elo[b]); });
    std::vector<char> inS(K, 0); int last = -1;
    for (int i : ord) if (last < d.elo[i]) { last = d.ehi[i] - 1; inS[last] = 1; }
    std::vector<int> cS(K + 1, 0); for (int k = 0; k < K; ++k) cS[k + 1] = cS[k] + inS[k];
    std::vector<double> num(K + 1, 0.0), den(K + 1, 0.0);
    for (int i = 0; i < d.n; ++i) {
      den[d.xlo[i]] += d.w[i]; den[d.xhi[i]] -= d.w[i];
      if (d.fin[i]) { const double c = d.w[i] / std::max(1, cS[d.ehi[i]] - cS[d.elo[i]]); num[d.elo[i]] += c; num[d.ehi[i]] -= c; }
    }
    double an = 0, ad = 0;
    for (int k = 0; k < K; ++k) { an += num[k]; ad += den[k]; lam[k] = (inS[k] && !d.bs[k + 1]) ? an / std::max(ad, 1e-300 + 1e-12 * an) : 0.0; }
  }
  std::vector<double> mode(nc, 0.0);
  if (nc > 0) sigma = std::max(sigma, 1e-3);
  std::vector<double> P = cumP(d, lam);
  std::vector<int> bend(K + 1);                      // next block start (or K + 1) for each position
  { int e = K + 1; for (int k = K; k >= 0; --k) { bend[k] = e; if (d.bs[k]) e = k; } }
  Eval E;
  int it = 0, nnewt = 0, nicm = 0, ninner = 0, nrel = 0; bool conv = false;
  double tm[8] = {0, 0, 0, 0, 0, 0, 0, 0};
  auto now = []() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
  double t0c = now();
  double ll = -INFINITY;
  std::vector<int> gid(K + 1, -1); std::vector<char> fixd(K, 0), rej(K, 0), fresh(K, 0);
  std::vector<double> rP(K + 1), cut(K + 1), Pc(K + 1), MzP(K + 1), gq(K + 1), rl(K);
  VectorXd thc(nt), r_t(nt), Mzt(nt);
  // M z in full coordinates (positions, theta moves): Laplacian, cross terms, theta block, minus the low rank
  auto Mmul = [&](const std::vector<double>& zP, const VectorXd& zt, std::vector<double>& yP, VectorXd& yt) {
    yP.assign(K + 1, 0.0); yt = VectorXd::Zero(nt);
    for (size_t e = 0; e < E.ew.size(); ++e) { const int a = E.ea[e], b = E.eb[e]; const double v = E.ew[e] * (zP[a] - zP[b]); yP[a] += v; yP[b] -= v; }
    for (int k = 0; k <= K; ++k) for (int a = 0; a < nt; ++a) { yP[k] += E.MPt(k, tix[a]) * zt[a]; yt[a] += E.MPt(k, tix[a]) * zP[k]; }
    for (int a = 0; a < nt; ++a) for (int b = 0; b < nt; ++b) yt[a] += E.Mtt(tix[a], tix[b]) * zt[b];
    for (int c = 0; c < nc; ++c) {
      const std::vector<int>& pos = E.cpos[c]; const MatrixXd& U = E.cU[c]; const int np = pos.size();
      for (int q = 0; q < U.cols(); ++q) {
        double dp = 0; for (int j = 0; j < np; ++j) dp += U(j, q) * zP[pos[j]]; for (int a = 0; a < nt; ++a) dp += U(np + tix[a], q) * zt[a];
        for (int j = 0; j < np; ++j) yP[pos[j]] -= dp * U(j, q); for (int a = 0; a < nt; ++a) yt[a] -= dp * U(np + tix[a], q);
      }
    }
  };
  // convex-minorant step in the masses (theta fixed): the fallback when a Newton step finds no ascent
  auto icm_step = [&]() -> bool {
    std::vector<double> Pn, Pt(K + 1);
    icm_target(d, P, E.GP, E.hd, Pn);
    double t = 1.0; ++nicm;
    for (int h = 0; h < 40; ++h) {
      for (int k = 0; k <= K; ++k) Pt[k] = P[k] + t * (Pn[k] - P[k]);
      std::vector<double> m2 = mode; const double v = loglik(d, beta, Pt, sigma, &m2);
      if (std::isfinite(v) && v > ll) { P = Pt; lam = lam_of(d, P); mode = m2; ll = v; return true; }
      t *= 0.5;
    }
    return false; };
  for (; it < maxit; ++it) {
    { const double ta = now(); evaluate(d, beta, P, sigma, mode, E); tm[5] += now() - ta; }
    ll = E.ll;
    if (!std::isfinite(ll)) { if (it == 0) Rcpp::stop("ic_cox(): the starting values give a zero likelihood"); Rcpp::stop("ic_cox(): internal error, likelihood lost at iteration %d", it); }
    // curvature of the likelihood in each mass alone (the weight of the Laplacian edges across its boundary)
    std::fill(cut.begin(), cut.end(), 0.0);
    for (size_t e = 0; e < E.ew.size(); ++e) { cut[E.ea[e]] += E.ew[e]; cut[E.eb[e]] -= E.ew[e]; }
    { double acc = 0; for (int k = 0; k < K; ++k) { acc += cut[k]; cut[k] = acc; } }
    // r = G + M z0 with z0 = (P, 0): the right side of the subproblem's normal equations
    { std::vector<double> y; VectorXd yt; Mmul(P, VectorXd::Zero(nt), y, yt);
      for (int k = 0; k <= K; ++k) rP[k] = E.GP[k] + y[k];
      for (int a = 0; a < nt; ++a) r_t[a] = E.Gt[tix[a]] + yt[a]; }
    // subproblem: maximize the quadratic model over P (nondecreasing in each block, 0 at block starts) and theta
    for (int k = 0; k < K; ++k) fixd[k] = d.bs[k + 1] ? 1 : !(lam[k] > 0);
    std::fill(rej.begin(), rej.end(), 0); std::fill(fresh.begin(), fresh.end(), 0);
    Pc = P; thc.setZero();
    bool qp_ok = false; int inner = 0;
    double Ptot_global = 0; for (int k = 0; k <= K; ++k) Ptot_global = std::max(Ptot_global, P[k]);
    for (; inner < 25; ++inner) {
      ++ninner; t0c = now();
      int nv = 0;
      for (int k = 0; k <= K; ++k) { if (d.bs[k]) { gid[k] = -1; continue; } gid[k] = fixd[k - 1] ? gid[k - 1] : nv++; }
      // reduced system
      std::vector<Eigen::Triplet<double>> tr; tr.reserve(E.ew.size() + nv);
      VectorXd dg = VectorXd::Zero(nv);
      for (size_t e = 0; e < E.ew.size(); ++e) {
        const int a = gid[E.ea[e]], b = gid[E.eb[e]]; const double wq = E.ew[e];
        if (a == b || !(wq > 0)) continue;
        if (a >= 0) dg[a] += wq; if (b >= 0) dg[b] += wq;
        if (a >= 0 && b >= 0) tr.emplace_back(std::max(a, b), std::min(a, b), -wq);
      }
      MatrixXd Mvt = MatrixXd::Zero(nv, nt), Mtt(nt, nt);
      VectorXd bv = VectorXd::Zero(nv), bt = r_t;
      for (int k = 0; k <= K; ++k) if (gid[k] >= 0) { bv[gid[k]] += rP[k]; for (int a = 0; a < nt; ++a) Mvt(gid[k], a) += E.MPt(k, tix[a]); }
      for (int a = 0; a < nt; ++a) for (int b = 0; b < nt; ++b) Mtt(a, b) = E.Mtt(tix[a], tix[b]);
      std::vector<std::vector<std::pair<int, double>>> Ucols;
      if (nc > 0) {
        std::vector<int> gmap(nv, -1);
        for (int c = 0; c < nc; ++c) {
          const std::vector<int>& pos = E.cpos[c]; const MatrixXd& U = E.cU[c]; const int np = pos.size();
          std::vector<int> gl2; for (int j = 0; j < np; ++j) { const int g = gid[pos[j]]; if (g >= 0 && gmap[g] < 0) { gmap[g] = gl2.size(); gl2.push_back(g); } }
          for (int q = 0; q < U.cols(); ++q) {
            std::vector<double> vals(gl2.size(), 0.0);
            for (int j = 0; j < np; ++j) { const int g = gid[pos[j]]; if (g >= 0) vals[gmap[g]] += U(j, q); }
            std::vector<std::pair<int, double>> col;
            for (size_t j = 0; j < gl2.size(); ++j) if (vals[j] != 0) col.emplace_back(gl2[j], vals[j]);
            for (int a = 0; a < nt; ++a) { const double v = U(np + tix[a], q); if (v != 0) col.emplace_back(nv + a, v); }
            if (!col.empty()) Ucols.push_back(col);
          }
          for (int g : gl2) gmap[g] = -1;
        }
      }
      tm[0] += now() - t0c; t0c = now();
      // the Laplacian of the reduced edges (lower triangle; duplicate group pairs summed)
      SpMat Lred(nv, nv);
      { for (int a = 0; a < nv; ++a) tr.emplace_back(a, a, dg[a]); Lred.setFromTriplets(tr.begin(), tr.end()); }
      double cost = 0;
      { std::vector<int> width(nv, 0);
        for (int c = 0; c < Lred.outerSize(); ++c) for (SpMat::InnerIterator itr(Lred, c); itr; ++itr) width[itr.row()] = std::max(width[itr.row()], (int)(itr.row() - itr.col()));
        for (int a = 0; a < nv; ++a) cost += (double)width[a] * width[a]; }
      // dense when the reduced Laplacian is mostly filled (wide event ranges over a small support)
      const bool dense = nv > 0 && nv <= 2500 && (double)Lred.nonZeros() > 0.02 * nv * (double)nv;
      const bool direct = dense || cost <= 5e7;
      if (trace && it < 2) Rcpp::Rcout << "  inner " << inner << " nv " << nv << " nnz " << Lred.nonZeros() << (dense ? " dense" : direct ? " sparse" : " cg") << "\n";
      double dmax = 1e-300; for (int a = 0; a < nv; ++a) dmax = std::max(dmax, dg[a]); for (int a = 0; a < nt; ++a) dmax = std::max(dmax, Mtt(a, a));
      Eigen::SimplicialLDLT<SpMat> ldl; Eigen::LLT<MatrixXd> dll;
      Eigen::ConjugateGradient<SpMat, Eigen::Lower, Eigen::IncompleteCholesky<double, Eigen::Lower, Eigen::AMDOrdering<int>>> cgs;
      SpMat Mvv; MatrixXd W; Eigen::LLT<MatrixXd> sch; bool ok = false; double mu = direct ? 0.0 : 1e-10;
      auto vsolve = [&](const MatrixXd& R) -> MatrixXd { if (dense) return dll.solve(R); if (direct) return ldl.solve(R); return cgs.solve(R); };
      MatrixXd Ld; if (dense) { Ld = MatrixXd(Lred); Ld = Ld.selfadjointView<Eigen::Lower>(); }
      for (int tryi = 0; tryi < 12 && !ok; ++tryi) {
        bool okv = true;
        if (nv > 0 && dense) {
          MatrixXd Md = Ld; if (mu > 0) for (int a = 0; a < nv; ++a) Md(a, a) += mu * std::max(dg[a], 1e-12 * dmax);
          dll.compute(Md); okv = dll.info() == Eigen::Success;
          if (okv && nt > 0) { W = vsolve(Mvt); okv = W.allFinite(); }
        } else if (nv > 0) {
          Mvv = Lred;
          if (mu > 0) for (int a = 0; a < nv; ++a) Mvv.coeffRef(a, a) += mu * std::max(dg[a], 1e-12 * dmax);
          if (direct) { ldl.compute(Mvv); okv = ldl.info() == Eigen::Success && (ldl.vectorD().array() > 0).all(); }
          else { cgs.setTolerance(1e-10); cgs.setMaxIterations(2000); cgs.compute(Mvv); okv = cgs.info() == Eigen::Success; }
          if (okv && nt > 0) { W = vsolve(Mvt); okv = W.allFinite(); }
        }
        if (okv) {
          MatrixXd S = Mtt; for (int a = 0; a < nt; ++a) S(a, a) += mu * std::max(Mtt(a, a), 1e-12 * dmax);
          if (nv > 0 && nt > 0) S.noalias() -= Mvt.transpose() * W;
          if (nt > 0) { sch.compute(S); okv = sch.info() == Eigen::Success; }
        }
        ok = okv;
        if (!ok) mu = mu == 0 ? 1e-10 : mu * 100;
      }
      tm[1] += now() - t0c; t0c = now();
      if (!ok) break;
      // the reduced model matrix times a vector (group values, theta moves), low-rank part included
      auto mult = [&](const VectorXd& x) {
        VectorXd y(nv + nt);
        if (nv > 0) y.head(nv) = Lred.selfadjointView<Eigen::Lower>() * x.head(nv);
        if (nt > 0) { if (nv > 0) y.head(nv).noalias() += Mvt * x.tail(nt); y.tail(nt) = Mtt * x.tail(nt); if (nv > 0) y.tail(nt).noalias() += Mvt.transpose() * x.head(nv); }
        for (const auto& col : Ucols) { double dp = 0; for (const auto& e : col) dp += e.second * x[e.first]; for (const auto& e : col) y[e.first] -= dp * e.second; }
        return y; };
      VectorXd rhs(nv + nt); rhs << bv, bt;
      auto qred = [&](const VectorXd& x) { return x.dot(rhs - 0.5 * mult(x)); };
      auto msolve = [&](const VectorXd& r) {
        VectorXd out(nv + nt);
        VectorXd yv = nv > 0 ? VectorXd(vsolve(r.head(nv))) : VectorXd(0);
        VectorXd zt(nt);
        if (nt > 0) { VectorXd rt = r.tail(nt); if (nv > 0) rt.noalias() -= Mvt.transpose() * yv; zt = sch.solve(rt); }
        if (nv > 0) { out.head(nv) = yv; if (nt > 0) out.head(nv).noalias() -= W * zt; }
        if (nt > 0) out.tail(nt) = zt;
        return out; };
      VectorXd ystar;
      if (Ucols.empty()) ystar = msolve(rhs);
      else {
        // start from the current point of the subproblem
        VectorXd x0(nv + nt); for (int k = 0; k <= K; ++k) if (gid[k] >= 0) x0[gid[k]] = Pc[k]; x0.tail(nt) = thc;
        ystar = x0;
        VectorXd r = rhs - mult(x0), z = msolve(r), pp = z; double rz = r.dot(z); const double r0 = std::sqrt(std::abs(rz));
        for (int cg = 0; cg < 300 && r0 > 0; ++cg) {
          VectorXd Ap = mult(pp); const double pAp = pp.dot(Ap);
          if (!(pAp > 0)) { if (cg == 0) ystar = x0 + z; break; }
          const double al = rz / pAp; ystar += al * pp; r -= al * Ap;
          z = msolve(r); const double rz2 = r.dot(z);
          if (std::sqrt(std::abs(rz2)) < 1e-12 * r0) break;
          pp = z + (rz2 / rz) * pp; rz = rz2;
        }
      }
      tm[2] += now() - t0c; t0c = now();
      if (!ystar.allFinite()) { ok = false; break; }
      // step from the current point toward the reduced optimum, stopping where a mass reaches zero
      std::vector<double> Ps(K + 1, 0.0); for (int k = 0; k <= K; ++k) Ps[k] = gid[k] >= 0 ? ystar[gid[k]] : 0.0;
      double alpha = 1.0;
      for (int k = 0; k < K; ++k) {
        if (fixd[k]) continue;
        const double lc = Pc[k + 1] - Pc[k], ls = Ps[k + 1] - Ps[k];
        if (ls < 0 && lc - ls > 0) alpha = std::min(alpha, lc / (lc - ls));
      }
      alpha = std::max(alpha, 0.0);
      if (alpha < 1.0) {
        // projected step first (Bertsekas): the masses that the reduced optimum makes negative are cut at zero
        // all at once, on the arc lambda(s) = max(lambda_c + s (lambda* - lambda_c), 0); accepted where it raises
        // the model, so a large change of support takes one step instead of one blocking step per mass. Positions
        // in a group share their value, so the model is evaluated on the reduced system
        auto qval = [&](const std::vector<double>& zP, const VectorXd& zt) {
          VectorXd x(nv + nt); for (int k = 0; k <= K; ++k) if (gid[k] >= 0) x[gid[k]] = zP[k]; x.tail(nt) = zt;
          return qred(x); };
        const double q0 = qval(Pc, thc);
        bool took = false;
        for (double sst = 1.0; sst > 0.1 && !took; sst *= 0.5) {
          std::vector<double> Pz(K + 1, 0.0); VectorXd tz = thc + sst * (ystar.tail(nt) - thc);
          for (int k = 0; k < K; ++k) {
            if (d.bs[k + 1]) { Pz[k + 1] = 0; continue; }
            const double lc = Pc[k + 1] - Pc[k], ls = Ps[k + 1] - Ps[k];
            Pz[k + 1] = Pz[k] + (fixd[k] ? 0.0 : std::max(lc + sst * (ls - lc), 0.0));
          }
          if (qval(Pz, tz) > q0) {
            took = true; Pc = Pz; thc = tz;
            // masses cut at zero are tied; one just released and cut again is not released again in this
            // subproblem (so the active-set iteration cannot cycle)
            for (int k = 0; k < K; ++k) if (!fixd[k] && !d.bs[k + 1] && !(Pc[k + 1] - Pc[k] > 0)) { fixd[k] = 1; if (fresh[k]) rej[k] = 1; }
          }
        }
        tm[3] += now() - t0c; t0c = now();
        if (took) { std::fill(fresh.begin(), fresh.end(), 0); continue; }
        // a mass just released that the reduced optimum would make negative at once is tied again (and not released
        // again in this subproblem)
        if (alpha <= 0) {
          bool any = false;
          for (int k = 0; k < K; ++k) if (fresh[k] && !fixd[k] && Ps[k + 1] - Ps[k] < 0 && Pc[k + 1] - Pc[k] <= 0) { fixd[k] = 1; rej[k] = 1; any = true; }
          if (any) { std::fill(fresh.begin(), fresh.end(), 0); continue; }
        }
      }
      std::fill(fresh.begin(), fresh.end(), 0);
      for (int k = 0; k <= K; ++k) Pc[k] += alpha * (Ps[k] - Pc[k]);
      thc += alpha * (ystar.tail(nt) - thc);
      if (alpha < 1.0) {
        // the masses that reached zero are tied (within rounding of the blocking step)
        const double thr = 1e-12 * std::max(Ptot_global, 1e-300);
        for (int k = 0; k < K; ++k) if (!fixd[k] && Pc[k + 1] - Pc[k] <= thr) { fixd[k] = 1; Pc[k + 1] = Pc[k]; }
        // keep P monotone after the snap
        for (int k = 0; k < K; ++k) if (!d.bs[k + 1] && Pc[k + 1] < Pc[k]) Pc[k + 1] = Pc[k];
        continue;
      }
      // reduced optimum reached: release tied masses whose model gradient is positive, at its peaks
      { std::vector<double> y; VectorXd yt; Mmul(Pc, thc, y, yt);
        for (int k = 0; k <= K; ++k) gq[k] = rP[k] - y[k];
        double acc = 0; for (int k = K - 1; k >= 0; --k) { if (d.bs[k + 1]) { acc = 0; rl[k] = 0; continue; } acc += gq[k + 1]; rl[k] = acc; } }
      std::vector<std::pair<double, int>> peaks;
      for (int k = 0; k < K; ++k) {
        if (!fixd[k] || rej[k] || d.bs[k + 1] || !(rl[k] > 0)) continue;
        const bool lp = k == 0 || d.bs[k] || !fixd[k - 1] || rl[k] >= rl[k - 1];
        const bool rp = k + 1 >= K || d.bs[k + 2] || !fixd[k + 1] || rl[k] > rl[k + 1];
        const double gain = rl[k] * rl[k] / std::max(cut[k], 1e-300);
        if (lp && rp && gain > 1e-15 * (1 + std::abs(ll))) peaks.emplace_back(gain, k);
      }
      tm[4] += now() - t0c; t0c = now();
      if (peaks.empty()) { qp_ok = true; break; }
      const size_t m = std::min(peaks.size(), (size_t)(16 + nv / 4));
      std::partial_sort(peaks.begin(), peaks.begin() + m, peaks.end(), [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; });
      for (size_t j = 0; j < m; ++j) { fixd[peaks[j].second] = 0; fresh[peaks[j].second] = 1; }
      nrel += m;
    }
    // the subproblem's solution as a move from the current point
    std::vector<double> lnew(K);
    double pred = 0;
    for (int k = 0; k < K; ++k) { lnew[k] = d.bs[k + 1] ? 0.0 : std::max(Pc[k + 1] - Pc[k], 0.0); }
    { double acc = 0; for (int k = K - 1; k >= 0; --k) { if (d.bs[k + 1]) { acc = 0; continue; } acc += E.GP[k + 1]; pred += acc * (lnew[k] - lam[k]); } }
    for (int a = 0; a < nt; ++a) pred += E.Gt[tix[a]] * thc[a];
    bool moved = false;
    if (qp_ok || pred > 0) {
      if (qp_ok && pred < tol * (1 + std::abs(ll))) { conv = true; break; }
      double t = 1.0;
      if (nc > 0) { const double ds = std::abs(thc[nt - 1]); if (ds > 1) t = 1 / ds; }
      for (int h = 0; h < 50 && pred > 0; ++h) {
        VectorXd l2(K);
        for (int k = 0; k < K; ++k) l2[k] = d.bs[k + 1] ? 0.0 : (t == 1.0 ? lnew[k] : lam[k] + t * (lnew[k] - lam[k]));
        VectorXd b2 = beta; double s2v = sigma;
        for (int a = 0; a < nt; ++a) { const double st = t * thc[a];
          if (tix[a] < p) b2[tix[a]] += st; else s2v = std::exp(std::min(std::max(std::log(sigma) + st, lsmin), lsmax)); }
        std::vector<double> P2 = cumP(d, l2), m2 = mode;
        const double v = loglik(d, b2, P2, s2v, &m2);
        if (qp_ok && h == 0 && !(v > ll) && pred < 1e-12 * (1 + std::abs(ll))) { conv = true; break; }
        if (std::isfinite(v) && v - ll >= 1e-4 * t * pred && v >= ll) {
          if (trace) Rcpp::Rcout << "it " << it << " inner " << inner << " t " << t << " pred " << pred << " gain " << v - ll << "\n";
          moved = v > ll; lam = l2; beta = b2; sigma = s2v; P = P2; mode = m2; ++nnewt; ll = v; break;
        }
        t *= 0.5;
      }
    }
    if (conv) break;
    if (!moved) {
      if (trace) Rcpp::Rcout << "it " << it << " no Newton step: inner " << inner << " qp " << qp_ok << " pred " << pred << "\n";
      if (!icm_step()) { conv = qp_ok; break; }
    }
  }
  if (trace) Rcpp::Rcout << "time: setup " << tm[0] << " factor " << tm[1] << " solve " << tm[2] << " arc " << tm[3] << " dual " << tm[4] << " evaluate " << tm[5] << "\n";
  return Rcpp::List::create(Rcpp::Named("beta") = beta, Rcpp::Named("lam") = lam, Rcpp::Named("loglik") = ll, Rcpp::Named("sigma") = nc > 0 ? sigma : 0.0,
                            Rcpp::Named("iterations") = it, Rcpp::Named("newton") = nnewt, Rcpp::Named("icm") = nicm, Rcpp::Named("inner") = ninner,
                            Rcpp::Named("released") = nrel, Rcpp::Named("converged") = conv, Rcpp::Named("modes") = mode);
}

// Turnbull intervals of the closed sets [Ls, R] (and [Es, Inf) for finite entry times) and each subject's index
// ranges on them: elo = #intervals with lower < Ls, ehi = #intervals with upper <= R, xlo = #intervals with
// upper < Es. Intervals are the adjacent (left end, right end) pairs of the sorted end points, left ends first
// at ties.
// [[Rcpp::export]]
Rcpp::List iccox_index_cpp(Rcpp::NumericVector Ls, Rcpp::NumericVector R, Rcpp::NumericVector Es) {
  const int n = Ls.size();
  std::vector<std::pair<double, int>> e; e.reserve(2 * n + n);
  for (int i = 0; i < n; ++i) { e.emplace_back(Ls[i], 0); e.emplace_back(R[i], 1); if (std::isfinite(Es[i])) { e.emplace_back(Es[i], 0); e.emplace_back(R_PosInf, 1); } }
  std::sort(e.begin(), e.end());
  std::vector<double> lo, hi;
  for (size_t j = 0; j + 1 < e.size(); ++j) if (e[j].second == 0 && e[j + 1].second == 1) { lo.push_back(e[j].first); hi.push_back(e[j + 1].first); }
  Rcpp::IntegerVector elo(n), ehi(n), xlo(n);
  for (int i = 0; i < n; ++i) {
    elo[i] = std::lower_bound(lo.begin(), lo.end(), Ls[i]) - lo.begin();
    ehi[i] = std::upper_bound(hi.begin(), hi.end(), R[i]) - hi.begin();
    xlo[i] = std::isfinite(Es[i]) ? (int)(std::lower_bound(hi.begin(), hi.end(), Es[i]) - hi.begin()) : 0;
  }
  return Rcpp::List::create(Rcpp::Named("lower") = lo, Rcpp::Named("upper") = hi, Rcpp::Named("elo") = elo, Rcpp::Named("ehi") = ehi, Rcpp::Named("xlo") = xlo);
}

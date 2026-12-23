// Robust linear mixed models: the DAS-tau estimating equations of Koller (2016, JSS 75(6), eqs. 5-8 and appendix C)
// for random-effect terms with diagonal covariance (scalar terms and diag() terms on any grouping, crossed or nested).
//
// Model y = X beta + Z U(theta) b* + U_e eps*, b* ~ N(0, sigma^2 I), eps* ~ N(0, sigma^2 I); U(theta) diagonal, one
// theta per variance component; U_e diagonal known (prior weights). With A = U_e^{-1}[X, Z U] and y scaled alike:
//  * fixed and random effects solve A' psi_e(eps/sigma) = (0, Lambda_b psi_b(b*/sigma)), Lambda_b = lambda_e / lambda_b,
//    lambda = E0 psi' (eq. 5), by iteratively reweighted Henderson equations (appendix C.2);
//  * sigma solves the design-adaptive scale equation (6): sum_i tau_i^2 w(r_i/(tau_i sigma)) [(r_i/(tau_i sigma))^2 - kappa]
//    = 0 with Proposal II weights w = (psi_s(x)/x)^2 and kappa = E0[w eps^2] / E0[w]; each variance component the
//    same equation (8) in its spherical random effects;
//  * tau_i makes the expectation of the i-th term zero (7) under the linear approximation of the estimates. The paper
//    defers that approximation to Koller (2013); here it is derived from eq. (5): replacing psi' by its expectation,
//    (beta, b*) - truth = C^{-1} (A' psi_e(eps) - (0, Lambda_b psi_b(b*))) / lambda_e with C = A'A + diag(0, I), so
//      eps_hat_i = eps_i - H_ii psi_e(eps_i) / lambda_e + R_i,    b_hat_j = b_j - (C^{-1})_jj psi_b(b_j) / lambda_b + R_j,
//    H = A C^{-1} A', with the remainders R (sums over the other observations and random effects) taken as normal with
//    variance sum H_ik^2 E psi_e^2 / lambda_e^2 + sum B_ik^2 E psi_b^2 / lambda_b^2 (B = A C^{-1} on the random effects;
//    likewise for b). In the classical case (psi = identity) this is exact and the equations are the REML equations.
//    The expectation (7) is a two-dimensional integral (eps_i or b_j, and R) done by Gauss-Legendre rules on pieces split
//    at the kinks of psi and of the scale weights, so it is accurate to the last digits.
//  * C^{-1} enters through H_ii, sum_k H_ik^2 = H_ii - |(C^{-1} a_i)_b|^2 (because C = A'A + I_b), (C^{-1})_jj and
//    sum_{k in b} (C^{-1})_jk^2: sparse Cholesky of C (AMD ordering) and solves in blocks of columns, threaded.
// The covariance of the fixed effects is the sandwich of the same linearization:
//   sigma^2 / lambda_e^2 [C^{-1} (E psi_e^2 A'A + Lambda_b^2 E psi_b^2 I_b) C^{-1}]_beta.
#include <RcppEigen.h>
#include <Eigen/SparseCholesky>
#include <cmath>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]
using Mat = Eigen::MatrixXd; using Vec = Eigen::VectorXd; using SpMat = Eigen::SparseMatrix<double>; using Trip = Eigen::Triplet<double>;

namespace {
// smoothed Huber psi (Koller 2016, eq. 4): x for |x| <= c, sign(x) (k - 1 / (|x| - d)^s) beyond
struct SH {
  double k, s, c, d;
  SH(double k_ = 1.345, double s_ = 10) : k(k_), s(s_) { c = k - std::pow(s, -s / (s + 1)); d = c - std::pow(s, 1 / (s + 1)); }
  double psi(double x) const { const double a = std::fabs(x); return a <= c ? x : (x > 0 ? 1.0 : -1.0) * (k - 1 / std::pow(a - d, s)); }
  double w(double x) const { return x == 0 ? 1.0 : psi(x) / x; }
  double w2(double x) const { const double v = w(x); return v * v; }
};

struct GL { std::vector<double> x, w; GL(int m) {
  x.assign(m, 0); w.assign(m, 0);
  for (int i = 0; i < m; ++i) { double z = std::cos(M_PI * (i + 0.75) / (m + 0.5)), z1, pp;
    do { double p1 = 1, p2 = 0; for (int j = 0; j < m; ++j) { const double p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); }
      pp = m * (z * p1 - p2) / (z * z - 1); z1 = z; z = z1 - p1 / pp; } while (std::fabs(z - z1) > 1e-15);
    x[i] = z; w[i] = 2 / ((1 - z * z) * pp * pp); } } };

const double ISQ2PI = 0.3989422804014327;

// tau solving E[w2(r/tau) ((r/tau)^2 - kappa)] = 0, r = e - h psi(e) + R, e ~ N(0,1), R ~ N(0, v):
// tau = F(tau) = sqrt(E[w2 r^2] / (kappa E[w2])), solved by the secant method on F(tau) - tau
struct TauSolver {
  const SH &pe, &ps; double kappa; const GL &ge, &gr;
  std::vector<double> ex, ew;
  TauSolver(const SH& pe_, const SH& ps_, double kappa_, const GL& ge_, const GL& gr_) : pe(pe_), ps(ps_), kappa(kappa_), ge(ge_), gr(gr_) {
    // pieces of [-9, 9] at fixed points and at the kinks of psi
    std::vector<double> br = {-9, -6, -3, 0, 3, 6, 9}; if (pe.c < 9) { br.push_back(-pe.c); br.push_back(pe.c); }
    std::sort(br.begin(), br.end()); br.erase(std::unique(br.begin(), br.end()), br.end());
    for (size_t s = 0; s + 1 < br.size(); ++s) for (size_t i = 0; i < ge.x.size(); ++i) { const double a = br[s], b = br[s + 1], x = (a + b) / 2 + (b - a) / 2 * ge.x[i];
      ex.push_back(x); ew.push_back((b - a) / 2 * ge.w[i] * ISQ2PI * std::exp(-0.5 * x * x)); } }
  double F(double h, double v, double tau) const {
    const double sv = std::sqrt(std::max(v, 1e-16)), kc = ps.c * tau, lo = -9 * sv, hi = 9 * sv;
    double num = 0, den = 0;
    for (size_t a = 0; a < ex.size(); ++a) {
      const double g = ex[a] - h * pe.psi(ex[a]);
      // fixed pieces (ascending) and the kinks of the weights, inserted in order
      double b[7] = {-9.0 * sv, -4.5 * sv, 0.0 * sv, 4.5 * sv, 9.0 * sv, 0.0, 0.0}; int nb = 5;
      const double t1 = -kc - g, t2 = kc - g;
      for (const double t : {t1, t2}) if (t > lo && t < hi) { int i = nb++; while (i > 0 && b[i - 1] > t) { b[i] = b[i - 1]; --i; } b[i] = t; }
      double sn = 0, sd = 0;
      for (int s = 0; s + 1 < nb; ++s) { if (b[s + 1] <= b[s]) continue; const double m = (b[s] + b[s + 1]) / 2, hl = (b[s + 1] - b[s]) / 2;
        for (size_t j = 0; j < gr.x.size(); ++j) { const double R = m + hl * gr.x[j], wt = hl * gr.w[j] * std::exp(-0.5 * R * R / (sv * sv));
          const double r = g + R, ww = ps.w2(r / tau); sn += wt * ww * r * r; sd += wt * ww; } }
      num += ew[a] * sn; den += ew[a] * sd;
    }
    return std::sqrt(num / (kappa * den));
  }
  double solve(double h, double v, double tau0) const {
    double t0 = std::max(tau0, 1e-3), f0 = F(h, v, t0) - t0;
    if (std::fabs(f0) < 1e-13) return t0;
    double t1 = t0 + f0, f1 = F(h, v, t1) - t1;
    for (int it = 0; it < 100 && std::fabs(t1 - t0) > 1e-12 * t1; ++it) {
      double t2 = (f1 != f0) ? t1 - f1 * (t1 - t0) / (f1 - f0) : t1 + f1;
      if (!(t2 > 0) || !std::isfinite(t2)) t2 = F(h, v, t1);
      t0 = t1; f0 = f1; t1 = t2; f1 = F(h, v, t1) - t1;
    }
    return t1;
  }
};

// tau over many (h, v): tau depends on the observation only through (h, v), and smoothly, so with many observations it
// is interpolated on a tensor Chebyshev grid in (h, sqrt(v)) (barycentric formula), the grid doubled until the
// interpolant agrees with direct solutions at checkpoints to 1e-11; with few, or when that fails, every tau is solved
void tau_many(const TauSolver& ts, const std::vector<int>& idx, const Vec& h, const Vec& v, Vec& tau, int nthreads) {
  const int m = idx.size(); if (!m) return;
  auto direct = [&]() {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 16)
#endif
    for (int a = 0; a < m; ++a) { const int i = idx[a]; tau[i] = ts.solve(h[i], v[i], tau[i]); } };
  double h0 = 1e300, h1 = -1e300, u0 = 1e300, u1 = -1e300;
  for (int i : idx) { h0 = std::min(h0, h[i]); h1 = std::max(h1, h[i]); const double u = std::sqrt(std::max(v[i], 0.0)); u0 = std::min(u0, u); u1 = std::max(u1, u); }
  for (int g = 8; g <= 48; g *= 2) {
    const int g1 = h1 - h0 > 1e-12 ? g : 1, g2 = u1 - u0 > 1e-12 ? g : 1;
    if (g1 * g2 * 2 >= m) break;
    std::vector<double> x1(g1), x2(g2), w1(g1), w2(g2);
    for (int k = 0; k < g1; ++k) { x1[k] = g1 == 1 ? h0 : (h0 + h1) / 2 + (h1 - h0) / 2 * std::cos(M_PI * (k + 0.5) / g1); w1[k] = (k % 2 ? -1 : 1) * std::sin(M_PI * (k + 0.5) / g1); }
    for (int k = 0; k < g2; ++k) { x2[k] = g2 == 1 ? u0 : (u0 + u1) / 2 + (u1 - u0) / 2 * std::cos(M_PI * (k + 0.5) / g2); w2[k] = (k % 2 ? -1 : 1) * std::sin(M_PI * (k + 0.5) / g2); }
    Mat F(g1, g2);
    double tstart = 0; for (int i : idx) tstart += tau[i]; tstart /= m;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
    for (int k = 0; k < g1 * g2; ++k) F(k % g1, k / g1) = ts.solve(x1[k % g1], x2[k / g1] * x2[k / g1], tstart);
    auto bary = [](const std::vector<double>& x, const std::vector<double>& w, double t, std::vector<double>& c) {
      const int n = x.size(); c.assign(n, 0); if (n == 1) { c[0] = 1; return; }
      for (int k = 0; k < n; ++k) if (t == x[k]) { c[k] = 1; return; }
      double s = 0; for (int k = 0; k < n; ++k) { c[k] = w[k] / (t - x[k]); s += c[k]; } for (int k = 0; k < n; ++k) c[k] /= s; };
    auto interp = [&](double hh, double uu) { std::vector<double> c1, c2; bary(x1, w1, hh, c1); bary(x2, w2, uu, c2);
      double r = 0; for (int b = 0; b < g2; ++b) { double t = 0; for (int a = 0; a < g1; ++a) t += c1[a] * F(a, b); r += c2[b] * t; } return r; };
    // checkpoints: the observations at the extremes and spread through the list
    std::vector<int> chk; for (int a = 0; a < 24; ++a) chk.push_back(idx[(size_t)((double)a / 23 * (m - 1))]);
    double err = 0;
    for (int i : chk) { const double t = ts.solve(h[i], v[i], tau[i]), ti = interp(h[i], std::sqrt(std::max(v[i], 0.0))); err = std::max(err, std::fabs(ti - t) / t); }
    if (err < 1e-10) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
      for (int a = 0; a < m; ++a) { const int i = idx[a]; tau[i] = interp(h[i], std::sqrt(std::max(v[i], 0.0))); }
      return;
    }
  }
  direct();
}

struct Design {
  int n = 0, p = 0, q = 0, K = 0, nc = 0;
  Mat X; Vec y;
  std::vector<int> rj, rc; std::vector<double> rz;     // per observation, K random-effect entries: column, component, value
  std::vector<int> compj;                              // component of each random effect
};

// Henderson matrix A'WA + diag(0, D) with A = [X, Z U]; W the observation weights, D the random-effect diagonal
SpMat henderson(const Design& d, const Vec& theta, const Vec& we, const Vec& D) {
  const int p = d.p, q = d.q, K = d.K;
  Mat XX = Mat::Zero(p, p), XZ = Mat::Zero(p, q);
  std::vector<Trip> tr; tr.reserve((size_t)d.n * K * K + q + p * p + 2 * (size_t)p * q);
  for (int i = 0; i < d.n; ++i) {
    const double w = we[i];
    XX.selfadjointView<Eigen::Lower>().rankUpdate(d.X.row(i).transpose(), w);
    for (int a = 0; a < K; ++a) { const int ja = d.rj[(size_t)i * K + a]; const double za = d.rz[(size_t)i * K + a] * theta[d.rc[(size_t)i * K + a]];
      XZ.col(ja).noalias() += w * za * d.X.row(i).transpose();
      for (int c = 0; c < K; ++c) { const int jc = d.rj[(size_t)i * K + c]; const double zc = d.rz[(size_t)i * K + c] * theta[d.rc[(size_t)i * K + c]];
        tr.emplace_back(p + ja, p + jc, w * za * zc); } }
  }
  for (int j = 0; j < q; ++j) tr.emplace_back(p + j, p + j, D[j]);
  for (int c = 0; c < p; ++c) for (int r = c; r < p; ++r) { tr.emplace_back(r, c, XX(r, c)); if (r != c) tr.emplace_back(c, r, XX(r, c)); }
  for (int j = 0; j < q; ++j) for (int r = 0; r < p; ++r) { tr.emplace_back(r, p + j, XZ(r, j)); tr.emplace_back(p + j, r, XZ(r, j)); }
  SpMat C(p + q, p + q); C.setFromTriplets(tr.begin(), tr.end()); return C;
}
}

// [[Rcpp::export]]
Rcpp::List rlmm_das_cpp(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, Rcpp::IntegerVector rj, Rcpp::IntegerVector rc,
                        Rcpp::NumericVector rz, int K, int q, Rcpp::IntegerVector compj, Eigen::VectorXd theta, double sigma,
                        Eigen::VectorXd beta, Eigen::VectorXd bstar, double ke, double kb, double ks, Rcpp::NumericVector kbs,
                        double lam_e, double lam_b, double Epe2, double Epb2, double kap_e, Rcpp::NumericVector kap_b,
                        int maxit, double tol, int ne, int nr, Rcpp::IntegerVector grp_, int nthreads) {
  const std::vector<int> grp = Rcpp::as<std::vector<int>>(grp_);
  Design d; d.n = X.rows(); d.p = X.cols(); d.q = q; d.K = K; d.X = X; d.y = y; d.nc = theta.size();
  d.rj = Rcpp::as<std::vector<int>>(rj); d.rc = Rcpp::as<std::vector<int>>(rc); d.rz = Rcpp::as<std::vector<double>>(rz); d.compj = Rcpp::as<std::vector<int>>(compj);
  const int n = d.n, p = d.p, nc = d.nc;
  const SH pe(ke), pb(kb), ps(ks); std::vector<SH> pbs; for (int c = 0; c < nc; ++c) pbs.emplace_back(kbs[c]);
  const double Lb = lam_e / lam_b;
  const GL ge(ne), gr(nr);
  const TauSolver tse(pe, ps, kap_e, ge, gr);
  std::vector<TauSolver> tsb; for (int c = 0; c < nc; ++c) tsb.emplace_back(pb, pbs[c], kap_b[c], ge, gr);
  Eigen::SimplicialLLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>> llt;
  bool analysed = false;
  auto zb = [&](int i, const Vec& th, const Vec& bs) { double s = 0; for (int a = 0; a < K; ++a) s += d.rz[(size_t)i * K + a] * th[d.rc[(size_t)i * K + a]] * bs[d.rj[(size_t)i * K + a]]; return s; };
  auto factor = [&](const SpMat& C) { if (!analysed) { llt.analyzePattern(C); analysed = true; } llt.factorize(C);
    if (llt.info() != Eigen::Success) Rcpp::stop("robust mixed model: the Henderson matrix is not positive definite"); };
  // step 2: fixed and random effects for given theta, sigma (reweighted Henderson equations)
  auto fe_re = [&](const Vec& th) {
    Vec we(n), D(q);
    for (int it = 0; it < 500; ++it) {
      for (int i = 0; i < n; ++i) we[i] = pe.w((y[i] - X.row(i).dot(beta) - zb(i, th, bstar)) / sigma);
      for (int j = 0; j < q; ++j) D[j] = Lb * pb.w(bstar[j] / sigma);
      factor(henderson(d, th, we, D));
      Vec rhs(p + q); rhs.head(p) = X.transpose() * we.cwiseProduct(y); rhs.tail(q).setZero();
      for (int i = 0; i < n; ++i) for (int a = 0; a < K; ++a) rhs[p + d.rj[(size_t)i * K + a]] += we[i] * y[i] * d.rz[(size_t)i * K + a] * th[d.rc[(size_t)i * K + a]];
      const Vec sol = llt.solve(rhs);
      const double ch = std::max((sol.head(p) - beta).cwiseAbs().maxCoeff(), q ? (sol.tail(q) - bstar).cwiseAbs().maxCoeff() : 0.0);
      beta = sol.head(p); bstar = sol.tail(q);
      if (ch < 1e-11 * std::max(1.0, sol.cwiseAbs().maxCoeff())) break;
    }
  };
  // linearization quantities from C = A'A + diag(0, I): H_ii, |(C^{-1} a_i)_b|^2, (C^{-1})_jj, sum_b (C^{-1})_jk^2
  Vec Hii(n), Hb2(n), Cjj(q), Mjj(q);
  // one grouping factor (every term on the same groups): C's random-effect block is block diagonal by group, and the
  // Schur complement on the fixed effects gives the same quantities in O(n (p^2 + K^2)). With
  // G_g = C_bb,g, P_g = G_g^{-1} F_g' (F_g = C_beta,b,g), S = C_bb,beta - sum_g F_g P_g, u_i = x_i - P_g' z_i and Qp = sum_g P_g'P_g:
  //   H_ii = u_i'S^{-1}u_i + z_i'G_g^{-1}z_i,  |(C^{-1}a_i)_b|^2 = |G_g^{-1}z_i|^2 - 2 (G_g^{-1}z_i)'P_g S^{-1}u_i + (S^{-1}u_i)'Qp(S^{-1}u_i),
  //   (C^{-1})_jj = (G_g^{-1} + P_g S^{-1}P_g')_aa,  sum_b (C^{-1})_jk^2 = |G_g^{-1}e_a + P_g w|^2 - |P_g w|^2 + w'Qp w, w = S^{-1}P_g'e_a
  const bool one = grp.size() == (size_t)n;
  std::vector<std::vector<int>> gobs; std::vector<std::vector<int>> gcols;
  if (one) { int ng = 0; for (int g : grp) ng = std::max(ng, g + 1); gobs.assign(ng, {}); gcols.assign(ng, std::vector<int>(K, -1));
    for (int i = 0; i < n; ++i) { gobs[grp[i]].push_back(i); for (int a = 0; a < K; ++a) gcols[grp[i]][a] = d.rj[(size_t)i * K + a]; } }
  Mat Sinv, Qp;
  auto linq_one = [&](const Vec& th) {
    const int ng = gobs.size();
    std::vector<Mat> Gi(ng), Pg(ng); Mat S = Mat::Zero(p, p); Qp = Mat::Zero(p, p);
    for (int i = 0; i < n; ++i) S.noalias() += X.row(i).transpose() * X.row(i);
    for (int g = 0; g < ng; ++g) {
      Mat Gg = Mat::Identity(K, K), F = Mat::Zero(p, K);
      for (int i : gobs[g]) { Vec z(K); for (int a = 0; a < K; ++a) z[a] = d.rz[(size_t)i * K + a] * th[d.rc[(size_t)i * K + a]];
        Gg.noalias() += z * z.transpose(); F.noalias() += X.row(i).transpose() * z.transpose(); }
      Eigen::LLT<Mat> lg(Gg); Gi[g] = lg.solve(Mat::Identity(K, K)); Pg[g] = Gi[g] * F.transpose();
      S.noalias() -= F * Pg[g]; Qp.noalias() += Pg[g].transpose() * Pg[g];
    }
    Sinv = Eigen::LLT<Mat>((S + S.transpose()) / 2).solve(Mat::Identity(p, p));
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 8)
#endif
    for (int g = 0; g < ng; ++g) {
      for (int i : gobs[g]) {
        Vec z(K); for (int a = 0; a < K; ++a) z[a] = d.rz[(size_t)i * K + a] * th[d.rc[(size_t)i * K + a]];
        const Vec u = X.row(i).transpose() - Pg[g].transpose() * z, su = Sinv * u, gz = Gi[g] * z;
        Hii[i] = u.dot(su) + z.dot(gz);
        Hb2[i] = gz.squaredNorm() - 2 * gz.dot(Pg[g] * su) + su.dot(Qp * su);
      }
      for (int a = 0; a < K; ++a) { const int j = gcols[g][a]; if (j < 0) continue;
        const Vec w = Sinv * Pg[g].row(a).transpose(); const Vec Pw = Pg[g] * w;
        Cjj[j] = Gi[g](a, a) + Pg[g].row(a).dot(w);
        Mjj[j] = (Gi[g].col(a) + Pw).squaredNorm() - Pw.squaredNorm() + w.dot(Qp * w); }
    }
  };
  auto linq = [&](const Vec& th) {
    if (one) { linq_one(th); return; }
    factor(henderson(d, th, Vec::Ones(n), Vec::Ones(q)));
    const int B = 64, nb = (n + B - 1) / B, mb = (q + B - 1) / B;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
    for (int t = 0; t < nb + mb; ++t) {
      if (t < nb) {
        const int i0 = t * B, m = std::min(B, n - i0); Mat R = Mat::Zero(p + q, m);
        for (int c = 0; c < m; ++c) { const int i = i0 + c; R.col(c).head(p) = X.row(i).transpose();
          for (int a = 0; a < K; ++a) R(p + d.rj[(size_t)i * K + a], c) += d.rz[(size_t)i * K + a] * th[d.rc[(size_t)i * K + a]]; }
        const Mat S = llt.solve(R);
        for (int c = 0; c < m; ++c) { Hii[i0 + c] = R.col(c).dot(S.col(c)); Hb2[i0 + c] = S.col(c).tail(q).squaredNorm(); }
      } else {
        const int j0 = (t - nb) * B, m = std::min(B, q - j0); Mat R = Mat::Zero(p + q, m);
        for (int c = 0; c < m; ++c) R(p + j0 + c, c) = 1;
        const Mat S = llt.solve(R);
        for (int c = 0; c < m; ++c) { Cjj[j0 + c] = S(p + j0 + c, c); Mjj[j0 + c] = S.col(c).tail(q).squaredNorm(); }
      }
    }
  };
  const double ce = Epe2 / (lam_e * lam_e), cb = Epb2 / (lam_b * lam_b);
  Vec tau_e = Vec::Ones(n), tau_b = Vec::Ones(q), he(n), ve(n), hb(q), vb(q), res(n);
  // one pass of the algorithm of appendix C (steps 2-4) as a map of (theta, sigma); the fixed point is accelerated by
  // SQUAREM (Varadhan and Roland 2008), the merit being the size of the step: the plain EM-type iteration converges
  // linearly and can stop far from the solution when a variance component is poorly determined
  std::vector<int> all_e(n); for (int i = 0; i < n; ++i) all_e[i] = i;
  std::vector<std::vector<int>> comp_idx(nc); for (int j = 0; j < q; ++j) comp_idx[d.compj[j]].push_back(j);
  auto G = [&](const Vec& x) {
    theta = x.head(nc); sigma = x[nc];
    fe_re(theta);
    linq(theta);
    for (int i = 0; i < n; ++i) { const double H2 = Hii[i] - Hb2[i]; he[i] = Hii[i] / lam_e; ve[i] = std::max(H2 - Hii[i] * Hii[i], 0.0) * ce + std::max(Hb2[i], 0.0) * cb; }
    for (int j = 0; j < q; ++j) { hb[j] = Cjj[j] / lam_b; vb[j] = std::max(Mjj[j] - Cjj[j] * Cjj[j], 0.0) * cb + std::max(Cjj[j] - Mjj[j], 0.0) * ce; }
    tau_many(tse, all_e, he, ve, tau_e, nthreads);
    for (int c = 0; c < nc; ++c) tau_many(tsb[c], comp_idx[c], hb, vb, tau_b, nthreads);
    for (int i = 0; i < n; ++i) res[i] = y[i] - X.row(i).dot(beta) - zb(i, theta, bstar);
    double sg = sigma;
    for (int it = 0; it < 1000; ++it) {
      double nm = 0, dn = 0; for (int i = 0; i < n; ++i) { const double ww = ps.w2(res[i] / (tau_e[i] * sg)); nm += ww * res[i] * res[i]; dn += tau_e[i] * tau_e[i] * ww; }
      const double sn = std::sqrt(nm / (kap_e * dn)); const bool done = std::fabs(sn - sg) < 1e-14 * sn; sg = sn; if (done) break;
    }
    Vec out(nc + 1); out[nc] = sg;
    for (int c = 0; c < nc; ++c) {
      double nm = 0, dn = 0;
      for (int j = 0; j < q; ++j) if (d.compj[j] == c) { const double u = bstar[j] / sg, ww = pbs[c].w2(u / tau_b[j]); nm += ww * u * u; dn += tau_b[j] * tau_b[j] * ww; }
      out[c] = (theta[c] > 0 && dn > 0) ? theta[c] * std::sqrt(nm / (kap_b[c] * dn)) : theta[c];
    }
    return out;
  };
  auto step = [&](const Vec& a, const Vec& b) { double m = 0; for (int k = 0; k <= nc; ++k) m = std::max(m, std::fabs(b[k] - a[k]) / std::max(std::fabs(b[k]), 1e-8)); return m; };
  Vec x(nc + 1); x.head(nc) = theta; x[nc] = sigma;
  int it_out = 0; bool conv = false;
  while (it_out < maxit) {
    const Vec x1 = G(x); ++it_out;
    if (step(x, x1) < tol) { x = x1; conv = true; break; }
    const Vec x2 = G(x1); ++it_out;
    if (step(x1, x2) < tol) { x = x2; conv = true; break; }
    const Vec r = x1 - x, v = x2 - x1 - r;
    double al = -r.norm() / std::max(v.norm(), 1e-300); if (al > -1) al = -1;
    const Vec xs = x - 2 * al * r + al * al * v;
    x = (xs.allFinite() && (xs.array() >= 0).all() && xs[nc] > 0) ? xs : x2;
  }
  theta = x.head(nc); sigma = x[nc];
  fe_re(theta); linq(theta);
  // sandwich covariance of the fixed effects (in units of sigma^2): C^{-1} on the beta columns
  Mat Cbb, Q;
  if (one) { Cbb = Sinv; Q = Sinv * Qp * Sinv; }
  else { Mat E = Mat::Zero(p + q, p); for (int c = 0; c < p; ++c) E(c, c) = 1;
    const Mat S = llt.solve(E); Cbb = S.topRows(p); const Mat Cb = S.bottomRows(q); Q = Cb.transpose() * Cb; }   // [C^{-1} I_b C^{-1}]_beta
  const Mat V = (Epe2 * (Cbb - Q) + Lb * Lb * Epb2 * Q) / (lam_e * lam_e);
  Vec we(n), wb(q); for (int i = 0; i < n; ++i) { res[i] = y[i] - X.row(i).dot(beta) - zb(i, theta, bstar); we[i] = pe.w(res[i] / sigma); }
  for (int j = 0; j < q; ++j) wb[j] = pb.w(bstar[j] / sigma);
  return Rcpp::List::create(Rcpp::Named("beta") = beta, Rcpp::Named("bstar") = bstar, Rcpp::Named("theta") = theta, Rcpp::Named("sigma") = sigma,
                            Rcpp::Named("V") = V, Rcpp::Named("we") = we, Rcpp::Named("wb") = wb, Rcpp::Named("tau_e") = tau_e, Rcpp::Named("tau_b") = tau_b,
                            Rcpp::Named("resid") = res, Rcpp::Named("iterations") = it_out, Rcpp::Named("converged") = conv);
}

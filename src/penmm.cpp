// Whitening for penalized mixed models. With V = s^2 D^-1/2 (I + A A') D^-1/2, A = D^1/2 Z Lambda (D the working
// weights, Lambda the relative covariance factor), the matrix W = (I + A A')^-1/2 D^1/2 has W'W = s^2 V^-1, so a
// penalized generalized least-squares problem in the fixed effects becomes an ordinary one on (W X, W y). V is
// block diagonal over the connected components of observations and random-effect levels; in each block,
// (I + A A')^-1/2 = I + A f(A'A) A' with f(m) = ((1 + m)^-1/2 - 1) / m applied through the eigenvalues of the small
// matrix A'A (q_g x q_g), so a block costs O(n_g q_g^2 + q_g^3 + n_g q_g p). The block log-determinants give
// log |I + A A'| for the likelihood.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include <functional>
using Eigen::MatrixXd; using Eigen::VectorXd;

// [[Rcpp::export]]
Rcpp::List pmm_whiten(Rcpp::IntegerVector block, int nblock, Rcpp::List codes, Rcpp::List Xt, Rcpp::List Tl, Rcpp::IntegerVector nlev,
                      Rcpp::NumericVector sw, const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y) {
  const int n = X.rows(), p = X.cols(), T = codes.size();
  std::vector<std::vector<int>> rows(nblock);
  for (int i = 0; i < n; ++i) rows[block[i]].push_back(i);
  std::vector<Rcpp::IntegerVector> cd(T); std::vector<Rcpp::NumericMatrix> xt(T); std::vector<MatrixXd> Tm(T); std::vector<int> k(T);
  std::vector<std::vector<int>> loc(T);
  for (int t = 0; t < T; ++t) { cd[t] = Rcpp::as<Rcpp::IntegerVector>(codes[t]); xt[t] = Rcpp::as<Rcpp::NumericMatrix>(Xt[t]); Tm[t] = Rcpp::as<MatrixXd>(Tl[t]); k[t] = xt[t].ncol(); loc[t].assign(nlev[t], -1); }
  MatrixXd Xw(n, p); VectorXd yw(n); double logdet = 0;
  for (int g = 0; g < nblock; ++g) {
    const std::vector<int>& r = rows[g]; const int ng = r.size(); if (!ng) continue;
    // local columns: the levels of each term met in the block, k_t columns each
    std::vector<std::pair<int, int>> used; int q = 0;
    std::vector<std::vector<int>> start(T);
    for (int t = 0; t < T; ++t) for (int i : r) { const int l = cd[t][i]; if (loc[t][l] < 0) { loc[t][l] = q; q += k[t]; used.emplace_back(t, l); } }
    MatrixXd A = MatrixXd::Zero(ng, q);
    for (int a = 0; a < ng; ++a) { const int i = r[a];
      for (int t = 0; t < T; ++t) { const int c0 = loc[t][cd[t][i]];
        for (int c = 0; c < k[t]; ++c) { double s = 0; for (int e = 0; e < k[t]; ++e) s += xt[t](i, e) * Tm[t](e, c); A(a, c0 + c) = sw[i] * s; } } }
    for (auto& u : used) loc[u.first][u.second] = -1;
    MatrixXd Xg(ng, p); VectorXd yg(ng);
    for (int a = 0; a < ng; ++a) { Xg.row(a) = sw[r[a]] * X.row(r[a]); yg[a] = sw[r[a]] * y[r[a]]; }
    if (q > 0) {
      Eigen::SelfAdjointEigenSolver<MatrixXd> es(A.transpose() * A);
      VectorXd ev = es.eigenvalues().cwiseMax(0.0), f(q);
      for (int j = 0; j < q; ++j) { const double m = ev[j]; f[j] = m > 1e-12 ? (1 / std::sqrt(1 + m) - 1) / m : -0.5 + 0.375 * m; logdet += std::log1p(m); }
      const MatrixXd& U = es.eigenvectors();
      MatrixXd AU = A * U;                                       // n_g x q
      Xg += AU * (f.asDiagonal() * (AU.transpose() * Xg));
      yg += AU * (f.asDiagonal() * (AU.transpose() * yg));
    }
    for (int a = 0; a < ng; ++a) { Xw.row(r[a]) = Xg.row(a); yw[r[a]] = yg[a]; }
  }
  return Rcpp::List::create(Rcpp::Named("X") = Xw, Rcpp::Named("y") = yw, Rcpp::Named("logdet") = logdet);
}

// connected components of observations linked through shared random-effect levels (union-find)
// [[Rcpp::export]]
Rcpp::IntegerVector pmm_blocks(Rcpp::List codes, Rcpp::IntegerVector nlev, int n) {
  const int T = codes.size();
  std::vector<int> par(n); for (int i = 0; i < n; ++i) par[i] = i;
  std::function<int(int)> find = [&](int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; };
  for (int t = 0; t < T; ++t) {
    Rcpp::IntegerVector c = codes[t]; std::vector<int> first(nlev[t], -1);
    for (int i = 0; i < n; ++i) { const int l = c[i]; if (first[l] < 0) first[l] = i; else { const int a = find(i), b = find(first[l]); if (a != b) par[a] = b; } }
  }
  Rcpp::IntegerVector out(n); std::vector<int> id(n, -1); int nb = 0;
  for (int i = 0; i < n; ++i) { const int rt = find(i); if (id[rt] < 0) id[rt] = nb++; out[i] = id[rt]; }
  out.attr("nblock") = nb;
  return out;
}

// ---------------------------------------------------------------------------------------------
// Coordinate descent for the fixed effects of a penalized (generalized, through PQL) linear mixed model at fixed
// covariance parameters, in Gram form: the objective (1/2n)(b'Hb - 2c'b) + lam sum_j pf_j p(b_j) with
// H = X'(W^-1 + Z G Z')^-1 X and c = X'(W^-1 + Z G Z')^-1 y, scaled by the residual variance (G = Lambda Lambda').
// By Woodbury, block by block (the connected components of observations and levels), H = X'WX - sum_g C_g' K_g C_g with
// C_g = Z_g'W X_g and K_g = Lambda_g (I + Lambda_g' Z_g'W Z_g Lambda_g)^-1 Lambda_g'. Nothing in a sweep depends on n:
// C_g and the Gram columns of X are computed once per set of weights (once for a linear mixed model), K_g once per
// covariance step (O(sum q_g^3)), a column of H only when its coefficient first moves (O(np) once per weights for
// X'WX, then O(sum q_g^2 + Q p)), and the gradient is updated along the moved columns (glmnet's covariance updates).
// Lasso and elastic net coordinates are soft-thresholded; MCP and SCAD coordinates are minimized exactly in one
// dimension (candidate points of each piece, valid without standardization, where a coordinate's curvature can fall
// below the penalty's concavity).
// ---------------------------------------------------------------------------------------------
struct PMM {
  int n, p, T, nb;
  MatrixXd X; std::vector<MatrixXd> xt; std::vector<Rcpp::IntegerVector> cd; std::vector<int> k;
  std::vector<std::vector<int>> rows;                 // observations of each block
  std::vector<std::vector<std::pair<int, int>>> lev;  // (term, level) of each local level block, in local order
  std::vector<std::vector<int>> lc;                   // T x n: local column start of observation i's level in term t
  std::vector<int> q;                                 // random effects per block
  VectorXd w, y;
  std::vector<MatrixXd> ZWZ; std::vector<VectorXd> ZWy;
  int Q = 0; std::vector<int> qoff; std::vector<size_t> loff;   // stacked rows of each block; offsets of its q x q arrays
  MatrixXd Cst; VectorXd zwyst, omega;                          // C = Z'WX and Z'Wy stacked; omega = K Z'Wy
  std::vector<double> Lst, Mcst; bool haveTheta = false;        // per block: the factor L and chol(I + L'SL)
  int Kz = 0; std::vector<int> zrow; std::vector<int> blk;      // per observation: stacked row of each Z entry (n x Kz), block
  std::vector<double> zv;                                       // per observation: the Z entries (n x Kz)
  VectorXd XWy, XWXd, c, Hd; double yWy = 0, cyy = 0;
  std::vector<VectorXd> XWXc, Hc; std::vector<char> hX, hH;
};

// [[Rcpp::export]]
SEXP pmm_new(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> scale, Rcpp::List codes, Rcpp::List Xt,
             Rcpp::IntegerVector nlev, Rcpp::IntegerVector block, int nblock) {
  PMM* m = new PMM(); m->n = X.rows(); m->p = X.cols(); m->T = codes.size(); m->nb = nblock;
  m->X = X * scale.cwiseInverse().asDiagonal();                // columns on the penalty's scale
  const int n = m->n, T = m->T;
  m->xt.resize(T); m->cd.resize(T); m->k.resize(T); m->lc.assign(T, std::vector<int>(n, 0));
  for (int t = 0; t < T; ++t) { m->cd[t] = Rcpp::as<Rcpp::IntegerVector>(codes[t]); m->xt[t] = Rcpp::as<MatrixXd>(Xt[t]); m->k[t] = m->xt[t].cols(); }
  m->rows.assign(nblock, {}); for (int i = 0; i < n; ++i) m->rows[block[i]].push_back(i);
  m->lev.assign(nblock, {}); m->q.assign(nblock, 0);
  std::vector<std::vector<int>> loc(T); for (int t = 0; t < T; ++t) loc[t].assign(nlev[t], -1);
  for (int g = 0; g < nblock; ++g) { int qq = 0;
    for (int t = 0; t < T; ++t) for (int i : m->rows[g]) { const int l = m->cd[t][i];
      if (loc[t][l] < 0) { loc[t][l] = qq; qq += m->k[t]; m->lev[g].emplace_back(t, l); } m->lc[t][i] = loc[t][l]; }
    for (auto& u : m->lev[g]) loc[u.first][u.second] = -1;
    m->q[g] = qq;
  }
  m->qoff.assign(nblock + 1, 0); m->loff.assign(nblock + 1, 0);
  for (int g = 0; g < nblock; ++g) { m->qoff[g + 1] = m->qoff[g] + m->q[g]; m->loff[g + 1] = m->loff[g] + (size_t)m->q[g] * m->q[g]; }
  m->Q = m->qoff[nblock]; m->Lst.assign(m->loff[nblock], 0.0); m->Mcst.assign(m->loff[nblock], 0.0);
  m->Kz = 0; for (int t = 0; t < T; ++t) m->Kz += m->k[t];
  m->blk.assign(block.begin(), block.end()); m->zrow.assign((size_t)n * m->Kz, 0);
  for (int i = 0; i < n; ++i) { int e = 0; const int o = m->qoff[block[i]];
    for (int t = 0; t < T; ++t) for (int c = 0; c < m->k[t]; ++c) m->zrow[(size_t)i * m->Kz + e++] = o + m->lc[t][i] + c; }
  m->zv.assign((size_t)n * m->Kz, 0.0);
  for (int i = 0; i < n; ++i) { int e = 0; for (int t = 0; t < T; ++t) for (int c = 0; c < m->k[t]; ++c) m->zv[(size_t)i * m->Kz + e++] = m->xt[t](i, c); }
  m->ZWZ.assign(nblock, MatrixXd()); for (int g = 0; g < nblock; ++g) m->ZWZ[g].resize(m->q[g], m->q[g]);
  m->Cst.resize(m->Q, m->p);
  Rcpp::XPtr<PMM> ptr(m, true); return ptr;
}

// working weights: Z'WZ and C = Z'WX per block, the diagonal of X'WX; Gram columns are recomputed lazily
// [[Rcpp::export]]
void pmm_set_weights(SEXP ptr, const Eigen::Map<Eigen::VectorXd> w) {
  Rcpp::XPtr<PMM> m(ptr); const int nb = m->nb, p = m->p, n = m->n, Kz = m->Kz; m->w = w;
  // one pass over the observations in chunks: each chunk of X transposed to rows (contiguous p-vectors), then
  // C += z w x' row by row (vectorized p-long updates of the stacked rows of C), the diagonal of X'WX, and Z'WZ
  for (int g = 0; g < nb; ++g) m->ZWZ[g].setZero();
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Cr = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>::Zero(m->Q, p);
  VectorXd xd = VectorXd::Zero(p);
  const int CH = 256; std::vector<double> buf((size_t)CH * p);
  for (int i0 = 0; i0 < n; i0 += CH) { const int nc = std::min(CH, n - i0);
    for (int j = 0; j < p; ++j) { const double* xj = m->X.col(j).data() + i0; for (int ii = 0; ii < nc; ++ii) buf[(size_t)ii * p + j] = xj[ii]; }
    for (int ii = 0; ii < nc; ++ii) { const int i = i0 + ii; const double wi = w[i]; if (wi == 0) continue;
      Eigen::Map<const VectorXd> xi(buf.data() + (size_t)ii * p, p);
      xd.array() += wi * xi.array().square();
      const double* z = m->zv.data() + (size_t)i * Kz; const int* r = m->zrow.data() + (size_t)i * Kz;
      const int g = m->blk[i], o = m->qoff[g]; MatrixXd& S = m->ZWZ[g];
      for (int a = 0; a < Kz; ++a) { const double wa = wi * z[a];
        Cr.row(r[a]) += wa * xi.transpose();
        for (int b2 = 0; b2 < Kz; ++b2) S(r[a] - o, r[b2] - o) += wa * z[b2]; } } }
  m->Cst = Cr; m->XWXd = xd;
  m->XWXc.assign(p, VectorXd()); m->hX.assign(p, 0); m->Hc.assign(p, VectorXd()); m->hH.assign(p, 0); m->haveTheta = false;
}

// [[Rcpp::export]]
void pmm_set_y(SEXP ptr, const Eigen::Map<Eigen::VectorXd> y) {
  Rcpp::XPtr<PMM> m(ptr); m->y = y; VectorXd wy = m->w.cwiseProduct(y); const int Kz = m->Kz;
  m->XWy.noalias() = m->X.transpose() * wy; m->yWy = y.dot(wy);
  m->zwyst.setZero(m->Q);
  for (int i = 0; i < m->n; ++i) { const int* r = m->zrow.data() + (size_t)i * Kz; int e = 0;
    for (int t = 0; t < m->T; ++t) for (int c = 0; c < m->k[t]; ++c) m->zwyst[r[e++]] += m->xt[t](i, c) * wy[i]; }
  m->ZWy.assign(m->nb, VectorXd()); for (int g = 0; g < m->nb; ++g) m->ZWy[g] = m->zwyst.segment(m->qoff[g], m->q[g]);
  m->haveTheta = false;
}

static inline void fwd(const double* Mc, int q, double* x);
static inline void bwd(const double* Mc, int q, double* x);
// K x block by block for a stacked vector (K_g = L M^-1 L', from the stored factors)
static void kmul(const PMM* m, const double* x, double* out) {
  std::vector<double> t;
  for (int g = 0; g < m->nb; ++g) { const int q = m->q[g]; if (!q) continue; const size_t o = m->qoff[g];
    const double* L = m->Lst.data() + m->loff[g]; const double* Mc = m->Mcst.data() + m->loff[g]; t.assign(q, 0.0);
    for (int i = 0; i < q; ++i) { double v = 0; for (int r = i; r < q; ++r) v += L[i * q + r] * x[o + r]; t[i] = v; }
    fwd(Mc, q, t.data()); bwd(Mc, q, t.data());
    for (int i = 0; i < q; ++i) { double v = 0; for (int r = 0; r <= i; ++r) v += L[r * q + i] * t[r]; out[o + i] = v; } }
}
// Gram columns X'Wx_j for a set of columns not yet cached, in one matrix product
static void ensure_xwx(PMM* m, const std::vector<int>& J) {
  std::vector<int> need; for (int j : J) if (!m->hX[j]) need.push_back(j);
  if (need.empty()) return;
  MatrixXd WX(m->n, need.size()); for (size_t a = 0; a < need.size(); ++a) WX.col(a) = m->w.cwiseProduct(m->X.col(need[a]));
  MatrixXd G = m->X.transpose() * WX;
  for (size_t a = 0; a < need.size(); ++a) { m->XWXc[need[a]] = G.col(a); m->hX[need[a]] = 1; }
}
// column j of H = X'WX - C'KC (and its diagonal entry), computed when first needed at these factors
static const VectorXd& pmm_hcol(PMM* m, int j) {
  if (m->hH[j]) return m->Hc[j];
  if (!m->hX[j]) { m->XWXc[j] = m->X.transpose() * m->w.cwiseProduct(m->X.col(j)); m->hX[j] = 1; }
  VectorXd kc(m->Q); kmul(m, m->Cst.col(j).data(), kc.data());
  VectorXd h = m->XWXc[j]; h.noalias() -= m->Cst.transpose() * kc;
  m->Hd[j] = h[j]; m->Hc[j] = std::move(h); m->hH[j] = 1; return m->Hc[j];
}

// exact minimizer of (v/2) b^2 - z b + pen(b) in one coordinate (l1 = lam * alpha * pf, l2 = lam * (1 - alpha) * pf)
static inline double soft(double z, double l) { return z > l ? z - l : (z < -l ? z + l : 0.0); }
static inline double pen1(int pen, double b, double l1, double ga) {
  const double a = std::fabs(b);
  if (pen == 1) return a <= ga * l1 ? l1 * a - a * a / (2 * ga) : ga * l1 * l1 / 2;
  if (pen == 2) return a <= l1 ? l1 * a : (a <= ga * l1 ? (2 * ga * l1 * a - a * a - l1 * l1) / (2 * (ga - 1)) : l1 * l1 * (ga + 1) / 2);
  return l1 * a;
}
static double coord(int pen, double z, double v, double l1, double l2, double ga, double sc) {
  // minimizes (v/2) b^2 - z b + sc * pen(b), pen with lasso part l1 and ridge part l2 (sc: the residual variance)
  const double vv = v + sc * l2;
  if (pen == 0 || l1 <= 0) return soft(z, sc * l1) / vv;
  const double sg = z >= 0 ? 1.0 : -1.0, az = std::fabs(z);
  auto f = [&](double a) { return 0.5 * vv * a * a - az * a + sc * pen1(pen, a, l1, ga); };
  double best = 0, fb = 0;
  auto tryp = [&](double a, double lo, double hi) { if (a >= lo && a <= hi) { const double fa = f(a); if (fa < fb) { fb = fa; best = a; } } };
  if (pen == 1) {
    if (vv - sc / ga > 0) tryp((az - sc * l1) / (vv - sc / ga), 0, ga * l1);
    tryp(ga * l1, 0, ga * l1); tryp(az / vv, ga * l1, INFINITY);
  } else {
    tryp((az - sc * l1) / vv, 0, l1); tryp(l1, 0, l1);
    if (vv - sc / (ga - 1) > 0) tryp((az - sc * ga * l1 / (ga - 1)) / (vv - sc / (ga - 1)), l1, ga * l1);
    tryp(ga * l1, l1, ga * l1); tryp(az / vv, ga * l1, INFINITY);
  }
  return sg * best;
}

// [[Rcpp::export]]
Rcpp::List pmm_cd(SEXP ptr, double lam, const Eigen::Map<Eigen::VectorXd> pf, double alpha, double gamma, int pen,
                  Eigen::VectorXd beta, double sc, double thresh, int maxit) {
  Rcpp::XPtr<PMM> m(ptr); PMM* M = m.get(); const int p = M->p; const double n = M->n;
  if (!M->haveTheta) Rcpp::stop("pmm_cd: covariance factors not set");
  VectorXd g = M->c;                                  // c - H beta (unscaled)
  { std::vector<int> J; for (int j = 0; j < p; ++j) if (beta[j] != 0) J.push_back(j); ensure_xwx(M, J); }
  for (int j = 0; j < p; ++j) if (beta[j] != 0) g.noalias() -= pmm_hcol(M, j) * beta[j];
  const double tol = thresh * std::max(M->cyy / n, 1e-300);
  std::vector<char> act(p, 0); for (int j = 0; j < p; ++j) act[j] = beta[j] != 0;
  int it = 0; double maxd = 0;
  auto upd = [&](int j) {
    const double lj = lam * pf[j];
    // a coordinate at zero stays there when its gradient is inside the penalty's subdifferential (no column needed)
    if (beta[j] == 0 && lj > 0 && std::fabs(g[j] / n) <= sc * lj * alpha) return;
    const VectorXd& h = pmm_hcol(M, j); const double v = M->Hd[j] / n;
    const double z = g[j] / n + v * beta[j];
    const double bn = coord(pen, z, v, lj * alpha, lj * (1 - alpha), gamma, sc);
    if (bn != beta[j]) { const double d = bn - beta[j]; g.noalias() -= h * d; beta[j] = bn; act[j] = 1; maxd = std::max(maxd, v * d * d); }
  };
  bool conv = false;
  while (it < maxit) {
    maxd = 0; ++it; for (int j = 0; j < p; ++j) upd(j);
    if (maxd < tol) { conv = true; break; }
    std::vector<int> A; for (int j = 0; j < p; ++j) if (act[j]) A.push_back(j);
    while (it < maxit) { maxd = 0; ++it; for (int j : A) upd(j); if (maxd < tol) break; }
  }
  return Rcpp::List::create(Rcpp::Named("beta") = beta, Rcpp::Named("grad") = VectorXd(g / n), Rcpp::Named("iterations") = it,
                            Rcpp::Named("converged") = conv);
}


// ---------------------------------------------------------------------------------------------
// The covariance step on a fixed pattern of the fixed effects. With the active set A, the signs, and (MCP, SCAD) the
// piece of the penalty each active coefficient sits on held fixed, the penalty is quadratic, P(b) = e'b + b'Dg b/2,
// so the fixed effects and the residual variance solve (H_AA + n s Dg) b = c_A - n s e and s = Q(b) / n (Newton on
// the scalar s; s is held at 1 for the working model of PQL). Their profile in the covariance parameters,
//   F(theta) = (n/2) log s + (1/2) log|I + Lambda'Z'WZ Lambda| + Q / (2 s) + n P(b),
// has gradient (envelope theorem: b and s are stationary) dF/dLambda_g = S Lambda M^-1 - (u - S K u) a' / s per block,
// with S = Z_g'WZ_g, M = I + Lambda'S Lambda, u = Z_g'W(y - X b), a = M^-1 Lambda'u; summed over the levels of each term
// into its factor. Nothing here depends on n: O(sum q_g^3 + sum q_g^2 |A| + |A|^3) per evaluation.
// ---------------------------------------------------------------------------------------------
static std::vector<MatrixXd> theta_T(const PMM* m, const double* th) {
  std::vector<MatrixXd> Tm(m->T); int c = 0;
  for (int t = 0; t < m->T; ++t) { const int k = m->k[t]; Tm[t] = MatrixXd::Zero(k, k); for (int j = 0; j < k; ++j) for (int i = j; i < k; ++i) Tm[t](i, j) = th[c++]; }
  return Tm;
}

// Small dense kernels for one block (q random effects; raw loops: blocks are usually a handful of effects, where
// library calls cost more in setup than in arithmetic). Column-major q x q arrays.
struct BlockWork {
  std::vector<double> L, SL, Mc, V, wy, u, av, Su, G, tmp;
  void size(int q, int a) { const size_t qq = (size_t)q * q; if (L.size() < qq) { L.resize(qq); SL.resize(qq); Mc.resize(qq); G.resize(qq); tmp.resize(qq); }
    if (V.size() < (size_t)q * std::max(a, 1)) V.resize((size_t)q * std::max(a, 1)); if (wy.size() < (size_t)q) { wy.resize(q); u.resize(q); av.resize(q); Su.resize(q); } }
};
// L (block-diagonal factor), SL = S L, Mc = chol(I + L'S L) (lower); returns log|I + L'SL|, or NaN if not positive definite
static double block_factor(const PMM* m, int g, const std::vector<MatrixXd>& Tm, BlockWork& W) {
  const int q = m->q[g]; double* L = W.L.data(); double* SL = W.SL.data(); double* Mc = W.Mc.data();
  std::fill(L, L + (size_t)q * q, 0.0); int s = 0;
  for (auto& lv : m->lev[g]) { const int kt = m->k[lv.first]; const MatrixXd& T = Tm[lv.first];
    for (int j = 0; j < kt; ++j) for (int i = j; i < kt; ++i) L[(s + j) * q + s + i] = T(i, j); s += kt; }
  const double* S = m->ZWZ[g].data();
  for (int j = 0; j < q; ++j) for (int i = 0; i < q; ++i) { double v = 0; for (int r = j; r < q; ++r) v += S[r * q + i] * L[j * q + r]; SL[j * q + i] = v; }
  for (int j = 0; j < q; ++j) for (int i = j; i < q; ++i) { double v = i == j ? 1.0 : 0.0; for (int r = i; r < q; ++r) v += L[i * q + r] * SL[j * q + r]; Mc[j * q + i] = v; }
  double ld = 0;
  for (int j = 0; j < q; ++j) {                                          // in-place Cholesky, lower triangle
    double d = Mc[j * q + j]; for (int r = 0; r < j; ++r) d -= Mc[r * q + j] * Mc[r * q + j];
    if (!(d > 0)) return NAN; d = std::sqrt(d); Mc[j * q + j] = d; ld += 2 * std::log(d);
    for (int i = j + 1; i < q; ++i) { double v = Mc[j * q + i]; for (int r = 0; r < j; ++r) v -= Mc[r * q + i] * Mc[r * q + j]; Mc[j * q + i] = v / d; }
  }
  return ld;
}
static inline void fwd(const double* Mc, int q, double* x) { for (int i = 0; i < q; ++i) { double v = x[i]; for (int r = 0; r < i; ++r) v -= Mc[r * q + i] * x[r]; x[i] = v / Mc[i * q + i]; } }
static inline void bwd(const double* Mc, int q, double* x) { for (int i = q - 1; i >= 0; --i) { double v = x[i]; for (int r = i + 1; r < q; ++r) v -= Mc[i * q + r] * x[r]; x[i] = v / Mc[i * q + i]; } }

// [[Rcpp::export]]
Rcpp::List pmm_profile(SEXP ptr, Rcpp::NumericVector theta, Rcpp::IntegerVector A, Eigen::VectorXd Dg, Eigen::VectorXd e,
                       double sfix, double s0, bool grad) {
  Rcpp::XPtr<PMM> m(ptr); PMM* M = m.get(); const int nb = M->nb, a = A.size(); const double n = M->n;
  std::vector<MatrixXd> Tm = theta_T(M, theta.begin());
  MatrixXd H(a, a); VectorXd c(a); double cyy = M->yWy, logdet = 0;
  ensure_xwx(M, std::vector<int>(A.begin(), A.end()));
  for (int j = 0; j < a; ++j) { const int jj = A[j];
    for (int i = 0; i < a; ++i) H(i, j) = M->XWXc[jj][A[i]]; c[j] = M->XWy[jj]; }
  // the active columns of C gathered block by block (each block's q x a slice contiguous)
  std::vector<double> CAb((size_t)M->Q * std::max(a, 1));
  for (int j = 0; j < a; ++j) { const double* cj = M->Cst.data() + (size_t)A[j] * M->Q;
    for (int g = 0; g < nb; ++g) { const int q = M->q[g]; std::copy(cj + M->qoff[g], cj + M->qoff[g] + q, CAb.begin() + (size_t)M->qoff[g] * a + (size_t)j * q); } }
  BlockWork W;
  // pass 1: H -= V'V, c -= V'wy, cyy -= wy'wy with V = Mc^-1 L'C_A, wy = Mc^-1 L'Z'Wy
  for (int g = 0; g < nb; ++g) { const int q = M->q[g]; if (!q) continue;
    W.size(q, a);
    const double ld = block_factor(M, g, Tm, W); if (std::isnan(ld)) Rcpp::stop("pmm_profile: factorization failed");
    logdet += ld; const double* L = W.L.data(); const double* Mc = W.Mc.data(); const double* Cg = CAb.data() + (size_t)M->qoff[g] * a; const size_t ldc = q;
    double* V = W.V.data(); double* wy = W.wy.data(); const double* zy = M->ZWy[g].data();
    for (int j = 0; j < a; ++j) { const double* cj = Cg + (size_t)j * ldc; double* vj = V + (size_t)j * q;
      for (int i = 0; i < q; ++i) { double v = 0; for (int r = i; r < q; ++r) v += L[i * q + r] * cj[r]; vj[i] = v; } fwd(Mc, q, vj); }
    for (int i = 0; i < q; ++i) { double v = 0; for (int r = i; r < q; ++r) v += L[i * q + r] * zy[r]; wy[i] = v; } fwd(Mc, q, wy);
    for (int j = 0; j < a; ++j) { const double* vj = V + (size_t)j * q; double cw = 0; for (int r = 0; r < q; ++r) cw += vj[r] * wy[r]; c[j] -= cw;
      for (int i = 0; i <= j; ++i) { const double* vi = V + (size_t)i * q; double h = 0; for (int r = 0; r < q; ++r) h += vi[r] * vj[r]; H(i, j) -= h; } }
    double yy = 0; for (int r = 0; r < q; ++r) yy += wy[r] * wy[r]; cyy -= yy;
  }
  for (int j = 0; j < a; ++j) for (int i = j + 1; i < a; ++i) H(i, j) = H(j, i);
  // fixed effects and residual variance on the pattern
  VectorXd b(a); double s = sfix > 0 ? sfix : std::max(s0, 1e-300), Q = cyy;
  Eigen::LDLT<MatrixXd> fac;
  auto solve_b = [&](double ss) { MatrixXd Hs = H; Hs.diagonal() += n * ss * Dg; fac.compute(Hs); b = fac.solve(c - n * ss * e); };
  auto Qof = [&]() { return a ? cyy - 2 * c.dot(b) + b.dot(H * b) : cyy; };
  if (sfix > 0) { if (a) solve_b(s); Q = Qof(); }
  else {
    for (int it = 0; it < 100; ++it) {
      if (a) solve_b(s); Q = Qof();
      const double h = s - Q / n;
      double dQ = 0; if (a) { VectorXd v = Dg.cwiseProduct(b) + e; dQ = 2 * n * n * s * v.dot(fac.solve(v)); }
      const double hp = 1 - dQ / n; double sn = hp > 1e-8 ? s - h / hp : Q / n;
      if (!(sn > 0)) sn = Q / n > 0 ? Q / n : s / 2;
      const bool done = std::fabs(sn - s) <= 1e-15 * s; s = sn; if (done) break;
    }
    if (a) solve_b(s); Q = Qof();
  }
  const double pen = a ? e.dot(b) + 0.5 * b.dot(Dg.cwiseProduct(b)) : 0.0;
  const double F = 0.5 * n * std::log(s) + 0.5 * logdet + Q / (2 * s) + n * pen;
  // pass 2 (gradient): dF/dL = S L M^-1 - (u - S L a) a' / s, u = Z'W(y - X b), a = M^-1 L'u
  Rcpp::NumericVector gth(theta.size());
  if (grad) {
    std::vector<int> toff(M->T + 1, 0); for (int t = 0; t < M->T; ++t) toff[t + 1] = toff[t] + M->k[t] * (M->k[t] + 1) / 2;
    for (int g = 0; g < nb; ++g) { const int q = M->q[g]; if (!q) continue;
      W.size(q, a); block_factor(M, g, Tm, W);
      const double* L = W.L.data(); const double* SL = W.SL.data(); const double* Mc = W.Mc.data(); const double* Cg = CAb.data() + (size_t)M->qoff[g] * a; const size_t ldc = q;
      double* u = W.u.data(); double* av = W.av.data(); double* Su = W.Su.data(); double* G = W.G.data(); double* tmp = W.tmp.data();
      const double* zy = M->ZWy[g].data();
      for (int i = 0; i < q; ++i) { double v = zy[i]; for (int j = 0; j < a; ++j) v -= Cg[(size_t)j * ldc + i] * b[j]; u[i] = v; }
      for (int i = 0; i < q; ++i) { double v = 0; for (int r = i; r < q; ++r) v += L[i * q + r] * u[r]; av[i] = v; }
      fwd(Mc, q, av); bwd(Mc, q, av);                                    // a = M^-1 L'u
      for (int i = 0; i < q; ++i) { double v = 0; for (int r = 0; r < q; ++r) v += SL[r * q + i] * av[r]; Su[i] = u[i] - v; }
      // tmp = (S L M^-1)' = M^-1 (S L)' column by column
      for (int i = 0; i < q; ++i) { double* ti = tmp + (size_t)i * q; for (int r = 0; r < q; ++r) ti[r] = SL[r * q + i]; fwd(Mc, q, ti); bwd(Mc, q, ti); }
      for (int j = 0; j < q; ++j) for (int i = 0; i < q; ++i) G[j * q + i] = tmp[i * q + j] - Su[i] * av[j] / s;
      int sb = 0;
      for (auto& lv : M->lev[g]) { const int t = lv.first, kt = M->k[t]; int cc = toff[t];
        for (int j = 0; j < kt; ++j) for (int i = j; i < kt; ++i) gth[cc++] += G[(sb + j) * q + sb + i];
        sb += kt; }
    }
  }
  return Rcpp::List::create(Rcpp::Named("F") = F, Rcpp::Named("grad") = gth, Rcpp::Named("beta") = b, Rcpp::Named("s") = s,
                            Rcpp::Named("logdet") = logdet, Rcpp::Named("Q") = Q, Rcpp::Named("pen") = pen);
}

// covariance factors (one k_t x k_t lower-triangular factor per term): per block the factor L and
// Mc = chol(I + L'SL); omega = K Z'Wy, c = X'Wy - C'omega (one product over the stacked C) and y'V^-1 y; columns of H
// and their diagonal entries lazily (pmm_hcol). O(sum q_g^3 + Q p) per call.
// [[Rcpp::export]]
void pmm_set_theta(SEXP ptr, Rcpp::List Tl) {
  Rcpp::XPtr<PMM> m(ptr); PMM* M = m.get(); const int nb = M->nb, p = M->p;
  std::vector<MatrixXd> Tm(M->T); for (int t = 0; t < M->T; ++t) Tm[t] = Rcpp::as<MatrixXd>(Tl[t]);
  BlockWork W;
  for (int g = 0; g < nb; ++g) { const int q = M->q[g]; if (!q) continue;
    W.size(q, 1);
    if (std::isnan(block_factor(M, g, Tm, W))) Rcpp::stop("pmm_set_theta: factorization failed");
    std::copy(W.L.begin(), W.L.begin() + (size_t)q * q, M->Lst.begin() + M->loff[g]);
    std::copy(W.Mc.begin(), W.Mc.begin() + (size_t)q * q, M->Mcst.begin() + M->loff[g]); }
  M->omega.resize(M->Q); kmul(M, M->zwyst.data(), M->omega.data());
  M->c = M->XWy; M->c.noalias() -= M->Cst.transpose() * M->omega;
  M->cyy = M->yWy - M->zwyst.dot(M->omega);
  M->Hd.setConstant(p, NAN); M->Hc.assign(p, VectorXd()); M->hH.assign(p, 0); M->haveTheta = true;
}

// random effects (BLUP, b_g = K_g Z_g'W (y - X b)) at the factors last set, by term and level (level-major), and Z b
// [[Rcpp::export]]
Rcpp::List pmm_blup(SEXP ptr, Rcpp::IntegerVector nlev, const Eigen::Map<Eigen::VectorXd> beta, bool zb) {
  Rcpp::XPtr<PMM> m(ptr); const int T = m->T;
  std::vector<int> off(T + 1, 0); for (int t = 0; t < T; ++t) off[t + 1] = off[t] + nlev[t] * m->k[t];
  VectorXd bb = VectorXd::Zero(off[T]), Zb = VectorXd::Zero(m->n);
  if (!m->haveTheta) Rcpp::stop("pmm_blup: covariance factors not set");
  VectorXd u = m->zwyst; for (int j = 0; j < m->p; ++j) if (beta[j] != 0) u.noalias() -= beta[j] * m->Cst.col(j);
  VectorXd bst(m->Q); kmul(m.get(), u.data(), bst.data());
  for (int g = 0; g < m->nb; ++g) { const int q = m->q[g]; if (!q) continue; const double* bg = bst.data() + m->qoff[g];
    int s = 0;
    for (auto& lv : m->lev[g]) { const int tt = lv.first, kt = m->k[tt]; for (int c = 0; c < kt; ++c) bb[off[tt] + lv.second * kt + c] = bg[s + c]; s += kt; }
    if (zb) for (int i : m->rows[g]) { double z = 0; for (int tt = 0; tt < T; ++tt) for (int c = 0; c < m->k[tt]; ++c) z += m->xt[tt](i, c) * bg[m->lc[tt][i] + c]; Zb[i] = z; }
  }
  return Rcpp::List::create(Rcpp::Named("b") = bb, Rcpp::Named("Zb") = Zb);
}

// X b over the nonzero coefficients only
// [[Rcpp::export]]
Eigen::VectorXd pmm_xb(SEXP ptr, const Eigen::Map<Eigen::VectorXd> beta) {
  Rcpp::XPtr<PMM> m(ptr); VectorXd out = VectorXd::Zero(m->n);
  for (int j = 0; j < m->p; ++j) if (beta[j] != 0) out.noalias() += beta[j] * m->X.col(j);
  return out;
}

// Laplace terms at the mode for the factors last set: log|I + L'Z'WZ L| and the squared length of the spherical mode
// u = M^-1 L'Z'W(y - X b) (b = L u is the BLUP). The weights and working response must be those at the mode.
// [[Rcpp::export]]
Rcpp::List pmm_laplace(SEXP ptr, const Eigen::Map<Eigen::VectorXd> beta) {
  Rcpp::XPtr<PMM> m(ptr); if (!m->haveTheta) Rcpp::stop("pmm_laplace: covariance factors not set");
  VectorXd u = m->zwyst; for (int j = 0; j < m->p; ++j) if (beta[j] != 0) u.noalias() -= beta[j] * m->Cst.col(j);
  double ld = 0, uu = 0; std::vector<double> t;
  for (int g = 0; g < m->nb; ++g) { const int q = m->q[g]; if (!q) continue; const size_t o = m->qoff[g];
    const double* L = m->Lst.data() + m->loff[g]; const double* Mc = m->Mcst.data() + m->loff[g]; t.assign(q, 0.0);
    for (int i = 0; i < q; ++i) { ld += 2 * std::log(Mc[i * q + i]); double v = 0; for (int r = i; r < q; ++r) v += L[i * q + r] * u[o + r]; t[i] = v; }
    fwd(Mc, q, t.data()); bwd(Mc, q, t.data());
    for (int i = 0; i < q; ++i) uu += t[i] * t[i]; }
  return Rcpp::List::create(Rcpp::Named("logdet") = ld, Rcpp::Named("uu") = uu);
}

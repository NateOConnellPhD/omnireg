// Categorical responses with softmax category probabilities: K categories, category 1 the baseline,
// linear predictors eta_ik = A_(ik) coef + Z_(ik) b for k = 2..K (rows ik = i (K-1) + k - 2). Baseline-category
// logits (multinomial) and adjacent-category logits (parallel or not) are designs A, Z built in R.
// Random effects b = Lambda u are integrated out by the Laplace approximation (mode found by Newton).
#include <RcppEigen.h>
#include <cmath>
#include <vector>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;
typedef Eigen::SparseMatrix<double> SpMat;
typedef Eigen::SparseMatrix<double, Eigen::RowMajor> RSp;
#include "omni_sp.h"

struct MnlData {
  int n = 0, K = 0, P = 0, q = 0;
  RSp A;                         // n (K-1) x P, sparse by rows: each row holds one category's block (and, for factor
                                 // designs, few nonzeros), so products cost the nonzeros, not P per row
  std::vector<int> zp, zi;       // CSR over the n (K-1) rows
  std::vector<double> zx;
  Mat Y;                         // n x K counts
  Vec off;                       // n (K-1) offsets
  Vec w;                         // n prior weights
};

static inline double rowdot(const RSp& A, int r, const Vec& c) {
  double s = 0; for (RSp::InnerIterator it(A, r); it; ++it) s += it.value() * c[it.col()]; return s;
}

static double mnl_eval(const MnlData& d, const Vec& coef, const Vec& b, bool derivs, Vec& g, Mat& H) {
  const int K1 = d.K - 1, m = d.P + d.q;
  double ll = 0;
  if (derivs) { g = Vec::Zero(m); H = Mat::Zero(m, m); }
  Vec eta(K1), pr(K1);
  for (int i = 0; i < d.n; ++i) {
    double mx = 0;
    for (int k = 0; k < K1; ++k) {
      const int r = i * K1 + k;
      double e = d.off[r] + rowdot(d.A, r, coef);
      for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) e += d.zx[j] * b[d.zi[j]];
      eta[k] = e; mx = std::max(mx, e);
    }
    double den = std::exp(-mx); for (int k = 0; k < K1; ++k) den += std::exp(eta[k] - mx);
    const double lden = mx + std::log(den);
    double mi = 0; for (int k = 0; k < d.K; ++k) mi += d.Y(i, k);
    double li = -mi * lden;
    for (int k = 0; k < K1; ++k) { li += d.Y(i, k + 1) * eta[k]; pr[k] = std::exp(eta[k] - lden); }
    ll += d.w[i] * li;
    if (!derivs) continue;
    // score in eta and information W = m (diag(p) - p p')
    Vec se(K1); for (int k = 0; k < K1; ++k) se[k] = d.w[i] * (d.Y(i, k + 1) - mi * pr[k]);
    Mat W = (-d.w[i] * mi) * pr * pr.transpose(); for (int k = 0; k < K1; ++k) W(k, k) += d.w[i] * mi * pr[k];
    // fixed-effect score and information from the nonzeros of the rows: H_AA += sum_kl W_kl a_k a_l' (lower triangle)
    for (int k = 0; k < K1; ++k) {
      const int rk = i * K1 + k;
      for (RSp::InnerIterator ia(d.A, rk); ia; ++ia) {
        const int ca = ia.col(); const double va = ia.value();
        g[ca] += va * se[k];
        for (int l = 0; l < K1; ++l) {
          const double wkl = W(k, l) * va;
          if (wkl == 0) continue;
          for (RSp::InnerIterator ib(d.A, i * K1 + l); ib; ++ib) if (ib.col() <= ca) H(ca, ib.col()) += wkl * ib.value();
        }
      }
    }
    for (int k = 0; k < K1; ++k) {
      const int r = i * K1 + k;
      for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) {
        const int a = d.P + d.zi[j]; const double va = d.zx[j];
        g[a] += va * se[k];
        // cross with the fixed-effect part: sum_l W_lk a_l
        for (int l = 0; l < K1; ++l) { const double wlk = W(l, k) * va; if (wlk == 0) continue;
          for (RSp::InnerIterator ib(d.A, i * K1 + l); ib; ++ib) H(a, ib.col()) += wlk * ib.value(); }
        for (int l = 0; l < K1; ++l) {
          const int r2 = i * K1 + l; const double wkl = W(k, l);
          if (wkl == 0) continue;
          for (int j2 = d.zp[r2]; j2 < d.zp[r2 + 1]; ++j2) { const int bb = d.P + d.zi[j2]; if (bb <= a) H(a, bb) += va * d.zx[j2] * wkl; }
        }
      }
    }
  }
  if (derivs) {
    // fill the upper triangle: every entry was written on or below the diagonal
    for (int a = 0; a < m; ++a) for (int c = 0; c < a; ++c) H(c, a) = H(a, c);
  }
  return ll;
}

// [[Rcpp::export]]
SEXP mnl_new(SEXP A, List zrows, int q, NumericMatrix Y, NumericVector offset, NumericVector weights) {
  MnlData* d = new MnlData();
  d->K = Y.ncol(); d->n = Y.nrow(); d->q = q;
  if (Rf_isNewList(A)) {                 // compressed rows: list(p, i, x, nrow, ncol), 0-based column indices
    List a(A); IntegerVector ap = a["p"], ai = a["i"]; NumericVector ax = a["x"];
    const int nr = as<int>(a["nrow"]), nc = as<int>(a["ncol"]);
    std::vector<Eigen::Triplet<double>> tr; tr.reserve(ax.size());
    for (int r = 0; r < nr; ++r) for (int e = ap[r]; e < ap[r + 1]; ++e) tr.emplace_back(r, ai[e], ax[e]);
    d->A.resize(nr, nc); d->A.setFromTriplets(tr.begin(), tr.end()); d->P = nc;
  } else {
    NumericMatrix Ad(A); d->P = Ad.ncol();
    d->A = Eigen::Map<Mat>(Ad.begin(), Ad.nrow(), Ad.ncol()).sparseView();
  }
  d->A.makeCompressed();
  d->Y = Eigen::Map<Mat>(Y.begin(), Y.nrow(), Y.ncol());
  d->off = Eigen::Map<Vec>(offset.begin(), offset.size());
  d->w = Eigen::Map<Vec>(weights.begin(), weights.size());
  IntegerVector rp = zrows["p"], ri = zrows["i"]; NumericVector rx = zrows["x"];
  d->zp.assign(rp.begin(), rp.end()); d->zi.assign(ri.begin(), ri.end()); d->zx.assign(rx.begin(), rx.end());
  XPtr<MnlData> ptr(d, true);
  return ptr;
}

// [[Rcpp::export]]
List mnl_eval_r(SEXP ptr, NumericVector coef, NumericVector b, bool derivs = true) {
  XPtr<MnlData> d(ptr);
  Vec c = as<Vec>(coef), bb = d->q ? as<Vec>(b) : Vec::Zero(0), g; Mat H;
  double ll = mnl_eval(*d, c, bb, derivs, g, H);
  if (!derivs) return List::create(_["loglik"] = ll);
  return List::create(_["loglik"] = ll, _["gradient"] = g, _["info"] = H);
}

// [[Rcpp::export]]
List mnl_mode(SEXP ptr, NumericVector coef0, NumericVector u0, List LamL, int maxit = 60, double tol = 1e-10,
              bool fixcoef = false) {
  XPtr<MnlData> dp(ptr); const MnlData& d = *dp;
  const int P = d.P, q = d.q, m = P + q;
  Vec cf = as<Vec>(coef0), u = q ? as<Vec>(u0) : Vec::Zero(0);
  SpMat L = sp_from_list(LamL);
  auto evalAt = [&](const Vec& c, const Vec& uu, bool derivs, double& llo, Vec& G, Mat& I) -> double {
    Vec bb = q ? Vec(L * uu) : Vec::Zero(0), g; Mat H;
    llo = mnl_eval(d, c, bb, derivs, g, H);
    double ppl = llo - 0.5 * uu.squaredNorm();
    if (derivs) {
      G.resize(m); I.resize(m, m);
      G.head(P) = g.head(P);
      if (q) {
        G.tail(q) = L.transpose() * g.tail(q) - uu;
        I.topLeftCorner(P, P) = H.topLeftCorner(P, P);
        Mat HbL = H.bottomRightCorner(q, q) * L;
        I.bottomRightCorner(q, q) = L.transpose() * HbL;
        I.bottomRightCorner(q, q).diagonal().array() += 1.0;
        Mat Hxb = H.bottomLeftCorner(q, P);
        I.bottomLeftCorner(q, P) = L.transpose() * Hxb;
        I.topRightCorner(P, q) = I.bottomLeftCorner(q, P).transpose();
      } else I = H;
      if (fixcoef) { G.head(P).setZero(); I.topRows(P).setZero(); I.leftCols(P).setZero(); for (int j = 0; j < P; ++j) I(j, j) = 1; }
    }
    return ppl;
  };
  double ll; Vec G; Mat I;
  double ppl = evalAt(cf, u, true, ll, G, I);
  int it; bool conv = false;
  for (it = 1; it <= maxit; ++it) {
    Eigen::LLT<Mat> llt(I);
    Vec step;
    if (llt.info() == Eigen::Success) step = llt.solve(G);
    else { Mat I2 = I; I2.diagonal().array() += 1e-8 * (1 + I.diagonal().array().abs()); step = I2.ldlt().solve(G); }
    double a = 1.0, pn = -INFINITY, lln; Vec cn, un, G2; Mat I2;
    for (int h = 0; h < 30; ++h) {
      cn = cf + a * step.head(P); un = u + a * step.tail(q);
      pn = evalAt(cn, un, false, lln, G2, I2);
      if (std::isfinite(pn) && pn >= ppl - 1e-12 * (1 + std::fabs(ppl))) break;
      a *= 0.5;
    }
    if (!std::isfinite(pn)) break;
    const double dec = pn - ppl;
    cf = cn; u = un;
    ppl = evalAt(cf, u, true, ll, G, I);
    if (std::fabs(dec) < tol * (1 + std::fabs(ppl)) && step.cwiseAbs().maxCoeff() * a < 1e-7) { conv = true; break; }
  }
  double ldu = 0;
  if (q) {
    Eigen::LLT<Mat> lu(I.bottomRightCorner(q, q));
    if (lu.info() != Eigen::Success) ldu = NAN;
    else { const Mat& Lm = lu.matrixLLT(); for (int j = 0; j < q; ++j) ldu += 2 * std::log(Lm(j, j)); }
  }
  return List::create(_["coef"] = cf, _["u"] = u, _["b"] = q ? Vec(L * u) : Vec::Zero(0), _["loglik"] = ll, _["ppl"] = ppl,
                      _["logdet"] = ldu, _["info"] = I, _["iterations"] = it, _["converged"] = conv);
}

// fitted category probabilities (n x K)
// [[Rcpp::export]]
NumericMatrix mnl_probs(SEXP ptr, NumericVector coef, NumericVector b) {
  XPtr<MnlData> dp(ptr); const MnlData& d = *dp;
  const int K1 = d.K - 1;
  Vec c = as<Vec>(coef), bb = d.q ? as<Vec>(b) : Vec::Zero(0);
  NumericMatrix out(d.n, d.K);
  for (int i = 0; i < d.n; ++i) {
    std::vector<double> e(K1); double mx = 0;
    for (int k = 0; k < K1; ++k) { const int r = i * K1 + k; double v = d.off[r] + rowdot(d.A, r, c);
      for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) v += d.zx[j] * bb[d.zi[j]]; e[k] = v; mx = std::max(mx, v); }
    double den = std::exp(-mx); for (int k = 0; k < K1; ++k) den += std::exp(e[k] - mx);
    out(i, 0) = std::exp(-mx) / den;
    for (int k = 0; k < K1; ++k) out(i, k + 1) = std::exp(e[k] - mx) / den;
  }
  return out;
}

// Laplace deviance -2 [l(eta) - |u|^2/2] + log|H|, H = Lambda' Z' W Z Lambda + I, at the conditional mode u (for
// fixed coef and Lambda), and its exact gradient in coef and in the covariance parameters (dLam[j] = d Lambda/d psi_j):
// the envelope theorem for the first term; for log|H| the derivative of W through eta, including the mode's
// implicit dependence du = H^{-1} [Lambda_j' Z' s - Lambda' Z' W (A dcoef + Z Lambda_j u)].
// [[Rcpp::export]]
List mnl_lap_grad(SEXP ptr, NumericVector coef, NumericVector u0, List LamL, List dLam) {
  const SpMat Lam = sp_from_list(LamL);
  XPtr<MnlData> dp(ptr); const MnlData& d = *dp;
  const int K1 = d.K - 1, nr = d.n * K1, q = d.q, J = dLam.size();
  Vec c = as<Vec>(coef), u = as<Vec>(u0);
  // Z as a sparse matrix (nr x q)
  std::vector<Eigen::Triplet<double>> tr; tr.reserve(d.zx.size());
  for (int r = 0; r < nr; ++r) for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) tr.emplace_back(r, d.zi[j], d.zx[j]);
  SpMat Z(nr, q); Z.setFromTriplets(tr.begin(), tr.end());
  SpMat B = Z * Lam;
  Vec b = Lam * u, eta = d.A * c + Z * b + d.off;
  // probabilities, score s, information blocks W_i, multinomial log-likelihood
  Vec s(nr); std::vector<Mat> W(d.n); Mat Pm(d.n, K1); Vec mi(d.n); double ll = 0;
  for (int i = 0; i < d.n; ++i) {
    double mx = 0; for (int k = 0; k < K1; ++k) mx = std::max(mx, eta[i * K1 + k]);
    double den = std::exp(-mx); for (int k = 0; k < K1; ++k) den += std::exp(eta[i * K1 + k] - mx);
    double lden = mx + std::log(den), m = 0; for (int k = 0; k < d.K; ++k) m += d.Y(i, k); mi[i] = m;
    double li = -m * lden;
    for (int k = 0; k < K1; ++k) { double p = std::exp(eta[i * K1 + k] - lden); Pm(i, k) = p; li += d.Y(i, k + 1) * eta[i * K1 + k]; s[i * K1 + k] = d.w[i] * (d.Y(i, k + 1) - m * p); }
    ll += d.w[i] * li;
    Mat Wi = (-d.w[i] * m) * Pm.row(i).transpose() * Pm.row(i); for (int k = 0; k < K1; ++k) Wi(k, k) += d.w[i] * m * Pm(i, k);
    W[i] = Wi;
  }
  auto Wmul = [&](const Mat& V) { Mat out(V.rows(), V.cols()); for (int i = 0; i < d.n; ++i) out.middleRows(i * K1, K1) = W[i] * V.middleRows(i * K1, K1); return out; };
  // H and its inverse
  Mat Bd = Mat(B);                                    // nr x q (dense; q is moderate for the dense engine)
  Mat WB = Wmul(Bd);
  Mat H = Bd.transpose() * WB; H.diagonal().array() += 1.0;
  Eigen::LLT<Mat> llt(H);
  if (llt.info() != Eigen::Success) return List::create(_["deviance"] = R_PosInf);
  double logdet = 0; { const Mat& Lm = llt.matrixLLT(); for (int j = 0; j < q; ++j) logdet += 2 * std::log(Lm(j, j)); }
  Mat Hinv = llt.solve(Mat::Identity(q, q));
  Mat BH = Bd * Hinv;                                 // nr x q
  // t_ic = sum_kl M_i(k,l) dW_i(k,l)/d eta_ic with M_i = B_i H^{-1} B_i'
  Vec t(nr);
  for (int i = 0; i < d.n; ++i) {
    Mat Mi = BH.middleRows(i * K1, K1) * Bd.middleRows(i * K1, K1).transpose();
    const double wm = d.w[i] * mi[i];
    for (int cc = 0; cc < K1; ++cc) {
      // dp_k/deta_c = p_k (delta_kc - p_c); dW_kl/deta_c = wm [delta_kl dp_k - dp_k p_l - p_k dp_l]
      double acc = 0;
      for (int k = 0; k < K1; ++k) { double dpk = Pm(i, k) * ((k == cc) - Pm(i, cc));
        for (int l = 0; l < K1; ++l) { double dpl = Pm(i, l) * ((l == cc) - Pm(i, cc));
          double dW = wm * ((k == l) * dpk - dpk * Pm(i, l) - Pm(i, k) * dpl); acc += Mi(k, l) * dW; } }
      t[i * K1 + cc] = acc;
    }
  }
  Vec v = Hinv * (Bd.transpose() * t);               // H^{-1} Lambda' Z' t
  Vec Bv = Bd * v; Mat WBv = Wmul(Mat(Bv));
  Vec gc = -2.0 * (d.A.transpose() * s) + d.A.transpose() * t - d.A.transpose() * Vec(WBv.col(0));
  Mat WBH = Wmul(BH);                                 // W B H^{-1}
  Vec gp(J);
  for (int j = 0; j < J; ++j) {
    SpMat Lj = sp_from_list(dLam[j]); SpMat ZLj = Z * Lj;
    Vec ZLju = ZLj * u;
    double tr2 = 0;
    for (int col = 0; col < ZLj.outerSize(); ++col) for (SpMat::InnerIterator it(ZLj, col); it; ++it) tr2 += WBH(it.row(), it.col()) * it.value();
    gp[j] = -2.0 * s.dot(ZLju) + 2.0 * tr2 + t.dot(ZLju) + s.dot(ZLj * v) - Vec(WBv.col(0)).dot(ZLju);
  }
  double dev = -2.0 * (ll - 0.5 * u.squaredNorm()) + logdet;
  return List::create(_["deviance"] = dev, _["grad_coef"] = gc, _["grad_psi"] = gp, _["loglik"] = ll, _["logdet"] = logdet);
}

// the same with H block-diagonal by group (every random-effects term on one grouping factor): all of H^{-1}, the
// leverage blocks and the trace terms are computed group by group in small dense algebra
// [[Rcpp::export]]
List mnl_lap_grad_blocks(SEXP ptr, NumericVector coef, NumericVector u0, List LamL, List dLam,
                         List colgroups, IntegerVector obsgroup) {
  const SpMat Lam = sp_from_list(LamL);
  XPtr<MnlData> dp(ptr); const MnlData& d = *dp;
  const int K1 = d.K - 1, nr = d.n * K1, q = d.q, J = dLam.size(), G = colgroups.size();
  Vec c = as<Vec>(coef), u = as<Vec>(u0);
  std::vector<Eigen::Triplet<double>> tr; tr.reserve(d.zx.size());
  for (int r = 0; r < nr; ++r) for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) tr.emplace_back(r, d.zi[j], d.zx[j]);
  SpMat Z(nr, q); Z.setFromTriplets(tr.begin(), tr.end());
  typedef Eigen::SparseMatrix<double, Eigen::RowMajor> SpR;
  SpR B = Z * Lam;
  std::vector<SpR> ZL(J); for (int j = 0; j < J; ++j) ZL[j] = Z * sp_from_list(dLam[j]);
  Vec b = Lam * u, eta = d.A * c + Z * b + d.off;
  Vec s(nr); Mat Pm(d.n, K1); Vec mi(d.n); double ll = 0;
  for (int i = 0; i < d.n; ++i) {
    double mx = 0; for (int k = 0; k < K1; ++k) mx = std::max(mx, eta[i * K1 + k]);
    double den = std::exp(-mx); for (int k = 0; k < K1; ++k) den += std::exp(eta[i * K1 + k] - mx);
    double lden = mx + std::log(den), m = 0; for (int k = 0; k < d.K; ++k) m += d.Y(i, k); mi[i] = m;
    double li = -m * lden;
    for (int k = 0; k < K1; ++k) { double p = std::exp(eta[i * K1 + k] - lden); Pm(i, k) = p; li += d.Y(i, k + 1) * eta[i * K1 + k]; s[i * K1 + k] = d.w[i] * (d.Y(i, k + 1) - m * p); }
    ll += d.w[i] * li;
  }
  auto Wi = [&](int i) { Mat W = (-d.w[i] * mi[i]) * Pm.row(i).transpose() * Pm.row(i); for (int k = 0; k < K1; ++k) W(k, k) += d.w[i] * mi[i] * Pm(i, k); return W; };
  std::vector<std::vector<int>> obs(G); for (int i = 0; i < d.n; ++i) if (obsgroup[i] >= 0) obs[obsgroup[i]].push_back(i);
  std::vector<int> loc(q, -1);
  double logdet = 0; Vec t = Vec::Zero(nr), WBv = Vec::Zero(nr), Bv = Vec::Zero(nr); Vec gp = Vec::Zero(J);
  std::vector<double> trj(J, 0.0);
  for (int g = 0; g < G; ++g) {
    IntegerVector cg = colgroups[g]; const int dg = cg.size(), ng = obs[g].size();
    for (int a = 0; a < dg; ++a) loc[cg[a]] = a;
    Mat Bl = Mat::Zero(ng * K1, dg), Wl = Mat::Zero(ng * K1, ng * K1);
    for (int o = 0; o < ng; ++o) { int i = obs[g][o];
      for (int k = 0; k < K1; ++k) for (SpR::InnerIterator it(B, i * K1 + k); it; ++it) Bl(o * K1 + k, loc[it.col()]) = it.value();
      Wl.block(o * K1, o * K1, K1, K1) = Wi(i); }
    Mat WB = Wl * Bl, H = Bl.transpose() * WB; H.diagonal().array() += 1.0;
    Eigen::LLT<Mat> llt(H); if (llt.info() != Eigen::Success) return List::create(_["deviance"] = R_PosInf);
    { const Mat& Lm = llt.matrixLLT(); for (int a = 0; a < dg; ++a) logdet += 2 * std::log(Lm(a, a)); }
    Mat Hi = llt.solve(Mat::Identity(dg, dg)), BH = Bl * Hi;
    for (int o = 0; o < ng; ++o) { int i = obs[g][o];
      Mat Mi = BH.middleRows(o * K1, K1) * Bl.middleRows(o * K1, K1).transpose(); const double wm = d.w[i] * mi[i];
      for (int cc = 0; cc < K1; ++cc) { double acc = 0;
        for (int k = 0; k < K1; ++k) { double dpk = Pm(i, k) * ((k == cc) - Pm(i, cc));
          for (int l = 0; l < K1; ++l) { double dpl = Pm(i, l) * ((l == cc) - Pm(i, cc)); acc += Mi(k, l) * wm * ((k == l) * dpk - dpk * Pm(i, l) - Pm(i, k) * dpl); } }
        t[i * K1 + cc] = acc; } }
    Vec tl(ng * K1); for (int o = 0; o < ng; ++o) tl.segment(o * K1, K1) = t.segment(obs[g][o] * K1, K1);
    Vec v = Hi * (Bl.transpose() * tl), bv = Bl * v, wbv = Wl * bv;
    for (int o = 0; o < ng; ++o) { Bv.segment(obs[g][o] * K1, K1) = bv.segment(o * K1, K1); WBv.segment(obs[g][o] * K1, K1) = wbv.segment(o * K1, K1); }
    Mat WBH = Wl * BH;
    for (int j = 0; j < J; ++j) { double acc = 0, sv = 0;
      for (int o = 0; o < ng; ++o) { int i = obs[g][o];
        for (int k = 0; k < K1; ++k) { const int r = i * K1 + k;
          for (SpR::InnerIterator it(ZL[j], r); it; ++it) { int a = loc[it.col()]; if (a < 0) continue; acc += WBH(o * K1 + k, a) * it.value(); sv += s[r] * it.value() * v[a]; } } }
      trj[j] += 2.0 * acc; gp[j] += sv; }
    for (int a = 0; a < dg; ++a) loc[cg[a]] = -1;
  }
  Vec gc = -2.0 * (d.A.transpose() * s) + d.A.transpose() * t - d.A.transpose() * WBv;
  for (int j = 0; j < J; ++j) { Vec ZLju = ZL[j] * u; gp[j] += -2.0 * s.dot(ZLju) + trj[j] + t.dot(ZLju) - WBv.dot(ZLju); }
  double dev = -2.0 * (ll - 0.5 * u.squaredNorm()) + logdet;
  return List::create(_["deviance"] = dev, _["grad_coef"] = gc, _["grad_psi"] = gp, _["loglik"] = ll, _["logdet"] = logdet);
}

// log-likelihood and its gradient in (coef, b) without the information matrix
// [[Rcpp::export]]
List mnl_lg(SEXP ptr, NumericVector coef, NumericVector b) {
  XPtr<MnlData> dp(ptr); const MnlData& d = *dp;
  const int K1 = d.K - 1;
  Vec c = as<Vec>(coef), bb = d.q ? as<Vec>(b) : Vec::Zero(0);
  Vec gc = Vec::Zero(d.P), gb = Vec::Zero(d.q); double ll = 0;
  std::vector<double> eta(K1);
  for (int i = 0; i < d.n; ++i) {
    double mx = 0;
    for (int k = 0; k < K1; ++k) { const int r = i * K1 + k; double e = d.off[r] + rowdot(d.A, r, c);
      for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) e += d.zx[j] * bb[d.zi[j]]; eta[k] = e; mx = std::max(mx, e); }
    double den = std::exp(-mx); for (int k = 0; k < K1; ++k) den += std::exp(eta[k] - mx);
    const double lden = mx + std::log(den); double m = 0; for (int k = 0; k < d.K; ++k) m += d.Y(i, k);
    double li = -m * lden;
    for (int k = 0; k < K1; ++k) { const int r = i * K1 + k; li += d.Y(i, k + 1) * eta[k];
      const double se = d.w[i] * (d.Y(i, k + 1) - m * std::exp(eta[k] - lden));
      for (RSp::InnerIterator it(d.A, r); it; ++it) gc[it.col()] += se * it.value();
      for (int j = d.zp[r]; j < d.zp[r + 1]; ++j) gb[d.zi[j]] += d.zx[j] * se; }
    ll += d.w[i] * li;
  }
  return List::create(_["loglik"] = ll, _["gradient"] = gc, _["grad_b"] = gb);
}

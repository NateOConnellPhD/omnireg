// Kenward-Roger (1997) when V = sum_t Z_t (I x C_t) Z_t' + R is block diagonal over components of the observations
// (observations linked by a residual cluster or by a level of any random-effect term). Every piece is a sum over
// the blocks V_c = L_c L_c':
//   X'V^{-1}X, tr(V^{-1}V_a V^{-1}V_b), P_a = -X'V^{-1}V_a V^{-1}X, Q_ab = X'V^{-1}V_a V^{-1}V_b V^{-1}X,
// and the rank-p part of P = V^{-1} - V^{-1}X Phi X'V^{-1} enters through Phi:
//   tr(P V_a P V_b) = tr(V^{-1}V_a V^{-1}V_b) - 2 tr(Phi Q_ab) + tr(Phi P_a Phi P_b).
// With G_a = L^{-1} V_a V^{-1} X, Q_ab = G_a'G_b, so tr(Phi Q_ab) = <G_a M, G_b M> (Phi = M M') and
// sum_ab W_ab Q_ab = sum_a G_a'(sum_b W_ab G_b): O(n p nf^2) work rather than O(n p^2 nf^2).
// The second-derivative terms R_ab = X'V^{-1}V_ab V^{-1}X come for the pairs the caller lists.
// Observed information (mmrm's choice) adds y'P V_a P V_b P y and, for listed pairs, tr(P V_ab)/2 - y'P V_ab P y/2.
// Threads take contiguous runs of components and their sums are added in thread order (deterministic for a given
// thread count).
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]

using Mat = Eigen::MatrixXd; using Vec = Eigen::VectorXd;

namespace {
// residual covariance at one parameter point: scale * s_i s_j cor_ij within a residual cluster, the correlation of
// the layout's kind: 0 none (diagonal), 1 matrix T indexed by visit, 2 lag correlations T(|v_i - v_j|),
// 3 spatial (coordinates, type, range, nugget), 4 rho^|pos_i - pos_j|, 5 compound symmetry rho
struct RPt { double w = 1, scale = 1, rho = 0, range = 1, nugget = 0; int sptype = 0; Vec s; Mat T; };
struct Piece {                       // one symmetric matrix sum_t Z_t (I x C_t) Z_t' + sum_k w_k R(point_k)
  std::vector<int> tidx; std::vector<Mat> C; std::vector<RPt> pts;
};
struct Layout {
  std::vector<std::vector<int>> codes; std::vector<Mat> Xt;          // random-effect terms
  std::vector<bool> link;                                            // terms handled by Woodbury (not in the blocks)
  int rk = 0; std::vector<int> vis; Vec pos; Mat coords;               // residual correlation layout
  std::vector<std::vector<int>> rrows;                               // residual clusters (0-based rows)
  std::vector<std::vector<int>> ob, rbl;                             // per component: rows, residual clusters
  std::vector<int> lpos;                                             // row -> position in its component
};

double spcor(int type, double d, double range, double nugget) {
  if (d <= 0) return 1.0;
  const double r = d / range; double v;
  switch (type) {
    case 1: v = std::exp(-r); break;
    case 2: v = std::exp(-r * r); break;
    case 3: v = r < 1 ? 1 - r : 0; break;
    case 4: v = 1 / (1 + r * r); break;
    case 5: v = r < 1 ? 1 - 1.5 * r + 0.5 * r * r * r : 0; break;
    default: v = 0;
  }
  return (1 - nugget) * v;
}

inline double rcor(const RPt& q, const Layout& Ly, int a, int b) {
  switch (Ly.rk) {
    case 1: return q.T(Ly.vis[a], Ly.vis[b]);
    case 2: { const int lag = std::abs(Ly.vis[a] - Ly.vis[b]); return lag < q.T.rows() ? q.T(lag, 0) : 0.0; }
    case 3: { double d2 = 0; for (int k = 0; k < Ly.coords.cols(); ++k) { const double z = Ly.coords(a, k) - Ly.coords(b, k); d2 += z * z; }
              return spcor(q.sptype, std::sqrt(d2), q.range, q.nugget); }
    case 4: return std::pow(q.rho, std::abs(Ly.pos[a] - Ly.pos[b]));
    case 5: return a == b ? 1.0 : q.rho;
    default: return a == b ? 1.0 : 0.0;
  }
}

Piece read_piece(Rcpp::List p, int nterm) {
  Piece out;
  if (p.containsElementNamed("C") && !Rf_isNull(p["C"])) {
    Rcpp::List C = p["C"];
    for (int t = 0; t < nterm; ++t) if (!Rf_isNull(C[t])) { out.tidx.push_back(t); out.C.push_back(Rcpp::as<Mat>(C[t])); }
  }
  if (p.containsElementNamed("R") && !Rf_isNull(p["R"])) {
    Rcpp::List R = p["R"]; Rcpp::List pts = R["pts"]; Rcpp::NumericVector w = R["w"];
    for (int k = 0; k < pts.size(); ++k) {
      Rcpp::List q = pts[k]; RPt r; r.w = w[k]; r.scale = Rcpp::as<double>(q["scale"]); r.s = Rcpp::as<Vec>(q["s"]);
      if (q.containsElementNamed("T")) r.T = Rcpp::as<Mat>(q["T"]);
      if (q.containsElementNamed("rho")) r.rho = Rcpp::as<double>(q["rho"]);
      if (q.containsElementNamed("range")) { r.range = Rcpp::as<double>(q["range"]); r.nugget = Rcpp::as<double>(q["nugget"]); r.sptype = Rcpp::as<int>(q["sptype"]); }
      out.pts.push_back(r);
    }
  }
  return out;
}

void add_piece(Mat& M, int c, const Piece& pc, const Layout& Ly) {
  const std::vector<int>& ob = Ly.ob[c]; const int m = ob.size();
  for (size_t s = 0; s < pc.tidx.size(); ++s) {
    const int t = pc.tidx[s]; if (Ly.link[t]) continue;
    const std::vector<int>& code = Ly.codes[t]; const Mat& Xt = Ly.Xt[t]; const int k = Xt.cols();
    Mat Xc(m, k); for (int i = 0; i < m; ++i) Xc.row(i) = Xt.row(ob[i]);
    const Mat XC = Xc * pc.C[s];
    bool one = true; for (int i = 1; i < m && one; ++i) one = code[ob[i]] == code[ob[0]];
    if (one) M.noalias() += XC * Xc.transpose();
    else for (int j = 0; j < m; ++j) { const int cj = code[ob[j]];
      for (int i = 0; i < m; ++i) if (code[ob[i]] == cj) M(i, j) += XC.row(i).dot(Xc.row(j)); }
  }
  for (const RPt& q : pc.pts) {
    const double ws = q.w * q.scale; const bool hs = q.s.size() > 0;
    if (Ly.rk == 0) { for (int i = 0; i < m; ++i) { const double si = hs ? q.s[ob[i]] : 1.0; M(i, i) += ws * si * si; } continue; }
    for (int b : Ly.rbl[c]) {
      const std::vector<int>& rw = Ly.rrows[b]; const int mb = rw.size();
      for (int j = 0; j < mb; ++j) { const int gj = rw[j], lj = Ly.lpos[gj]; const double sj = hs ? q.s[gj] : 1.0;
        for (int i = 0; i < mb; ++i) { const int gi = rw[i]; M(Ly.lpos[gi], lj) += ws * (hs ? q.s[gi] : 1.0) * sj * rcor(q, Ly, gi, gj); } }
    }
  }
}


// ---- linking terms: V = Rt + Z (I x C) Z', Rt block diagonal (residual and the other terms), handled by Woodbury in
// the coordinates whitened by Rt = L L' (hats): Vh = I + Zh C Zh', Vh^{-1} = I - Zh Gam Zh', Gam = (C^{-1} + H)^{-1}
// formed as Lam (I + Lam' H Lam)^{-1} Lam' (C = Lam Lam' may be singular), H = Zh'Zh. A parameter's derivative is
// Vh_a = S_a + Zh D_a Zh' with S_a = L^{-1} Rt_a L^{-T}, D_a = I x dC; every trace reduces to block sums and q x q algebra.
struct LinkCols { std::vector<int> t, off, kt; int q = 0; };

// D x M for the block-diagonal D = sum over link terms of I x dC (piece pc), M with q rows
Mat applyD(const Piece& pc, const Layout& Ly, const LinkCols& LC, const Mat& M) {
  Mat out = Mat::Zero(LC.q, M.cols());
  for (size_t s = 0; s < pc.tidx.size(); ++s) {
    const int t = pc.tidx[s]; if (!Ly.link[t]) continue;
    int j = 0; while (LC.t[j] != t) ++j;
    const int k = LC.kt[j], nl = (j + 1 < (int)LC.t.size() ? LC.off[j + 1] : LC.q) - LC.off[j];
    for (int l = 0; l < nl / k; ++l) out.middleRows(LC.off[j] + l * k, k).noalias() = pc.C[s] * M.middleRows(LC.off[j] + l * k, k);
  }
  return out;
}
bool hasD(const Piece& pc, const Layout& Ly) { for (int t : pc.tidx) if (Ly.link[t]) return true; return false; }
// <D, M> for symmetric M
double dotD(const Piece& pc, const Layout& Ly, const LinkCols& LC, const Mat& M) {
  double v = 0;
  for (size_t s = 0; s < pc.tidx.size(); ++s) {
    const int t = pc.tidx[s]; if (!Ly.link[t]) continue;
    int j = 0; while (LC.t[j] != t) ++j;
    const int k = LC.kt[j], nl = (j + 1 < (int)LC.t.size() ? LC.off[j + 1] : LC.q) - LC.off[j];
    for (int l = 0; l < nl / k; ++l) v += pc.C[s].cwiseProduct(M.block(LC.off[j] + l * k, LC.off[j] + l * k, k, k)).sum();
  }
  return v;
}
}

// [[Rcpp::export]]
Rcpp::List kr_block_cpp(Rcpp::IntegerVector comp, int K, const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y,
                        Rcpp::List terms, Rcpp::LogicalVector link, Rcpp::List rlay, Rcpp::List base, Rcpp::List first,
                        Rcpp::List second, Rcpp::IntegerVector pa, Rcpp::IntegerVector pb, bool observed, int nthreads) {
  const int n = X.rows(), p = X.cols(), nf = first.size(), np = second.size(), nterm = terms.size();
  Layout Ly; LinkCols LC;
  for (int t = 0; t < nterm; ++t) { Rcpp::List tt = terms[t]; Ly.codes.push_back(Rcpp::as<std::vector<int>>(tt["codes"])); Ly.Xt.push_back(Rcpp::as<Mat>(tt["Xt"]));
    Ly.link.push_back(link[t]);
    if (link[t]) { int nl = 0; for (int v : Ly.codes[t]) nl = std::max(nl, v + 1);
      LC.t.push_back(t); LC.off.push_back(LC.q); LC.kt.push_back(Ly.Xt[t].cols()); LC.q += nl * Ly.Xt[t].cols(); } }
  const int q = LC.q;
  Ly.rk = Rcpp::as<int>(rlay["kind"]); Ly.vis = Rcpp::as<std::vector<int>>(rlay["vis"]); Ly.pos = Rcpp::as<Vec>(rlay["pos"]);
  Ly.coords = Rcpp::as<Mat>(rlay["coords"]);
  Rcpp::List rrows = rlay["rows"];
  for (int b = 0; b < rrows.size(); ++b) { std::vector<int> r = Rcpp::as<std::vector<int>>(rrows[b]); for (int& v : r) --v; Ly.rrows.push_back(r); }
  Ly.ob.assign(K, {}); Ly.rbl.assign(K, {}); Ly.lpos.assign(n, 0);
  for (int i = 0; i < n; ++i) { Ly.lpos[i] = Ly.ob[comp[i]].size(); Ly.ob[comp[i]].push_back(i); }
  for (int b = 0; b < (int)Ly.rrows.size(); ++b) if (!Ly.rrows[b].empty()) Ly.rbl[comp[Ly.rrows[b][0]]].push_back(b);
  const Piece P0 = read_piece(base, nterm);
  std::vector<Piece> F, S2;
  for (int f = 0; f < nf; ++f) F.push_back(read_piece(first[f], nterm));
  for (int qq = 0; qq < np; ++qq) S2.push_back(read_piece(second[qq], nterm));
  // linking columns of each component, and Z restricted to them
  std::vector<std::vector<int>> cols(K);
  auto zc = [&](int c) {
    const std::vector<int>& ob = Ly.ob[c]; const std::vector<int>& cl = cols[c]; Mat Z = Mat::Zero(ob.size(), cl.size());
    for (size_t j = 0; j < LC.t.size(); ++j) { const int t = LC.t[j], k = LC.kt[j];
      for (size_t i = 0; i < ob.size(); ++i) { const int c0 = LC.off[j] + Ly.codes[t][ob[i]] * k;
        const int pos = std::lower_bound(cl.begin(), cl.end(), c0) - cl.begin();
        for (int a = 0; a < k; ++a) Z(i, pos + a) = Ly.Xt[t](ob[i], a); } }
    return Z;
  };
  for (int c = 0; c < K; ++c) if (q) {
    std::vector<int>& cl = cols[c];
    for (size_t j = 0; j < LC.t.size(); ++j) for (int i : Ly.ob[c]) { const int c0 = LC.off[j] + Ly.codes[LC.t[j]][i] * LC.kt[j];
      for (int a = 0; a < LC.kt[j]; ++a) cl.push_back(c0 + a); }
    std::sort(cl.begin(), cl.end()); cl.erase(std::unique(cl.begin(), cl.end()), cl.end());
  }
#ifdef _OPENMP
  const int nth = std::max(1, std::min(nthreads, K));
#else
  const int nth = 1;
#endif
  auto tid = []() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
  };
  auto scatter = [](Mat& G, const std::vector<int>& cl, const Mat& B) {        // G[cl, cl] += B
    for (size_t j = 0; j < cl.size(); ++j) for (size_t i = 0; i < cl.size(); ++i) G(cl[i], cl[j]) += B(i, j); };
  auto scatterR = [](Mat& G, const std::vector<int>& cl, const Mat& B) {       // G[cl, ] += B
    for (size_t i = 0; i < cl.size(); ++i) G.row(cl[i]) += B.row(i); };
  auto gatherR = [](const Mat& G, const std::vector<int>& cl) { Mat B(cl.size(), G.cols()); for (size_t i = 0; i < cl.size(); ++i) B.row(i) = G.row(cl[i]); return B; };
  // ---- pass 1: factor the blocks of Rt; whitened cross products
  std::vector<Mat> Lc(K), Zh(K); Mat Xh(n, p); Vec yh(n);
  std::vector<Mat> aXX(nth, Mat::Zero(p, p)), aH(nth, Mat::Zero(q, q)), aZX(nth, Mat::Zero(q, p)); std::vector<Vec> aXy(nth, Vec::Zero(p)), aZy(nth, Vec::Zero(q));
  std::vector<int> bad(nth, 0);
#pragma omp parallel for num_threads(nth) schedule(static)
  for (int c = 0; c < K; ++c) {
    const int th = tid(); const std::vector<int>& ob = Ly.ob[c]; const int m = ob.size();
    Mat V = Mat::Zero(m, m); add_piece(V, c, P0, Ly);
    Eigen::LLT<Mat> llt(V);
    if (llt.info() != Eigen::Success) { bad[th] = 1; continue; }
    Lc[c] = llt.matrixL(); const auto TL = Lc[c].triangularView<Eigen::Lower>();
    Mat Xc(m, p); Vec yc(m); for (int i = 0; i < m; ++i) { Xc.row(i) = X.row(ob[i]); yc[i] = y[ob[i]]; }
    const Mat Xs = TL.solve(Xc); const Vec ys = TL.solve(yc);
    for (int i = 0; i < m; ++i) { Xh.row(ob[i]) = Xs.row(i); yh[ob[i]] = ys[i]; }
    aXX[th].noalias() += Xs.transpose() * Xs; aXy[th].noalias() += Xs.transpose() * ys;
    if (q) { Zh[c] = TL.solve(zc(c)); const Mat& Z = Zh[c];
      scatter(aH[th], cols[c], Z.transpose() * Z); scatterR(aZX[th], cols[c], Z.transpose() * Xs);
      const Vec zy = Z.transpose() * ys; for (size_t i = 0; i < cols[c].size(); ++i) aZy[th][cols[c][i]] += zy[i]; }
  }
  for (int th = 0; th < nth; ++th) if (bad[th]) Rcpp::stop("Kenward-Roger: a block of V is not positive definite");
  Mat XX = Mat::Zero(p, p), H = Mat::Zero(q, q), ZX = Mat::Zero(q, p); Vec Xy = Vec::Zero(p), Zy = Vec::Zero(q);
  for (int th = 0; th < nth; ++th) { XX += aXX[th]; H += aH[th]; ZX += aZX[th]; Xy += aXy[th]; Zy += aZy[th]; }
  Mat Gam = Mat::Zero(q, q);
  if (q) {
    Mat Lam = Mat::Zero(q, q);
    for (size_t j = 0; j < LC.t.size(); ++j) { const int k = LC.kt[j]; const int nl = ((j + 1 < LC.t.size() ? LC.off[j + 1] : q) - LC.off[j]) / k;
      Mat Ct = Mat::Zero(k, k); for (int s = 0; s < (int)P0.tidx.size(); ++s) if (P0.tidx[s] == LC.t[j]) Ct = P0.C[s];
      Eigen::SelfAdjointEigenSolver<Mat> es(Ct); const Vec lv = es.eigenvalues().cwiseMax(0).cwiseSqrt();
      const Mat Lt = es.eigenvectors() * lv.asDiagonal();
      for (int l = 0; l < nl; ++l) Lam.block(LC.off[j] + l * k, LC.off[j] + l * k, k, k) = Lt; }
    const Mat Mt = Mat::Identity(q, q) + Lam.transpose() * H * Lam;
    Eigen::LLT<Mat> lm(Mt); Gam = Lam * lm.solve(Lam.transpose()); Gam = (Gam + Gam.transpose()) / 2;
  }
  Mat XVX = XX - ZX.transpose() * Gam * ZX; XVX = (XVX + XVX.transpose()) / 2;
  const Vec XVy = Xy - ZX.transpose() * (Gam * Zy);
  Eigen::LLT<Mat> lx(XVX);
  if (lx.info() != Eigen::Success) Rcpp::stop("Kenward-Roger: X'V^{-1}X is singular");
  const Mat Phi = lx.solve(Mat::Identity(p, p)); const Vec beta = lx.solve(XVy);
  const Mat Mphi = Eigen::LLT<Mat>(Phi).matrixL();
  const Mat B = Gam * ZX;                                     // Xtil = Xh - Zh B, Zh'Xtil = ZX - H B
  const Mat ZXt = ZX - H * B;
  Mat Xtl(n, p), Xo(n, p);
#pragma omp parallel for num_threads(nth) schedule(static)
  for (int c = 0; c < K; ++c) {
    const std::vector<int>& ob = Ly.ob[c]; const int m = ob.size();
    Mat Xs(m, p); for (int i = 0; i < m; ++i) Xs.row(i) = Xh.row(ob[i]);
    if (q) Xs.noalias() -= Zh[c] * gatherR(B, cols[c]);
    const Mat O = Lc[c].triangularView<Eigen::Lower>().transpose().solve(Xs);
    for (int i = 0; i < m; ++i) { Xtl.row(ob[i]) = Xs.row(i); Xo.row(ob[i]) = O.row(i); }
  }
  // observed information: whitened residuals and Zh'P y
  Vec Gr = Vec::Zero(q), ZPy = Vec::Zero(q);
  if (observed && q) { const Vec Zr = Zy - ZX * beta; Gr = Gam * Zr; ZPy = Zr - H * Gr; }
  std::vector<Mat> DZX(nf), DZP(nf); std::vector<bool> hd(nf);
  for (int f = 0; f < nf; ++f) { hd[f] = q && hasD(F[f], Ly); if (hd[f]) { DZX[f] = applyD(F[f], Ly, LC, ZXt); if (observed) DZP[f] = applyD(F[f], Ly, LC, ZPy); } }
  // ---- pass 2
  std::vector<Mat> aA1(nth, Mat::Zero(nf, nf)), aT2(nth, Mat::Zero(nf, nf)), aFF(nth, Mat::Zero(nf, nf)), aS(nth, Mat::Zero(nf, nf)), aG(nth, Mat::Zero(p, nf));
  std::vector<std::vector<Mat>> aP(nth, std::vector<Mat>(nf, Mat::Zero(p, p))), aR(nth, std::vector<Mat>(np, Mat::Zero(p, p)));
  std::vector<std::vector<Mat>> aPsi(nth, std::vector<Mat>(q ? nf : 0, Mat::Zero(q, q))), aZU(nth, std::vector<Mat>(q ? nf : 0, Mat::Zero(q, p)));
  std::vector<std::vector<Mat>> aPsq(nth, std::vector<Mat>(q && observed ? np : 0, Mat::Zero(q, q)));
  std::vector<Mat> aZV(nth, Mat::Zero(q, observed ? nf : 0));
  std::vector<Vec> aTr(nth, Vec::Zero(np)), aPy(nth, Vec::Zero(np));
#pragma omp parallel for num_threads(nth) schedule(static)
  for (int c = 0; c < K; ++c) {
    const int th = tid(); const std::vector<int>& ob = Ly.ob[c]; const int m = ob.size(); const int qc = q ? cols[c].size() : 0;
    const auto TL = Lc[c].triangularView<Eigen::Lower>();
    Mat Xs(m, p); for (int i = 0; i < m; ++i) Xs.row(i) = Xtl.row(ob[i]);
    Mat rho;                                                                             // Gam[cols, cols] = rho rho'
    if (qc) { Mat Gc(qc, qc); for (int j = 0; j < qc; ++j) for (int i = 0; i < qc; ++i) Gc(i, j) = Gam(cols[c][i], cols[c][j]);
      Eigen::SelfAdjointEigenSolver<Mat> es(Gc); rho = es.eigenvectors() * es.eigenvalues().cwiseMax(0).cwiseSqrt().asDiagonal(); }
    Vec Py;
    if (observed) { Vec r(m); for (int i = 0; i < m; ++i) r[i] = y[ob[i]] - X.row(ob[i]).dot(beta);
      Py = TL.solve(r); if (qc) Py.noalias() -= Zh[c] * gatherR(Gr, cols[c]); }
    const int ch = std::max(1, std::min(nf, (int)(4000000 / std::max(1, m * m))));
    const bool keep = ch == nf;
    Mat SA(keep ? m * m : 0, keep ? nf : 0), Ust(m * p, nf), Yst(m * qc, nf), Vst(observed ? m : 0, observed ? nf : 0);
    auto Sof = [&](const Piece& pc) { Mat Vf = Mat::Zero(m, m); add_piece(Vf, c, pc, Ly); Mat T = TL.solve(Vf); return Mat(TL.solve(T.transpose())); };
    for (int f = 0; f < nf; ++f) {
      const Mat S = Sof(F[f]);
      Mat U = S * Xs; if (hd[f]) U.noalias() += Zh[c] * gatherR(DZX[f], cols[c]);
      aP[th][f].noalias() -= Xs.transpose() * U;
      const Mat UM = U * Mphi; Ust.col(f) = Eigen::Map<const Vec>(UM.data(), m * p);
      if (keep) SA.col(f) = Eigen::Map<const Vec>(S.data(), m * m);
      if (qc) { const Mat SZ = S * Zh[c];
        scatterR(aZU[th][f], cols[c], SZ.transpose() * Xs);
        scatter(aPsi[th][f], cols[c], Zh[c].transpose() * SZ);
        const Mat Y = SZ * rho; Yst.col(f) = Eigen::Map<const Vec>(Y.data(), m * qc); }
      if (observed) { Vec v = S * Py; if (qc) { const Vec zsp = (S * Zh[c]).transpose() * Py; for (int i = 0; i < qc; ++i) aZV[th](cols[c][i], f) += zsp[i];
          if (hd[f]) v.noalias() += (Zh[c] * gatherR(DZP[f], cols[c])).col(0); }
        Vst.col(f) = v; aG[th].col(f).noalias() += Xs.transpose() * v; }
    }
    if (keep) aA1[th].noalias() += SA.transpose() * SA;
    else for (int a0 = 0; a0 < nf; a0 += ch) {
      const int na = std::min(ch, nf - a0); Mat SAc(m * m, na);
      for (int a = 0; a < na; ++a) { const Mat S = Sof(F[a0 + a]); SAc.col(a) = Eigen::Map<const Vec>(S.data(), m * m); }
      aA1[th].block(a0, a0, na, na).noalias() += SAc.transpose() * SAc;
      for (int b0 = a0 + ch; b0 < nf; b0 += ch) {
        const int nb = std::min(ch, nf - b0); Mat SB(m * m, nb);
        for (int b = 0; b < nb; ++b) { const Mat S = Sof(F[b0 + b]); SB.col(b) = Eigen::Map<const Vec>(S.data(), m * m); }
        aA1[th].block(a0, b0, na, nb).noalias() += SAc.transpose() * SB;
      }
    }
    aT2[th].noalias() += Ust.transpose() * Ust;
    if (qc) aFF[th].noalias() += Yst.transpose() * Yst;
    if (observed) aS[th].noalias() += Vst.transpose() * Vst;
    for (int s = 0; s < np; ++s) {
      const Mat S = Sof(S2[s]);
      aR[th][s].noalias() += Xs.transpose() * S * Xs;
      if (observed) { aTr[th][s] += S.trace(); aPy[th][s] += Py.dot(S * Py);
        if (qc) scatter(aPsq[th][s], cols[c], Zh[c].transpose() * S * Zh[c]); }
    }
  }
  Mat A1 = Mat::Zero(nf, nf), T2 = Mat::Zero(nf, nf), FF = Mat::Zero(nf, nf), Sy = Mat::Zero(nf, nf), Gy = Mat::Zero(p, nf), ZV = Mat::Zero(q, observed ? nf : 0);
  std::vector<Mat> Pl(nf, Mat::Zero(p, p)), Rq(np, Mat::Zero(p, p)), Psi(q ? nf : 0, Mat::Zero(q, q)), ZU(q ? nf : 0, Mat::Zero(q, p)), Psq(q && observed ? np : 0, Mat::Zero(q, q));
  Vec Trq = Vec::Zero(np), Pyq = Vec::Zero(np);
  for (int th = 0; th < nth; ++th) {
    A1 += aA1[th]; T2 += aT2[th]; FF += aFF[th]; Sy += aS[th]; Gy += aG[th]; ZV += aZV[th]; Trq += aTr[th]; Pyq += aPy[th];
    for (int f = 0; f < nf; ++f) Pl[f] += aP[th][f];
    for (int s = 0; s < np; ++s) Rq[s] += aR[th][s];
    if (q) { for (int f = 0; f < nf; ++f) { Psi[f] += aPsi[th][f]; ZU[f] += aZU[th][f]; } if (observed) for (int s = 0; s < np; ++s) Psq[s] += aPsq[th][s]; }
  }
  A1 = A1.selfadjointView<Eigen::Upper>();
  // ---- linking-term parts of the traces (q x q)
  std::vector<Mat> GZU(q ? nf : 0);
  if (q) {
    std::vector<Mat> Am(nf), Bm(nf), Cm(nf), Em(nf), Gm(nf);
    for (int f = 0; f < nf; ++f) {
      if (hd[f]) { Bm[f] = applyD(F[f], Ly, LC, H); Cm[f] = Gam * Bm[f].transpose(); Em[f] = H * Bm[f]; Em[f] = (Em[f] + Em[f].transpose()) / 2;
        ZU[f].noalias() += H * DZX[f]; if (observed) ZV.col(f) += (H * DZP[f]).col(0); }
      Am[f] = Gam * Psi[f];
      Gm[f] = Gam * (hd[f] ? Mat(Psi[f] + Em[f]) : Psi[f]);
      GZU[f] = Gam * ZU[f];
    }
    for (int a = 0; a < nf; ++a) for (int b = a; b < nf; ++b) {
      double tvv = 0, tzvvz = FF(a, b);
      if (hd[b]) { tvv += dotD(F[b], Ly, LC, Psi[a]); tzvvz += Am[a].transpose().cwiseProduct(Bm[b]).sum(); }
      if (hd[a]) { tvv += dotD(F[a], Ly, LC, Psi[b]); tzvvz += Cm[a].cwiseProduct(Psi[b]).sum(); }
      if (hd[a] && hd[b]) { tvv += Bm[a].transpose().cwiseProduct(Bm[b]).sum(); tzvvz += Cm[a].transpose().cwiseProduct(Em[b]).sum(); }
      const double v = A1(a, b) + tvv - 2 * tzvvz + Gm[a].transpose().cwiseProduct(Gm[b]).sum();
      A1(a, b) = A1(b, a) = v;
      const double t2 = T2(a, b) - ZU[a].cwiseProduct(GZU[b] * Phi).sum();
      T2(a, b) = T2(b, a) = t2;
    }
    for (int s = 0; s < np; ++s) {
      const bool hs = hasD(S2[s], Ly);
      if (hs) Rq[s].noalias() += ZXt.transpose() * applyD(S2[s], Ly, LC, ZXt);
      if (observed) {
        Mat Pq = Psq[s]; if (hs) { const Mat DH = applyD(S2[s], Ly, LC, H); Pq.noalias() += H * DH; Trq[s] += dotD(S2[s], Ly, LC, H); Pyq[s] += ZPy.dot(applyD(S2[s], Ly, LC, ZPy).col(0)); }
        Trq[s] -= Gam.cwiseProduct(Pq).sum();
      }
    }
  }
  Mat Inf(nf, nf); std::vector<Mat> PP(nf);
  for (int a = 0; a < nf; ++a) PP[a] = Phi * Pl[a];
  for (int a = 0; a < nf; ++a) for (int b = a; b < nf; ++b) {
    const double v = 0.5 * (A1(a, b) - 2 * T2(a, b) + (PP[a].cwiseProduct(PP[b].transpose())).sum());
    Inf(a, b) = Inf(b, a) = v;
  }
  if (observed) {
    const Mat PG = Phi * Gy; Mat GZV = Gam * ZV;
    for (int a = 0; a < nf; ++a) for (int b = a; b < nf; ++b) {
      const double s = Sy(a, b) - (q ? ZV.col(a).dot(GZV.col(b)) : 0.0);
      Inf(a, b) = Inf(b, a) = -Inf(a, b) + s - Gy.col(a).dot(PG.col(b)); }
    for (int s = 0; s < np; ++s) { const int a = pa[s] - 1, b = pb[s] - 1;
      const double v = 0.5 * (Trq[s] - (Phi.cwiseProduct(Rq[s])).sum()) - 0.5 * Pyq[s];
      Inf(a, b) += v; if (a != b) Inf(b, a) += v; }
  }
  Eigen::SelfAdjointEigenSolver<Mat> es(Inf);
  const Vec ev = es.eigenvalues(); const double emax = ev.maxCoeff(); Vec iv(nf);
  for (int i = 0; i < nf; ++i) iv[i] = ev[i] > 1e-10 * emax ? 1 / ev[i] : 0;
  const Mat W = es.eigenvectors() * iv.asDiagonal() * es.eigenvectors().transpose();
  // ---- pass 3: sum_ab W_ab Q_ab, Q_ab = U_a'U_b - (Zh'U_a)' Gam (Zh'U_b)
  std::vector<Mat> aQ(nth, Mat::Zero(p, p));
#pragma omp parallel for num_threads(nth) schedule(static)
  for (int c = 0; c < K; ++c) {
    const int th = tid(); const std::vector<int>& ob = Ly.ob[c]; const int m = ob.size(); const bool qc = q && !cols[c].empty();
    const auto TL = Lc[c].triangularView<Eigen::Lower>();
    Mat Xs(m, p); for (int i = 0; i < m; ++i) Xs.row(i) = Xo.row(ob[i]);
    Mat Gv(m * nf, p);
    for (int f = 0; f < nf; ++f) { Mat Va = Mat::Zero(m, m); add_piece(Va, c, F[f], Ly); Mat G = TL.solve(Va * Xs);
      if (qc && hd[f]) G.noalias() += Zh[c] * gatherR(DZX[f], cols[c]);
      for (int j = 0; j < p; ++j) Gv.col(j).segment(f * m, m) = G.col(j); }
    Mat Hv(m * nf, p);
    for (int j = 0; j < p; ++j) { Eigen::Map<const Mat> Bj(Gv.col(j).data(), m, nf); Eigen::Map<Mat>(Hv.col(j).data(), m, nf).noalias() = Bj * W; }
    aQ[th].noalias() += Gv.transpose() * Hv;
  }
  Mat Lam = Mat::Zero(p, p);
  for (int th = 0; th < nth; ++th) Lam += aQ[th];
  if (q) for (int a = 0; a < nf; ++a) { Mat Wg = Mat::Zero(q, p); for (int b = 0; b < nf; ++b) if (W(a, b) != 0) Wg += W(a, b) * GZU[b]; Lam.noalias() -= ZU[a].transpose() * Wg; }
  for (int a = 0; a < nf; ++a) for (int b = 0; b < nf; ++b) if (W(a, b) != 0) Lam.noalias() -= W(a, b) * (Pl[a] * PP[b]);
  for (int s = 0; s < np; ++s) { const int a = pa[s] - 1, b = pb[s] - 1; Lam -= (a == b ? 1.0 : 2.0) * W(a, b) * Rq[s] / 4; }
  Lam = (Lam + Lam.transpose()) / 2;
  const Mat PhiA = Phi + 2 * Phi * Lam * Phi;
  Rcpp::List P(nf); for (int f = 0; f < nf; ++f) P[f] = Pl[f];
  return Rcpp::List::create(Rcpp::Named("Phi") = Phi, Rcpp::Named("PhiA") = Mat((PhiA + PhiA.transpose()) / 2),
                            Rcpp::Named("P") = P, Rcpp::Named("W") = W, Rcpp::Named("Info") = Inf);
}

// connected components of the observations under "same residual block" and "same level of a term" (union-find)
// [[Rcpp::export]]
Rcpp::IntegerVector kr_components_cpp(int n, Rcpp::List codes, Rcpp::List rrows) {
  std::vector<int> par(n); for (int i = 0; i < n; ++i) par[i] = i;
  auto find = [&](int i) { while (par[i] != i) { par[i] = par[par[i]]; i = par[i]; } return i; };
  auto unite = [&](int a, int b) { a = find(a); b = find(b); if (a != b) { if (a < b) par[b] = a; else par[a] = b; } };
  for (int t = 0; t < codes.size(); ++t) {
    Rcpp::IntegerVector cd = codes[t]; std::vector<int> first;
    for (int i = 0; i < n; ++i) { const int g = cd[i]; if (g == NA_INTEGER || g < 0) continue;
      if (g >= (int)first.size()) first.resize(g + 1, -1);
      if (first[g] < 0) first[g] = i; else unite(first[g], i); }
  }
  for (int b = 0; b < rrows.size(); ++b) { Rcpp::IntegerVector r = rrows[b]; for (int j = 1; j < r.size(); ++j) unite(r[0] - 1, r[j] - 1); }
  Rcpp::IntegerVector out(n); std::vector<int> lab(n, -1); int K = 0;
  for (int i = 0; i < n; ++i) { const int r = find(i); if (lab[r] < 0) lab[r] = K++; out[i] = lab[r] + 1; }
  return out;
}

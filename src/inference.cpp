// omnireg: post-fit inference kernels.
//
// CR2 (Bell-McCaffrey) cluster-robust covariance for Gaussian models with the fitted model as the
// working model. Within a cluster the marginal covariance is V_j = s2 (I + R_j R_j'), where R_j holds
// the random-effects columns of the terms nested in the cluster. V_j, X_j M X_j' and hence the CR2
// adjustment A_j all act as multiples of the identity on the orthogonal complement of span[R_j, X_j],
// and A_j is the identity there. So every per-cluster matrix function reduces to an r x r problem
// (r = rank[R_j, X_j] <= q_j + p) instead of an n_j x n_j one.
//
// The Bell-McCaffrey df and the HTZ test need traces of products of the G x G matrices
// G(a, b) = diag(a' Q_j b) - U_a' M U_b with U_a = [K_j a]_j. Expanding the products leaves only
// per-cluster scalars and p x p sums, so no G x G matrix is formed.

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <vector>
#include <cmath>

typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

// A_j W_j X_j in the reduced basis: returns g (r x p) with A W X = Qbasis * g, plus Vs.
static void cr2_core_small(const Mat& Vs, const Mat& xs, const Mat& M, double compEig, bool hasComp,
                           Mat& g) {
  const int r = Vs.rows();
  Eigen::LLT<Mat> llt(Vs);
  Mat Dt = llt.matrixL();                 // Vs = Dt Dt', D = Dt' upper, D'D = Vs
  Mat Ss = Vs - xs * M * xs.transpose();
  Mat B = Dt.transpose() * Ss * Dt;       // D Ss D'
  B = 0.5 * (B + B.transpose());
  Eigen::SelfAdjointEigenSolver<Mat> es(B);
  const Vec& lam = es.eigenvalues();
  double mx = r ? lam.maxCoeff() : 0.0; if (hasComp && compEig > mx) mx = compEig;
  Vec d(r);
  for (int i = 0; i < r; ++i) d[i] = lam[i] > 1e-10 * mx ? 1.0 / std::sqrt(lam[i]) : 0.0;
  Mat Bmh = es.eigenvectors() * d.asDiagonal() * es.eigenvectors().transpose();
  Mat As = Dt * Bmh * Dt.transpose();     // D' B^{-1/2} D
  g = As * llt.solve(xs);                 // A V^{-1} X
}

// [[Rcpp::export]]
Rcpp::List cr2_core(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> e,
                    const Rcpp::IntegerVector cl, int G, const Rcpp::List codesL, const Rcpp::List XtL,
                    const Rcpp::List TL, double s2, const Eigen::Map<Eigen::MatrixXd> M) {
  const int n = X.rows(), p = X.cols(), nT = codesL.size();
  std::vector<Rcpp::IntegerVector> codes(nT);
  std::vector<Mat> XT(nT);
  std::vector<int> kk(nT), nlev(nT);
  for (int t = 0; t < nT; ++t) {
    codes[t] = codesL[t];
    Rcpp::NumericMatrix xm = XtL[t]; Rcpp::NumericMatrix tm = TL[t];
    Mat Xt = Eigen::Map<Mat>(xm.begin(), xm.nrow(), xm.ncol());
    Mat Tt = Eigen::Map<Mat>(tm.begin(), tm.nrow(), tm.ncol());
    XT[t] = Xt * Tt; kk[t] = Xt.cols();
    int mxl = 0; for (int i = 0; i < n; ++i) if (codes[t][i] > mxl) mxl = codes[t][i];
    nlev[t] = mxl + 1;
  }
  // rows by cluster (counting sort); nesting check
  std::vector<int> start(G + 1, 0), order(n);
  for (int i = 0; i < n; ++i) start[cl[i]]++;
  for (int j = 0; j < G; ++j) start[j + 1] += start[j];
  { std::vector<int> pos(start.begin(), start.end() - 1); for (int i = 0; i < n; ++i) order[pos[cl[i] - 1]++] = i; }
  std::vector<std::vector<int>> owner(nT), loc(nT);
  for (int t = 0; t < nT; ++t) {
    owner[t].assign(nlev[t], -1); loc[t].assign(nlev[t], -1);
    for (int i = 0; i < n; ++i) { int l = codes[t][i], c = cl[i] - 1;
      if (owner[t][l] < 0) owner[t][l] = c; else if (owner[t][l] != c) return Rcpp::List::create(Rcpp::_["crossed"] = t + 1); }
  }
  Mat S(G, p);
  Rcpp::NumericVector Qa(Rcpp::no_init((size_t)p * p * G)), Ka(Rcpp::no_init((size_t)p * p * G));
  int nLow = 0, nDense = 0;
  for (int j = 0; j < G; ++j) {
    const int r0 = start[j], nj = start[j + 1] - r0;
    // local random-effect columns of this cluster
    int qj = 0;
    for (int t = 0; t < nT; ++t) for (int a = r0; a < r0 + nj; ++a) { int l = codes[t][order[a]];
      if (loc[t][l] < 0) { loc[t][l] = qj; qj += kk[t]; } }
    Mat Rj = Mat::Zero(nj, qj), Xj(nj, p); Vec ej(nj);
    for (int a = 0; a < nj; ++a) { int i = order[r0 + a]; Xj.row(a) = X.row(i); ej[a] = e[i];
      for (int t = 0; t < nT; ++t) Rj.block(a, loc[t][codes[t][i]], 1, kk[t]) = XT[t].row(i); }
    for (int t = 0; t < nT; ++t) for (int a = r0; a < r0 + nj; ++a) loc[t][codes[t][order[a]]] = -1;
    Mat Vs, xs, g; Vec es_;
    const int m = qj + p;
    bool low = nj > m;
    if (low) {
      Mat U(nj, m); U << Rj, Xj;
      Eigen::ColPivHouseholderQR<Mat> qr(U);
      qr.setThreshold(1e-12);
      int r = qr.rank();
      // Q'U = R_qr P' (top r rows); Q'e by applying the Householder reflectors: Q is never formed
      Mat Rt = Mat(qr.matrixR().topRows(r)).triangularView<Eigen::Upper>();
      Mat QtU = Rt * qr.colsPermutation().inverse();
      Mat v = QtU.leftCols(qj);
      xs = QtU.rightCols(p);
      Vec he = ej; he.applyOnTheLeft(qr.householderQ().transpose()); es_ = he.head(r);
      Vs = s2 * (Mat::Identity(r, r) + v * v.transpose());
      cr2_core_small(Vs, xs, M, s2 * s2, nj > r, g);
      ++nLow;
    } else {
      Vs = s2 * (Mat::Identity(nj, nj) + Rj * Rj.transpose());
      xs = Xj; es_ = ej;
      cr2_core_small(Vs, xs, M, 0.0, false, g);
      ++nDense;
    }
    S.row(j) = (g.transpose() * es_).transpose();
    Mat Qj = g.transpose() * Vs * g, Kj = xs.transpose() * g;
    std::copy(Qj.data(), Qj.data() + p * p, Qa.begin() + (size_t)j * p * p);
    std::copy(Kj.data(), Kj.data() + p * p, Ka.begin() + (size_t)j * p * p);
  }
  Rcpp::IntegerVector dm = Rcpp::IntegerVector::create(p, p, G);
  Qa.attr("dim") = dm; Ka.attr("dim") = dm;
  return Rcpp::List::create(Rcpp::_["S"] = S, Rcpp::_["Q"] = Qa, Rcpp::_["K"] = Ka,
                            Rcpp::_["n_lowrank"] = nLow, Rcpp::_["n_dense"] = nDense);
}

// Omega_st = tr G(a_s, a_t) and den = sum_{s,t} [tr(G_ss G_tt) + tr(G_st G_st)] for the columns of A.
static void cr2_traces_impl(const double* Qa, const double* Ka, int p, int G, const Mat& M, const Mat& A,
                            Mat& Omega, double& den) {
  const int q = A.cols();
  Omega = Mat::Zero(q, q);
  Mat A1 = Mat::Zero(q, q), A2 = Mat::Zero(q, q), A3 = Mat::Zero(q, q), A4 = Mat::Zero(q, q);
  Mat P = Mat::Zero(p * q, p * q);
  Mat U(p, q), D(q, q), W(q, q);
  for (int j = 0; j < G; ++j) {
    Eigen::Map<const Mat> Qj(Qa + (size_t)j * p * p, p, p), Kj(Ka + (size_t)j * p * p, p, p);
    U.noalias() = Kj * A;
    D.noalias() = A.transpose() * Qj * A;
    W.noalias() = U.transpose() * M * U;
    Omega += D - W;
    for (int s = 0; s < q; ++s) for (int t = 0; t < q; ++t) {
      A1(s, t) += D(s, s) * D(t, t); A2(s, t) += D(s, s) * W(t, t);
      A3(s, t) += D(s, t) * D(s, t); A4(s, t) += D(s, t) * W(s, t);
    }
    Eigen::Map<const Vec> u(U.data(), p * q);
    P.selfadjointView<Eigen::Lower>().rankUpdate(u);
  }
  P.triangularView<Eigen::StrictlyUpper>() = P.transpose();
  // MP_xy = M P_xy for every block
  std::vector<Mat> MP((size_t)q * q);
  for (int s = 0; s < q; ++s) for (int t = 0; t < q; ++t) MP[(size_t)s * q + t] = M * P.block(s * p, t * p, p, p);
  auto trpp = [&](int b, int c, int d, int a) {   // tr(M P_bc M P_da)
    return (MP[(size_t)b * q + c].array() * MP[(size_t)d * q + a].transpose().array()).sum(); };
  den = 0;
  for (int s = 0; s < q; ++s) for (int t = 0; t < q; ++t) {
    den += A1(s, t) - A2(s, t) - A2(t, s) + trpp(s, t, t, s);
    den += A3(s, t) - 2 * A4(s, t) + trpp(t, s, t, s);
  }
}

// [[Rcpp::export]]
Rcpp::List cr2_traces(const Rcpp::NumericVector Qa, const Rcpp::NumericVector Ka, const Eigen::Map<Eigen::MatrixXd> M,
                      const Eigen::Map<Eigen::MatrixXd> A) {
  Rcpp::IntegerVector dm = Qa.attr("dim");
  Mat Om; double den;
  cr2_traces_impl(Qa.begin(), Ka.begin(), dm[0], dm[2], Mat(M), Mat(A), Om, den);
  return Rcpp::List::create(Rcpp::_["Omega"] = Om, Rcpp::_["den"] = den);
}

// Bell-McCaffrey df for each column a = M l of A: tr(G)^2 / ||G||_F^2 = 2 tr(G)^2 / den.
// [[Rcpp::export]]
Rcpp::NumericVector cr2_df_core(const Rcpp::NumericVector Qa, const Rcpp::NumericVector Ka, const Eigen::Map<Eigen::MatrixXd> M,
                                const Eigen::Map<Eigen::MatrixXd> A) {
  Rcpp::IntegerVector dm = Qa.attr("dim");
  const int p = dm[0], G = dm[2], q = A.cols();
  Rcpp::NumericVector out(q);
  Mat Mm(M);
  for (int c = 0; c < q; ++c) {
    // single column: G = diag(dg) - S' M S with s_j = K_j a
    Vec a = A.col(c);
    double tr = 0, sdg2 = 0, sdw = 0; Mat P = Mat::Zero(p, p); Vec s(p), Ms(p);
    for (int j = 0; j < G; ++j) {
      Eigen::Map<const Mat> Qj(Qa.begin() + (size_t)j * p * p, p, p), Kj(Ka.begin() + (size_t)j * p * p, p, p);
      s.noalias() = Kj * a; Ms.noalias() = Mm * s;
      double dg = a.dot(Qj * a), w = s.dot(Ms);
      tr += dg - w; sdg2 += dg * dg; sdw += dg * w;
      P.selfadjointView<Eigen::Lower>().rankUpdate(s);
    }
    P.triangularView<Eigen::StrictlyUpper>() = P.transpose();
    Mat MP = Mm * P;
    double n2 = sdg2 - 2 * sdw + (MP.array() * MP.transpose().array()).sum();
    out[c] = tr * tr / n2;
  }
  return out;
}

// CR2 with a general working covariance inside each cluster, Phi_j = diag(v_j) + R_j R_j' (R_j the random-effect
// columns of the terms nested in the cluster, rows already scaled), for non-gaussian models on the response scale
// (Pustejovsky and Tipton 2018): W_j = Phi_j^-1, M = (sum_j X_j' W_j X_j)^-1, A_j = D_j' B_j^{-1/2} D_j with
// Phi_j = D_j' D_j and B_j = D_j (Phi_j - X_j M X_j') D_j' (the cluster block of (I - H) Phi (I - H)' when W = Phi^-1).
// Returns the rows e_j' A_j W_j X_j (S), Q_j = g' Phi_j g and K_j = X_j' g with g = A_j W_j X_j, and M.
// [[Rcpp::export]]
Rcpp::List cr2_work_core(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> e, const Eigen::Map<Eigen::VectorXd> v,
                         const Rcpp::IntegerVector cl, int G, const Rcpp::List codesL, const Rcpp::List RL) {
  const int n = X.rows(), p = X.cols(), nT = codesL.size();
  std::vector<Rcpp::IntegerVector> codes(nT);
  std::vector<Eigen::Map<Mat>> RT; std::vector<int> kk(nT), nlev(nT);
  for (int t = 0; t < nT; ++t) {
    codes[t] = codesL[t]; Rcpp::NumericMatrix rm = RL[t];
    RT.emplace_back(rm.begin(), rm.nrow(), rm.ncol()); kk[t] = rm.ncol();
    int mxl = 0; for (int i = 0; i < n; ++i) mxl = std::max(mxl, (int)codes[t][i]);
    nlev[t] = mxl + 1;
  }
  std::vector<int> start(G + 1, 0), order(n);
  for (int i = 0; i < n; ++i) start[cl[i]]++;
  for (int j = 0; j < G; ++j) start[j + 1] += start[j];
  { std::vector<int> pos(start.begin(), start.end() - 1); for (int i = 0; i < n; ++i) order[pos[cl[i] - 1]++] = i; }
  std::vector<std::vector<int>> loc(nT);
  for (int t = 0; t < nT; ++t) loc[t].assign(nlev[t], -1);
  // per-cluster working covariance and design
  std::vector<Mat> Phi(G), Xc(G); std::vector<Vec> ec(G);
  Mat XWX = Mat::Zero(p, p);
  for (int j = 0; j < G; ++j) {
    const int r0 = start[j], nj = start[j + 1] - r0;
    int qj = 0;
    for (int t = 0; t < nT; ++t) for (int a = r0; a < r0 + nj; ++a) { const int l = codes[t][order[a]]; if (loc[t][l] < 0) { loc[t][l] = qj; qj += kk[t]; } }
    Mat Rj = Mat::Zero(nj, qj); Xc[j].resize(nj, p); ec[j].resize(nj); Vec vj(nj);
    for (int a = 0; a < nj; ++a) { const int i = order[r0 + a]; Xc[j].row(a) = X.row(i); ec[j][a] = e[i]; vj[a] = v[i];
      for (int t = 0; t < nT; ++t) Rj.block(a, loc[t][codes[t][i]], 1, kk[t]) = RT[t].row(i); }
    for (int t = 0; t < nT; ++t) for (int a = r0; a < r0 + nj; ++a) loc[t][codes[t][order[a]]] = -1;
    Phi[j] = Rj * Rj.transpose(); Phi[j].diagonal() += vj;
    Eigen::LLT<Mat> llt(Phi[j]);
    XWX += Xc[j].transpose() * llt.solve(Xc[j]);
  }
  const Mat M = Eigen::LLT<Mat>(XWX).solve(Mat::Identity(p, p));
  Mat S(G, p);
  Rcpp::NumericVector Qa(Rcpp::no_init((size_t)p * p * G)), Ka(Rcpp::no_init((size_t)p * p * G));
  for (int j = 0; j < G; ++j) {
    Mat g; cr2_core_small(Phi[j], Xc[j], M, 0.0, false, g);
    S.row(j) = (g.transpose() * ec[j]).transpose();
    const Mat Qj = g.transpose() * Phi[j] * g, Kj = Xc[j].transpose() * g;
    std::copy(Qj.data(), Qj.data() + p * p, Qa.begin() + (size_t)j * p * p);
    std::copy(Kj.data(), Kj.data() + p * p, Ka.begin() + (size_t)j * p * p);
  }
  Rcpp::IntegerVector dm = Rcpp::IntegerVector::create(p, p, G);
  Qa.attr("dim") = dm; Ka.attr("dim") = dm;
  return Rcpp::List::create(Rcpp::_["S"] = S, Rcpp::_["Q"] = Qa, Rcpp::_["K"] = Ka, Rcpp::_["M"] = M);
}

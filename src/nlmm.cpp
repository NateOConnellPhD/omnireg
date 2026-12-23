// Gauss-Newton step of penalized nonlinear least squares (the PNLS step of Lindstrom and Bates 1990) for a
// nonlinear mixed model with one grouping factor: the least-squares solution of
//   [ X    Z~ ] [d beta]   [ y - f ]
//   [ 0    I  ] [d u   ] ~ [  -u   ]
// where Z~ (n x Gq) holds each row's q columns Z T in its group's block. The block structure is used: each group's
// (n_g + q) x q block [Z~_g; I] is reduced by its own Householder QR, which leaves an n x p least-squares problem
// for d beta, and each group's d u_g follows by back-substitution. The cost is linear in n and G (a dense QR of the
// stacked system costs n (p + Gq)^2) and the solution is the same least-squares solution.
#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

// [[Rcpp::export]]
Eigen::VectorXd pnls_step_cpp(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::MatrixXd> ZT, Rcpp::IntegerVector codes,
                              int G, const Eigen::Map<Eigen::VectorXd> r, const Eigen::Map<Eigen::MatrixXd> U) {
  const int n = X.rows(), p = X.cols(), q = ZT.cols();
  if (ZT.rows() != n || r.size() != n || codes.size() != n || U.rows() != G || U.cols() != q) Rcpp::stop("pnls_step_cpp: dimensions");
  // rows of each group (counting sort)
  std::vector<int> start(G + 1, 0);
  for (int i = 0; i < n; ++i) { const int g = codes[i]; if (g < 0 || g >= G) Rcpp::stop("pnls_step_cpp: group code"); ++start[g + 1]; }
  for (int g = 0; g < G; ++g) start[g + 1] += start[g];
  std::vector<int> rows(n), fill(start.begin(), start.end() - 1);
  for (int i = 0; i < n; ++i) rows[fill[codes[i]]++] = i;
  Mat Xr(n, p); Vec rr(n);                       // the reduced problem for d beta
  std::vector<Mat> Rg(G), Tg(G);                 // each group's triangular factor and the top rows of Q' [X r]
  int pos = 0;
  for (int g = 0; g < G; ++g) {
    const int ng = start[g + 1] - start[g];
    Mat M(ng + q, q), B(ng + q, p + 1);
    for (int k = 0; k < ng; ++k) { const int i = rows[start[g] + k];
      M.row(k) = ZT.row(i); B.row(k).head(p) = X.row(i); B(k, p) = r[i]; }
    M.bottomRows(q).setIdentity(); B.bottomRows(q).setZero(); B.bottomRows(q).col(p) = -U.row(g).transpose();
    Eigen::HouseholderQR<Mat> qr(M);
    B.applyOnTheLeft(qr.householderQ().adjoint());
    Rg[g] = qr.matrixQR().topRows(q).triangularView<Eigen::Upper>();
    Tg[g] = B.topRows(q);
    Xr.middleRows(pos, ng) = B.block(q, 0, ng, p); rr.segment(pos, ng) = B.block(q, p, ng, 1);
    pos += ng;
  }
  // d beta: column-pivoted QR; columns beyond the numerical rank get 0 (as qr.coef's NA set to 0)
  Eigen::ColPivHouseholderQR<Mat> cq(Xr);
  cq.setThreshold(1e-7);
  Vec db = Vec::Zero(p);
  const int rk = cq.rank();
  if (rk == p) db = cq.solve(rr);
  else if (rk > 0) {
    Vec qtr = cq.householderQ().adjoint() * rr;
    Mat R1 = cq.matrixQR().topLeftCorner(rk, rk).triangularView<Eigen::Upper>();
    Vec z = R1.triangularView<Eigen::Upper>().solve(qtr.head(rk));
    for (int j = 0; j < rk; ++j) db[cq.colsPermutation().indices()[j]] = z[j];
  }
  Vec st(p + (size_t)G * q); st.head(p) = db;
  for (int g = 0; g < G; ++g) {
    Vec rhs = Tg[g].col(p) - Tg[g].leftCols(p) * db;
    st.segment(p + (size_t)g * q, q) = Rg[g].triangularView<Eigen::Upper>().solve(rhs);
  }
  return st;
}

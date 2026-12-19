// Sparse matrices passed from R as list(i, j, x, n): 1-based row and column indices and values of an n x n matrix
// (omnireg's own triplet form, so no sparse-matrix package is needed on the R side).
#ifndef OMNI_SP_H
#define OMNI_SP_H
#include <RcppEigen.h>
inline Eigen::SparseMatrix<double> sp_from_list(SEXP s) {
  Rcpp::List L(s);
  Rcpp::IntegerVector i = L["i"], j = L["j"]; Rcpp::NumericVector x = L["x"]; const int n = Rcpp::as<int>(L["n"]);
  std::vector<Eigen::Triplet<double>> tr; tr.reserve(x.size());
  for (R_xlen_t a = 0; a < x.size(); ++a) tr.emplace_back(i[a] - 1, j[a] - 1, x[a]);
  Eigen::SparseMatrix<double> M(n, n); M.setFromTriplets(tr.begin(), tr.end()); M.makeCompressed();
  return M;
}
#endif

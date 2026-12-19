// Dense linear algebra for the mixed-model engine: each routine calls the BLAS/LAPACK that R links, or Eigen's own
// blocked kernels, whichever is faster on this machine. R's reference BLAS (the default on macOS and Windows) runs
// matrix products several times slower than Eigen; an optimized BLAS (OpenBLAS, Accelerate, MKL) is as fast or faster.
// The choice is made once per session by timing one matrix product both ways (la_probe), and can be forced from R
// with options(omnireg.blas = "blas" | "eigen").
#ifndef OMNI_LA_H
#define OMNI_LA_H

#include <RcppEigen.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <chrono>
#ifndef FCONE
#define FCONE
#endif

namespace omnila {

typedef Eigen::MatrixXd Mat;

// -1 not yet decided, 0 Eigen, 1 BLAS/LAPACK
inline int& mode() { static int m = -1; return m; }

inline void probe() {
  const int n = 256;
  Mat A(n, n), B(n, n), C(n, n);                  // fixed values (no random number generator)
  for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) { A(i, j) = ((i * 31 + j * 17) % 97) / 97.0 - 0.5; B(i, j) = ((i * 13 + j * 29) % 89) / 89.0 - 0.5; }
  typedef std::chrono::steady_clock clk;
  double tb = 1e300, te = 1e300;
  for (int rep = 0; rep < 2; ++rep) {
    double one = 1.0, zero = 0.0; int nn = n;
    auto t0 = clk::now();
    F77_CALL(dgemm)("N", "N", &nn, &nn, &nn, &one, A.data(), &nn, B.data(), &nn, &zero, C.data(), &nn FCONE FCONE);
    auto t1 = clk::now();
    C.noalias() = A * B;
    auto t2 = clk::now();
    tb = std::min(tb, std::chrono::duration<double>(t1 - t0).count());
    te = std::min(te, std::chrono::duration<double>(t2 - t1).count());
  }
  mode() = tb <= te ? 1 : 0;
}
inline bool blas() { if (mode() < 0) probe(); return mode() == 1; }

// C = op(A) op(B)
inline void gemm(bool ta, bool tb, const Mat& A, const Mat& B, Mat& C) {
  const int m = ta ? A.cols() : A.rows(), kk = ta ? A.rows() : A.cols(), nn = tb ? B.rows() : B.cols();
  if ((double)m * nn * kk < 4096.0 || !blas()) {
    if (!ta && !tb) C.noalias() = A * B; else if (ta && !tb) C.noalias() = A.transpose() * B;
    else if (!ta && tb) C.noalias() = A * B.transpose(); else C.noalias() = A.transpose() * B.transpose();
    return; }
  C.resize(m, nn); double one = 1.0, zero = 0.0; int lda = A.rows(), ldb = B.rows(), ldc = m;
  F77_CALL(dgemm)(ta ? "T" : "N", tb ? "T" : "N", &m, &nn, &kk, &one, A.data(), &lda, B.data(), &ldb, &zero, C.data(), &ldc FCONE FCONE);
}

// lower triangle of C <- alpha op(A) op(A)' + beta C, op(A) = A ("N", n x k) or A' ("T", A is k x n); C is n x n
inline void syrk(bool trans, int n, int k, double alpha, const double* A, int lda, double beta, double* C, int ldc) {
  if (n == 0) return;
  if (blas()) {
    F77_CALL(dsyrk)("L", trans ? "T" : "N", &n, &k, &alpha, A, &lda, &beta, C, &ldc FCONE FCONE);
    return; }
  Eigen::Map<Mat, 0, Eigen::OuterStride<>> Cm(C, n, n, Eigen::OuterStride<>(ldc));
  if (beta == 0.0) Cm.triangularView<Eigen::Lower>().setZero();
  else if (beta != 1.0) Cm.triangularView<Eigen::Lower>() *= beta;
  if (k == 0) return;
  if (trans) { Eigen::Map<const Mat, 0, Eigen::OuterStride<>> Am(A, k, n, Eigen::OuterStride<>(lda)); Cm.selfadjointView<Eigen::Lower>().rankUpdate(Am.transpose(), alpha); }
  else { Eigen::Map<const Mat, 0, Eigen::OuterStride<>> Am(A, n, k, Eigen::OuterStride<>(lda)); Cm.selfadjointView<Eigen::Lower>().rankUpdate(Am, alpha); }
}

// Cholesky factor in the lower triangle of the n x n matrix S (upper triangle untouched); info != 0 on failure
inline int potrf(Mat& S) {
  int n = S.rows(), info = 0;
  if (n == 0) return 0;
  if (blas()) { F77_CALL(dpotrf)("L", &n, S.data(), &n, &info FCONE); return info; }
  Eigen::LLT<Eigen::Ref<Mat>, Eigen::Lower> llt(S);
  return llt.info() == Eigen::Success ? 0 : 1;
}

// B <- L^{-1} B (trans false) or L^{-T} B (trans true), L the lower triangle of Lf
inline void trsm(const Mat& Lf, bool trans, Mat& B) {
  int n = Lf.rows(), m = B.cols();
  if (n == 0 || m == 0) return;
  if (blas()) { double one = 1.0;
    F77_CALL(dtrsm)("L", "L", trans ? "T" : "N", "N", &n, &m, &one, Lf.data(), &n, B.data(), &n FCONE FCONE FCONE FCONE); return; }
  if (trans) Lf.triangularView<Eigen::Lower>().transpose().solveInPlace(B); else Lf.triangularView<Eigen::Lower>().solveInPlace(B);
}

// B <- (L L')^{-1} B from the factor in the lower triangle of Lf
inline void potrs(const Mat& Lf, Mat& B) {
  int n = Lf.rows(), m = B.cols(), info = 0;
  if (n == 0 || m == 0) return;
  if (blas()) { F77_CALL(dpotrs)("L", &n, &m, Lf.data(), &n, B.data(), &n, &info FCONE); return; }
  Lf.triangularView<Eigen::Lower>().solveInPlace(B); Lf.triangularView<Eigen::Lower>().transpose().solveInPlace(B);
}

// lower triangle of Mi <- (L L')^{-1}, Mi holding the factor L in its lower triangle on entry (upper triangle undefined on exit)
inline int potri(Mat& Mi) {
  int n = Mi.rows(), info = 0;
  if (n == 0) return 0;
  if (blas()) { F77_CALL(dpotri)("L", &n, Mi.data(), &n, &info FCONE); return info; }
  Mat Li = Mat::Identity(n, n); Mi.triangularView<Eigen::Lower>().solveInPlace(Li);     // L^{-1}, lower triangular
  Mi.triangularView<Eigen::Lower>().setZero();
  Mi.selfadjointView<Eigen::Lower>().rankUpdate(Li.transpose());                     // L^{-T} L^{-1}
  return 0;
}

} // namespace omnila

#endif

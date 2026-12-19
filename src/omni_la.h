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

// Weighted cross-products over rows, S = X' diag(w) X (full, symmetric) and, for nv > 0, G = X' V (V is n x nv):
// one pass over X in row blocks of 128 (each block scaled by sqrt|w| into cache and added with a rank-k update;
// rows with negative weight go to a second block that is subtracted). The rows are split into a fixed number of
// chunks that depends on n and p only, so the result does not depend on the number of threads; the chunks' partial
// sums are added in chunk order.
inline void wcross(const double* X, int ldx, int n, int p, const double* w, const double* V, int ldv, int nv,
                   Mat& S, Mat* G, int nthreads) {
  S.setZero(p, p); if (G) G->setZero(p, nv);
  if (n == 0 || p == 0) return;
  const double cap = 3.3e7 / std::max(1.0, (double)p * p);
  int nck = std::max(1, std::min({64, n / 4096, (int)cap}));
  std::vector<Mat> Sc(nck), Gc(G ? nck : 0);
  const int B = 128;
#ifdef _OPENMP
#pragma omp parallel for num_threads(std::max(1, std::min(nthreads, nck))) schedule(dynamic, 1)
#endif
  for (int c = 0; c < nck; ++c) {
    const int r0 = (int)((long long)n * c / nck), r1 = (int)((long long)n * (c + 1) / nck);
    Mat& Sl = Sc[c]; Sl.setZero(p, p); if (G) Gc[c].setZero(p, nv);
    Mat Yp(B, p), Yn(B, p);
    for (int b0 = r0; b0 < r1; b0 += B) {
      const int nb = std::min(B, r1 - b0); int np_ = 0, nn_ = 0;
      int idxp[B], idxn[B]; double sp[B], sn[B];
      for (int i = 0; i < nb; ++i) { const double wi = w[b0 + i];
        if (wi > 0) { idxp[np_] = b0 + i; sp[np_++] = std::sqrt(wi); } else if (wi < 0) { idxn[nn_] = b0 + i; sn[nn_++] = std::sqrt(-wi); } }
      for (int j = 0; j < p; ++j) { const double* xc = X + (size_t)j * ldx;
        double* yp = Yp.data() + (size_t)j * B; for (int a = 0; a < np_; ++a) yp[a] = sp[a] * xc[idxp[a]];
        if (nn_) { double* yn = Yn.data() + (size_t)j * B; for (int a = 0; a < nn_; ++a) yn[a] = sn[a] * xc[idxn[a]]; } }
      if (np_) syrk(true, p, np_, 1.0, Yp.data(), B, 1.0, Sl.data(), p);
      if (nn_) syrk(true, p, nn_, -1.0, Yn.data(), B, 1.0, Sl.data(), p);
      if (G) { Mat& Gl = Gc[c];
        for (int j = 0; j < p; ++j) { const double* xc = X + (size_t)j * ldx + b0;
          for (int v = 0; v < nv; ++v) { const double* vc = V + (size_t)v * ldv + b0; double acc = 0;
            for (int i = 0; i < nb; ++i) acc += xc[i] * vc[i];
            Gl(j, v) += acc; } } }
    }
  }
  for (int c = 0; c < nck; ++c) { S += Sc[c]; if (G) *G += Gc[c]; }
  for (int j = 1; j < p; ++j) for (int i = 0; i < j; ++i) S(i, j) = S(j, i);
}

} // namespace omnila

#endif

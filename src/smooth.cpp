// Smoothing-basis kernels: thin plate regression splines (Wood 2003), Duchon splines (Duchon 1977; Miller &
// Wood 2014) and Gaussian-process smooths (Kammann & Wand 2003): the knot kernel matrix, its leading
// eigenpairs by block Lanczos, and the basis at data rows (radial part times the knot weights plus the
// polynomial part), threaded over fixed row blocks so the result does not depend on the number of threads.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <cstring>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Map;

namespace {

// radial function of the squared distance s = r^2
//   type 0: c r^p (p odd or fractional), type 1: c r^p log r (p even), type 2: GP correlation at r / rho,
//   type 3: kernel on the sphere (points as unit vectors, so s = 2 - 2 cos angle)
// integer powers are products and the log is taken of s, so no pow() or sqrt() is spent where it is not needed
struct Kernel {
  int type, sub; double c, p;
  int ip; bool odd, integer;
  Kernel(int type_, int sub_, double c_, double p_) : type(type_), sub(sub_), c(c_), p(p_) {
    integer = std::abs(p - std::round(p)) < 1e-12; ip = (int)std::round(p); odd = integer && (ip % 2 != 0);
  }
  static inline double ipow(double x, int e) { double r = 1.0; while (e > 0) { if (e & 1) r *= x; x *= x; e >>= 1; } return r; }
  // dilogarithm on [0, 1]: power series below 1/2, Euler's reflection above
  static double li2(double x) {
    if (x <= 0) return 0.0;
    if (x >= 1) return 1.6449340668482264;
    auto ser = [](double u) { double t = u, sum = 0; for (int k = 1; k <= 200; ++k) { sum += t / ((double)k * k); t *= u; if (t < 1e-18) break; } return sum; };
    if (x <= 0.5) return ser(x);
    return 1.6449340668482264 - std::log(x) * std::log1p(-x) - ser(1.0 - x);
  }
  // kernels on the sphere at cosine z of the angle between two points:
  //   m = 0: the second-order spline (Wendelberger 1981): sum_l (2l+1)/(l(l+1))^2 P_l(z) = 1 - pi^2/6 + Li2((1+z)/2)
  //   m > 0: Wahba's (1981) pseudo-spline q_m(z) / m! - 1 / (m+1)!, q_m(z) = int_0^1 (1-h)^m (1 - 2hz + h^2)^{-1/2} dh,
  //          penalty order (m+2)/2 (the additive constant matters once the basis is truncated),
  //          by the binomial expansion of (1-h)^m and the recurrence of I_j = int_0^1 h^j / R(h) dh
  static double sphere(double z, int m) {
    if (z > 1) z = 1; if (z < -1) z = -1;
    if (m == 0) return 1.0 - 1.6449340668482264 + li2(0.5 * (1.0 + z));
    double fm = 1.0; for (int j = 2; j <= m; ++j) fm *= j;          // m!
    if (1.0 - z < 1e-13) return (1.0 / m) / fm - 1.0 / (fm * (m + 1));
    long double R1 = std::sqrt(2.0L - 2.0L * z), zz = z;
    std::vector<long double> I(m + 1);
    I[0] = std::log1p(std::sqrt(2.0L / (1.0L - zz)));
    if (m >= 1) I[1] = R1 - 1.0L + zz * I[0];
    for (int j = 2; j <= m; ++j) I[j] = (R1 + (2.0L * j - 1.0L) * zz * I[j - 1] - (j - 1.0L) * I[j - 2]) / j;
    long double q = 0, b = 1;
    for (int j = 0; j <= m; ++j) { q += ((j % 2) ? -b : b) * I[j]; b = b * (m - j) / (j + 1); }
    return (double)(q / fm - 1.0 / (fm * (m + 1)));           // Wahba's q_m / m! - 1 / (m + 1)!
  }
  inline double operator()(double s) const {
    if (type == 0) {
      if (s <= 0) return 0.0;
      if (odd) return c * ipow(s, (ip - 1) / 2) * std::sqrt(s);
      if (integer) return c * ipow(s, ip / 2);
      return c * std::pow(s, 0.5 * p);
    }
    if (type == 1) return s <= 0 ? 0.0 : 0.5 * c * ipow(s, ip / 2) * std::log(s);
    if (type == 3) return c * sphere(1.0 - 0.5 * s, sub);
    double a = std::sqrt(s) / c;
    switch (sub) {
    case 1: return a >= 1 ? 0.0 : 1.0 - 1.5 * a + 0.5 * a * a * a;              // spherical
    case 2: return std::exp(-std::pow(a, p));                                     // power exponential
    case 3: return (1.0 + a) * std::exp(-a);                                      // Matern 3/2
    case 4: return (1.0 + a + a * a / 3.0) * std::exp(-a);                        // Matern 5/2
    default: return (1.0 + a + 0.4 * a * a + a * a * a / 15.0) * std::exp(-a);   // Matern 7/2
    }
  }
};

inline double dist2_rows(const double* A, size_t lda, size_t i, const double* B, size_t ldb, size_t j, int d) {
  double s = 0;
  for (int v = 0; v < d; ++v) { double t = A[i + v * lda] - B[j + v * ldb]; s += t * t; }
  return s;
}

int nthreads_of(int nt) {
#ifdef _OPENMP
  return std::max(1, nt);
#else
  (void)nt; return 1;
#endif
}

}  // namespace

// kernel matrix K[i, j] = kernel(|A_i - B_j|)
// [[Rcpp::export]]
Eigen::MatrixXd sl_kernel_cpp(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, int type, int sub, double c, double p, int nthreads = 1) {
  Kernel K(type, sub, c, p);
  const int na = A.rows(), nb = B.rows(), d = A.cols();
  MatrixXd out(na, nb);
  const double* a = A.data(); const double* b = B.data();
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
  for (int j = 0; j < nb; ++j)
    for (int i = 0; i < na; ++i) out(i, j) = K(dist2_rows(a, na, i, b, nb, j, d));
  return out;
}

// basis at data rows: X = K(x, knots) W + T(x) Wt, where T holds the monomials x^pw (pw: M x d powers)
// [[Rcpp::export]]
Eigen::MatrixXd sl_radial_design_cpp(const Eigen::MatrixXd& x, const Eigen::MatrixXd& knots, const Eigen::MatrixXd& W, const Eigen::MatrixXd& Wt,
                                     const Eigen::MatrixXi& pw, int type, int sub, double c, double p, int nthreads = 1) {
  Kernel K(type, sub, c, p);
  const int n = x.rows(), nk = knots.rows(), d = x.cols(), k = W.cols(), M = pw.rows();
  MatrixXd X(n, k);
  const int bs = 128, nblk = (n + bs - 1) / bs;
  const double* xa = x.data(); const double* ka = knots.data();
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(dynamic, 1)
  for (int b = 0; b < nblk; ++b) {
    const int r0 = b * bs, nr = std::min(bs, n - r0);
    MatrixXd E(nr, nk);
    for (int j = 0; j < nk; ++j)
      for (int i = 0; i < nr; ++i) E(i, j) = K(dist2_rows(xa, n, r0 + i, ka, nk, j, d));
    MatrixXd blk = E * W;
    if (M > 0) {
      MatrixXd T(nr, M);
      for (int l = 0; l < M; ++l)
        for (int i = 0; i < nr; ++i) {
          double t = 1.0;
          for (int v = 0; v < d; ++v) for (int e = 0; e < pw(l, v); ++e) t *= xa[r0 + i + (size_t)v * n];
          T(i, l) = t;
        }
      blk.noalias() += T * Wt;
    }
    X.middleRows(r0, nr) = blk;
  }
  return X;
}

// one-dimensional radial part c sum_j |x - u_j|^p W_j for odd integer p, in O((n + nk) log nk + n k p) by
// prefix moments of the sorted knots: sum_{u_j < x} (x - u_j)^p W_j expanded binomially. Coordinates are
// scaled to [-1, 1] first so the expansion does not lose accuracy to large magnitudes.
// [[Rcpp::export]]
Eigen::MatrixXd sl_radial1_cpp(const Eigen::VectorXd& x, const Eigen::VectorXd& u, const Eigen::MatrixXd& W, double c, int p, int nthreads = 1) {
  const int n = x.size(), nk = u.size(), k = W.cols();
  std::vector<int> o(nk); for (int j = 0; j < nk; ++j) o[j] = j;
  std::sort(o.begin(), o.end(), [&](int a, int b) { return u[a] < u[b]; });
  double cen = 0.5 * (u.maxCoeff() + u.minCoeff()), sc = 0.5 * (u.maxCoeff() - u.minCoeff());
  for (int i = 0; i < n; ++i) sc = std::max(sc, std::abs(x[i] - cen));
  if (sc <= 0) sc = 1;
  std::vector<double> us(nk); for (int j = 0; j < nk; ++j) us[j] = (u[o[j]] - cen) / sc;
  // prefix moments P[q](t, col) = sum_{j < t} (-u_j)^q W_j
  std::vector<MatrixXd> P(p + 1, MatrixXd::Zero(nk + 1, k));
  for (int t = 0; t < nk; ++t) {
    double mu = 1.0;
    for (int q = 0; q <= p; ++q) { P[q].row(t + 1) = P[q].row(t) + mu * W.row(o[t]); mu *= -us[t]; }
  }
  std::vector<double> binom(p + 1, 1.0);
  for (int q = 1; q <= p; ++q) binom[q] = binom[q - 1] * (p - q + 1) / q;
  const double scp = c * std::pow(sc, p);
  MatrixXd X(n, k);
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
  for (int i = 0; i < n; ++i) {
    double xs = (x[i] - cen) / sc;
    int t = std::lower_bound(us.begin(), us.end(), xs) - us.begin();
    std::vector<double> xp(p + 1, 1.0); for (int q = 1; q <= p; ++q) xp[q] = xp[q - 1] * xs;
    for (int col = 0; col < k; ++col) {
      double left = 0, all = 0;
      for (int q = 0; q <= p; ++q) { double cf = binom[q] * xp[p - q]; left += cf * P[q](t, col); all += cf * P[q](nk, col); }
      X(i, col) = scp * (2.0 * left - all);
    }
  }
  return X;
}

// leading k eigenpairs (largest |lambda|) of the symmetric matrix A by block Lanczos with full
// reorthogonalization and Rayleigh-Ritz on the whole Krylov basis. Blocks of size b keep eigenvalues of
// multiplicity up to b (symmetric knot layouts) apart. Stops when every wanted Ritz pair has residual
// below tol * |lambda_1|; falls back to the dense solver when the basis would be large.
// [[Rcpp::export]]
Rcpp::List sl_top_eigen_cpp(const Eigen::MatrixXd& A, int k, int b = 8, double tol = 1e-12, int nthreads = 1) {
  const int n = A.rows();
  auto dense = [&]() {
    Eigen::SelfAdjointEigenSolver<MatrixXd> es(A);
    std::vector<int> o(n); for (int i = 0; i < n; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](int a, int c) { return std::abs(es.eigenvalues()[a]) > std::abs(es.eigenvalues()[c]); });
    VectorXd val(k); MatrixXd vec(n, k);
    for (int j = 0; j < k; ++j) { val[j] = es.eigenvalues()[o[j]]; vec.col(j) = es.eigenvectors().col(o[j]); }
    return Rcpp::List::create(Rcpp::Named("values") = val, Rcpp::Named("vectors") = vec, Rcpp::Named("dim") = n);
  };
  if (n <= std::max(400, 3 * k)) return dense();
  b = std::max(1, std::min(b, k));
  const int maxdim = std::min(n, std::max(6 * k + 4 * b, 300));
  MatrixXd V(n, maxdim), AV(n, maxdim);
  // deterministic start block (SplitMix64 normals)
  uint64_t s = 0x9E3779B97F4A7C15ULL;
  auto unif = [&]() { s += 0x9E3779B97F4A7C15ULL; uint64_t z = s; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
                      z ^= (z >> 31); return ((z >> 11) + 0.5) * (1.0 / 9007199254740992.0); };
  MatrixXd Q(n, b);
  for (int j = 0; j < b; ++j) for (int i = 0; i < n; ++i) Q(i, j) = std::sqrt(-2 * std::log(unif())) * std::cos(6.283185307179586 * unif());
  int m = 0;
  VectorXd val; MatrixXd vec;
  while (true) {
    // orthogonalize the new block against the basis (twice) and within itself
    for (int pass = 0; pass < 2; ++pass) if (m > 0) Q -= V.leftCols(m) * (V.leftCols(m).transpose() * Q);
    Eigen::HouseholderQR<MatrixXd> qr(Q);
    MatrixXd Qo = qr.householderQ() * MatrixXd::Identity(n, Q.cols());
    VectorXd rd = qr.matrixQR().diagonal().cwiseAbs();
    int nb = 0;
    for (int j = 0; j < Q.cols(); ++j) if (rd[j] > 1e-10 * std::max(1.0, rd.maxCoeff())) ++nb;
    if (nb == 0 || m + nb > maxdim) { if (m < k) return dense(); break; }
    int add = std::min(nb, maxdim - m);
    V.middleCols(m, add) = Qo.leftCols(add);
    {
      MatrixXd blk(n, add);
      const int nbl = (add + 0);
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
      for (int j = 0; j < nbl; ++j) blk.col(j) = A * V.col(m + j);
      AV.middleCols(m, add) = blk;
    }
    m += add;
    if (m >= k + b) {
      MatrixXd H = V.leftCols(m).transpose() * AV.leftCols(m);
      H = 0.5 * (H + H.transpose());
      Eigen::SelfAdjointEigenSolver<MatrixXd> es(H);
      std::vector<int> o(m); for (int i = 0; i < m; ++i) o[i] = i;
      std::stable_sort(o.begin(), o.end(), [&](int a, int c) { return std::abs(es.eigenvalues()[a]) > std::abs(es.eigenvalues()[c]); });
      val.resize(k); MatrixXd S(m, k);
      for (int j = 0; j < k; ++j) { val[j] = es.eigenvalues()[o[j]]; S.col(j) = es.eigenvectors().col(o[j]); }
      vec = V.leftCols(m) * S;
      MatrixXd R = AV.leftCols(m) * S - vec * val.asDiagonal();
      double worst = 0; for (int j = 0; j < k; ++j) worst = std::max(worst, R.col(j).norm());
      if (worst <= tol * std::abs(val[0])) break;
      if (m + b > maxdim) { if (worst > 1e-8 * std::abs(val[0])) return dense(); break; }
    }
    Q = AV.middleCols(m - add, add);
  }
  for (int j = 0; j < k; ++j) { int im = 0; vec.col(j).cwiseAbs().maxCoeff(&im); if (vec(im, j) < 0) vec.col(j) *= -1; }
  return Rcpp::List::create(Rcpp::Named("values") = val, Rcpp::Named("vectors") = vec, Rcpp::Named("dim") = m);
}

// nearest-data distance test for plotting grids: bucket the data in a square grid of cell size dist, so each
// node only looks at the 3 x 3 cells around it
// [[Rcpp::export]]
Rcpp::LogicalVector sl_too_far_cpp(const Rcpp::NumericVector& gx, const Rcpp::NumericVector& gy, const Rcpp::NumericVector& dx,
                                   const Rcpp::NumericVector& dy, double dist) {
  const int ng = gx.size(), nd = dx.size();
  Rcpp::LogicalVector out(ng, true);
  if (nd == 0) return out;
  double h = std::max(dist, 1e-12);
  double x0 = *std::min_element(dx.begin(), dx.end()), y0 = *std::min_element(dy.begin(), dy.end());
  double x1 = *std::max_element(dx.begin(), dx.end()), y1 = *std::max_element(dy.begin(), dy.end());
  long nx = std::min<long>(4096, (long)std::floor((x1 - x0) / h) + 1), ny = std::min<long>(4096, (long)std::floor((y1 - y0) / h) + 1);
  double hx = (x1 - x0) / nx + 1e-300, hy = (y1 - y0) / ny + 1e-300;
  if (hx < h) hx = h; if (hy < h) hy = h;
  nx = (long)std::floor((x1 - x0) / hx) + 1; ny = (long)std::floor((y1 - y0) / hy) + 1;
  std::vector<int> cnt(nx * ny + 1, 0), idx(nd);
  auto cell = [&](double x, double y) { long i = (long)std::floor((x - x0) / hx), j = (long)std::floor((y - y0) / hy);
                                        i = std::max(0L, std::min(nx - 1, i)); j = std::max(0L, std::min(ny - 1, j)); return j * nx + i; };
  for (int i = 0; i < nd; ++i) cnt[cell(dx[i], dy[i]) + 1]++;
  for (long c = 0; c < nx * ny; ++c) cnt[c + 1] += cnt[c];
  std::vector<int> fill(cnt.begin(), cnt.end() - 1);
  for (int i = 0; i < nd; ++i) idx[fill[cell(dx[i], dy[i])]++] = i;
  const double d2 = dist * dist;
  for (int g = 0; g < ng; ++g) {
    long ci = (long)std::floor((gx[g] - x0) / hx), cj = (long)std::floor((gy[g] - y0) / hy);
    bool far = true;
    for (long j = cj - 1; j <= cj + 1 && far; ++j) {
      if (j < 0 || j >= ny) continue;
      for (long i = ci - 1; i <= ci + 1 && far; ++i) {
        if (i < 0 || i >= nx) continue;
        long c = j * nx + i;
        for (int t = cnt[c]; t < cnt[c + 1]; ++t) { double a = gx[g] - dx[idx[t]], b = gy[g] - dy[idx[t]]; if (a * a + b * b <= d2) { far = false; break; } }
      }
    }
    out[g] = far;
  }
  return out;
}

// cubic regression spline basis (values at the knots as coefficients; F maps them to second derivatives at the
// knots), linear beyond the end knots; cyclic version wraps x into the period. One pass per column.
// [[Rcpp::export]]
Eigen::MatrixXd sl_cr_X_cpp(const Eigen::VectorXd& x, const Eigen::VectorXd& kn, const Eigen::MatrixXd& F, bool cyclic, int nthreads = 1) {
  const int n = x.size(), nk = kn.size(), k = F.cols();
  std::vector<int> jj(n); std::vector<double> am(n), ap(n), cm(n), cp(n); std::vector<signed char> side(n, 0);
  std::vector<double> h(nk - 1); for (int j = 0; j < nk - 1; ++j) h[j] = kn[j + 1] - kn[j];
  const double P = kn[nk - 1] - kn[0];
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
  for (int i = 0; i < n; ++i) {
    double xi = x[i];
    if (cyclic) { xi = kn[0] + std::fmod(xi - kn[0], P); if (xi < kn[0]) xi += P; }
    if (!cyclic && xi < kn[0]) { side[i] = -1; jj[i] = 0; am[i] = xi - kn[0]; continue; }
    if (!cyclic && xi > kn[nk - 1]) { side[i] = 1; jj[i] = nk - 2; am[i] = xi - kn[nk - 1]; continue; }
    int j = (int)(std::upper_bound(kn.data(), kn.data() + nk, xi) - kn.data()) - 1;
    if (j < 0) j = 0; if (j > nk - 2) j = nk - 2;
    const double hj = h[j], a = kn[j + 1] - xi, b = xi - kn[j];
    jj[i] = j; am[i] = a / hj; ap[i] = b / hj; cm[i] = (a * a * a / hj - hj * a) / 6.0; cp[i] = (b * b * b / hj - hj * b) / 6.0;
  }
  MatrixXd X(n, k);
  // derivative rows at the ends (for extrapolation): f'(kn0) and f'(kn_last) as linear functionals of the coefficients
  VectorXd d0 = VectorXd::Zero(k), d1 = VectorXd::Zero(k);
  if (!cyclic) {
    const double h0 = h[0], hl = h[nk - 2];
    for (int c = 0; c < k; ++c) { d0[c] = -h0 / 3.0 * F(0, c) - h0 / 6.0 * F(1, c); d1[c] = hl / 6.0 * F(nk - 2, c) + hl / 3.0 * F(nk - 1, c); }
    d0[0] += -1.0 / h0; d0[1] += 1.0 / h0; d1[nk - 2] += -1.0 / hl; d1[nk - 1] += 1.0 / hl;
  }
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
  for (int c = 0; c < k; ++c) {
    double* col = X.col(c).data();
    for (int i = 0; i < n; ++i) {
      const int j = jj[i];
      if (side[i] < 0) { col[i] = (c == 0 ? 1.0 : 0.0) + am[i] * d0[c]; continue; }
      if (side[i] > 0) { col[i] = (c == nk - 1 ? 1.0 : 0.0) + am[i] * d1[c]; continue; }
      const int j1 = cyclic && j == nk - 2 ? 0 : j + 1;
      double v = cm[i] * F(j, c) + cp[i] * F(j1, c);
      if (c == j) v += am[i];
      if (c == j1) v += ap[i];
      col[i] = v;
    }
  }
  return X;
}

// X <- X H with H = I - tau v v' (the Householder reflector of a one-row constraint), first column dropped
// [[Rcpp::export]]
Eigen::MatrixXd sl_house_absorb_cpp(const Eigen::MatrixXd& X, const Eigen::VectorXd& v, double tau, int nthreads = 1) {
  const int n = X.rows(), k = X.cols();
  VectorXd Xv = X * v;
  MatrixXd out(n, k - 1);
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
  for (int c = 1; c < k; ++c) { const double s = tau * v[c]; out.col(c - 1) = X.col(c) - s * Xv; }
  return out;
}

// row-wise Kronecker product of two matrices (the second varies fastest)
// [[Rcpp::export]]
Eigen::MatrixXd sl_rowkron2_cpp(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, int nthreads = 1) {
  const int n = A.rows(), ka = A.cols(), kb = B.cols();
  MatrixXd X(n, (size_t)ka * kb);
#pragma omp parallel for num_threads(nthreads_of(nthreads)) schedule(static)
  for (int a = 0; a < ka; ++a) for (int b = 0; b < kb; ++b) X.col((size_t)a * kb + b) = A.col(a).cwiseProduct(B.col(b));
  return X;
}

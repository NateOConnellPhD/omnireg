// Nodewise lasso regressions for the desparsified lasso (van de Geer, Buhlmann, Ritov and Dezeure 2014; the
// tuning of Dezeure, Buhlmann, Meier and Meinshausen 2015), written for omnireg.
//
// Every nodewise problem, column j on the other columns of a centered and standardized design, is a lasso
//   min_g (1/2) g' H g - c' g + lambda ||g||_1,  H = S[-j, -j], c = S[-j, j],
// in the covariance form, S the (fold's) covariance matrix of the columns, so all p problems share one p x p matrix
// per fold. Coordinate descent keeps the gradient r = c - H g; each coordinate move costs O(p). Paths run along a
// common decreasing grid with warm starts; nodes run in parallel.
//
// ps_nodewise_cv_cpp: K-fold cross-validation error of all nodes on the grid, summed over nodes (each fold's
//   training columns centered at the fold's means, its test rows at the same means).
// ps_nodewise_cpp: on the full data, for each node the pieces of the variance factor along the grid,
//   A = ||Z||^2 / n and B = x_j' Z / n (Z the nodewise residuals), and, for the nodes given an index, the residuals Z
//   at that grid point.

#include <RcppEigen.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppEigen)]]

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Map;

namespace {

inline double soft(double z, double l) { return z > l ? z - l : (z < -l ? z + l : 0.0); }

// exact solution on the current support and signs: S_AA g_A = c_A - lam sign(g_A), kept when the signs hold and
// every coordinate off the support meets its optimality condition (then r is updated and true is returned)
bool exact_cov(const MatrixXd& S, int j, double lam, VectorXd& g, VectorXd& r) {
  const int p = S.rows();
  std::vector<int> A;
  for (int k = 0; k < p; ++k) if (k != j && g[k] != 0.0) A.push_back(k);
  const int m = A.size();
  if (m == 0) return false;
  MatrixXd H(m, m); VectorXd rhs(m);
  for (int a = 0; a < m; ++a) {
    rhs[a] = S(A[a], j) - lam * (g[A[a]] > 0 ? 1.0 : -1.0);
    for (int b = 0; b < m; ++b) H(a, b) = S(A[a], A[b]);
  }
  Eigen::LLT<MatrixXd> llt(H);
  if (llt.info() != Eigen::Success) return false;
  VectorXd x = llt.solve(rhs);
  for (int a = 0; a < m; ++a) if ((x[a] > 0) != (g[A[a]] > 0) || x[a] == 0.0) return false;
  VectorXd gn = VectorXd::Zero(p);
  for (int a = 0; a < m; ++a) gn[A[a]] = x[a];
  VectorXd rn = S.col(j) - S * gn;
  for (int k = 0; k < p; ++k) if (k != j && gn[k] == 0.0 && std::abs(rn[k]) > lam * (1 + 1e-9) + 1e-14) return false;
  g = gn; r = rn;
  return true;
}

// one lasso solution at penalty lam from the warm start g (with r = c - S g kept up to date); j is skipped.
// Converged when the largest S_kk (change)^2 of a full pass is below thresh (the columns have unit variance, so
// thresh is relative to the response's variance); every 10 passes without convergence (small penalties on
// ill-conditioned columns) the exact solution on the support and signs is tried; at most maxit passes in all.
void cd_cov(const MatrixXd& S, int j, double lam, VectorXd& g, VectorXd& r, std::vector<char>& active,
            double thresh, int maxit) {
  const int p = S.rows();
  int passes = 0, next_exact = 10;
  while (passes < maxit) {
    double dmax = 0.0;
    for (int k = 0; k < p; ++k) {
      if (k == j) continue;
      double hk = S(k, k);
      if (hk <= 0) continue;
      double z = r[k] + hk * g[k];
      double nv = soft(z, lam) / hk;
      double d = nv - g[k];
      if (d != 0.0) {
        r.noalias() -= S.col(k) * d;
        g[k] = nv;
        if (nv != 0.0) active[k] = 1;
        double a = hk * d * d; if (a > dmax) dmax = a;
      }
    }
    ++passes;
    if (dmax < thresh) return;
    while (passes < maxit) {
      double dm2 = 0.0;
      for (int k = 0; k < p; ++k) {
        if (!active[k] || k == j) continue;
        double hk = S(k, k);
        double z = r[k] + hk * g[k];
        double nv = soft(z, lam) / hk;
        double d = nv - g[k];
        if (d != 0.0) {
          r.noalias() -= S.col(k) * d;
          g[k] = nv;
          double a = hk * d * d; if (a > dm2) dm2 = a;
        }
      }
      ++passes;
      if (dm2 < thresh) break;
      if (passes >= next_exact) { next_exact = passes + 10; if (exact_cov(S, j, lam, g, r)) return; }
    }
  }
}

} // namespace

// [[Rcpp::export]]
Rcpp::NumericVector ps_nodewise_cv_cpp(const Eigen::Map<Eigen::MatrixXd> X, const Rcpp::IntegerVector folds,
                                       const Rcpp::NumericVector grid, int nthreads, double thresh, int maxit) {
  const int n = X.rows(), p = X.cols(), L = grid.size();
  int K = 0; for (int i = 0; i < n; ++i) if (folds[i] + 1 > K) K = folds[i] + 1;
  std::vector<double> lam(grid.begin(), grid.end());
  std::vector<double> total(L, 0.0);
  for (int k = 0; k < K; ++k) {
    std::vector<int> tr, te;
    for (int i = 0; i < n; ++i) (folds[i] == k ? te : tr).push_back(i);
    const int ntr = tr.size(), nte = te.size();
    if (ntr < 2 || nte < 1) continue;
    MatrixXd Xtr(ntr, p), Xte(nte, p);
    for (int a = 0; a < ntr; ++a) Xtr.row(a) = X.row(tr[a]);
    for (int a = 0; a < nte; ++a) Xte.row(a) = X.row(te[a]);
    VectorXd m = Xtr.colwise().mean();
    Xtr.rowwise() -= m.transpose(); Xte.rowwise() -= m.transpose();
    MatrixXd S = (Xtr.transpose() * Xtr) / double(ntr);   // training covariance
    MatrixXd T = Xte.transpose() * Xte;                    // test cross-products (centered at the training means)
    std::vector<double> err(L, 0.0);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
    {
      std::vector<double> loc(L, 0.0);
      VectorXd g(p), r(p);
      std::vector<char> active(p);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
      for (int j = 0; j < p; ++j) {
        g.setZero(); r = S.col(j); std::fill(active.begin(), active.end(), 0);
        for (int l = 0; l < L; ++l) {
          cd_cov(S, j, lam[l], g, r, active, thresh, maxit);
          // test error of predicting column j: T_jj - 2 g' T_.j + g' T g
          double tj = T(j, j), cross = 0.0, quad = 0.0;
          for (int a = 0; a < p; ++a) if (g[a] != 0.0) {
            cross += g[a] * T(a, j);
            double s = 0.0;
            for (int b = 0; b < p; ++b) if (g[b] != 0.0) s += T(a, b) * g[b];
            quad += g[a] * s;
          }
          loc[l] += tj - 2.0 * cross + quad;
        }
      }
#ifdef _OPENMP
#pragma omp critical
#endif
      for (int l = 0; l < L; ++l) err[l] += loc[l];
    }
    for (int l = 0; l < L; ++l) total[l] += err[l];
  }
  return Rcpp::wrap(total);
}

// The same cross-validation with every fold's matrices and every node's path kept, the grid as the outer loop:
// it stops stop_after points past the minimum of the curve summed over folds and nodes (memory: two p x p
// matrices per fold, plus the gradients).
// [[Rcpp::export]]
Rcpp::List ps_nodewise_cv_stop_cpp(const Eigen::Map<Eigen::MatrixXd> X, const Rcpp::IntegerVector folds,
                                   const Rcpp::NumericVector grid, int nthreads, double thresh, int maxit, int stop_after) {
  const int n = X.rows(), p = X.cols(), L = grid.size();
  int K = 0; for (int i = 0; i < n; ++i) if (folds[i] + 1 > K) K = folds[i] + 1;
  std::vector<MatrixXd> S(K), Gm(K), Rm(K), Xte(K);
  std::vector<int> use;
  for (int k = 0; k < K; ++k) {
    std::vector<int> tr, te;
    for (int i = 0; i < n; ++i) (folds[i] == k ? te : tr).push_back(i);
    if (tr.size() < 2 || te.empty()) continue;
    MatrixXd Xtr(tr.size(), p); Xte[k].resize(te.size(), p);
    for (size_t a = 0; a < tr.size(); ++a) Xtr.row(a) = X.row(tr[a]);
    for (size_t a = 0; a < te.size(); ++a) Xte[k].row(a) = X.row(te[a]);
    VectorXd m = Xtr.colwise().mean();
    Xtr.rowwise() -= m.transpose(); Xte[k].rowwise() -= m.transpose();
    S[k] = (Xtr.transpose() * Xtr) / double(tr.size());
    Gm[k] = MatrixXd::Zero(p, p);
    Rm[k] = S[k];                           // gradients r = S_.j - S g of every node at g = 0
    use.push_back(k);
  }
  const int nk = use.size();
  std::vector<double> err;
  int best = 0;
  for (int l = 0; l < L; ++l) {
    double tot = 0.0;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads) reduction(+:tot)
#endif
    {
      VectorXd g(p), r(p);
      std::vector<char> active(p);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
      for (int t = 0; t < nk * p; ++t) {
        int k = use[t / p], j = t % p;
        const MatrixXd& Sk = S[k];
        g = Gm[k].col(j);
        r = Rm[k].col(j);
        for (int a = 0; a < p; ++a) active[a] = g[a] != 0.0;
        cd_cov(Sk, j, grid[l], g, r, active, thresh, maxit);
        Gm[k].col(j) = g; Rm[k].col(j) = r;
        const MatrixXd& T = Xte[k];
        VectorXd e = T.col(j);
        for (int a = 0; a < p; ++a) if (g[a] != 0.0) e.noalias() -= T.col(a) * g[a];
        tot += e.squaredNorm();
      }
    }
    err.push_back(tot);
    if (tot < err[best]) best = l;
    if (l - best >= stop_after) break;
  }
  return Rcpp::List::create(Rcpp::Named("cv") = Rcpp::wrap(err), Rcpp::Named("best") = best + 1);
}

// [[Rcpp::export]]
Rcpp::List ps_nodewise_cpp(const Eigen::Map<Eigen::MatrixXd> X, const Rcpp::NumericVector grid, const Rcpp::IntegerVector sel,
                           int nthreads, double thresh, int maxit) {
  const int n = X.rows(), p = X.cols(), L = grid.size();
  std::vector<double> lam(grid.begin(), grid.end());
  MatrixXd S = (X.transpose() * X) / double(n);
  Rcpp::NumericMatrix A(p, L), B(p, L);
  MatrixXd G = MatrixXd::Zero(p, p);       // nodewise coefficients at the selected grid points (column j: node j)
  bool want = false; for (int j = 0; j < p; ++j) if (sel[j] >= 0) want = true;
  std::vector<double> Av(p * L), Bv(p * L);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    VectorXd g(p), r(p);
    std::vector<char> active(p);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (int j = 0; j < p; ++j) {
      g.setZero(); r = S.col(j); std::fill(active.begin(), active.end(), 0);
      if (want) {
        if (sel[j] < 0) continue;
        for (int l = 0; l <= sel[j] && l < L; ++l) cd_cov(S, j, lam[l], g, r, active, thresh, maxit);
        G.col(j) = g;
        continue;
      }
      for (int l = 0; l < L; ++l) {
        cd_cov(S, j, lam[l], g, r, active, thresh, maxit);
        // A = ||Z||^2 / n = S_jj - 2 g'c + g'Sg; B = x_j'Z / n = S_jj - g'c; with r = c - S g, g'Sg = g'c - g'r
        double gc = 0.0, gr = 0.0;
        for (int a = 0; a < p; ++a) if (g[a] != 0.0) { gc += g[a] * S(a, j); gr += g[a] * r[a]; }
        Av[j + p * l] = S(j, j) - 2.0 * gc + (gc - gr);
        Bv[j + p * l] = S(j, j) - gc;
      }
    }
  }
  for (int j = 0; j < p; ++j) for (int l = 0; l < L; ++l) { A(j, l) = Av[j + p * l]; B(j, l) = Bv[j + p * l]; }
  if (!want) return Rcpp::List::create(Rcpp::Named("A") = A, Rcpp::Named("B") = B);
  MatrixXd Z = X - X * G;                  // column j: x_j - X_{-j} g_j (g_j has no entry j)
  return Rcpp::List::create(Rcpp::Named("Z") = Z);
}

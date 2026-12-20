// omnireg: the quadratic subproblem of proximal Newton for penalized Laplace GLMMs.
//
// Minimizes q(y) = g'(y - x) + (1/2)(y - x)'H(y - x) + n sum_j pen_j(y_j) over y by cyclic coordinate descent,
// keeping the model gradient r = g + H(y - x) up to date. Coordinate kinds:
//   0  unpenalized, within [lower, upper] (covariance parameters, unpenalized fixed effects, family parameters);
//   1  penalized fixed effect: elastic net, MCP or SCAD with l1 = lam f_j alpha, l2 = lam f_j (1 - alpha) (the ncvreg
//      forms; the univariate problem is solved exactly, piece by piece, so it holds when a + n c2 <= 0 as well);
//   2  variance of a random-effect component: linear penalty n rpen_j y_j on y_j >= 0 (rpen = lambda r_j);
//   3  held at its current value.

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <limits>

namespace {

// minimize (1/2) a z^2 - m z + n pen(z) for one penalized coefficient
double uni_pen(double a, double m, double n, double l1, double l2, int pcode, double gam) {
  double best = 0.0, fbest = 0.0;                     // z = 0: value 0
  auto consider = [&](double z, double c1, double c2, double c0, double s) {
    double f = 0.5 * (a + n * c2) * z * z - (m - n * c1 * s) * z + n * c0;
    if (f < fbest) { fbest = f; best = z; }
  };
  const double inf = std::numeric_limits<double>::infinity();
  for (int si = 0; si < 2; ++si) {
    double s = si == 0 ? 1.0 : -1.0;
    // pieces: [lo, hi] in |z|, with pen = c1 |z| + (1/2) c2 z^2 + c0 there
    double lo[3], hi[3], c1[3], c2[3], c0[3]; int np = 0;
    if (pcode == 0) { lo[0] = 0; hi[0] = inf; c1[0] = l1; c2[0] = l2; c0[0] = 0; np = 1; }
    else if (pcode == 1) {
      lo[0] = 0; hi[0] = gam * l1; c1[0] = l1; c2[0] = l2 - 1.0 / gam; c0[0] = 0;
      lo[1] = gam * l1; hi[1] = inf; c1[1] = 0; c2[1] = l2; c0[1] = gam * l1 * l1 / 2; np = 2;
    } else {
      lo[0] = 0; hi[0] = l1; c1[0] = l1; c2[0] = l2; c0[0] = 0;
      lo[1] = l1; hi[1] = gam * l1; c1[1] = gam * l1 / (gam - 1); c2[1] = l2 - 1.0 / (gam - 1); c0[1] = -l1 * l1 / (2 * (gam - 1));
      lo[2] = gam * l1; hi[2] = inf; c1[2] = 0; c2[2] = l2; c0[2] = l1 * l1 * (gam + 1) / 2; np = 3;
    }
    for (int k = 0; k < np; ++k) {
      double curv = a + n * c2[k];
      if (curv > 0) {
        double t = (s * m - n * c1[k]) / curv;       // stationary |z| (z = s t)
        t = std::max(lo[k], std::min(hi[k], t));
        if (std::isfinite(t)) consider(s * t, c1[k], c2[k], c0[k], s);
      }
      if (std::isfinite(lo[k])) consider(s * lo[k], c1[k], c2[k], c0[k], s);
      if (std::isfinite(hi[k])) consider(s * hi[k], c1[k], c2[k], c0[k], s);
    }
  }
  return best;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List pglmm_sub(const Eigen::MatrixXd& H, const Eigen::VectorXd& g, const Eigen::VectorXd& x, const Eigen::VectorXi& kind,
                     const Eigen::VectorXd& lower, const Eigen::VectorXd& upper, const Eigen::VectorXd& l1, const Eigen::VectorXd& l2,
                     const Eigen::VectorXd& rpen, double n, int pcode, double gam, double tol, int maxit) {
  int d = x.size();
  Eigen::VectorXd y = x, r = g;
  int sweep;
  for (sweep = 0; sweep < maxit; ++sweep) {
    double mx = 0;
    for (int j = 0; j < d; ++j) {
      double a = H(j, j); if (!(a > 0) || kind[j] == 3) continue;     // 3: held where it is
      double m = a * y[j] - r[j], z;
      if (kind[j] == 1) z = uni_pen(a, m, n, l1[j], l2[j], pcode, gam);
      else if (kind[j] == 2) z = std::max(0.0, (m - n * rpen[j]) / a);
      else z = std::max(lower[j], std::min(upper[j], m / a));
      double dz = z - y[j];
      if (dz != 0) { r.noalias() += H.col(j) * dz; y[j] = z; mx = std::max(mx, std::fabs(dz) * std::sqrt(a)); }
    }
    if (mx < tol) break;
  }
  return Rcpp::List::create(Rcpp::Named("y") = y, Rcpp::Named("sweeps") = sweep + 1);
}

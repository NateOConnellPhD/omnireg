// Linear quantile regression: the Frisch-Newton interior-point method of Koenker and Portnoy (1997)
// for the dual problem max y'a s.t. X'a = (1 - tau) X'1, 0 <= a <= 1 (Mehrotra predictor-corrector),
// followed by purification to the exact vertex: the p observations with the smallest residuals are
// interpolated and kept if the objective does not increase (the solution of the simplex method when unique).
#include <RcppEigen.h>
#include <algorithm>
#include <numeric>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

static double step_bound(const Vec& x, const Vec& dx) {
  double m = 1e20;
  for (int i = 0; i < x.size(); ++i) if (dx[i] < 0) m = std::min(m, -x[i] / dx[i]);
  return m;
}

static Vec fnb(const Mat& X, const Vec& yobs, double tau, const Vec& w, int maxit, double tol, int& iters) {
  const int n = X.rows(), p = X.cols();
  const double beta = 0.99995;
  // weighted problem: rows scaled by w (weights multiply the check loss)
  Mat A = (X.array().colwise() * w.array()).matrix().transpose();   // p x n
  Vec c = -(yobs.array() * w.array()).matrix();
  Vec u = Vec::Ones(n);
  Vec x = Vec::Constant(n, 1 - tau);
  Vec b = A * x;
  Vec s = u - x;
  Mat AAt = A * A.transpose();
  Vec yv = AAt.ldlt().solve(A * c);
  Vec r = c - A.transpose() * yv;
  Vec z = r.cwiseMax(0.0), wv = z - r;
  double gap = c.dot(x) - yv.dot(b) + wv.dot(u);
  iters = 0;
  Vec yprev = yv;
  while (gap > tol && iters < maxit) {
    ++iters;
    yprev = yv;
    Vec q = (z.array() / x.array() + wv.array() / s.array()).inverse().matrix();
    r = z - wv;
    Mat AQ = A * q.asDiagonal();
    Mat M = AQ * A.transpose();
    Eigen::LLT<Mat> llt(M);
    Vec rhs = (q.array() * r.array()).matrix();
    Vec dy = llt.solve(A * rhs);
    Vec dx = (q.array() * ((A.transpose() * dy).array() - r.array())).matrix();
    Vec ds = -dx;
    Vec dz = (-z.array() * (dx.array() / x.array() + 1)).matrix();
    Vec dw = (-wv.array() * (ds.array() / s.array() + 1)).matrix();
    double fp = std::min(std::min(step_bound(x, dx), step_bound(s, ds)) * beta, 1.0);
    double fd = std::min(std::min(step_bound(wv, dw), step_bound(z, dz)) * beta, 1.0);
    if (std::min(fp, fd) < 1) {
      double mu = z.dot(x) + wv.dot(s);
      double g = (z + fd * dz).dot(x + fp * dx) + (wv + fd * dw).dot(s + fp * ds);
      mu = mu * std::pow(g / mu, 3) / (2.0 * n);
      Vec dxdz = (dx.array() * dz.array()).matrix(), dsdw = (ds.array() * dw.array()).matrix();
      Vec xinv = x.cwiseInverse(), sinv = s.cwiseInverse();
      Vec xi = mu * (xinv - sinv);
      rhs = rhs + (q.array() * (dxdz - dsdw - xi).array()).matrix();
      dy = llt.solve(A * rhs);
      dx = (q.array() * ((A.transpose() * dy).array() + xi.array() - r.array() - dxdz.array() + dsdw.array())).matrix();
      ds = -dx;
      dz = (mu * xinv.array() - z.array() - xinv.array() * z.array() * dx.array() - dxdz.array()).matrix();
      dw = (mu * sinv.array() - wv.array() - sinv.array() * wv.array() * ds.array() - dsdw.array()).matrix();
      fp = std::min(std::min(step_bound(x, dx), step_bound(s, ds)) * beta, 1.0);
      fd = std::min(std::min(step_bound(wv, dw), step_bound(z, dz)) * beta, 1.0);
    }
    x += fp * dx; s += fp * ds;
    yv += fd * dy; wv += fd * dw; z += fd * dz;
    gap = c.dot(x) - yv.dot(b) + wv.dot(u);
    if (!yv.allFinite() || !std::isfinite(gap)) { yv = yprev; break; }
  }
  return -yv;
}

static double check_loss(const Mat& X, const Vec& y, const Vec& b, double tau, const Vec& w) {
  Vec r = y - X * b; double s = 0;
  for (int i = 0; i < r.size(); ++i) s += w[i] * (r[i] >= 0 ? tau * r[i] : (tau - 1) * r[i]);
  return s;
}

// [[Rcpp::export]]
List rq_fit_fn(const Eigen::Map<Eigen::MatrixXd> X, const Eigen::Map<Eigen::VectorXd> y, double tau, NumericVector weights,
               int maxit = 100, double tol = 1e-6, bool purify = true) {
  const int n = X.rows(), p = X.cols();
  Vec w = as<Vec>(weights);
  int it = 0;
  Mat Xm = X; Vec ym = y;
  Vec b = fnb(Xm, ym, tau, w, maxit, tol, it);
  double obj = check_loss(Xm, ym, b, tau, w);
  bool pur = false;
  if (purify) {
    Vec r = ym - Xm * b;
    std::vector<int> o(n); std::iota(o.begin(), o.end(), 0);
    std::sort(o.begin(), o.end(), [&](int a, int c) { return std::fabs(r[a]) < std::fabs(r[c]); });
    // greedy basis: the smallest residuals whose rows are linearly independent
    std::vector<int> h; Mat Xh(0, p);
    for (int k = 0; k < n && (int)h.size() < p; ++k) {
      Mat T(Xh.rows() + 1, p); T << Xh, Xm.row(o[k]);
      Eigen::FullPivLU<Mat> lu(T);
      if (lu.rank() == T.rows()) { Xh = T; h.push_back(o[k]); }
    }
    if ((int)h.size() == p) {
      Vec yh(p); for (int k = 0; k < p; ++k) yh[k] = ym[h[k]];
      Vec bh = Xh.fullPivLu().solve(yh);
      double oh = check_loss(Xm, ym, bh, tau, w);
      if (oh <= obj * (1 + 1e-12) + 1e-12) { b = bh; obj = oh; pur = true; }
    }
  }
  return List::create(_["coefficients"] = b, _["objective"] = obj, _["iterations"] = it, _["vertex"] = pur);
}

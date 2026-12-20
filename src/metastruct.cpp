// Multilevel/multivariate meta-analysis with structured random effects: the marginal covariance of the outcomes,
// M = V + sum_c C_c, is block diagonal over clusters of rows linked by any component (or by the sampling covariance);
// each block's M_b is built densely and factored once per evaluation. Returns the pieces of the (restricted)
// log-likelihood and of its exact gradient in every covariance parameter:
//   log|M_b|, X'M^-1 X, X'M^-1 y, y'M^-1 y, and per parameter l: tr(M^-1 dM_l), (M^-1 X)' dM_l (M^-1 X),
//   (M^-1 X)' dM_l (M^-1 y), (M^-1 y)' dM_l (M^-1 y).
// Components (row codes are 0-based; a negative code leaves the row out of the component):
//   kind 0: shared level (~ 1 | id): sigma^2 1{g_i = g_k}
//   kind 1: levels with a known correlation matrix R: sigma^2 R[g_i, g_k]
//   kind 2: inner factor within outer (CS, HCS, UN, ID, DIAG, AR, HAR): S[j_i, j_k] 1{o_i = o_k}, S and dS/dtheta given
//   kind 3: random slopes within outer (GEN): z_i' S z_k 1{o_i = o_k}
//   kind 4: continuous-time AR within outer (CAR): tau^2 rho^|t_i - t_k| 1{o_i = o_k}
//   kind 5: spatial within outer: tau^2 f(d_ik / rho) (exponential, Gaussian, linear, rational quadratic, spherical)
#include <RcppEigen.h>
#include <cmath>
using namespace Rcpp;
typedef Eigen::MatrixXd Mat; typedef Eigen::VectorXd Vec;

static inline double sp_cor(int type, double d, double rho) {
  const double u = d / rho;
  switch (type) {
    case 1: return std::exp(-u);
    case 2: return std::exp(-u * u);
    case 3: return u < 1 ? 1 - u : 0.0;
    case 4: return 1 - u * u / (1 + u * u);
    default: return u < 1 ? 1 - 1.5 * u + 0.5 * u * u * u : 0.0;
  }
}
// derivative of the spatial correlation in rho
static inline double sp_dcor(int type, double d, double rho) {
  const double u = d / rho, du = -d / (rho * rho);
  switch (type) {
    case 1: return -std::exp(-u) * du;
    case 2: return -2 * u * std::exp(-u * u) * du;
    case 3: return u < 1 ? -du : 0.0;
    case 4: return -2 * u / ((1 + u * u) * (1 + u * u)) * du;
    default: return u < 1 ? (-1.5 + 1.5 * u * u) * du : 0.0;
  }
}

// [[Rcpp::export]]
List meta_struct_eval(NumericVector y, NumericMatrix X, List blocks, List Vblocks, List comps, int npar, bool grad) {
  const int p = X.ncol(), nb = blocks.size(), nc = comps.size();
  Mat F = Mat::Zero(p, p); Vec Xy = Vec::Zero(p); double yy = 0, logdet = 0;
  std::vector<double> tr(npar, 0.0), yDy(npar, 0.0);
  std::vector<Mat> XDX(npar, Mat::Zero(p, p)); std::vector<Vec> XDy(npar, Vec::Zero(p));
  bool ok = true;
  for (int b = 0; b < nb && ok; ++b) {
    IntegerVector rows = blocks[b]; const int m = rows.size();
    NumericMatrix Vb = Vblocks[b];
    Mat M(m, m); for (int i = 0; i < m; ++i) for (int k = 0; k < m; ++k) M(i, k) = Vb(i, k);
    std::vector<Mat> dM; if (grad) dM.assign(npar, Mat::Zero(0, 0));
    auto dm = [&](int l) -> Mat& { if (dM[l].rows() == 0) dM[l] = Mat::Zero(m, m); return dM[l]; };
    for (int c = 0; c < nc; ++c) {
      List C = comps[c]; const int kind = as<int>(C["kind"]);
      IntegerVector g = C["g"];                                  // level (kinds 0, 1) or outer (2-5) code per row
      if (kind == 0 || kind == 1) {
        const double s2 = as<double>(C["s2"]); IntegerVector pidx = C["pidx"];
        NumericMatrix R = kind == 1 ? as<NumericMatrix>(C["R"]) : NumericMatrix(0, 0);
        for (int i = 0; i < m; ++i) { const int gi = g[rows[i]]; if (gi < 0) continue;
          for (int k = 0; k < m; ++k) { const int gk = g[rows[k]]; if (gk < 0) continue;
            const double r = kind == 0 ? (gi == gk ? 1.0 : 0.0) : R(gi, gk); if (r == 0) continue;
            M(i, k) += s2 * r; if (grad && pidx[0] >= 0) dm(pidx[0])(i, k) += r; } }
      } else if (kind == 2 || kind == 3) {
        NumericMatrix S = C["S"]; NumericVector dS = C["dS"]; IntegerVector dims = dS.attr("dim");
        const int q = S.nrow(), L = dims[2];
        IntegerVector jj = kind == 2 ? as<IntegerVector>(C["inner"]) : IntegerVector(0);
        NumericMatrix Z = kind == 3 ? as<NumericMatrix>(C["Z"]) : NumericMatrix(0, 0);
        IntegerVector pidx = C["pidx"];                          // global index of each derivative slice (-1: fixed)
        for (int i = 0; i < m; ++i) { const int oi = g[rows[i]]; if (oi < 0) continue;
          for (int k = 0; k < m; ++k) { if (g[rows[k]] != oi) continue;
            if (kind == 2) { const int a = jj[rows[i]], bq = jj[rows[k]];
              M(i, k) += S(a, bq);
              if (grad) for (int l = 0; l < L; ++l) if (pidx[l] >= 0) { const double v = dS[a + q * (bq + q * l)]; if (v != 0) dm(pidx[l])(i, k) += v; } }
            else { double v = 0; for (int a = 0; a < q; ++a) for (int bq = 0; bq < q; ++bq) v += Z(rows[i], a) * S(a, bq) * Z(rows[k], bq);
              M(i, k) += v;
              if (grad) for (int l = 0; l < L; ++l) if (pidx[l] >= 0) { double dv = 0;
                for (int a = 0; a < q; ++a) for (int bq = 0; bq < q; ++bq) dv += Z(rows[i], a) * dS[a + q * (bq + q * l)] * Z(rows[k], bq);
                if (dv != 0) dm(pidx[l])(i, k) += dv; } } } }
      } else {
        const double t2 = as<double>(C["tau2"]), rho = as<double>(C["rho"]); IntegerVector pidx = C["pidx"];
        NumericMatrix co = C["coords"]; const int sptype = kind == 5 ? as<int>(C["sptype"]) : 0;
        for (int i = 0; i < m; ++i) { const int oi = g[rows[i]]; if (oi < 0) continue;
          for (int k = 0; k < m; ++k) { if (g[rows[k]] != oi) continue;
            double d = 0; for (int a = 0; a < co.ncol(); ++a) { const double e = co(rows[i], a) - co(rows[k], a); d += kind == 4 ? std::fabs(e) : e * e; }
            if (kind == 5) d = std::sqrt(d);
            const double r = kind == 4 ? std::pow(rho, d) : sp_cor(sptype, d, rho);
            M(i, k) += t2 * r;
            if (grad) { if (pidx[0] >= 0) dm(pidx[0])(i, k) += r;
              if (pidx[1] >= 0) { const double dr = kind == 4 ? (d == 0 ? 0.0 : d * std::pow(rho, d - 1)) : sp_dcor(sptype, d, rho); dm(pidx[1])(i, k) += t2 * dr; } } } }
      }
    }
    Eigen::LLT<Mat> llt(M);
    if (llt.info() != Eigen::Success) { ok = false; break; }
    Mat Xb(m, p); Vec yb(m);
    for (int i = 0; i < m; ++i) { yb[i] = y[rows[i]]; for (int j = 0; j < p; ++j) Xb(i, j) = X(rows[i], j); }
    const Mat L = llt.matrixL();
    for (int i = 0; i < m; ++i) logdet += 2 * std::log(L(i, i));
    const Mat MiX = llt.solve(Xb); const Vec Miy = llt.solve(yb);
    F += Xb.transpose() * MiX; Xy += Xb.transpose() * Miy; yy += yb.dot(Miy);
    if (grad) {
      const Mat Mi = llt.solve(Mat::Identity(m, m));
      for (int l = 0; l < npar; ++l) { if (dM[l].rows() == 0) continue; const Mat& D = dM[l];
        tr[l] += (Mi.cwiseProduct(D)).sum();
        const Mat DX = D * MiX; const Vec Dy = D * Miy;
        XDX[l] += MiX.transpose() * DX; XDy[l] += MiX.transpose() * Dy; yDy[l] += Miy.dot(Dy); }
    }
  }
  if (!ok) return List::create(_["ok"] = false);
  List out = List::create(_["ok"] = true, _["logdet"] = logdet, _["F"] = F, _["Xy"] = Xy, _["yy"] = yy);
  if (grad) {
    List xdx(npar), xdy(npar);
    for (int l = 0; l < npar; ++l) { xdx[l] = XDX[l]; xdy[l] = XDy[l]; }
    out["tr"] = tr; out["XDX"] = xdx; out["XDy"] = xdy; out["yDy"] = yDy;
  }
  return out;
}

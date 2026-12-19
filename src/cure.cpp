// Parametric cure models (Boag 1949; Farewell 1982; Yakovlev and Tsodikov 1996; Chen, Ibrahim and Sinha 1999):
// the mixture model S(t) = pi + (1 - pi) S_u(t), logit(pi) = a (the cure probability), and the promotion-time
// (non-mixture) model S(t) = exp(-theta F_u(t)), log(theta) = a (cure probability exp(-theta)), with an AFT latency
// distribution S_u(t) = S_W((log t - b) / sigma): Weibull, lognormal or log-logistic. Exact, right-, left- and
// interval-censored times and left truncation. Each observation's log-likelihood is written in (a, w_1, w_2, w_e)
// with exact first and second partial derivatives, chained to (a, b, log sigma) and accumulated over the rows into
// the gradient and Hessian of the coefficients in one pass.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {
struct WV { double S, F, f, g1, g2, lS, lF, lf; };
inline double expit_(double v) { return v >= 0 ? 1 / (1 + std::exp(-v)) : std::exp(v) / (1 + std::exp(v)); }
inline double log1pexp_(double x) { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }
inline WV wat(int form, double w) {
  WV r;
  if (form == 0) {                                  // Weibull: W standard minimum extreme value
    const double e = std::exp(w);
    r.lS = -e; r.S = std::exp(-e); r.F = -std::expm1(-e); r.lF = std::log(r.F); r.lf = w - e; r.f = std::exp(r.lf); r.g1 = 1 - e; r.g2 = -e;
  } else if (form == 1) {                           // lognormal
    r.S = 0.5 * std::erfc(w * M_SQRT1_2); r.F = 0.5 * std::erfc(-w * M_SQRT1_2); r.lS = std::log(r.S); r.lF = std::log(r.F);
    r.lf = -0.5 * w * w - 0.5 * std::log(2 * M_PI); r.f = std::exp(r.lf); r.g1 = -w; r.g2 = -1;
  } else {                                          // log-logistic
    r.F = expit_(w); r.S = expit_(-w); r.lS = -log1pexp_(w); r.lF = -log1pexp_(-w); r.lf = r.lF + r.lS; r.f = r.F * r.S;
    r.g1 = 1 - 2 * r.F; r.g2 = -2 * r.F * r.S;
  }
  return r;
}
// partials of one observation in v = (a, w1, w2, we): value, gradient (4), Hessian (4 x 4)
struct Part { double l; double g[4]; double H[4][4]; };
inline void zero(Part& P) { P.l = 0; for (int i = 0; i < 4; ++i) { P.g[i] = 0; for (int j = 0; j < 4; ++j) P.H[i][j] = 0; } }

// mixture: log(pi + (1 - pi) S(w)) in (a, w) at slot k, added with sign sg
inline void mix_right(Part& P, double a, const WV& v, int k, double sg) {
  const double pi = expit_(a), q = 1 - pi, A = pi + q * v.S;
  const double Aa = pi * q * (1 - v.S), Aw = -q * v.f, Aaa = pi * q * (1 - 2 * pi) * (1 - v.S), Aaw = pi * q * v.f, Aww = -q * v.f * v.g1;
  const double la = Aa / A, lw = Aw / A;
  P.l += sg * std::log(A); P.g[0] += sg * la; P.g[k] += sg * lw;
  P.H[0][0] += sg * (Aaa / A - la * la); P.H[0][k] += sg * (Aaw / A - la * lw); P.H[k][0] += sg * (Aaw / A - la * lw); P.H[k][k] += sg * (Aww / A - lw * lw);
}
// promotion time: H = theta F(w) in (a, w) at slot k: value and partials
struct HP { double H, Ha, Hw, Haa, Haw, Hww; };
inline HP hp(double a, const WV& v) { const double th = std::exp(a); HP h; h.H = th * v.F; h.Ha = h.H; h.Haa = h.H; h.Hw = th * v.f; h.Haw = h.Hw; h.Hww = th * v.f * v.g1; return h; }
inline void add_H(Part& P, const HP& h, int k, double c) {   // c * H
  P.l += c * h.H; P.g[0] += c * h.Ha; P.g[k] += c * h.Hw; P.H[0][0] += c * h.Haa; P.H[0][k] += c * h.Haw; P.H[k][0] += c * h.Haw; P.H[k][k] += c * h.Hww;
}

inline void obs(int type, int form, double a, const WV* v1, const WV* v2, const WV* ve, int cens, Part& P) {
  zero(P);
  if (type == 0) {
    const double pi = expit_(a);
    if (cens == 0) {                                // log(1 - pi) + log f(w)
      P.l = std::log1p(-pi) + v1->lf; P.g[0] = -pi; P.H[0][0] = -pi * (1 - pi); P.g[1] = v1->g1; P.H[1][1] = v1->g2;
    } else if (cens == 1) mix_right(P, a, *v1, 1, 1.0);
    else if (cens == 2) {                           // log(1 - pi) + log F(w)
      const double r = v1->f / v1->F;
      P.l = std::log1p(-pi) + v1->lF; P.g[0] = -pi; P.H[0][0] = -pi * (1 - pi); P.g[1] = r; P.H[1][1] = r * (v1->g1 - r);
    } else {                                        // log(1 - pi) + log(S(w1) - S(w2))
      const double D = v1->S < 0.5 ? v1->S - v2->S : v2->F - v1->F;
      const double d1 = -v1->f / D, d2 = v2->f / D;
      P.l = std::log1p(-pi) + std::log(D); P.g[0] = -pi; P.H[0][0] = -pi * (1 - pi);
      P.g[1] = d1; P.g[2] = d2;
      P.H[1][1] = d1 * v1->g1 - d1 * d1; P.H[2][2] = d2 * v2->g1 - d2 * d2; P.H[1][2] = P.H[2][1] = -d1 * d2;
    }
    if (ve) mix_right(P, a, *ve, 3, -1.0);
  } else {
    if (cens == 0) {                                // a + log f(w) - H
      HP h = hp(a, *v1); P.l = a + v1->lf; P.g[0] = 1; P.g[1] = v1->g1; P.H[1][1] = v1->g2; add_H(P, h, 1, -1.0);
    } else if (cens == 1) { HP h = hp(a, *v1); add_H(P, h, 1, -1.0); }
    else if (cens == 2) {                           // log(1 - exp(-H))
      HP h = hp(a, *v1); const double k = 1 / std::expm1(h.H), kk = -k * (1 + k);
      P.l = std::log(-std::expm1(-h.H));
      P.g[0] = k * h.Ha; P.g[1] = k * h.Hw;
      P.H[0][0] = k * h.Haa + kk * h.Ha * h.Ha; P.H[0][1] = P.H[1][0] = k * h.Haw + kk * h.Ha * h.Hw; P.H[1][1] = k * h.Hww + kk * h.Hw * h.Hw;
    } else {                                        // -H1 + log(1 - exp(-(H2 - H1)))
      HP h1 = hp(a, *v1), h2 = hp(a, *v2); const double Dl = h2.H - h1.H, m = 1 / std::expm1(Dl), mm = -m * (1 + m);
      add_H(P, h1, 1, -1.0);
      P.l += std::log(-std::expm1(-Dl));
      const double da = h2.Ha - h1.Ha, d1 = -h1.Hw, d2 = h2.Hw;
      P.g[0] += m * da; P.g[1] += m * d1; P.g[2] += m * d2;
      const double daa = h2.Haa - h1.Haa, da1 = -h1.Haw, da2 = h2.Haw, d11 = -h1.Hww, d22 = h2.Hww;
      P.H[0][0] += m * daa + mm * da * da; P.H[0][1] += m * da1 + mm * da * d1; P.H[1][0] = P.H[0][1];
      P.H[0][2] += m * da2 + mm * da * d2; P.H[2][0] = P.H[0][2];
      P.H[1][1] += m * d11 + mm * d1 * d1; P.H[2][2] += m * d22 + mm * d2 * d2; P.H[1][2] += mm * d1 * d2; P.H[2][1] = P.H[1][2];
    }
    if (ve) { HP h = hp(a, *ve); add_H(P, h, 3, 1.0); }
  }
}
}  // namespace

// type 0 mixture, 1 promotion time; form 0 Weibull, 1 lognormal, 2 log-logistic; fix_s: sigma fixed at exp(s)
// (exponential). y1, y2, ye: log times (y2 = Inf for none, ye = -Inf for no truncation); cens 0 exact, 1 right,
// 2 left, 3 interval. Z: cure design (n x pz), X: latency design (n x px), offsets included in a and b.
// [[Rcpp::export]]
List cure_ll_cpp(int type, int form, bool fix_s, NumericVector a, NumericVector b, double s, NumericVector y1, NumericVector y2,
                 IntegerVector cens, NumericVector ye, NumericVector w, NumericMatrix Z, NumericMatrix X, bool derivs, int nthreads) {
  const int n = a.size(), pz = Z.ncol(), px = X.ncol(), m = pz + px + (fix_s ? 0 : 1);
  const double sig = std::exp(s), is = 1 / sig;
  double ll = 0; bool bad = false;
  Eigen::VectorXd G = Eigen::VectorXd::Zero(derivs ? m : 0); Eigen::MatrixXd H = Eigen::MatrixXd::Zero(derivs ? m : 0, derivs ? m : 0);
  const double* zp = Z.begin(); const double* xp = X.begin();
#pragma omp parallel num_threads(nthreads)
  {
    double lll = 0; bool badl = false;
    Eigen::VectorXd Gl = Eigen::VectorXd::Zero(derivs ? m : 0); Eigen::MatrixXd Hl = Eigen::MatrixXd::Zero(derivs ? m : 0, derivs ? m : 0);
    Eigen::VectorXd u(derivs ? m : 0);
#pragma omp for schedule(static)
    for (int i = 0; i < n; ++i) {
      if (w[i] == 0) continue;
      const int c = (cens[i] == 3 && !std::isfinite(y2[i])) ? 1 : cens[i];
      double wv[4] = {0, (y1[i] - b[i]) * is, 0, 0};
      WV v1 = wat(form, wv[1]), v2, ve; const WV* p2 = nullptr; const WV* pe = nullptr;
      if (c == 3) { wv[2] = (y2[i] - b[i]) * is; v2 = wat(form, wv[2]); p2 = &v2; }
      if (std::isfinite(ye[i])) { wv[3] = (ye[i] - b[i]) * is; ve = wat(form, wv[3]); pe = &ve; }
      Part P; obs(type, form, a[i], &v1, p2, pe, c, P);
      double li = P.l - (c == 0 ? s + y1[i] : 0.0);
      if (!std::isfinite(li)) { badl = true; continue; }
      lll += w[i] * li;
      if (!derivs) continue;
      // chain to (a, b, s): dw_k/db = -1/sigma, dw_k/ds = -w_k; d2w/dbds = 1/sigma, d2w/ds2 = w_k
      double gb = 0, gs = (c == 0 ? -1.0 : 0.0), ga = P.g[0];
      for (int k = 1; k < 4; ++k) { gb += P.g[k] * (-is); gs += P.g[k] * (-wv[k]); }
      double hab = 0, has = 0, hbb = 0, hbs = 0, hss = 0;
      for (int k = 1; k < 4; ++k) {
        hab += P.H[0][k] * (-is); has += P.H[0][k] * (-wv[k]);
        for (int j = 1; j < 4; ++j) { hbb += P.H[k][j] * is * is; hbs += P.H[k][j] * (-is) * (-wv[j]); hss += P.H[k][j] * wv[k] * wv[j]; }
        hbs += P.g[k] * is; hss += P.g[k] * wv[k];
      }
      const double haa = P.H[0][0], wi = w[i];
      for (int j = 0; j < pz; ++j) u[j] = zp[i + (size_t)n * j];
      for (int j = 0; j < px; ++j) u[pz + j] = xp[i + (size_t)n * j];
      // gradient
      for (int j = 0; j < pz; ++j) Gl[j] += wi * ga * u[j];
      for (int j = 0; j < px; ++j) Gl[pz + j] += wi * gb * u[pz + j];
      if (!fix_s) Gl[m - 1] += wi * gs;
      // Hessian (lower triangle filled below)
      for (int j = 0; j < pz; ++j) for (int k = 0; k <= j; ++k) Hl(j, k) += wi * haa * u[j] * u[k];
      for (int j = 0; j < px; ++j) { for (int k = 0; k < pz; ++k) Hl(pz + j, k) += wi * hab * u[pz + j] * u[k];
        for (int k = 0; k <= j; ++k) Hl(pz + j, pz + k) += wi * hbb * u[pz + j] * u[pz + k]; }
      if (!fix_s) { for (int k = 0; k < pz; ++k) Hl(m - 1, k) += wi * has * u[k]; for (int k = 0; k < px; ++k) Hl(m - 1, pz + k) += wi * hbs * u[pz + k];
        Hl(m - 1, m - 1) += wi * hss; }
    }
#pragma omp critical
    { ll += lll; bad = bad || badl; if (derivs) { G += Gl; H += Hl; } }
  }
  if (bad) ll = R_NegInf;
  if (derivs) for (int j = 0; j < m; ++j) for (int k = j + 1; k < m; ++k) H(j, k) = H(k, j);
  return List::create(_["ll"] = ll, _["grad"] = G, _["hess"] = H);
}

// population survival, cure-free (latency) survival and the cure probability at times for each row: n x m
// [[Rcpp::export]]
List cure_surv_cpp(int type, int form, NumericVector a, NumericVector b, double s, NumericVector times) {
  const int n = a.size(), m = times.size(); const double is = std::exp(-s);
  NumericMatrix Sp(n, m), Su(n, m); NumericVector cure(n);
  for (int i = 0; i < n; ++i) {
    const double pi = type == 0 ? expit_(a[i]) : std::exp(-std::exp(a[i])); cure[i] = pi;
    for (int k = 0; k < m; ++k) {
      const WV v = wat(form, (std::log(times[k]) - b[i]) * is);
      if (type == 0) { Su(i, k) = v.S; Sp(i, k) = pi + (1 - pi) * v.S; }
      else { const double th = std::exp(a[i]); Sp(i, k) = std::exp(-th * v.F); Su(i, k) = (Sp(i, k) - pi) / (1 - pi); }
    }
  }
  return List::create(_["S"] = Sp, _["Su"] = Su, _["cure"] = cure);
}

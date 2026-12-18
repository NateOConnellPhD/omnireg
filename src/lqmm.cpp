// Linear quantile mixed models (asymmetric Laplace working likelihood, Gaussian random effects).
// One random effect per group: the marginal likelihood is exact. The exponent -sum rho_tau(r_j - z_j u)/sigma is
// piecewise linear in u with breaks at r_j / z_j, so each piece integrates against the normal density in closed form;
// scores follow from the posterior of u over the pieces (truncated normals). Several random effects per group:
// Gauss-Hermite product rule over the Cholesky-scaled nodes, with the exact gradient of the rule.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static const double LOG_SQRT_2PI = 0.91893853320467274178;
static inline double lphi(double x) { return -0.5 * x * x - LOG_SQRT_2PI; }
// log Phi(x) from erfc (fast and accurate), with the continued fraction for the Mills ratio far in the lower tail
static inline double lPhi(double x) {
  if (x >= 0) return std::log1p(-0.5 * std::erfc(x / M_SQRT2));
  if (x > -6) return std::log(0.5 * std::erfc(-x / M_SQRT2));
  double y = -x, t = y; for (int k = 80; k >= 2; --k) t = y + k / t;
  return lphi(x) - std::log(y + 1.0 / t);
}
static inline double lphi(double x);
static inline double lPhi(double x);
// log(Phi(b) - Phi(a)), a < b, stable in both tails
static inline double ldPhi(double a, double b) {
  if (!(b > a)) return R_NegInf;
  if (a > 0) { double la = lPhi(-a), lb = lPhi(-b); return la + std::log1p(-std::exp(lb - la)); }
  double la = lPhi(a), lb = lPhi(b); return lb + std::log1p(-std::exp(la - lb));
}
static inline double lse(double a, double b) { if (a == R_NegInf) return b; if (b == R_NegInf) return a; double m = std::max(a, b); return m + std::log(std::exp(a - m) + std::exp(b - m)); }

// log Mills ratio log(Phibar(x) / phi(x)) for x >= 0, and D(x) = 1 / M(x) - x (continued fraction in the tail)
static inline void mills(double x, double &lM, double &D) {
  if (x < 6) { lM = std::log(0.5 * std::erfc(x / M_SQRT2)) - lphi(x); D = std::exp(-lM) - x; return; }
  double t = x; for (int k = 80; k >= 2; --k) t = x + k / t;
  D = 1.0 / t; lM = -std::log(x + D);
}
// one piece: log of int_l^h exp(a + b u) phi(u; 0, psi) du and the first two moments of u under the normalized
// integrand (a normal with mean b psi^2 truncated to [l, h]), computed from the end of the piece nearest the mode
static void piece(double a, double b, double l, double h, double psi, double &lI, double &Eu, double &Eu2) {
  if (!(h > l)) { lI = R_NegInf; Eu = Eu2 = 0; return; }
  double mu = b * psi * psi, al = (l - mu) / psi, be = (h - mu) / psi;
  if (al > 0) { piece(a, -b, -h, -l, psi, lI, Eu, Eu2); Eu = -Eu; return; }   // mode below: mirror
  if (be < 0) {                                                              // mode above the piece
    double x = -be, lMx, Dx; mills(x, lMx, Dx);
    double lr = R_NegInf;
    if (std::isfinite(al)) { double lMy, Dy; mills(-al, lMy, Dy); lr = -(al - be) * (al + be) / 2 + lMy - lMx; }
    double rho = std::exp(lr), l1 = std::log1p(-rho);
    lI = a + b * h - h * h / (2 * psi * psi) - LOG_SQRT_2PI + lMx + l1;
    double rb = (x + Dx) / (1 - rho), e = (x * rho + Dx) / (1 - rho);      // rb = phi(be)/Z, e = rb - x
    double ra = std::isfinite(al) ? std::exp(-(al - be) * (al + be) / 2) * rb : 0.0;
    Eu = h + psi * (ra - e);
    double v = 1 - rb * e + (std::isfinite(al) ? al * ra : 0.0) - ra * ra + 2 * ra * rb;
    if (v < 0) v = 0;
    Eu2 = psi * psi * v + Eu * Eu;
    return;
  }
  double lZ = ldPhi(al, be);
  lI = a + 0.5 * b * b * psi * psi + lZ;
  if (lZ == R_NegInf) { Eu = mu; Eu2 = mu * mu; return; }
  double ra = std::isfinite(al) ? std::exp(lphi(al) - lZ) : 0.0, rb = std::isfinite(be) ? std::exp(lphi(be) - lZ) : 0.0;
  double t1 = ra - rb, t2 = (std::isfinite(al) ? al * ra : 0.0) - (std::isfinite(be) ? be * rb : 0.0);
  double v = 1.0 + t2 - t1 * t1; if (v < 0) v = 0;
  Eu = mu + psi * t1; Eu2 = psi * psi * v + Eu * Eu;
}

// exact one-dimensional marginal likelihood of one group: residuals r (length m), random-effect design z, AL scale
// sigma, random-effect SD psi; fills d ll / d r, d ll / d log sigma, d ll / d log psi
struct Work { std::vector<int> idx, ord; std::vector<double> bp, Lk, Ak, Bk, Eu, Eu2, cum;
  void reserve(int m) { idx.reserve(m); ord.resize(m); bp.resize(m); Lk.resize(m + 1); Ak.resize(m + 1); Bk.resize(m + 1); Eu.resize(m + 1); Eu2.resize(m + 1); cum.resize(m + 2); } };

static void exact_group(const double *r, const double *z, int m, double tau, double sigma, double psi,
                        double *dr, double &ll, double &dls, double &dlp, Work &W) {
  W.reserve(m);
  std::vector<int> &idx = W.idx; idx.clear();
  double A0 = 0, B0 = 0;
  for (int j = 0; j < m; ++j) {
    if (z[j] != 0) { idx.push_back(j); double sb = z[j] > 0 ? tau : tau - 1.0; A0 -= sb * r[j]; B0 += sb * z[j]; }
    else { double s = r[j] >= 0 ? tau : tau - 1.0; A0 -= s * r[j]; }
  }
  int nb = idx.size();
  std::vector<double> &bp = W.bp; for (int k = 0; k < nb; ++k) bp[k] = r[idx[k]] / z[idx[k]];
  std::vector<int> &ord = W.ord; for (int k = 0; k < nb; ++k) ord[k] = k;
  std::sort(ord.begin(), ord.begin() + nb, [&](int a, int b) { return bp[a] < bp[b]; });
  int K = nb + 1;
  std::vector<double> &Lk = W.Lk, &Ak = W.Ak, &Bk = W.Bk, &Eu = W.Eu, &Eu2 = W.Eu2;
  double A = A0, B = B0;
  for (int k = 0; k < K; ++k) {
    double lo = k == 0 ? R_NegInf : bp[ord[k - 1]], hi = k == K - 1 ? R_PosInf : bp[ord[k]];
    if (k > 0) { int j = idx[ord[k - 1]]; double sb = z[j] > 0 ? tau : tau - 1.0, sa = sb - (z[j] > 0 ? 1.0 : -1.0);
      A += (sb - sa) * r[j]; B += (sa - sb) * z[j]; }
    Ak[k] = A / sigma; Bk[k] = B / sigma;
    piece(Ak[k], Bk[k], lo, hi, psi, Lk[k], Eu[k], Eu2[k]);
  }
  double L = R_NegInf; for (int k = 0; k < K; ++k) L = lse(L, Lk[k]);
  double ES = 0, Eu2s = 0; std::vector<double> &cum = W.cum; cum[0] = 0;
  for (int k = 0; k < K; ++k) { double p = std::exp(Lk[k] - L); cum[k + 1] = cum[k] + p; if (p > 0) { ES += p * (Ak[k] + Bk[k] * Eu[k]); Eu2s += p * Eu2[k]; } }
  ll = m * std::log(tau * (1 - tau) / sigma) + L;
  dls = -m - ES; dlp = Eu2s / (psi * psi) - 1.0;
  for (int q = 0; q < nb; ++q) {
    int j = idx[ord[q]]; double pb = cum[q + 1];
    double sb = z[j] > 0 ? tau : tau - 1.0, sa = sb - (z[j] > 0 ? 1.0 : -1.0);
    dr[j] = -(sb * pb + sa * (1 - pb)) / sigma;
  }
  for (int j = 0; j < m; ++j) if (z[j] == 0) dr[j] = -(r[j] >= 0 ? tau : tau - 1.0) / sigma;
}

// [[Rcpp::export]]
List lqmm_exact_cpp(NumericVector r, NumericVector z, IntegerVector gstart, double tau, double sigma, double psi) {
  int G = gstart.size() - 1, n = r.size();
  NumericVector dr(n), ll(G), dls(G), dlp(G);
  for (int g = 0; g < G; ++g) {
    int s0 = gstart[g], m = gstart[g + 1] - s0; double a, b, c; Work W;
    exact_group(&r[s0], &z[s0], m, tau, sigma, psi, &dr[s0], a, b, c, W); ll[g] = a; dls[g] = b; dlp[g] = c;
  }
  return List::create(_["ll"] = ll, _["dr"] = dr, _["dlsigma"] = dls, _["dlpsi"] = dlp);
}

// several random effects: the first (z1) is integrated exactly given the others, the others by a Gauss-Hermite rule
// centred and scaled per group (C: G x q1 centres, S: G x q1^2 lower Cholesky scales, both in the standard-normal
// coordinates v): v = c + S x, weight w(x) |S| phi(v) / phi(x). Cholesky factor of Psi in the order (others, first):
// u_rest = Lrr v, u_1 = l1r' v + s e, e ~ N(0, 1). Returns group log-likelihoods, scores in r, log sigma, log s, Lrr
// (full storage) and l1r, and each group's posterior mean and covariance of v.
// [[Rcpp::export]]
List lqmm_mix_cpp(NumericVector r, NumericVector z1, NumericMatrix Zr, IntegerVector gstart, double tau, double sigma, double s,
                  NumericMatrix Lrr, NumericVector l1r, NumericMatrix X, NumericVector w, NumericMatrix C, NumericMatrix S, int nthreads) {
  int G = gstart.size() - 1, n = r.size(), q1 = Zr.ncol(), K = X.nrow();
  NumericVector dr(n), ll(G), dls(G), dlsd(G); NumericMatrix dLrr(G, q1 * q1), dl1r(G, q1), post(G, q1 + q1 * q1);
  std::vector<double> lphix(K);
  for (int k = 0; k < K; ++k) { double t = 0; for (int a = 0; a < q1; ++a) t += X(k, a) * X(k, a); lphix[k] = -0.5 * t; }
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
#endif
  for (int g = 0; g < G; ++g) {
    int s0 = gstart[g], m = gstart[g + 1] - s0; Work W;
    std::vector<double> rk(m), drk((size_t)m * K), llk(K), dlsk(K), dlpk(K), v((size_t)K * q1), uu(q1);
    double ldet = 0; for (int a = 0; a < q1; ++a) ldet += std::log(S(g, a + q1 * a));
    double L = R_NegInf;
    for (int k = 0; k < K; ++k) {
      double lv = 0, mm = 0;
      for (int a = 0; a < q1; ++a) { double t = C(g, a); for (int b = 0; b <= a; ++b) t += S(g, a + q1 * b) * X(k, b); v[(size_t)k * q1 + a] = t; lv -= 0.5 * t * t; }
      for (int a = 0; a < q1; ++a) { double t = 0; for (int b = 0; b <= a; ++b) t += Lrr(a, b) * v[(size_t)k * q1 + b]; uu[a] = t; mm += l1r[a] * v[(size_t)k * q1 + a]; }
      for (int j = 0; j < m; ++j) { double e = r[s0 + j] - z1[s0 + j] * mm; for (int a = 0; a < q1; ++a) e -= Zr(s0 + j, a) * uu[a]; rk[j] = e; }
      exact_group(rk.data(), &z1[s0], m, tau, sigma, s, &drk[(size_t)k * m], llk[k], dlsk[k], dlpk[k], W);
      llk[k] += std::log(w[k]) + ldet + lv - lphix[k]; L = lse(L, llk[k]);
    }
    ll[g] = L; double a1 = 0, a2 = 0;
    for (int j = 0; j < m; ++j) dr[s0 + j] = 0;
    std::vector<double> mv(q1, 0.0), cv(q1 * q1, 0.0);
    if (!std::isfinite(L)) { for (int a = 0; a < q1; ++a) { post(g, a) = R_NaN; } continue; }
    for (int k = 0; k < K; ++k) {
      double p = std::exp(llk[k] - L); if (p < 1e-300) continue;
      const double *vk = &v[(size_t)k * q1];
      a1 += p * dlsk[k]; a2 += p * dlpk[k];
      for (int a = 0; a < q1; ++a) { mv[a] += p * vk[a]; for (int b = 0; b < q1; ++b) cv[a + q1 * b] += p * vk[a] * vk[b]; }
      for (int j = 0; j < m; ++j) {
        double d = p * drk[(size_t)k * m + j]; dr[s0 + j] += d;
        for (int a = 0; a < q1; ++a) { double c = -d * Zr(s0 + j, a); for (int b = 0; b <= a; ++b) dLrr(g, a + q1 * b) += c * vk[b]; dl1r(g, a) -= d * z1[s0 + j] * vk[a]; }
      }
    }
    dls[g] = a1; dlsd[g] = a2;
    for (int a = 0; a < q1; ++a) { post(g, a) = mv[a]; for (int b = 0; b < q1; ++b) post(g, q1 + a + q1 * b) = cv[a + q1 * b] - mv[a] * mv[b]; }
  }
  return List::create(_["ll"] = ll, _["dr"] = dr, _["dlsigma"] = dls, _["dls"] = dlsd, _["dLrr"] = dLrr, _["dl1r"] = dl1r, _["post"] = post);
}


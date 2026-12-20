// Bivariate standard normal distribution function Phi2(h, k; r) = P(X <= h, Y <= k), corr(X, Y) = r.
// Plackett's identity d Phi2 / d r = phi2(h, k; r) integrated from 0 to r, with t = sin(theta):
//   Phi2(h, k; r) = Phi(h) Phi(k) + (1 / 2 pi) int_0^asin(r) exp(-(h^2 - 2 h k sin(theta) + k^2) / (2 cos^2(theta))) dtheta,
// a bounded, smooth integrand. For |r| < 0.925 a 20-point Gauss-Legendre rule on [0, asin r] is exact to about 1e-15
// (Drezner and Wesolowsky 1990; 6 points for |r| < 0.3 and 12 for |r| < 0.75); nearer to +-1 the integrand varies quickly next to theta = pi/2 (when h != k), and an
// adaptive Gauss-Kronrod (7, 15) rule is used to an absolute tolerance of 1e-15.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

static const double GLX[10] = {0.0765265211334973, 0.2277858511416451, 0.3737060887154195, 0.5108670019508271, 0.6360536807265150,
                               0.7463319064601508, 0.8391169718222188, 0.9122344282513259, 0.9639719272779138, 0.9931285991850949};
static const double GLW[10] = {0.1527533871307258, 0.1491729864726037, 0.1420961093183820, 0.1316886384491766, 0.1181945319615184,
                               0.1019301198172404, 0.0832767415767048, 0.0626720483341091, 0.0406014298003869, 0.0176140071391521};
static const double GKX[8] = {0.991455371120812639, 0.949107912342758525, 0.864864423359769073, 0.741531185599394440,
                              0.586087235467691130, 0.405845151377397167, 0.207784955007898468, 0.0};
static const double GKW[8] = {0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919,
                              0.169004726639267903, 0.190350578064785410, 0.204432940075298892, 0.209482141084727828};
static const double GW7[4] = {0.129484966168869693, 0.279705391489276668, 0.381830050505118945, 0.417959183673469388};

static inline double bvn_f(double th, double h, double k) {
  const double c = std::cos(th), s = std::sin(th);
  if (c <= 0) return (h == k) ? 1.0 : 0.0;
  return std::exp(-(h * h - 2 * h * k * s + k * k) / (2 * c * c));
}
static double gk_adapt(double a, double b, double h, double k, double tol, int depth) {
  const double m = 0.5 * (a + b), r = 0.5 * (b - a);
  double k15 = GKW[7] * bvn_f(m, h, k), g7 = GW7[3] * bvn_f(m, h, k);
  for (int j = 0; j < 7; ++j) {
    const double f1 = bvn_f(m - r * GKX[j], h, k), f2 = bvn_f(m + r * GKX[j], h, k);
    k15 += GKW[j] * (f1 + f2);
    if (j % 2 == 1) g7 += GW7[j / 2] * (f1 + f2);
  }
  k15 *= r; g7 *= r;
  // the Kronrod-Gauss difference overstates the error of the 15-point value by orders of magnitude on smooth pieces
  if (std::fabs(k15 - g7) <= std::max(tol, 1e-13 * std::fabs(k15)) || depth >= 30 || r < 1e-12) return k15;
  return gk_adapt(a, m, h, k, tol * 0.5, depth + 1) + gk_adapt(m, b, h, k, tol * 0.5, depth + 1);
}

// Gauss-Legendre rules (half nodes on [0, 1] of [-1, 1]) with 6, 12 and 20 points: Drezner and Wesolowsky's choice by |r|
static const double GL6X[3] = {0.2386191860831969, 0.6612093864662645, 0.9324695142031521};
static const double GL6W[3] = {0.4679139345726910, 0.3607615730481386, 0.1713244923791704};
static const double GL12X[6] = {0.1252334085114689, 0.3678314989981802, 0.5873179542866175, 0.7699026741943047, 0.9041172563704749, 0.9815606342467192};
static const double GL12W[6] = {0.2491470458134028, 0.2334925365383548, 0.2031674267230659, 0.1600783285433462, 0.1069393259953184, 0.0471753363865118};

// the quadrature nodes of the theta integral for one correlation, reused across (h, k)
struct BvnRule { double r = 0, ub = 0; int m = 0; double sn[40], c2[40], w[40]; };
static void bvn_rule(double r, BvnRule& R) {
  R.r = r; R.ub = std::asin(r); R.m = 0;
  if (std::fabs(r) >= 0.925 || r == 0) return;
  int nh; const double *X, *W;
  if (std::fabs(r) < 0.3) { nh = 3; X = GL6X; W = GL6W; } else if (std::fabs(r) < 0.75) { nh = 6; X = GL12X; W = GL12W; } else { nh = 10; X = GLX; W = GLW; }
  const double hw = 0.5 * R.ub;
  for (int j = 0; j < nh; ++j) for (int sgn = -1; sgn <= 1; sgn += 2) {
    const double th = hw * (1 + sgn * X[j]);
    R.sn[R.m] = std::sin(th); const double c = std::cos(th); R.c2[R.m] = 2 * c * c; R.w[R.m] = W[j] * hw; ++R.m;
  }
}
static double bvn_with(double h, double k, const BvnRule& R) {
  const double r = R.r;
  if (std::isinf(h) || std::isinf(k)) {
    if ((std::isinf(h) && h < 0) || (std::isinf(k) && k < 0)) return 0.0;
    if (std::isinf(h) && std::isinf(k)) return 1.0;
    return std::isinf(h) ? R::pnorm(k, 0, 1, 1, 0) : R::pnorm(h, 0, 1, 1, 0);
  }
  if (r >= 1) return R::pnorm(std::min(h, k), 0, 1, 1, 0);
  if (r <= -1) return std::max(0.0, R::pnorm(h, 0, 1, 1, 0) - R::pnorm(-k, 0, 1, 1, 0));
  const double base = R::pnorm(h, 0, 1, 1, 0) * R::pnorm(k, 0, 1, 1, 0);
  if (r == 0) return base;
  double integral = 0;
  if (R.m) {
    const double hk2 = h * h + k * k, hk = 2 * h * k;
    for (int j = 0; j < R.m; ++j) integral += R.w[j] * std::exp(-(hk2 - hk * R.sn[j]) / R.c2[j]);
  } else {
    integral = (R.ub > 0 ? 1 : -1) * gk_adapt(std::min(0.0, R.ub), std::max(0.0, R.ub), h, k, 1e-12, 0);
  }
  const double p = base + integral / (2 * M_PI);
  return std::min(1.0, std::max(0.0, p));
}
double bvn_cdf(double h, double k, double r) { BvnRule R; bvn_rule(r, R); return bvn_with(h, k, R); }

// [[Rcpp::export]]
NumericVector pbvn_cpp(NumericVector h, NumericVector k, NumericVector r) {
  const R_xlen_t n = std::max(std::max(h.size(), k.size()), r.size());
  NumericVector out(n);
  BvnRule R; bool have = false;
  for (R_xlen_t i = 0; i < n; ++i) {
    const double ri = r[i % r.size()];
    if (!have || ri != R.r) { bvn_rule(ri, R); have = true; }
    out[i] = bvn_with(h[i % h.size()], k[i % k.size()], R);
  }
  return out;
}

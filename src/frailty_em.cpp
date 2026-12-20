// omnireg: posterior integrals for gamma-frailty models with nonparametric baselines.
//
// Joint frailty model for recurrent events and a terminal event (Rondeau, Mathoulin-Pelissier, Jacqmin-Gadda, Brouste
// and Soubeyran 2007): given u ~ Gamma(1/theta, 1/theta), the recurrent intensity u r0(t) exp(x'beta) and the terminal
// hazard u^gamma lambda0(t) exp(z'alpha). With HR = the recurrent cumulative intensity over the subject's follow-up,
// HD the terminal cumulative hazard, m recurrent events and delta the terminal indicator, the part of the marginal
// log-likelihood that involves u is
//   log int exp{ s v - r e^v - HD e^(gamma v) } dv - log Gamma(1/theta) - log(theta) / theta,
// s = m + gamma delta + 1/theta, r = HR + 1/theta, v = log u: the integrand is log-concave in v, and the integral and
// posterior moments come from adaptive Gauss-Hermite quadrature at its mode (one fixed rule, so the log-likelihood is
// smooth in the parameters, as the profile Newton iteration and its difference Hessian need). Closed forms where the
// case is fixed by the data or the user: no terminal hazard (HD = 0), or gamma fixed at 0 or 1.
//
// Nested frailty model (Rondeau, Filleul and Joly 2006): cluster frailty Z ~ Gamma(1/alpha, 1/alpha), subgroup frailty
// W ~ Gamma(1/eta, 1/eta); W integrates out in closed form and Z by adaptive Gauss-Hermite quadrature on v = log Z for
// the kernel Z^(D + 1/alpha) exp(-Z / alpha) prod_j (1 + eta Z H_j)^-(d_j + 1/eta), log-concave in v.

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <Rmath.h>
#include <cmath>
#include <vector>

typedef Eigen::VectorXd Vec;


// [[Rcpp::export]]
Rcpp::List joint_estep(const Eigen::VectorXd& m, const Eigen::VectorXd& HR, const Eigen::VectorXd& delta, const Eigen::VectorXd& HD,
                       const Eigen::VectorXd& wt, double theta, double gamma, const Eigen::VectorXd& z, const Eigen::VectorXd& w, bool gamma_fixed) {
  int n = m.size(), Q = z.size();
  Vec Eu(n), Eug(n), Ev(n), Eugv(n), lli(n);
  double ll = 0, dth = 0, dga = 0, it = 1.0 / theta;
  double cst = -std::lgamma(it) - it * std::log(theta);
  for (int i = 0; i < n; ++i) {
    double s = m[i] + gamma * delta[i] + it, r = HR[i] + it, hd = HD[i];
    if (gamma_fixed && gamma == 1.0) { r += hd; hd = 0; }
    double li;
    if (hd == 0 || (gamma_fixed && gamma == 0.0)) {                          // closed form (gamma = 0: u^0 = 1, a constant factor)
      double c0 = gamma == 0.0 ? -hd : 0.0;
      li = std::lgamma(s) - s * std::log(r) + cst + c0;
      Eu[i] = s / r; Ev[i] = R::digamma(s) - std::log(r);
      if (gamma == 0.0) { Eug[i] = 1; Eugv[i] = Ev[i]; }
      else { Eug[i] = std::exp(std::lgamma(s + gamma) - std::lgamma(s) - gamma * std::log(r)); Eugv[i] = Eug[i] * (R::digamma(s + gamma) - std::log(r)); }
    } else {                                                // adaptive Gauss-Hermite on v = log u
      double v = 0.0;
      for (int k = 0; k < 200; ++k) {
        double ev = std::exp(v), eg = std::exp(gamma * v);
        double g1 = s - r * ev - gamma * hd * eg, g2 = -r * ev - gamma * gamma * hd * eg;
        double st = g1 / g2; if (st > 3) st = 3; if (st < -3) st = -3; v -= st; if (std::fabs(st) < 1e-12) break;
      }
      double ev = std::exp(v), eg = std::exp(gamma * v);
      double f0 = s * v - r * ev - hd * eg, sd = 1.0 / std::sqrt(r * ev + gamma * gamma * hd * eg);
      double S0 = 0, Su = 0, Sg = 0, Sv = 0, Sgv = 0;
      for (int q = 0; q < Q; ++q) {
        double vq = v + sd * z[q], u = std::exp(vq), ug = std::exp(gamma * vq);
        double om = w[q] * std::exp(s * vq - r * u - hd * ug - f0 + 0.5 * z[q] * z[q]);
        S0 += om; Su += om * u; Sg += om * ug; Sv += om * vq; Sgv += om * ug * vq;
      }
      li = f0 + std::log(S0 * sd * std::sqrt(2 * M_PI)) + cst;
      Eu[i] = Su / S0; Eug[i] = Sg / S0; Ev[i] = Sv / S0; Eugv[i] = Sgv / S0;
    }
    lli[i] = li; ll += wt[i] * li;
    dth += wt[i] * (-(Ev[i] - Eu[i]) + R::digamma(it) + std::log(theta) - 1.0) / (theta * theta);
    dga += wt[i] * (delta[i] * Ev[i] - HD[i] * Eugv[i]);
  }
  return Rcpp::List::create(Rcpp::Named("loglik") = ll, Rcpp::Named("lli") = lli, Rcpp::Named("Eu") = Eu, Rcpp::Named("Eug") = Eug,
                            Rcpp::Named("Ev") = Ev, Rcpp::Named("Eugv") = Eugv, Rcpp::Named("dtheta") = dth, Rcpp::Named("dgamma") = dga);
}

// cstart: start of each cluster's subgroups (length G + 1); d, H: events and cumulative hazard of each subgroup
// [[Rcpp::export]]
Rcpp::List nested_estep(const Eigen::VectorXi& cstart, const Eigen::VectorXd& d, const Eigen::VectorXd& H, double alpha, double eta,
                        const Eigen::VectorXd& z, const Eigen::VectorXd& w) {
  int G = cstart.size() - 1, J = d.size();
  Vec EZW(J);
  double ll = 0, dal = 0, det = 0, ia = 1.0 / alpha, ie = 1.0 / eta;
  double ca = -std::lgamma(ia) - ia * std::log(alpha);
  for (int g = 0; g < G; ++g) {
    int j0 = cstart[g], j1 = cstart[g + 1];
    double D = 0; for (int j = j0; j < j1; ++j) D += d[j];
    double s = D + ia;
    // log posterior kernel of Z beyond (s - 1) log Z: -Z/alpha - sum_j (d_j + 1/eta) log(1 + eta Z H_j)
    auto k1 = [&](double Z) { double v = ia, c = 0; for (int j = j0; j < j1; ++j) { double x = eta * Z * H[j]; v += (d[j] + ie) * eta * H[j] / (1 + x);
      c -= (d[j] + ie) * eta * H[j] * eta * H[j] / ((1 + x) * (1 + x)); } return std::make_pair(v, c); };   // -(d/dZ), d2/dZ2 of the sum part
    // adaptive Gauss-Hermite on v = log Z (log-concave): mode by Newton, curvature at the mode
    auto fv = [&](double v, double& g1, double& g2) {
      double Z = std::exp(v), val = s * v - Z * ia; g1 = s - Z * ia; g2 = -Z * ia;
      for (int j = j0; j < j1; ++j) { double a = d[j] + ie, x = eta * Z * H[j]; val -= a * std::log1p(x); g1 -= a * x / (1 + x); g2 -= a * x / ((1 + x) * (1 + x)); }
      return val; };
    double v = std::log(std::max(s, 1e-8) / (ia + 1e-300)), g1, g2;
    for (int k = 0; k < 200; ++k) { fv(v, g1, g2); double st = g1 / g2; if (st > 3) st = 3; if (st < -3) st = -3; v -= st; if (std::fabs(st) < 1e-13) break; }
    double f0 = fv(v, g1, g2), sd = 1.0 / std::sqrt(-g2);
    int Qn = z.size(); std::vector<double> Zq(Qn), om(Qn); double S0 = 0, Sv = 0, Sz = 0, Sde = 0;
    for (int q = 0; q < Qn; ++q) { double vq = v + sd * z[q], a, b; Zq[q] = std::exp(vq); om[q] = w[q] * std::exp(fv(vq, a, b) - f0 + 0.5 * z[q] * z[q]);
      S0 += om[q]; Sv += om[q] * vq; Sz += om[q] * Zq[q]; }
    double Ev = Sv / S0, Ez = Sz / S0, lint = f0 + std::log(S0 * sd * std::sqrt(2 * M_PI));
    for (int j = j0; j < j1; ++j) {
      double a = d[j] + ie, Sj = 0;
      for (int k = 0; k < Qn; ++k) Sj += om[k] * Zq[k] * a / (ie + Zq[k] * H[j]);
      EZW[j] = Sj / S0;
    }
    for (int k = 0; k < Qn; ++k) {
      double fe = 0;
      for (int j = j0; j < j1; ++j) { double x = eta * Zq[k] * H[j]; fe += std::log1p(x) / (eta * eta) - (d[j] + ie) * Zq[k] * H[j] / (1 + x); }
      Sde += om[k] * fe;
    }
    double cg = 0, dcg = 0;
    for (int j = j0; j < j1; ++j) {
      cg += std::lgamma(d[j] + ie) - std::lgamma(ie) + d[j] * std::log(eta);
      dcg += (-R::digamma(d[j] + ie) + R::digamma(ie)) / (eta * eta) + d[j] / eta;
    }
    ll += lint + ca + cg;
    dal += -(Ev - Ez) / (alpha * alpha) + (R::digamma(ia) + std::log(alpha) - 1.0) / (alpha * alpha);
    det += Sde / S0 + dcg;
  }
  return Rcpp::List::create(Rcpp::Named("loglik") = ll, Rcpp::Named("EZW") = EZW, Rcpp::Named("dalpha") = dal, Rcpp::Named("deta") = det);
}

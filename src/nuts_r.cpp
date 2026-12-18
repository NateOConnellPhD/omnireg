// No-U-turn sampler for a log density given as an R function returning list(lp, grad): the models whose
// likelihoods live outside the mixed-model engine (Cox, multinomial, quantile, nonlinear). Same sampler and
// adaptation (dual averaging, windowed dense or diagonal metric) as bayes_chain.
#include <RcppEigen.h>
#include <cmath>
// [[Rcpp::depends(RcppEigen)]]
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;
static const double INFv = std::numeric_limits<double>::infinity();

namespace nutsr {
struct RModel {
  Rcpp::Function f;
  explicit RModel(Rcpp::Function f_) : f(f_) {}
  double logp(const Vec& q, Vec& g) {
    // the target may call compiled code that syncs R's RNG state on entry and exit: hand it the current state and
    // take it back, or the sampler's draws would restart from a stale seed after every evaluation
    PutRNGstate();
    Rcpp::List r = f(Rcpp::wrap(q));
    GetRNGstate();
    double lp = Rcpp::as<double>(r["lp"]);
    if (!std::isfinite(lp)) { g = Vec::Zero(q.size()); return -INFv; }
    g = Rcpp::as<Vec>(r["grad"]);
    for (int i = 0; i < g.size(); ++i) if (!std::isfinite(g[i])) return -INFv;
    return lp;
  }
};
struct PS { Vec q, p, g; double lp; };
class Nuts {
public:
  RModel& mod; int dim; Vec minv; double eps = 1.0; int maxDepth = 10; double maxDeltaH = 1000;
  bool dense = false; Mat Minv, Lminv;
  PS z; int depth = 0; bool divergent = false; int nLeap = 0;
  Nuts(RModel& m_, int d) : mod(m_), dim(d), minv(Vec::Ones(d)), Minv(Mat::Identity(d, d)), Lminv(Mat::Identity(d, d)) {}
  double unif() { return R::unif_rand(); }
  Vec sharp(const PS& s) const { return dense ? Vec(Minv * s.p) : Vec((minv.array() * s.p.array()).matrix()); }
  double H(const PS& s) const { return -s.lp + 0.5 * s.p.dot(sharp(s)); }
  void evalAt(PS& s) { s.lp = mod.logp(s.q, s.g); }
  void leapfrog(PS& s, double e) { s.p += 0.5 * e * s.g; s.q += e * sharp(s); evalAt(s); s.p += 0.5 * e * s.g; }
  void drawP(PS& s) {
    Vec zz(dim); for (int i = 0; i < dim; ++i) zz[i] = R::norm_rand();
    if (dense) s.p = Lminv.transpose().triangularView<Eigen::Upper>().solve(zz);
    else for (int i = 0; i < dim; ++i) s.p[i] = zz[i] / std::sqrt(minv[i]);
  }
  static bool crit(const Vec& pm, const Vec& pp, const Vec& rho) { return pp.dot(rho) > 0 && pm.dot(rho) > 0; }
  static double lse(double a, double b) { if (a == -INFv) return b; if (b == -INFv) return a; double m = std::max(a, b); return m + std::log(std::exp(a - m) + std::exp(b - m)); }
  bool buildTree(int d, PS& zp, Vec& psBeg, Vec& psEnd, Vec& rho, Vec& pBeg, Vec& pEnd, double H0, double sgn, double& lsw, double& sumMetro) {
    if (d == 0) {
      leapfrog(z, sgn * eps); ++nLeap;
      double h = H(z); if (std::isnan(h)) h = INFv;
      if (h - H0 > maxDeltaH) divergent = true;
      lsw = lse(lsw, H0 - h); sumMetro += (H0 - h > 0) ? 1.0 : std::exp(H0 - h);
      zp = z; psBeg = sharp(z); psEnd = psBeg; rho += z.p; pBeg = z.p; pEnd = pBeg;
      return !divergent;
    }
    double lswInit = -INFv; Vec pInitEnd(dim), psInitEnd(dim), rhoInit = Vec::Zero(dim);
    if (!buildTree(d - 1, zp, psBeg, psInitEnd, rhoInit, pBeg, pInitEnd, H0, sgn, lswInit, sumMetro)) return false;
    PS zpf = z; double lswFin = -INFv; Vec pFinBeg(dim), psFinBeg(dim), rhoFin = Vec::Zero(dim);
    if (!buildTree(d - 1, zpf, psFinBeg, psEnd, rhoFin, pFinBeg, pEnd, H0, sgn, lswFin, sumMetro)) return false;
    double lswSub = lse(lswInit, lswFin); lsw = lse(lsw, lswSub);
    if (lswFin > lswSub) zp = zpf; else if (unif() < std::exp(lswFin - lswSub)) zp = zpf;
    Vec rhoSub = rhoInit + rhoFin; rho += rhoSub;
    bool persist = crit(psBeg, psEnd, rhoSub);
    persist = persist && crit(psBeg, psFinBeg, Vec(rhoInit + pFinBeg));
    persist = persist && crit(psInitEnd, psEnd, Vec(rhoFin + pInitEnd));
    return persist;
  }
  double transition() {
    drawP(z);
    PS zf = z, zb = z, zs = z, zp = z;
    Vec pff = z.p, psff = sharp(z), pfb = z.p, psfb = psff, pbf = z.p, psbf = psff, pbb = z.p, psbb = psff;
    Vec rho = z.p; double lsw = 0, H0 = H(z), sumMetro = 0; nLeap = 0; depth = 0; divergent = false;
    while (depth < maxDepth) {
      Vec rhoF = Vec::Zero(dim), rhoB = Vec::Zero(dim); bool valid; double lswSub = -INFv;
      if (unif() > 0.5) { z = zf; rhoB = rho; pbf = pfb; psbf = psfb; valid = buildTree(depth, zp, psfb, psff, rhoF, pfb, pff, H0, 1.0, lswSub, sumMetro); zf = z; }
      else { z = zb; rhoF = rho; pfb = pbf; psfb = psbf; valid = buildTree(depth, zp, psbf, psbb, rhoB, pbf, pbb, H0, -1.0, lswSub, sumMetro); zb = z; }
      if (!valid) break;
      ++depth;
      if (lswSub > lsw) zs = zp; else if (unif() < std::exp(lswSub - lsw)) zs = zp;
      lsw = lse(lsw, lswSub); rho = rhoB + rhoF;
      bool persist = crit(psbb, psff, rho);
      persist = persist && crit(psbb, psfb, Vec(rhoB + pfb));
      persist = persist && crit(psbf, psff, Vec(rhoF + pbf));
      if (!persist) break;
    }
    z = zs;
    return nLeap ? sumMetro / nLeap : 0.0;
  }
  void initStepsize() {
    PS z0 = z; drawP(z); double H0 = H(z); PS zs = z;
    leapfrog(z, eps); double h = H(z); if (std::isnan(h)) h = INFv;
    double delta = H0 - h; int dir = delta > std::log(0.8) ? 1 : -1;
    for (int it = 0; it < 100; ++it) {
      z = zs; drawP(z); H0 = H(z); leapfrog(z, eps); h = H(z); if (std::isnan(h)) h = INFv; delta = H0 - h;
      if (dir == 1 && !(delta > std::log(0.8))) break;
      if (dir == -1 && !(delta < std::log(0.8))) break;
      eps = dir == 1 ? 2 * eps : 0.5 * eps;
      if (eps > 1e7 || eps < 1e-12) break;
    }
    z = z0;
  }
};
}  // namespace nutsr

// [[Rcpp::export]]
Rcpp::List nuts_r_chain(Rcpp::Function logp, Eigen::VectorXd x0, int warmup, int iter, double adaptDelta, int maxDepth, bool dense,
                        Rcpp::Nullable<Rcpp::NumericMatrix> Minv0 = R_NilValue) {
  using namespace nutsr;
  const int dim = x0.size();
  RModel mod(logp); Nuts nuts(mod, dim); nuts.maxDepth = maxDepth; nuts.dense = dense;
  if (Minv0.isNotNull()) { Rcpp::NumericMatrix M0(Minv0); Mat Mi = Eigen::Map<Mat>(M0.begin(), M0.nrow(), M0.ncol());
    if (Mi.rows() == dim) { if (dense) { Eigen::LLT<Mat> lm(Mi); if (lm.info() == Eigen::Success) { nuts.Minv = Mi; nuts.Lminv = lm.matrixL(); } }
      else nuts.minv = Mi.diagonal().cwiseMax(1e-8); } }
  nuts.z.q = x0; nuts.z.p = Vec::Zero(dim); nuts.evalAt(nuts.z);
  if (!std::isfinite(nuts.z.lp)) Rcpp::stop("the log posterior is not finite at the initial values");
  nuts.initStepsize();
  int initBuf = 75, termBuf = 50, baseWin = 25;
  if (warmup < 20) { initBuf = warmup; termBuf = 0; baseWin = 0; }
  else if (initBuf + baseWin + termBuf > warmup) { initBuf = (int)(0.15 * warmup); termBuf = (int)(0.1 * warmup); baseWin = warmup - initBuf - termBuf; }
  int winSize = baseWin, winEnd = initBuf + winSize;
  double mu = std::log(10 * nuts.eps), sbar = 0, xbar = 0; int cnt = 0; const double gam = 0.05, t0 = 10, kap = 0.75;
  Vec wMean = Vec::Zero(dim), wM2 = Vec::Zero(dim); Mat wC = Mat::Zero(dense ? dim : 0, dense ? dim : 0); int wN = 0;
  const int total = warmup + iter;
  Mat draws(iter, dim); Rcpp::NumericVector acc(total), stepv(total), lpv(total), energy(total); Rcpp::IntegerVector tdep(total), nlf(total), div(total);
  for (int it = 0; it < total; ++it) {
    if ((it + 1) % 50 == 0) Rcpp::checkUserInterrupt();
    double a = nuts.transition();
    acc[it] = a; stepv[it] = nuts.eps; tdep[it] = nuts.depth; nlf[it] = nuts.nLeap; div[it] = nuts.divergent ? 1 : 0;
    lpv[it] = nuts.z.lp; energy[it] = nuts.H(nuts.z);
    if (it < warmup) {
      ++cnt; double adapt = std::min(1.0, a), eta_ = 1.0 / (cnt + t0);
      sbar = (1 - eta_) * sbar + eta_ * (adaptDelta - adapt);
      double xx = mu - sbar * std::sqrt((double)cnt) / gam, xe = std::pow((double)cnt, -kap);
      xbar = (1 - xe) * xbar + xe * xx; nuts.eps = std::exp(xx);
      if (baseWin > 0 && it >= initBuf && it < warmup - termBuf) {
        ++wN; Vec dlt = nuts.z.q - wMean; wMean += dlt / wN; Vec dlt2 = nuts.z.q - wMean;
        wM2 += (dlt.array() * dlt2.array()).matrix();
        if (dense) wC += dlt * dlt2.transpose();
        if (it + 1 == winEnd) {
          if (dense) { Mat C = wC / std::max(wN - 1, 1); C = 0.5 * (C + C.transpose());
            Mat Mi = (wN / (wN + 5.0)) * C; Mi.diagonal().array() += 1e-3 * (5.0 / (wN + 5.0));
            Eigen::LLT<Mat> lm(Mi); if (lm.info() == Eigen::Success) { nuts.Minv = Mi; nuts.Lminv = lm.matrixL(); } wC.setZero(); }
          else { Vec var = wM2 / std::max(wN - 1, 1); nuts.minv = ((wN / (wN + 5.0)) * var.array() + 1e-3 * (5.0 / (wN + 5.0))).matrix(); }
          wN = 0; wMean.setZero(); wM2.setZero();
          winSize *= 2; winEnd = it + 1 + winSize;
          if (winEnd + 2 * winSize > warmup - termBuf) winEnd = warmup - termBuf;
          nuts.initStepsize(); mu = std::log(10 * nuts.eps); sbar = 0; xbar = 0; cnt = 0;
        }
      }
      if (it + 1 == warmup) nuts.eps = std::exp(xbar);
    } else draws.row(it - warmup) = nuts.z.q.transpose();
  }
  return Rcpp::List::create(Rcpp::_["draws"] = draws, Rcpp::_["accept"] = acc, Rcpp::_["stepsize"] = stepv, Rcpp::_["treedepth"] = tdep,
    Rcpp::_["n_leapfrog"] = nlf, Rcpp::_["divergent"] = div, Rcpp::_["lp"] = lpv, Rcpp::_["energy"] = energy, Rcpp::_["stepsize_final"] = nuts.eps);
}

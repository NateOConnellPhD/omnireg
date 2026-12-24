// Shared pieces of the R interface of the penalized engine (settings, predictors, training
// problems, path dispatch and results).
#ifndef OMNIREG_PEN_R_H
#define OMNIREG_PEN_R_H

#include <RcppEigen.h>
#include "pen_solve.h"
#include "pen_more.h"
#include "pen_group.h"

namespace penr {
using namespace Rcpp;

inline pen::Settings read_settings(const List& s) {
  pen::Settings S;
  S.family = as<int>(s["family"]);
  S.link = as<int>(s["link"]);
  S.variance = as<int>(s["variance"]);
  S.theta = as<double>(s["theta"]);
  S.penalty = as<int>(s["penalty"]);
  S.alpha = as<double>(s["alpha"]);
  S.gamma = as<double>(s["gamma"]);
  S.intercept = as<bool>(s["intercept"]);
  S.standardize = as<bool>(s["standardize"]);
  S.thresh = as<double>(s["thresh"]);
  S.maxit = static_cast<long>(as<double>(s["maxit"]));
  S.pf = as<std::vector<double>>(s["pf"]);
  LogicalVector ex = s["exclude"];
  S.excl.assign(ex.begin(), ex.end());
  S.lo = as<std::vector<double>>(s["lower"]);
  S.hi = as<std::vector<double>>(s["upper"]);
  S.fdev = as<double>(s["fdev"]);
  S.devmax = as<double>(s["devmax"]);
  S.mnlam = as<int>(s["mnlam"]);
  S.dfmax = as<int>(s["dfmax"]);
  S.pmax = as<int>(s["pmax"]);
  S.covariance = as<bool>(s["covariance"]);
  if (s.containsElementNamed("polish")) S.polish = as<bool>(s["polish"]);
  if (s.containsElementNamed("cv_stop")) S.cv_stop = as<int>(s["cv_stop"]);
  if (s.containsElementNamed("warm") && !Rf_isNull(s["warm"])) S.warm = as<std::vector<double>>(s["warm"]);
  S.pmin = as<double>(s["pmin"]);
  S.early_stop = as<bool>(s["early_stop"]);
  if (s.containsElementNamed("nclass")) S.nclass = as<int>(s["nclass"]);
  if (s.containsElementNamed("grouped")) S.grouped = as<bool>(s["grouped"]);
  if (s.containsElementNamed("cox_hess")) S.cox_hess = as<int>(s["cox_hess"]);
  return S;
}

// Predictors from R: a numeric matrix, or a dgCMatrix kept sparse.
struct XIn {
  bool sparse = false;
  int n = 0, p = 0;
  const double* x = nullptr;
  IntegerVector xi, xp;
  NumericVector xx;
  NumericMatrix xd;
};

inline void read_x(SEXP x, XIn& in) {
  if (Rf_isS4(x)) {
    S4 m(x);
    IntegerVector dim = m.slot("Dim");
    in.sparse = true; in.n = dim[0]; in.p = dim[1];
    in.xi = as<IntegerVector>(m.slot("i")); in.xp = as<IntegerVector>(m.slot("p")); in.xx = as<NumericVector>(m.slot("x"));
  } else {
    in.xd = NumericMatrix(x);
    in.n = in.xd.nrow(); in.p = in.xd.ncol(); in.x = in.xd.begin();
  }
}

// Number of linear predictors (or responses) of a family.
inline int nlp_of(const pen::Settings& S) { return (S.family == pen::MULTI || S.family == pen::MGAUSS) ? S.nclass : 1; }

// Training rows (source indices, in training order) as segments of consecutive source rows.
inline std::vector<pen::Seg> to_segs(const std::vector<int>& rows) {
  std::vector<pen::Seg> sg;
  for (size_t t = 0; t < rows.size(); ++t) {
    if (!sg.empty() && sg.back().from + sg.back().len == rows[t]) sg.back().len++;
    else sg.push_back({rows[t], 1});
  }
  return sg;
}

// The problem on the training rows `rows` (source indices, in training order).
inline void prepare_rows(const XIn& in, const double* y, int nresp, const double* w, const double* off,
                         const std::vector<int>& rows, const pen::Settings& S, pen::Prob& P) {
  const int nt = static_cast<int>(rows.size()), nlp = nlp_of(S);
  if (in.sparse) {
    std::vector<int> map(in.n, -1);
    for (int t = 0; t < nt; ++t) map[rows[t]] = t;
    std::vector<double> yt(static_cast<size_t>(nt) * nresp), wt(nt), ot(off ? static_cast<size_t>(nt) * nlp : 0);
    for (int t = 0; t < nt; ++t) {
      for (int k = 0; k < nresp; ++k) yt[static_cast<size_t>(k) * nt + t] = y[static_cast<size_t>(k) * in.n + rows[t]];
      wt[t] = w[rows[t]];
      if (off) for (int k = 0; k < nlp; ++k) ot[static_cast<size_t>(k) * nt + t] = off[static_cast<size_t>(k) * in.n + rows[t]];
    }
    pen::prepare_sparse(in.xp.begin(), in.xi.begin(), in.xx.begin(), in.p, map, nt, yt.data(), nresp, wt.data(),
                        off ? ot.data() : nullptr, nlp, S, P);
  } else {
    pen::prepare_dense(in.x, in.n, in.p, to_segs(rows), y, nresp, w, off, nlp, S, P);
  }
}

inline bool keep_going(int, const std::vector<double>&, double) { return true; }

// The path on one training problem.
template <class CB>
inline void run_path(const pen::Prob& P, const pen::Settings& S, const std::vector<double>& ulam, int nlam, double ratio,
                     const pen::Start* st, bool keep, pen::Path& out, CB cb, pen::CovView* view = nullptr,
                     std::vector<std::vector<double>>* memo = nullptr) {
  using namespace pen;
  if (S.family == GAUSS) {
    if (S.covariance) {
      if (P.sparse) gauss_cov_sparse(P, S, ulam, nlam, ratio, st, keep, out, cb, view, memo);
      else gauss_cov_dense(P, S, ulam, nlam, ratio, st, keep, out, cb, view, memo);
    } else if (P.sparse) {
      SparseOps ops(P);
      for (int i = 0; i < P.n; ++i) ops.rt[i] = P.w[i] * P.y[i];
      ops.set_weights(P.w.data());
      gauss_naive(P, S, ulam, nlam, ratio, st, keep, out, cb, ops);
    } else {
      DenseSq ops(P);
      gauss_naive(P, S, ulam, nlam, ratio, st, keep, out, cb, ops);
    }
  } else if (S.family == BINOM || S.family == POIS || S.family == GLM) {
    GlmLik L(P, S);
    if (P.sparse) { SparseOps ops(P); glm_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, L); }
    else { DenseGlm ops(P); glm_path(P, S, ulam, nlam, ratio, st, keep, out, cb, ops, L); }
  } else {
    run_more(P, S, ulam, nlam, ratio, st, keep, out, cb);
  }
}

inline List path_list(const pen::Path& out, int rows, int nlp) {
  std::vector<int> bi, bp(out.nfit + 1, 0);
  std::vector<double> bx;
  for (int m = 0; m < out.nfit; ++m) {
    const double* b = out.beta.data() + static_cast<size_t>(rows) * m;
    for (int j = 0; j < rows; ++j) if (b[j] != 0.0) { bi.push_back(j); bx.push_back(b[j]); }
    bp[m + 1] = static_cast<int>(bi.size());
  }
  NumericMatrix a0(nlp, out.nfit);
  for (int m = 0; m < out.nfit; ++m) for (int k = 0; k < nlp; ++k) a0(k, m) = out.a0[static_cast<size_t>(m) * nlp + k];
  return List::create(_["a0"] = a0, _["beta_i"] = wrap(bi), _["beta_p"] = wrap(bp), _["beta_x"] = wrap(bx),
                      _["lambda"] = wrap(out.lambda), _["dev.ratio"] = wrap(out.dev), _["df"] = wrap(out.df),
                      _["nulldev"] = out.nulldev, _["npasses"] = static_cast<double>(out.npass), _["err"] = out.err,
                      _["msg"] = out.msg, _["lmax"] = out.lmax);
}


}  // namespace penr

#endif

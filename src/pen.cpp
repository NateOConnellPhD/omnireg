// R interface of the penalized engine: path fits.
#include "pen_r.h"

using namespace Rcpp;
using namespace penr;

// Full-data path. warm: original-scale coefficients and intercepts at penalty warm_lam.
// [[Rcpp::export]]
List pen_fit_cpp(SEXP x, NumericVector y, int nresp, NumericVector w, NumericVector offset, List spec,
                 NumericVector lambda, int nlam, double ratio, List extra,
                 NumericVector warm_beta = NumericVector(0), NumericVector warm_a0 = NumericVector(0), double warm_lam = 0.0) {
  pen::Settings S = read_settings(spec);
  XIn in; read_x(x, in);
  const int nlp = nlp_of(S);
  pen::Prob P;
  pen::Path out;
  std::vector<double> ulam(lambda.begin(), lambda.end());
  try {
    std::vector<int> rows(in.n);
    for (int i = 0; i < in.n; ++i) rows[i] = i;
    if (S.family == pen::COX) rows = pen::cox_rows(rows, y.begin(), extra);
    if (extra.containsElementNamed("group") && !Rf_isNull(extra["group"])) {
      // group penalties: squared error runs as a GLM with the identity link (response unscaled)
      pen::Settings S2 = S;
      if (S.family == pen::GAUSS) { S2.family = pen::GLM; S2.link = pen::IDENT; S2.variance = pen::VCONST; }
      prepare_rows(in, y.begin(), nresp, w.begin(), offset.size() ? offset.begin() : nullptr, rows, S2, P);
      attach_extra(P, S2, extra, rows);
      pen::GroupSpec GS;
      GS.gid = as<std::vector<int>>(extra["group"]);
      GS.mult = as<std::vector<double>>(extra["group_mult"]);
      if (extra.containsElementNamed("sgl_tau") && !Rf_isNull(extra["sgl_tau"])) { GS.ortho = false; GS.tau = as<double>(extra["sgl_tau"]); }
      if (static_cast<int>(GS.gid.size()) != in.p) stop("group must have one value per predictor");
      pen::Prob Q; pen::GroupDesign D;
      pen::group_design(P, S2, GS, Q, D);
      if (S2.family == pen::COX) { pen::CoxLik L(Q, S2); pen::DenseGlm ops(Q); pen::group_path(P, Q, D, GS, S2, ulam, nlam, ratio, true, out, keep_going, ops, L); }
      else { pen::GlmLik L(Q, S2); pen::DenseGlm ops(Q); pen::group_path(P, Q, D, GS, S2, ulam, nlam, ratio, true, out, keep_going, ops, L); }
      List Lr = path_list(out, in.p, 1);
      Lr["usable"] = wrap(P.use);
      return Lr;
    }
    prepare_rows(in, y.begin(), nresp, w.begin(), offset.size() ? offset.begin() : nullptr, rows, S, P);
    attach_extra(P, S, extra, rows);
    if (warm_beta.size() == static_cast<R_xlen_t>(in.p) * nlp && warm_a0.size() == nlp) {
      pen::Start st = start_from_original(P, S, warm_beta.begin(), warm_a0.begin(), warm_lam);
      run_path(P, S, ulam, nlam, ratio, &st, true, out, keep_going);
    } else {
      run_path(P, S, ulam, nlam, ratio, nullptr, true, out, keep_going);
    }
  } catch (std::exception& e) {
    stop(e.what());
  }
  List L = path_list(out, in.p * nlp, nlp);
  L["usable"] = wrap(P.use);
  return L;
}

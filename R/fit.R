# ---------------------------------------------------------------------------------------------
# reg(): one entry point for linear, generalized linear, ordinal and beta regression, with or
# without random effects. Linear mixed models: profiled ML/REML. Others: Laplace approximation
# (adaptive Gauss-Hermite with nAGQ > 1 for a single scalar random effect). Models without random
# effects are fitted by the same engine with a zero-variance dummy term, so every method applies.
# ---------------------------------------------------------------------------------------------

# A family or penalty argument written as a call to (or the name of) an exported omnireg constructor, such as
# `cox()` or `ridge()`, means omnireg's constructor even when a package attached after omnireg masks the name
# (survival::ridge, timereg::cox, glmmTMB::nbinom2, ...). Returns list(value) for such an argument, NULL otherwise
# (the argument is then evaluated as usual). A bare symbol bound to a non-function, a call through `::`, and an
# object passed by do.call() are left alone.
own_ctor <- function(e, env) {
  sym <- if (is.call(e) && is.symbol(e[[1]])) e[[1]] else if (is.symbol(e)) e else return(NULL)
  f <- as.character(sym)
  ns <- asNamespace("omnireg")
  if (!f %in% getNamespaceExports(ns)) return(NULL)
  own <- get(f, envir = ns)
  if (!is.function(own)) return(NULL)
  if (is.symbol(e)) {
    v <- get0(f, envir = env)
    if (!is.function(v) || identical(v, own)) return(NULL)
    return(list(own))
  }
  g <- get0(f, envir = env, mode = "function")
  if (!is.null(g) && identical(g, own)) return(NULL)
  e[[1]] <- own
  list(eval(e, env))
}

#' Fit a regression model, with or without random effects
#'
#' `reg()` fits linear, generalized linear, ordinal, beta and zero-inflated models, with or
#' without random effects, by (RE)ML or Laplace/adaptive Gauss-Hermite quadrature.
#'
#' Every argument that is given acts on the fit: an argument the chosen kind of model cannot use is an
#' error rather than silently ignored. Arguments at their defaults, and `start`, `control` and
#' `factorization`, are always accepted.
#'
#' @section Lifecycle:
#' Stable, except these experimental parts (validated by simulation, internal consistency or against a reference
#' for part of the model class; their interface and defaults may change): Bayesian fits (`method = "bayes"`),
#' quantile regression with random effects, robust (DAS-tau) mixed models, survey-weighted mixed models, and
#' penalized fits with random effects. See the README's Maturity section.
#' @param formula lme4-style formula. Random-effects terms: (1 | g), (1 + x | g), (x || g), nested
#'   (1 | a/b) and crossed terms. Covariance structures wrap a term: diag(), homdiag(), cs(), homcs(),
#'   ar1(), hetar1(), toep(), homtoep(), propto(term, K); us() is the default. Penalized smooths:
#'   s(x), s(x, by = f), te(x, z) (mgcv bases, smoothing parameters by (RE)ML). Regression splines
#'   ns(), bs(), poly() and rcs() can be used as fixed terms.
#' @param data data frame
#' @param family gaussian(), binomial(link), poisson(), nbinom2(), Gamma("log"), beta_family(),
#'   cumulative(link) (ordinal cumulative link), cratio(link) (continuation ratio). With the gaussian family an
#'   ordered-factor response is modeled as continuous on its level codes 1, ..., K (with a warning when `family`
#'   is not given, pointing to cumulative()); an unordered factor or character response stops. A family written
#'   as a call to its constructor, such as `cox()` or `nbinom2()`, is omnireg's even where a package attached
#'   later (timereg, glmmTMB, VGAM) has a function of that name; so is a penalty such as `ridge()` (survival).
#' @param REML restricted maximum likelihood. The default (NULL) is TRUE for linear mixed models (profiled REML)
#'   and FALSE otherwise; TRUE for other families integrates the fixed effects out with the random effects in
#'   the Laplace approximation (flat prior), as glmmTMB's REML = TRUE.
#' @param weights prior weights (precision weights for gaussian; for binomial with a proportion
#'   response, the number of trials), or a residual variance function ([var_ident()], [var_power()], ...; nlme's are accepted)
#' @param offset offset added to the linear predictor
#' @param correlation residual correlation within clusters for linear mixed models: an nlme
#'   correlation ([car1()], [arma()], [symm()], spatial [sp_exp()], ..., the visit structures [us()], [ar1()], [cs()], [toep()];
#'   nlme's corStruct objects are accepted), e.g. car1(time | id)
#' @param cov named list of custom covariance structures (reg_cov()) for random-effects terms, by
#'   grouping-factor name
#' @param ziformula one-sided formula for the zero-inflation probability (logit link; fixed effects),
#'   e.g. ~ 1 or ~ x; Poisson and nbinom2 families. Default ~0 (none)
#' @param dispformula one-sided formula for the log dispersion (NB2 size k, Gamma shape, beta precision);
#'   default ~1 (constant)
#' @param penalty "none", "firth" (Firth's bias-reduction penalty; binomial and Poisson models
#'   without random effects), or a penalty for penalized regression: [lasso()], [elastic_net()],
#'   [ridge()], [mcp()], [scad()], [group_lasso()], [sparse_group_lasso()], [adaptive_lasso()]
#'   (gaussian, binomial, Poisson and other GLM families, multinomial, several gaussian responses
#'   (`cbind(y1, y2) ~ ...`) and Cox models; with random-effects terms, the fixed effects of linear
#'   and generalized linear mixed models, see the "Mixed models" section of [reg_penalties]). The
#'   penalty level is chosen as `tune` says. Penalized fits give no standard errors.
#' @param tune for penalized fits: how the penalty level is chosen, [reg_tune()] (default: O'Connell's
#'   procedure for the lasso and elastic net, cross-validation otherwise; BIC for mixed models)
#' @param nAGQ number of adaptive Gauss-Hermite points per random-effect dimension (1 = Laplace); > 1 needs the
#'   random-effects terms on one grouping factor, or on factors nested in one another (integrated level by level)
#' @param contrasts contrasts for factors, as in model.matrix
#' @param control list: factr, pgtol, maxit, m (L-BFGS-B settings)
#' @param method "likelihood" (default: ML, REML or Laplace / quadrature) or "bayes" (posterior sampling of the same model
#'   by NUTS; see prior, chains, iter). Gaussian models integrate the random effects out analytically.
#' @param prior priors for method = "bayes", from reg_prior(); default flat on fixed effects, uniform on SDs, LKJ(1)
#' @param chains,iter,warmup number of chains, iterations per chain (including warmup), warmup iterations
#' @param adapt_delta target acceptance rate of the step-size adaptation (raise toward 0.95 after divergences)
#' @param max_treedepth maximum NUTS tree depth
#' @param seed random seed for the chains
#' @param factorization sparse-matrix method: "auto", "sparse" or "block"
#' @param select smooth-term selection (as mgcv's \code{select = TRUE}): each smooth also gets a penalty
#'   on its null space, so the whole term can be shrunk out of the model
#' @param discrete for large data with smooth terms (as mgcv's \code{bam(discrete = TRUE)}): the smooths'
#'   covariates are rounded to an equal-spaced grid (1000 values for one-variable smooths, 200 per axis
#'   for two-variable smooths, 40 for more; or a number of values given here), and the engine forms its
#'   cross-products over the distinct basis rows instead of all observations. An approximation: the fit
#'   is the model for the rounded covariates.
#' @param map fix or tie parameters, as glmmTMB's map: a list with any of `beta` (fixed effects), `cov`
#'   (covariance parameters, in the order of `fit$map$names`), `zi`, `disp` (zero-inflation and dispersion
#'   coefficients) and `family` (family parameters). Each is a vector with one entry per parameter: NA fixes
#'   the parameter at its value in `start` (`start$beta`, `start$psi`, `start$extra`; the default start
#'   otherwise) and equal values tie parameters to one estimate.
#' @param start optional list(psi = , beta = , extra = ) of starting values
#' @param id cluster variable: giving it fits generalized estimating equations (GEE) instead of a
#'   likelihood model. The formula then has no random-effects terms.
#' @param corstr GEE working correlation: "independence" (default), "exchangeable", "ar1",
#'   "m-dependent", "unstructured" or "fixed". With `family = cumulative()` (ordinal GEE: a cumulative-link marginal
#'   model, Lipsitz, Kim and Zhao 1994) the working association between two responses of a cluster is a global odds
#'   ratio: "independence" (the estimates are the cumulative-link ML estimates, with cluster-robust covariance),
#'   "exchangeable" (one odds ratio for all pairs) or "unstructured" (one per pair of waves), estimated by moment
#'   equations; the robust, CR1 and model-based covariances are available
#' @param waves GEE: position of each observation within its cluster (time); default the data order
#' @param Mv GEE: number of lags for "m-dependent"
#' @param R GEE: the working correlation matrix for corstr = "fixed" (one row per wave)
#' @param scale_fix,scale_value GEE: fix the scale parameter at scale_value instead of estimating it
#' @param pql fit binomial and poisson models by penalized quasi-likelihood (performance iteration, as
#'   \code{mgcv::bam}): each step fits the weighted gaussian working model by REML (or ML), with the scale held at 1.
#'   Much faster than the Laplace fit for large data; the estimates are PQL's, which can be biased for binary data
#'   with large variance components. Every method then works on the fit as usual. With a `penalty` and random effects,
#'   `pql = TRUE` fits the penalized GLMM by penalized quasi-likelihood (as glmmLasso) instead of the penalized Laplace
#'   likelihood.
#' @param design a complex survey design from svy_design(): design-weighted estimates with linearization standard
#'   errors. With random effects (one grouping factor, Gaussian, binomial or Poisson), a two-level model by
#'   multilevel pseudo-likelihood with `svy_design(weights = ~ cluster_weight + unit_weight)` and the design-based
#'   sandwich covariance
#' @param mediation causal mediation: [reg_medspec()] with the mediator models; `formula` is then the outcome model, each
#'   mediator model is fitted with the same data, weights and other arguments, and the result is that of
#'   [reg_mediate()] on the fits
#' @param nonlinear nonlinear mixed model: [reg_nlspec()]; `formula` is `response ~ nonlinear expression` (fitted by
#'   [reg_nl()])
#' @param multi several responses with shared random effects and correlated residuals: [reg_mvspec()]; `formula` is a
#'   list of formulas, one per response (fitted by [reg_multi()])
#' @param joint joint longitudinal and survival model: [reg_jmspec()]; `formula` is the longitudinal mixed model,
#'   fitted first, then the joint model by [reg_joint()]
#' @param causal average treatment effects by weighting: [reg_causalspec()]; `formula` is the outcome model
#'   `y ~ treatment` (IPW) or `y ~ covariates` (AIPW), fitted by [reg_ipw()] or [reg_aipw()]
#' @param na.action rows with missing values are left out of the fit; `na.omit` (default) gives residuals, fitted
#'   values and predictions for the rows used, `na.exclude` pads them with `NA` to one value per row of `data`,
#'   `na.fail` stops when any row is incomplete
#' @export
reg <- function(formula, data, family = gaussian(), REML = NULL, weights = NULL, offset = NULL, correlation = NULL,
               cov = NULL, ziformula = ~0, dispformula = ~1, penalty = c("none", "firth"), tune = NULL, nAGQ = 1L, contrasts = NULL,
               control = list(), method = c("likelihood", "bayes"), start = NULL,
               id = NULL, corstr = "independence", waves = NULL, Mv = 1, R = NULL, scale_fix = FALSE, scale_value = 1,
               prior = NULL, chains = 4, iter = 2000, warmup = floor(iter / 2), adapt_delta = 0.8, max_treedepth = 10, seed = NULL,
               factorization = c("auto", "sparse", "block"), map = NULL, select = FALSE, discrete = FALSE, pql = FALSE, design = NULL,
               mediation = NULL, nonlinear = NULL, multi = NULL, joint = NULL, causal = NULL, na.action = na.omit) {
  cl <- match.call()
  if (!missing(family) && !is.null(oc <- own_ctor(substitute(family), parent.frame()))) family <- oc[[1]]
  if (!missing(penalty) && !is.null(oc <- own_ctor(substitute(penalty), parent.frame()))) penalty <- oc[[1]]
  if (!is.null(mediation)) return(reg_mediation_fit(cl, mediation, parent.frame()))
  if (!is.null(nonlinear) || !is.null(multi) || !is.null(joint) || !is.null(causal))
    return(reg_special_fit(cl, list(nonlinear = nonlinear, multi = multi, joint = joint, causal = causal), parent.frame()))
  method <- match.arg(method)
  if (!missing(data)) data <- gaussian_factor_response(formula, data, family, missing(family))
  # every argument that is given must act on the fit: a branch that cannot use one stops rather than ignore it
  data0 <- if (missing(data)) NULL else data; env0 <- parent.frame()
  only <- function(uses, what) reg_check_args(cl, data0, env0, uses, what, method)
  if (!is.null(design)) {
    if (method == "bayes") stop("method = \"bayes\" is not available with survey designs")
    if (!is.null(substitute(weights))) stop("survey designs take their sampling weights from svy_design(weights = ); remove weights")
    only(c("design", "offset", "REML", "contrasts", "nAGQ", "control"), "survey designs")
    if (length(find_bars(formula[[length(formula)]])))     # random effects: multilevel pseudo-likelihood
      return(fit_survey_mixed(formula, data, family, design, cl, parent.frame(), offset = eval(substitute(offset), data, parent.frame()),
                              nAGQ = nAGQ, contrasts = contrasts, control = control))
    if (nAGQ != 1L) stop("nAGQ: survey designs with random effects only")
    return(fit_survey(formula, data, family, design, cl, parent.frame(), offset = eval(substitute(offset), data, parent.frame()),
                      REML = REML, contrasts = contrasts, control = control, start = start))
  }
  formula <- expand_dot(formula, data)
  factorization <- match.arg(factorization)
  if (method == "bayes") {
    REML <- NULL                                       # the sampler targets the likelihood; REML plays no part
  }
  w_val <- eval(substitute(weights), data, parent.frame())
  o_val <- eval(substitute(offset), data, parent.frame())
  id_val <- eval(substitute(id), data, parent.frame())
  if (inherits(penalty, "coxph.penalty"))
    stop("penalty: that ridge() is survival's (attached after omnireg); use omnireg::ridge() or penalty = \"ridge\"")
  if (is.character(penalty) && length(penalty) == 1 &&
      penalty %in% c("lasso", "ridge", "elastic_net", "mcp", "scad", "group_lasso", "sparse_group_lasso", "adaptive_lasso"))
    penalty <- get(penalty, envir = asNamespace("omnireg"))()
  if (inherits(penalty, "reg_penalty")) {
    if (method == "bayes") stop("penalized fits are not sampled; for shrinkage priors use method = \"bayes\" with reg_prior()")
    if (!is.null(id_val)) stop("penalized fits do not combine with GEE")
    only(c("penalty", "tune", "weights", "offset", "contrasts", "method", "pql"), "penalized fits")
    if (isTRUE(pql)) penalty$pql <- TRUE
    return(fit_penalized(formula, data, family, penalty, tune, w_val, o_val, contrasts, cl, parent.frame()))
  }
  fam_cox <- (is.list(family) && identical(family$family, "cox")) || (is.function(family) && identical(family, cox)) ||
    (missing(family) && is_surv_lhs(formula))
  if (isS4(family) && methods::is(family, "vglmff")) {
    vf <- family@vfamily[1]
    if (identical(vf, "multinomial")) family <- multinomial()
    else stop("family is VGAM's ", vf, "(); for adjacent-category models use omnireg::acat(), for ordinal models cumulative()")
  }
  if (is.list(family) && isTRUE(family$family %in% c("multinomial", "acat")) || (is.function(family) && (identical(family, multinomial) || identical(family, acat)))) {
    if (is.function(family)) family <- family()
    only(c("weights", "offset", "cov", "contrasts", "method"), "multinomial and adjacent-category models")
    f0 <- fit_categorical(formula, data, family, w_val, o_val, cov, control, contrasts, cl, parent.frame(), start = start)
    if (method == "bayes") return(reg_bayes(f0, if (is.null(prior)) reg_prior() else prior, chains, iter, warmup, adapt_delta, max_treedepth, seed))
    return(f0)
  }
  if (is.list(family) && identical(family$family, "clogit") || (is.function(family) && identical(family, clogistic))) {
    if (method == "bayes") stop("method = 'bayes' is not available for conditional logistic regression")
    only(c("weights", "offset", "cov", "contrasts", "method"), "conditional logistic regression")
    if (is.function(family)) family <- family()
    return(fit_clogit(formula, data, family, w_val, o_val, cov, control, contrasts, cl, parent.frame(), start = start))
  }
  if (is.list(family) && identical(family$family, "ic_cox") || (is.function(family) && identical(family, ic_cox))) {
    if (method == "bayes") stop("method = 'bayes' is not available for interval-censored Cox models")
    only(c("weights", "offset", "contrasts", "method"), "interval-censored Cox models")
    if (is.function(family)) family <- family()
    return(fit_iccox(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "robust") || (is.function(family) && identical(family, robust))) {
    if (method == "bayes") stop("method = 'bayes' is not available for robust regression")
    only(c("weights", "offset", "contrasts", "method"), "robust regression")
    if (is.function(family)) family <- family()
    return(fit_robust(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "aalen")) {
    if (method == "bayes") stop("method = 'bayes' is not available for aalen() models")
    only(c("contrasts", "method"), "aalen() models")
    return(fit_aalen(formula, data, family, contrasts, cl))
  }
  if (is.list(family) && identical(family$family, "addhaz")) {
    if (method == "bayes") stop("method = 'bayes' is not available for addhaz() models")
    only(c("weights", "offset", "contrasts", "method"), "addhaz() models")
    return(fit_addhaz(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "rmst_reg")) {
    if (method == "bayes") stop("method = 'bayes' is not available for rmst() models")
    only(c("weights", "offset", "contrasts", "method"), "rmst() models")
    return(fit_rmstreg(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "pseudo")) {
    if (method == "bayes") stop("method = 'bayes' is not available for pseudo_obs() models")
    only(c("weights", "offset", "contrasts", "method"), "pseudo_obs() models")
    return(fit_pseudo(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "meta_mh")) {
    if (method == "bayes") stop("method = 'bayes' is not available for meta-analysis models")
    only(c("method"), "meta-analysis models")
    return(fit_meta_mh(formula, data, family, cl))
  }
  if (is.list(family) && identical(family$family, "meta")) {
    if (method == "bayes") stop("method = 'bayes' is not available for meta-analysis models")
    only(c("method"), "meta-analysis models")
    return(fit_meta(formula, data, family, cl))
  }
  if (is.list(family) && identical(family$family, "cure")) {
    if (method == "bayes") stop("method = 'bayes' is not available for cure models")
    only(c("weights", "offset", "contrasts", "method"), "cure models")
    return(fit_cure(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "psurv")) {
    if (method == "bayes") stop("method = 'bayes' is not available for psurv() models")
    only(c("weights", "offset", "contrasts", "method"), "psurv() models")
    return(fit_psurv(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "rp")) {
    if (method == "bayes") stop("method = 'bayes' is not available for flexible parametric survival models")
    only(c("weights", "offset", "contrasts", "method"), "flexible parametric survival models")
    return(fit_rp(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (is.list(family) && identical(family$family, "pwexp")) {
    # weights and offsets are per subject: they are expanded with the rows; the other arguments pass to the Poisson fit
    args <- as.list(cl)[-1]; nm <- names(args); if (is.null(nm)) nm <- rep("", length(args))
    args <- args[nzchar(nm) & !nm %in% c("formula", "data", "family", "weights", "offset")]
    args <- lapply(args, eval, parent.frame())
    return(do.call(fit_pwexp, c(list(formula, data, family, cl, parent.frame(), w_subj = w_val, o_subj = o_val), args), quote = TRUE))
  }
  if (is.list(family) && identical(family$family, "quantile")) {
    only(c("weights", "offset", "contrasts", "method"), "quantile regression")
    f0 <- fit_rq(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame())
    if (method == "bayes") return(reg_bayes(f0, if (is.null(prior)) reg_prior() else prior, chains, iter, warmup, adapt_delta, max_treedepth, seed))
    return(f0)
  }
  if (is.list(family) && identical(family$family, "cumulative") && (!is.null(family$nominal) || !is.null(family$scale))) {
    if (method == "bayes") stop("method = 'bayes' is not available with nominal or scale effects")
    only(c("weights", "offset", "contrasts", "method"), "ordinal models with nominal or scale effects")
    return(fit_clm_ext(formula, data, family, w_val, o_val, contrasts, control, cl, parent.frame()))
  }
  if (fam_cox) {
    if (!is.null(id_val)) stop("Cox models: give cluster(id) in the formula for robust standard errors")
    if (is.function(family)) family <- family()
    if (missing(family)) family <- cox()
    if (!is.null(map)) stop("map is not available for Cox models yet")
    only(c("weights", "offset", "cov", "contrasts", "method"), "Cox models")
    yv <- tryCatch(eval(formula[[2]], data, environment(formula)), error = function(e) NULL)
    if (inherits(yv, "Surv") && (attr(yv, "type") %in% c("interval", "left") || (!is.null(family$event) && !is.null(family$cause)))) {
      if (!is.null(family$cause)) {
        only(c("weights", "contrasts", "method"), "interval-censored Fine-Gray models")
        return(fit_icfg(formula, data, family, w_val, contrasts, control, cl, parent.frame()))
      }
      # interval or left censoring: the semiparametric model with an NPMLE baseline
      if (method == "bayes") stop("method = 'bayes' is not available for interval-censored Cox models")
      if (!is.null(cov)) stop("cov is not available for interval-censored Cox models")
      return(fit_iccox(formula, data, ic_cox(), w_val, o_val, contrasts, control, cl, parent.frame()))
    }
    f0 <- fit_cox(formula, data, family, w_val, o_val, cov, control, contrasts, cl, parent.frame(), start = start)
    if (method == "bayes") return(reg_bayes(f0, if (is.null(prior)) reg_prior() else prior, chains, iter, warmup, adapt_delta, max_treedepth, seed))
    return(f0)
  }
  if (!is.null(id_val)) {
    if (method == "bayes") stop("method = 'bayes' fits the likelihood model; GEE has no likelihood to sample")
    only(c("id", "waves", "corstr", "Mv", "R", "scale_fix", "scale_value", "weights", "offset", "contrasts", "method"), "GEE")
    wv_val <- eval(substitute(waves), data, parent.frame())
    return(fit_gee(formula, data, family, w_val, o_val, id_val, wv_val, corstr, Mv, R, scale_fix, scale_value, control, contrasts,
                   cl, parent.frame()))
  }
  only(setdiff(names(formals(reg)), c("waves", "corstr", "Mv", "R", "scale_fix", "scale_value", "tune", "design",
                                      "prior", "chains", "iter", "warmup", "adapt_delta", "max_treedepth", "seed")),
       "models without a GEE id, penalty or survey design")
  fit0 <- fit_model(formula, data, family, REML, w_val, o_val, correlation, cov, match.arg(penalty), nAGQ, contrasts,
         control, factorization, start, cl, parent.frame(), ziformula = ziformula, dispformula = dispformula, pmap = map, select = select, discrete = discrete,
         pql = pql)
  fit_checks(fit0, match.arg(penalty))
  fit0$na.action <- na_info(na.action, fit0$frame$rows, nrow(data), row.names(data))
  # what a refit to a new response needs (refit_fast): the resolved arguments; the model frame is kept in the fit
  fit0$refit_args <- list(family = family, REML = REML, weights = if (inherits(w_val, "varFunc")) w_val else NULL, correlation = correlation, cov = cov,
                          penalty = match.arg(penalty), nAGQ = nAGQ, contrasts = contrasts, control = control, factorization = factorization,
                          ziformula = ziformula, dispformula = dispformula, map = map, select = select, discrete = discrete, pql = pql)
  if (method == "likelihood") return(fit0)
  fit_bayes(fit0, prior, chains = chains, iter = iter, warmup = warmup, adapt_delta = adapt_delta, max_treedepth = max_treedepth,
            seed = seed, cl = cl)
}

# warnings of a finished fit: an optimizer stopped early, separation in a binomial model (reg() and its refits)
fit_checks <- function(fit0, penalty) {
  # nlminb's own end states at strict tolerances (X-, relative, absolute or singular convergence) are at the optimum
  if (length(fit0$convergence) && !isTRUE(as.integer(fit0$convergence) == 0L) &&
      !grepl("X-convergence|relative convergence|absolute function convergence|singular convergence", fit0$message %||% ""))
    warning("the optimizer stopped before convergence (", fit0$message, "): the estimates may not be at the maximum; ",
            "refit with other starting values (start =) or a larger control$maxit", call. = FALSE)
  sep_check(fit0, penalty)
}

# A gaussian model of a factor response. An ordered factor is modeled on its level codes 1, ..., K, as a continuous
# score (with a warning when the family was left at its default, since cumulative() gives the ordinal model); an
# unordered factor or a character response has no scale, so it stops with the families that fit it. Only a response
# that is a column of data is checked.
gaussian_factor_response <- function(formula, data, family, default_family) {
  if (!inherits(formula, "formula") || length(formula) != 3 || !is.name(formula[[2]]) || !is.data.frame(data)) return(data)
  nm <- as.character(formula[[2]]); y <- data[[nm]]
  if (is.null(y) || !(is.factor(y) || is.character(y))) return(data)
  gauss <- default_family || isTRUE(tryCatch({ f <- if (is.character(family)) family else if (is.function(family)) family()$family else family$family
    identical(f, "gaussian") }, error = function(e) FALSE))
  if (!gauss) return(data)
  if (is.ordered(y)) {
    if (default_family) {
      codes <- paste(sprintf("%s = %d", utils::head(levels(y), 4), seq_len(min(4, nlevels(y)))), collapse = ", ")
      if (nlevels(y) > 4) codes <- paste0(codes, ", ...")
      warning(sprintf("the response '%s' is an ordered factor: it is modeled as continuous on its level codes 1 to %d (%s). For an ordinal model use family = cumulative().",
                      nm, nlevels(y), codes), call. = FALSE)
    }
    data[[nm]] <- as.integer(y)
    return(data)
  }
  stop(sprintf("the response '%s' is %s, which has no numeric scale for a gaussian model: use family = binomial() for two levels, multinomial() for more, or an ordered factor with cumulative()",
               nm, if (is.factor(y)) "an unordered factor" else "character"), call. = FALSE)
}

fit_model <- function(formula, data, family, REML, weights, offset, correlation, cov, penalty, nAGQ, contrasts, control,
                   factorization, start, cl, env, devFunOnly = FALSE, ziformula = ~0, dispformula = ~1, pmap = NULL, select = FALSE,
                   discrete = FALSE, pql = FALSE, frame = NULL, y_new = NULL) {
  omni_set_threads(omni_threads()); omni_set_la(la_mode())
  # nbinom2(theta = ): the engine's negative binomial with its dispersion held at the given theta
  th_fix <- nb_fixed_theta(family)
  if (!is.null(th_fix)) {
    if (!identical(deparse(dispformula), "~1")) stop("nbinom2(theta = ) holds the dispersion fixed; leave out dispformula", call. = FALSE)
    family <- nbinom2()
    pmap <- utils::modifyList(if (is.null(pmap)) list() else pmap, list(disp = NA))
    start <- utils::modifyList(if (is.null(start)) list() else start, list(extra = log(th_fix)))
  }
  if (!is.null(pmap)) {
    names(pmap)[names(pmap) == "theta"] <- "cov"; names(pmap)[names(pmap) == "betazi"] <- "zi"
    names(pmap)[names(pmap) == "betadisp"] <- "disp"; names(pmap)[names(pmap) == "psi"] <- "family"
    bad <- setdiff(names(pmap), c("beta", "cov", "zi", "disp", "family"))
    if (length(bad)) stop("map: unknown parts ", paste(bad, collapse = ", "), " (use beta, cov, zi, disp, family)")
  }
  now <- function() as.numeric(Sys.time())
  t0 <- now()
  # pre: the design-only pieces of an earlier fit to the same design (refits skip recomputing them)
  pre <- if (!is.null(frame)) frame$pre else NULL
  fam <- if (!is.null(pre$fam)) pre$fam else family_info(family)
  fam_raw <- fam
  ctrl <- utils::modifyList(list(factr = 1e5, pgtol = 0, maxit = 1000L, m = 5L), control)
  mode <- match(factorization, c("auto", "sparse", "block")) - 1L
  varfun <- NULL
  if (inherits(weights, "varFunc")) { varfun <- weights; weights <- NULL }
  if ((!is.null(correlation) || !is.null(varfun)) && fam$code != 0) stop("residual correlation / variance structures are for gaussian models")
  xv <- c(if (inherits(correlation, "reg_resid")) c(all.vars(correlation$visit), all.vars(correlation$group))
          else if (!is.null(correlation)) all.vars(stats::formula(correlation)), if (!is.null(varfun)) res_vf_vars(varfun),
          all.vars(ziformula), all.vars(dispformula), if (is.list(family) && !is.null(family$entry)) all.vars(family$entry))
  # frame: the model frame of an earlier fit to the same data (refits with a new response skip building it)
  mf <- if (!is.null(frame)) frame else
    build_frame(formula, data, fam, weights = weights, offset = offset, contrasts = contrasts, env = environment(formula), extra_vars = xv,
                select = select, discrete = if (fam$code == 0 && (!is.null(weights) || !is.null(correlation))) FALSE else discrete)
  n <- mf$n; X <- mf$X; yr <- mf$yr

  # ---- response by family
  trials <- NULL; pw <- NULL; ylev <- NULL; cr <- NULL
  has_zi <- if (!is.null(pre$has_zi)) pre$has_zi else !(is.null(ziformula) || (length(attr(stats::terms(ziformula), "term.labels")) == 0 && attr(stats::terms(ziformula), "intercept") == 0))
  if (fam$code == 0) { y <- as.numeric(yr); if (!is.null(mf$weights)) pw <- mf$weights }
  else if (fam$trials) {
    if (is.matrix(yr)) { trials <- as.numeric(yr[, 1] + yr[, 2]); y <- as.numeric(yr[, 1]) }
    else if (is.factor(yr)) y <- as.numeric(yr != levels(yr)[1])
    else if (is.logical(yr)) y <- as.numeric(yr)
    else y <- as.numeric(yr)
    if (!is.null(mf$weights)) {
      if (is.null(trials) && all(y >= 0 & y <= 1)) {
        yw <- y * mf$weights
        if (all(abs(yw - round(yw)) < 1e-8) && all(abs(mf$weights - round(mf$weights)) < 1e-8)) { trials <- mf$weights; y <- round(yw) }
        else pw <- mf$weights
      } else pw <- mf$weights
    }
    if (is.null(trials) && any(y < 0 | y > 1)) stop("binomial response must be 0/1, a two-level factor, a proportion with weights, or cbind(successes, failures)")
    if (fam$family == "betabinomial" && !is.null(pw)) stop("betabinomial: give the trials with cbind(successes, failures); weights would be prior weights")
  } else if (isTRUE(fam$aft)) {
    ar <- aft_response(yr, fam); y <- ar$y; aft_up <- ar$up; aft_cens <- ar$cens; aft_entry <- ar$entry
    if (!is.null(family$entry)) {
      if (!is.null(aft_entry)) stop("aft(): give the entry time either by Surv(start, stop, event) or by entry =, not both")
      aft_entry <- as.numeric(eval(family$entry[[length(family$entry)]], data[mf$rows, , drop = FALSE], environment(formula)))
      aft_entry[is.na(aft_entry)] <- -Inf
    }
    if (!is.null(aft_entry)) {
      ok <- is.finite(aft_entry) & (!fam$aft_log | aft_entry > 0)
      if (any(ok & ((aft_cens %in% c(0L, 2L) & aft_entry >= y) | (aft_cens %in% c(1L, 3L) & aft_entry > y)))) stop("aft(): an entry time is not before its exit time")
      if (!any(ok)) aft_entry <- NULL
    }
    if (!is.null(mf$weights)) pw <- mf$weights
    if (fam$aft_log && any(y <= 0)) stop(fam$family, ": times must be positive")
    if (has_zi) stop("zero-inflation is not available for aft() and tobit() models")
  } else if (fam$ordinal) {
    o <- ordinal_response(yr); y <- as.numeric(o$y); ylev <- o$levels
    if ("(Intercept)" %in% colnames(X)) { asg <- mf$assign[colnames(X) != "(Intercept)"]; ctr <- attr(X, "contrasts")
      X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; attr(X, "assign") <- asg; attr(X, "contrasts") <- ctr; mf$assign <- asg }
    if (!is.null(mf$weights)) pw <- mf$weights
  } else {
    y <- as.numeric(yr); if (!is.null(mf$weights)) pw <- mf$weights
    hurdle <- fam$zero == "hurdle" && has_zi
    if (fam$count && any(y < 0 | abs(y - round(y)) > 1e-8)) stop(fam$family, ": counts must be non-negative integers")
    if (fam$truncated && !hurdle && any(y < 1)) stop(fam$family, ": zero-truncated counts must be positive (add ziformula for a hurdle model)")
    if (fam$family %in% c("Gamma", "lognormal") && any(if (hurdle) y < 0 else y <= 0))
      stop(fam$family, " response must be positive", if (!hurdle) " (with zeros, add ziformula for a hurdle model)")
    if (fam$family == "tweedie" && any(y < 0)) stop("tweedie response must be non-negative")
    if (fam$family == "beta" && any(y <= 0 | y >= 1)) stop("beta response must lie strictly between 0 and 1")
    if (fam$family == "ordbeta" && any(y < 0 | y > 1)) stop("ordbeta response must lie in [0, 1]")
  }
  if (!is.null(y_new)) {       # a new response on the engine's scale (successes with trials; category codes for ordinal)
    if (isTRUE(fam$aft)) stop("refits with a new response are not available for aft() / tobit() models")
    if (length(y_new) != length(y)) stop("y_new must have one value per observation used in the fit")
    y <- as.numeric(y_new)
  }
  p <- ncol(X)
  # ---- map$beta: fixed coefficients move to the offset, tied ones share one column
  X_fit <- X; off_fix <- 0; Ab <- NULL; bfix <- NULL
  if (!is.null(pmap$beta)) {
    if (fam$ordinal) stop("map$beta is not available for ordinal models")
    bm <- pmap$beta; if (length(bm) != p) stop("map$beta must have one entry per fixed-effect column (", p, ")")
    bm <- as.integer(factor(bm)); fx <- is.na(bm)
    if (any(fx)) {
      if (is.null(start$beta) || length(start$beta) != p) stop("map$beta fixes coefficients: give all ", p, " in start = list(beta = ...)")
      bfix <- list(idx = which(fx), val = start$beta[fx]); off_fix <- drop(X[, fx, drop = FALSE] %*% start$beta[fx])
      start$beta <- vapply(seq_len(max(c(0, bm), na.rm = TRUE)), function(k) start$beta[which(bm == k)[1]], 0)
    }
    Ab <- matrix(0, p, max(c(0, bm), na.rm = TRUE)); Ab[cbind(which(!fx), bm[!fx])] <- 1
    X_fit <- X %*% Ab
    colnames(X_fit) <- vapply(seq_len(ncol(Ab)), function(k) paste(colnames(X)[Ab[, k] == 1], collapse = " = "), "")
    attr(X_fit, "assign") <- NULL
  }

  # ---- zero-inflation and dispersion designs; their random-effects terms join the term list
  aux <- if (!is.null(pre$aux)) pre$aux else aux_designs(ziformula, dispformula, fam, mf, discrete = discrete)
  if (length(aux$re) || (fam$family == "gaussian" && !is.null(aux$Xd_user))) {
    if (fam$family == "cratio") stop("zero-inflation / dispersion models are not available for cratio")
    fam <- jetify(fam)
    if (fam$code == 25L && is.null(aux$Xd)) aux$Xd <- matrix(1, mf$n, 1, dimnames = list(NULL, "(Intercept)"))
  }
  # ---- random-effects terms and covariance structures
  re <- c(mf$re, aux$re); nore <- length(re) == 0
  # (a refit to the same design was checked with the first fit; with a new fixed design the span check is redone)
  if (is.null(pre) || (isTRUE(mf$x_changed) && any(vapply(mf$re, function(r) identical(r$kind, "term") && length(r$levels) <= ncol(X_fit), NA))))
    re_identifiable(mf$re, X_fit, gauss_free_sigma = fam$code == 0 && is.null(correlation) && is.null(varfun) && is.null(pmap$disp) &&
                      identical(deparse(dispformula), "~1") &&
                      (is.null(mf$weights) || length(unique(mf$weights)) == 1L))
  reml_null <- is.null(REML)
  if (is.null(REML)) REML <- fam$code == 0
  reml_lap <- isTRUE(REML) && fam$code != 0
  if (reml_lap) {        # Laplace REML: the fixed effects join the random effects as an unpenalized term (flat prior)
    if (fam$ordinal) stop("REML is not available for ordinal models")
    if (nAGQ > 1) stop("REML = TRUE uses the Laplace approximation (nAGQ = 1)")
    if (penalty == "firth") stop("REML and penalty = 'firth' do not combine")
    if (!ncol(X_fit)) stop("REML needs at least one fixed effect")
    re <- c(list(list(kind = "fixed", group = "(fixed effects)", group_expr = NULL, lhs = NULL, lhs_info = NULL, structure = "fixed",
                      args = list(), codes = integer(n), levels = "(fixed)", Xt = X_fit)), re)
    nore <- FALSE
  }
  if (nore) {
    re <- list(list(kind = "dummy", group = "(none)", group_expr = NULL, structure = "us", args = list(),
                    codes = integer(n), levels = "(none)", Xt = matrix(0, n, 1, dimnames = list(NULL, "(Intercept)"))))
  }
  structs <- if (!is.null(pre$structs)) pre$structs else lapply(re, function(r) {
    cu <- if (!is.null(cov) && !is.null(cov[[r$group]])) cov[[r$group]] else NULL
    st <- cov_struct(r$structure, ncol(r$Xt), colnames(r$Xt), r$args, custom = cu, env = mf$env, lhs_info = r$lhs_info)
    if (identical(st$type, "penalty")) {           # log-SD range: exp(-20) to exp(20) times the data-scaled smoothing parameter
      cen <- smooth_start(r, st); st$center <- cen; st$lower <- cen - 10; st$upper <- cen + 10
      st$start <- pmin(pmax(st$start, st$lower + 0.5), st$upper - 0.5)
    }
    st
  })
  map <- if (!is.null(pre$map)) pre$map else make_map(structs)
  agq_d <- 1L; agq_nested <- NULL
  if (nAGQ > 1) {
    if (fam$code == 0) nAGQ <- 1L
    else {
      if (nore) stop("nAGQ > 1 needs random effects")
      if (any(vapply(re, function(r) !is.null(r$smooth) || !is.null(r$aux_smooth) || r$kind %in% c("smooth", "fixed"), NA)))
        stop("nAGQ > 1 is not available with smooth terms")
      agq_lv <- agq_levels(re, length(mf$re))
      if (length(agq_lv) == 1L) {
        agq_d <- sum(vapply(re, function(r) ncol(r$Xt), 0L))
        if (nAGQ^agq_d > 20000) stop(sprintf("nAGQ = %d in %d dimensions is %g nodes per group; lower nAGQ", nAGQ, agq_d, nAGQ^agq_d))
      } else {
        dl <- vapply(agq_lv, function(tt) sum(vapply(re[tt + 1L], function(r) ncol(r$Xt), 0L)), 0)
        if (any(nAGQ^dl > 20000) || prod(nAGQ^dl) > 2e6)
          stop(sprintf("nAGQ = %d over nested levels of dimensions %s is %g nodes per innermost group; lower nAGQ", nAGQ,
                       paste(dl, collapse = ", "), prod(nAGQ^dl)))
        agq_nested <- agq_lv
      }
    }
  }

  # ---- continuation ratio: expand to the sequential binary model
  if (fam$family == "cratio") {
    K <- length(ylev); ex <- cratio_expand(as.integer(y), K)
    cr <- list(id = ex$id, j = ex$j, K = K, n_orig = n)
    Xa <- matrix(0, length(ex$id), K - 1, dimnames = list(NULL, paste0(ylev[-K], "|", ylev[-1])))
    Xa[cbind(seq_along(ex$j), ex$j)] <- 1
    Xe <- cbind(Xa, -X[ex$id, , drop = FALSE])
    re_e <- lapply(re, function(r) { r$codes <- r$codes[ex$id]; r$Xt <- -r$Xt[ex$id, , drop = FALSE]; r })
    y_e <- ex$z; off_e <- -mf$offset[ex$id]; pw_e <- if (is.null(pw)) NULL else pw[ex$id]
  }

  # ---- engine inputs
  sw <- if (fam$code == 0 && !is.null(pw)) sqrt(pw) else NULL
  if (fam$family == "cratio") {
    eX <- Xe; ey <- y_e; ere <- re_e; eoff <- off_e; epw <- pw_e; etr <- NULL
  } else {
    eX <- X_fit; ey <- y; ere <- re; eoff <- mf$offset + off_fix; epw <- if (fam$code == 0) NULL else pw; etr <- trials
  }
  eycon <- NULL
  if (isTRUE(fam$aft)) { etr <- aft_up; eycon <- as.numeric(aft_cens) }
  if (fam$code == 0) {
    ey <- ey - eoff
    if (!is.null(sw)) { eX <- eX * sw; ey <- ey * sw; ere <- lapply(ere, function(r) { r$Xt <- r$Xt * sw; r }) }
  }
  # zero-inflation and dispersion designs (computed above)
  Xz <- aux$Xz; Xd <- aux$Xd
  if (fam$family == "cratio" && (!is.null(Xz) || !is.null(aux$Xd_user))) stop("zero-inflation / dispersion models are not available for cratio")
  nx <- if (fam$family == "cumulative") length(ylev) - 1L else (if (is.null(Xz)) 0L else ncol(Xz)) + (if (is.null(Xd)) 0L else ncol(Xd)) + fam$nsp
  X_start <- eX
  if (reml_lap) eX <- eX[, 0, drop = FALSE]
  eng <- list(X = eX, y = ey, codes = lapply(ere, `[[`, "codes"), Xt = lapply(ere, function(r) { x <- r$Xt; attr(x, "dimnames") <- NULL; x }),
              nlev = vapply(ere, function(r) length(r$levels), 0L), family = fam$code, reml = isTRUE(REML) && fam$code == 0,
              mode = mode, trials = etr, offset = if (fam$code == 0) NULL else eoff, link = fam$linkcode, pw = epw, nx = nx,
              Xz = Xz, Xd = Xd, nsp = fam$nsp, hurdle = fam$zero == "hurdle" && !is.null(Xz),
              pred = vapply(ere, function(r) switch(r$kind, zi = 1L, disp = 2L, 0L), 0L),
              penalized = vapply(ere, function(r) r$kind != "fixed", NA),
              ridx = lapply(ere, `[[`, "ridx"), Xu = lapply(ere, `[[`, "Xu"), ycon = eycon,
              entry = if (isTRUE(fam$aft)) aft_entry else NULL)
  t1 <- now()
  ptr <- engine_new(eng)
  t2 <- now()
  wconst <- if (fam$code == 0 && !is.null(pw)) -sum(log(pw)) else 0

  # ---- residual correlation / variance structure (gaussian)
  rs <- NULL
  if (!is.null(correlation) || !is.null(varfun)) rs <- resid_struct(correlation, varfun, mf, re, eng)

  obj <- list(fam = fam, map = map, p = ncol(eX), nx = nx, nore = nore, wconst = wconst, rs = rs, eng = eng, ptr = ptr, aux = aux,
              penalty = penalty, nAGQ = as.integer(nAGQ), reml_lap = reml_lap, reml_null = reml_null, Ab = Ab, bfix = bfix,
              agq_d = agq_d, agq_gen = nAGQ > 1 && (agq_d > 1 || length(aux$re) > 0 || isTRUE(fam$jet)), agq_nested = agq_nested,
              pmap = par_map(pmap, map, if (reml_lap) 0L else ncol(eX), Xz, Xd, fam, fam$code == 0, if (nore) 0L else map$npsi))
  # Laplace REML: the fixed effects start the modes of the unpenalized term
  set_u0 <- function(b0) if (reml_lap) engine_set_u0(ptr, c(b0, rep(0, sum(vapply(ere[-1], function(r) ncol(r$Xt) * length(r$levels), 0)))))
  if (devFunOnly) {
    out <- c(obj, list(mf = mf, theta0 = map$start, lower = map$lower))
    if (fam$code != 0) { st <- glmm_start(fam, X_start, ey, etr, eoff, epw, ylev, nx, Xz, Xd)
      if (reml_lap) { set_u0(st$beta); st$beta <- numeric(0) }
      out$par0 <- c(map$start, st$beta, st$extra)
      out$par_lower <- c(map$lower, rep(-Inf, length(st$beta) + length(st$extra))) }
    return(out)
  }

  # ---- starting values and optimization
  if (fam$code == 0) {
    fitres <- fit_lmm(obj, ctrl, start)
  } else {
    # without random effects the Newton fit converges from one weighted least-squares step; the Newton iterations
    # of a Laplace fit (fixed effects and covariance parameters together) need only a rough start for the fixed effects
    ai_fit <- !nore && map$identity && penalty != "firth" && is.null(pmap) && nAGQ <= 1 && nx == 0
    st <- if (isTRUE(pql)) list(beta = NULL, extra = numeric(0)) else glmm_start(fam, X_start, ey, etr, eoff, epw, ylev, nx, Xz, Xd,
                                                                                 iters = if (nore && penalty != "firth" && is.null(pmap)) 1L else if (ai_fit) 3L else 8L)
    if (!is.null(start$beta)) st$beta <- start$beta
    if (!is.null(start$extra)) st$extra <- start$extra
    if (isTRUE(pql)) {
      if (length(aux$re) || !is.null(Xz) || !is.null(aux$Xd_user)) stop("pql = TRUE: no zero-inflation or dispersion models")
      fitres <- fit_pql(obj, ctrl, st, start, list(X = X_start, ere = ere, structs = structs, y = ey, trials = etr, off = eoff, pw = epw))
    } else {
      # binomial / poisson with random effects or smooths: penalized quasi-likelihood gives the starting values
      # (close to the Laplace optimum, at the cost of a few weighted gaussian fits)
      pq <- NULL
      # (models with smooth terms: there it cuts the Laplace iterations by a factor of 2 to 4; plain GLMMs start well already)
      has_sm <- any(vapply(re, function(r) identical(r$kind, "smooth"), NA))
      if (pql_family_ok(fam) && !obj$nore && is.null(obj$pmap) && nAGQ == 1 && penalty == "none" && is.null(start$psi) &&
          !length(aux$re) && is.null(Xz) && is.null(aux$Xd_user) && (isTRUE(ctrl$pql_start) || (has_sm && !isFALSE(ctrl$pql_start)))) {
        pq <- tryCatch(fit_pql(obj, ctrl, st, start, list(X = X_start, ere = ere, structs = structs, y = ey, trials = etr, off = eoff, pw = epw),
                               start_only = TRUE), error = function(e) NULL)
        if (!is.null(pq) && all(is.finite(pq$psi)) && all(is.finite(pq$beta))) {
          start$psi <- pq$psi; st$beta <- pq$beta
        } else pq <- NULL
      }
      if (reml_lap) { if (!is.null(pq)) engine_set_u0(ptr, c(pq$beta, pq$u)) else set_u0(st$beta); st$beta <- numeric(0) }
      else if (!is.null(pq)) engine_set_u0(ptr, pq$u)
      fitres <- fit_glmm(obj, ctrl, st, start)
    }
  }
  # random slopes on uncentered or badly scaled covariates (x with a large mean, or an SD far from 1) make the
  # covariance parameters nearly collinear: the optimizer can stop short, or at a singular covariance that is not the
  # optimum. The model is invariant to an affine change of a slope's covariate within an unstructured term, so the
  # parameters are also optimized with the slope covariates centered and scaled, from the default start, and the
  # optimum mapped back starts a final fit in the original parametrization; the better of the two fits is kept.
  if (!nore && map$identity && is.null(rs) && is.null(obj$pmap) && is.null(start$psi) && nAGQ <= 1 && !reml_lap &&
      penalty == "none" && is.null(sw) && !isTRUE(pql) && !isFALSE(ctrl$recenter)) {
    tr <- slope_transforms(eng, ere, structs)
    if (!is.null(tr)) fitres <- recentered_fit(obj, fitres, tr, ctrl, if (fam$code == 0) NULL else st)
  }
  # a fit with a standard deviation at zero among several covariance parameters can sit at a boundary point that is
  # not the optimum (the objective is flat or symmetric there): two more starts, with every standard deviation away
  # from zero, and the best fit is kept
  if (!nore && is.null(rs) && is.null(obj$pmap) && is.null(start$psi) && nAGQ <= 1 && !reml_lap && penalty == "none" &&
      !isTRUE(pql) && !isFALSE(ctrl$restarts))
    fitres <- singular_restarts(obj, fitres, ctrl, if (fam$code == 0) NULL else st, structs)
  t3 <- now()
  obj$ptr <- fitres$ptr
  res <- assemble_fit(obj, fitres, mf, fam, X, y, trials, pw, ylev, cr, structs, re, REML, cl, env)
  t4 <- now()
  res$time <- c(frontend = t1 - t0, setup = t2 - t1, optimize = t3 - t2, finish = t4 - t3, total = t4 - t0)
  res$cache$pre <- list(fam = fam_raw, has_zi = has_zi, aux = aux, structs = structs, map = map)
  if (!is.null(fitres$pql)) res$pql <- fitres$pql[c("iterations", "converged")]
  if (obj$nAGQ > 1) res$agq <- list(d = obj$agq_d, gen = obj$agq_gen, nested = obj$agq_nested)
  res
}

# Affine maps of the random-effects design of unstructured terms that center and scale their slope columns:
# Xt T, with T the identity except T[j, j] = 1 / s_j and T[c, j] = -m_j / s_j (c the intercept column), for columns
# with |m_j| > s_j / 2 or s_j outside [1/4, 4]. NULL when no term needs one.
slope_transforms <- function(eng, ere, structs) {
  out <- vector("list", length(eng$Xt)); need <- FALSE
  for (i in seq_along(eng$Xt)) {
    Xt <- eng$Xt[[i]]; k <- ncol(Xt)
    if (k < 2 || i > length(structs) || !identical(structs[[i]]$type, "us") || !identical(ere[[i]]$kind, "term")) next
    c0 <- which(apply(Xt, 2, function(z) all(z == 1)))[1]
    Tm <- diag(k); any_j <- FALSE
    for (j in setdiff(seq_len(k), c0)) {
      z <- Xt[, j]; m <- mean(z); sdz <- stats::sd(z)
      if (!is.finite(sdz) || sdz <= 0 || length(unique(z)) < 3) next
      cen <- !is.na(c0) && abs(m) > sdz / 2; scl <- sdz < 0.25 || sdz > 4
      if (!cen && !scl) next
      Tm[j, j] <- 1 / sdz; if (cen) Tm[c0, j] <- -m / sdz; any_j <- TRUE
    }
    if (any_j) { out[[i]] <- Tm; need <- TRUE }
  }
  if (need) out else NULL
}

# the lower-triangular Cholesky factor (zero pivots allowed) of a positive semidefinite matrix, as a theta vector
chol_theta <- function(S) {
  k <- nrow(S); L <- matrix(0, k, k)
  for (j in seq_len(k)) {
    d <- S[j, j] - sum(L[j, seq_len(j - 1)]^2); L[j, j] <- if (d > 1e-14 * max(1, abs(S[j, j]))) sqrt(d) else 0
    if (j < k) for (i in (j + 1):k) L[i, j] <- if (L[j, j] > 0) (S[i, j] - sum(L[i, seq_len(j - 1)] * L[j, seq_len(j - 1)])) / L[j, j] else 0
  }
  L[lower.tri(L, diag = TRUE)]
}

# theta of the original parametrization from theta of the transformed one: Sigma = T Sigma' T' term by term
theta_back <- function(theta, tr, ks) {
  off <- 0; out <- numeric(0)
  for (i in seq_along(ks)) {
    k <- ks[i]; nt <- k * (k + 1) / 2; th <- theta[off + seq_len(nt)]; off <- off + nt
    if (is.null(tr[[i]])) { out <- c(out, th); next }
    L <- matrix(0, k, k); L[lower.tri(L, diag = TRUE)] <- th
    out <- c(out, chol_theta(tr[[i]] %*% tcrossprod(L) %*% t(tr[[i]])))
  }
  out
}

recentered_fit <- function(obj, fitres, tr, ctrl, st) {
  eng2 <- obj$eng
  for (i in seq_along(tr)) if (!is.null(tr[[i]])) eng2$Xt[[i]] <- eng2$Xt[[i]] %*% tr[[i]]
  obj2 <- obj; obj2$eng <- eng2
  alt <- tryCatch({
    obj2$ptr <- engine_new(eng2)
    f2 <- if (obj$fam$code == 0) fit_lmm(obj2, ctrl, list()) else fit_glmm(obj2, ctrl, st, list())
    ks <- vapply(obj$eng$Xt, ncol, 0L)
    th <- theta_back(f2$psi, tr, ks)
    if (obj$fam$code == 0) fit_lmm(obj, ctrl, list(psi = th))
    else { st3 <- st; st3$beta <- f2$beta; st3$extra <- f2$extra; fit_glmm(obj, ctrl, st3, list(psi = th)) }
  }, error = function(e) NULL)
  better <- !is.null(alt) && is.finite(alt$deviance) && alt$deviance < fitres$deviance - 1e-10 * (1 + abs(fitres$deviance))
  if (!better) { invisible(engine_dev(obj$ptr, fitres$epar)); return(fitres) }
  alt$message <- paste0(alt$message, " (from the optimum with the random-slope covariates centered and scaled)")
  alt
}

singular_restarts <- function(obj, fitres, ctrl, st, structs) {
  map <- obj$map; psi <- fitres$psi; np <- length(psi)
  if (!np || !all(vapply(structs, function(s) s$type %in% c("us", "diag"), NA))) return(fitres)
  sdp <- map$sdpar
  if (sum(sdp) < 2 || !any(sdp & psi <= 1e-6)) return(fitres)
  psc <- tryCatch(sd_probe_scale(obj, map, np), error = function(e) rep(1, np)); psc[!is.finite(psc) | psc <= 0] <- 1
  poff <- map$poff
  build <- function(f) unlist(lapply(seq_along(structs), function(i) { s <- structs[[i]]; idx <- poff[i] + seq_len(s$npar); f(s, psi[idx], psc[idx]) }))
  cov_of <- function(s, p) { k <- s$k; L <- matrix(0, k, k); L[lower.tri(L, diag = TRUE)] <- p; tcrossprod(L) }
  dpos <- function(k) cumsum(c(1, if (k > 1) k:2))
  # A: the estimate plus a typical variance on every dimension; B: the zero standard deviations at a typical size,
  # the others shrunk, correlations dropped
  starts <- list(
    build(function(s, p, sc) if (s$type == "diag") sqrt(p^2 + sc^2) else { S <- cov_of(s, p); chol_theta(S + diag(sc[dpos(s$k)]^2, s$k)) }),
    build(function(s, p, sc) if (s$type == "diag") ifelse(p <= 1e-6, sc, 0.1 * p) else {
      v <- diag(cov_of(s, p)); sd0 <- sc[dpos(s$k)]; chol_theta(diag(ifelse(v <= 1e-12, sd0^2, 0.01 * v), s$k)) }),
    # C: the zero standard deviations at a typical size and the others at zero (the complementary boundary point)
    build(function(s, p, sc) if (s$type == "diag") ifelse(p <= 1e-6, sc, 0) else {
      v <- diag(cov_of(s, p)); sd0 <- sc[dpos(s$k)]; chol_theta(diag(ifelse(v <= 1e-12, sd0^2, 0), s$k)) }))
  # D, E: two-dimensional unstructured terms near a correlation of +1 and -1 (the other singular boundary)
  if (any(vapply(structs, function(s) identical(s$type, "us") && s$k == 2, NA)))
    for (r in c(0.95, -0.95)) starts[[length(starts) + 1]] <- build(function(s, p, sc) if (s$type == "us" && s$k == 2) {
      sd0 <- sc[dpos(2)]; v <- pmax(diag(cov_of(s, p)), sd0^2); chol_theta(matrix(c(v[1], r * sqrt(v[1] * v[2]), r * sqrt(v[1] * v[2]), v[2]), 2)) } else p)
  best <- fitres
  for (k in seq_along(starts)) {
    alt <- tryCatch(if (obj$fam$code == 0) fit_lmm(obj, ctrl, list(psi = starts[[k]]))
                    else { st3 <- st; st3$beta <- fitres$beta; st3$extra <- fitres$extra; fit_glmm(obj, ctrl, st3, list(psi = starts[[k]])) },
                    error = function(e) NULL)
    if (!is.null(alt) && is.finite(alt$deviance) && alt$deviance < best$deviance - 1e-8 * (1 + abs(best$deviance))) {
      alt$message <- paste0(alt$message, " (after a restart away from a boundary point)"); best <- alt }
  }
  invisible(engine_dev(obj$ptr, best$epar))
  best
}

# optimization-vector map: NA = fixed, equal ids = tied; NULL when every parameter is free and distinct
par_map <- function(pmap, map, pb, Xz, Xd, fam, lmm, np) {
  if (is.null(pmap) || !length(setdiff(names(pmap), "beta"))) return(NULL)
  blk <- function(m, len, nm) { if (is.null(m)) return(seq_len(len)); if (length(m) != len) stop(sprintf("map$%s must have length %d", nm, len))
    as.integer(factor(m)) }
  if (!np && !is.null(pmap$cov)) stop("map$cov: the model has no covariance parameters")
  ids <- list(blk(pmap$cov, np, "cov"))
  if (!lmm) {
    ids <- c(ids, list(seq_len(pb), blk(pmap$zi, if (is.null(Xz)) 0L else ncol(Xz), "zi"),
                       blk(pmap$disp, if (is.null(Xd)) 0L else ncol(Xd), "disp"), blk(pmap$family, fam$nsp, "family")))
  } else if (length(setdiff(names(pmap), c("beta", "cov")))) stop("map: linear mixed models take map$beta and map$cov")
  off <- 0; out <- integer(0)
  for (v in ids) { out <- c(out, v + off); off <- off + max(c(0, v), na.rm = TRUE) }
  out
}
# L-BFGS-B over the free parameters of a map; returns the full parameter vector
opt_mapped <- function(fn, gr, par0, lower, upper, ctrl, sdpar, pm, logsd = NULL, pscale = NULL) {
  if (is.null(logsd)) logsd <- rep(FALSE, length(par0))
  if (is.null(pscale)) pscale <- rep(1, length(par0))
  nf <- max(c(0, pm), na.rm = TRUE); A <- matrix(0, length(pm), nf); A[cbind(which(!is.na(pm)), pm[!is.na(pm)])] <- 1
  first <- vapply(seq_len(nf), function(k) which(pm == k)[1], 0L)
  expand <- function(pf) { p <- par0; p[!is.na(pm)] <- pf[pm[!is.na(pm)]]; p }
  lo <- vapply(seq_len(nf), function(k) max(lower[pm %in% k]), 0); up <- vapply(seq_len(nf), function(k) min(upper[pm %in% k]), 0)
  o <- opt_lbfgsb(function(pf) fn(expand(pf)), function(pf) drop(crossprod(A, gr(expand(pf)))), par0[first], lo, up, ctrl, sdpar[first], logsd[first], pscale[first])
  o$par <- expand(o$par); o$A <- A
  o
}

engine_new <- function(eng) {
  ptr <- engine_setup(eng$X, eng$y, eng$codes, eng$Xt, eng$nlev, eng$family, eng$reml, eng$mode, trials = eng$trials,
           offset = eng$offset, link = eng$link, pweights = eng$pw, nx = eng$nx, Xz = eng$Xz, Xd = eng$Xd,
           nsp = if (is.null(eng$nsp)) 0L else eng$nsp, hurdle = isTRUE(eng$hurdle), pred = eng$pred, penalized = eng$penalized,
           init = !isFALSE(eng$init), ycon = eng$ycon, entry = eng$entry)
  for (t in seq_along(eng$ridx)) if (!is.null(eng$ridx[[t]])) engine_set_index(ptr, t, eng$ridx[[t]], eng$Xu[[t]])
  ptr
}

# Projected Newton iterations with the average information (mapped covariance parameters: the information in theta
# through the map's Jacobian, J'AJ), the exact gradient and an Armijo search along the projected path (Bertsekas
# 1982). Covariance parameters on a bound with the gradient pointing out of the box are held (an active set):
# a log standard deviation at the bottom of its range (a smooth penalized to its null space, where the criterion is
# flat) or a standard deviation at zero (where the gradient vanishes by symmetry). A step that sends a standard
# deviation past zero tries zero itself first, else approaches it by 0.9 of the remaining way until it is below 1e-3
# of its scale. At the end the
# held parameters are checked as opt_lbfgsb checks its bounds (a log standard deviation restarted at the centre of
# its range, a zero standard deviation probed at positive values) and a better point found there is optimized again.
# The first nbox coordinates (the covariance parameters) take steps of at most a trust radius per coordinate.
opt_ai <- function(fn, gr, aif, par0, lower, upper, ctrl, sdpar, logsd, pscale, nbox, maxit = 40L, tol = 1e-13) {
  k <- length(par0); nd <- 0; ng <- 0
  Fn <- function(p) { nd <<- nd + 1; v <- fn(p); if (is.finite(v)) v else 1e100 }
  Gr <- function(p) { ng <<- ng + 1; gr(p) }
  fallback <- function(p) { o <- opt_lbfgsb(fn, gr, p, lower, upper, ctrl, sdpar, logsd, pscale)
    o$n_dev <- o$n_dev + nd; o$n_grad <- o$n_grad + ng; o }
  bx <- seq_len(nbox); isb <- seq_len(k) <= nbox
  sdtiny <- 1e-3 * pmin(pscale, 1)
  clamp <- function(v) pmin(pmax(v, lower), upper)
  par <- clamp(par0); d <- Fn(par)
  if (d >= 1e99) return(fallback(par0))
  # standard deviations starting at zero (where their gradient vanishes): the best of the probes picks the basin
  probed <- which(sdpar & par <= lower + 1e-8); par_probed <- par
  for (j in probed) for (sv in sd_probes(pscale[j])) { pp <- par; pp[j] <- sv; dv <- Fn(pp)
    if (dv < d - 1e-7 * (1 + abs(d))) { d <- dv; par <- pp } }
  iters <- 0L
  newton <- function(par, d, maxit, abort = NULL) {
    g <- Gr(par); rad <- ifelse(logsd, 4, 0.5); it <- 0L; shrinks <- integer(k)
    repeat {
      if (it >= maxit) return(list(par = par, d = d, ok = FALSE))
      H <- tryCatch(aif(par), error = function(e) NULL)
      if (is.null(H) || !all(is.finite(H)) || !all(is.finite(g))) return(list(par = par, d = d, ok = FALSE))
      H <- (H + t(H)) / 2
      held <- isb & ((par <= lower + 1e-10 & g >= 0) | (par >= upper - 1e-10 & g <= 0))
      fr <- which(!held)
      if (!length(fr)) break
      Hf <- H[fr, fr, drop = FALSE]; gf <- g[fr]
      hmax <- max(abs(diag(Hf))); ridge <- 0; ch <- NULL
      repeat {
        ch <- tryCatch(chol(Hf + diag(ridge, length(fr))), error = function(e) NULL)
        if (!is.null(ch) && min(diag(ch)) > 1e-10 * sqrt(hmax + 1e-300)) break
        ridge <- if (ridge > 0) ridge * 10 else 1e-10 * (hmax + 1e-300)
        if (ridge > 1e6 * (hmax + 1e-300)) return(list(par = par, d = d, ok = FALSE))
      }
      dxf <- -backsolve(ch, forwardsolve(t(ch), gf))
      dec <- -sum(gf * dxf)
      if (!is.finite(dec) || dec < 0) return(list(par = par, d = d, ok = FALSE))
      if (dec <= min(tol * (1 + abs(d)), 1e-10 + 1e-15 * abs(d))) break
      dx <- numeric(k); dx[fr] <- dxf
      clipped <- any(abs(dx[bx]) > rad[bx]); dx[bx] <- pmax(pmin(dx[bx], rad[bx]), -rad[bx])
      pred <- -(sum(g * dx) + 0.5 * sum(dx * (H %*% dx)))
      path <- function(t) { v <- par + t * dx
        s0 <- sdpar & v < lower                                     # a standard deviation crossing zero: 0.9 of the way
        if (any(s0)) v[s0] <- ifelse(par[s0] - lower[s0] > sdtiny[s0], lower[s0] + 0.1 * (par[s0] - lower[s0]), lower[s0])
        clamp(v) }
      t <- 1; acc <- FALSE
      # a standard deviation that has been shrinking for two iterations and that the step sends past zero: zero first
      cross0 <- sdpar & isb & par + dx < lower & par > lower & shrinks >= 2
      if (any(cross0)) { pn <- clamp(par + dx); pn[cross0] <- lower[cross0]; dn <- Fn(pn)
        acc <- dn < 1e99 && dn <= d + 1e-4 * sum(g * (pn - par)) }
      if (!acc) for (ls in 1:40) {
        pn <- path(t); dn <- Fn(pn)
        if (dn < 1e99 && dn <= d + 1e-4 * sum(g * (pn - par))) { acc <- TRUE; break }
        t <- t / 2
      }
      if (!acc) { invisible(Fn(par)); if (dec <= 1e-8 * (1 + abs(d))) break; return(list(par = par, d = d, ok = FALSE)) }
      dd <- d - dn; rho <- if (pred > 0) dd / pred else 0
      used <- abs(pn - par)
      shrink <- t < 1 || rho < 0.25
      rad[bx] <- if (shrink) pmax(1e-4, 0.5 * pmax(used[bx], 1e-3)) else if (rho > 0.75 && clipped) pmin(ifelse(logsd[bx], 10, 1e3), 2 * rad[bx]) else rad[bx]
      # a standard deviation shrinking for three iterations under a poor quadratic model (its information vanishes
      # towards zero): try zero itself, where the iterations would otherwise creep
      shrinks <- ifelse(sdpar & isb & pn < par, shrinks + 1L, 0L)
      if (rho < 0.25 || t < 1) {
        dn_sd <- which(sdpar & isb & pn < par & pn > lower & shrinks >= 3)
        if (length(dn_sd)) { pz <- pn; pz[dn_sd] <- lower[dn_sd]; dz <- Fn(pz)
          if (dz < dn) { pn <- pz; dn <- dz; dd <- d - dn } }
      }
      par <- pn; d <- dn; g <- Gr(par); it <- it + 1L; iters <<- iters + 1L
      if (isTRUE(getOption("omnireg.trace_ai"))) cat(sprintf("it %d d %.8f t %g dec %.3g fr %d nd %d par %s\n", it, d, t, dec, length(fr), nd, paste(signif(par[bx], 4), collapse = " ")))
      if (dd <= 0.1 * tol * (1 + abs(d)) && t == 1) break
      if (!is.null(abort) && abort(par, d)) return(list(par = par, d = d, ok = FALSE))
    }
    list(par = par, d = d, ok = TRUE)
  }
  r <- newton(par, d, maxit)
  if (!r$ok) return(fallback(r$par))
  par <- r$par; d <- r$d
  tried <- integer(0)
  for (round in 1:5) {
    at0 <- which((sdpar & par <= lower + 1e-8) | (logsd & par < lower + 6))
    at0 <- setdiff(at0, tried); if (!length(at0)) break
    best <- NULL; bestd <- d
    for (j in at0) {
      tried <- c(tried, j)
      if (logsd[j]) { pp <- par; pp[j] <- lower[j] + 10
        # a restart that heads back down without improving returns to the same optimum: stop it there
        r2 <- newton(pp, Fn(pp), maxit, abort = function(x, dx) dx >= bestd && x[j] < pp[j] - 2)
        if (r2$ok && r2$d < bestd - 1e-7 * (1 + abs(bestd))) { bestd <- r2$d; best <- r2$par }
        next }
      # a standard deviation at zero: the deviance is even in it, so zero is a local minimum along it when the
      # gradient just above zero is positive; probed at the start and the rest nearly where it was then, that is
      # the whole check, else the probes look further out as well
      sm <- 1e-3 * min(pscale[j], 1); pp <- par; pp[j] <- sm; dv <- Fn(pp)
      if (dv < bestd - 1e-7 * (1 + abs(bestd))) { bestd <- dv; best <- pp; next }
      gj <- Gr(pp)[j]
      if (is.finite(gj) && gj < 0) { if (is.null(best)) { best <- pp; bestd <- min(bestd, dv) }; next }
      if (j %in% probed && max(c(0, abs(par - par_probed)[setdiff(bx, j)])) < 0.25) next
      for (s in sd_probes(pscale[j])) { pp <- par; pp[j] <- s; dv <- Fn(pp)
        if (dv < bestd - 1e-7 * (1 + abs(bestd))) { bestd <- dv; best <- pp } }
    }
    if (is.null(best)) break
    r <- newton(best, Fn(best), maxit); if (!r$ok) return(fallback(r$par))
    par <- r$par; d <- r$d
  }
  invisible(Fn(par))
  list(par = par, value = d, convergence = 0L, n_dev = nd, n_grad = ng,
       message = sprintf("converged (average-information Newton, %d iterations)", iters))
}

# average information in the mapped parameters psi: J'AJ from the engine (m directions instead of ntheta), plus the
# second-order term of a nonlinear map, sum_i g_i d2 theta_i / d psi^2 with g the gradient in theta at the same point
# (the theta gradient does not vanish at the optimum in psi). For GLMMs the fixed-effect rows follow the psi rows.
ai_mapped <- function(ptr, map, psi, epar, gmemo, th = epar) {
  J <- map$jac(psi); A <- engine_ai_map(ptr, epar, J)
  if (!map$linear) {
    if (is.null(gmemo$th) || !identical(gmemo$th, th)) { gmemo$g <- engine_grad(ptr, epar)[seq_len(map$ntheta)]; gmemo$th <- th }
    S <- map$hess2(psi, gmemo$g); m <- length(psi); A[seq_len(m), seq_len(m)] <- A[seq_len(m), seq_len(m)] + S
  }
  A
}

opt_lbfgsb <- function(fn, gr, par0, lower, upper, ctrl, sdpar, logsd = NULL, pscale = NULL) {
  if (is.null(logsd)) logsd <- rep(FALSE, length(par0))
  if (is.null(pscale)) pscale <- rep(1, length(par0))
  run <- function(p, maxit = ctrl$maxit) stats::optim(p, fn, gr, method = "L-BFGS-B", lower = lower, upper = upper,
                                  control = list(factr = ctrl$factr, pgtol = ctrl$pgtol, maxit = maxit, lmm = ctrl$m))
  ncall <- c(0, 0); tried <- integer(0)
  o <- run(par0); ncall <- ncall + o$counts
  for (r in 1:5) {
    at0 <- which((sdpar & o$par <= 1e-8) | (logsd & o$par < lower + 6))       # log-SD more than 4 below its centre: penalized to its null space
    if (!length(at0)) break
    best <- NULL; bestd <- o$value; restarted <- NULL
    for (j in at0) {
      if (logsd[j]) {                 # restart the whole optimization with this parameter at the centre of its range
        if (j %in% tried) next
        tried <- c(tried, j); pp <- o$par; pp[j] <- lower[j] + 10
        # a few iterations first: a restart that heads back down without improving returns to the same optimum
        o2 <- run(pp, 5L); ncall <- ncall + o2$counts
        if (o2$convergence == 1 && !(o2$value >= bestd && o2$par[j] < pp[j] - 2)) { o2 <- run(o2$par); ncall <- ncall + o2$counts }
        if (is.finite(o2$value) && o2$value < bestd - 1e-7 * (1 + abs(bestd))) { bestd <- o2$value; best <- o2$par; restarted <- o2 }
        next
      }
      for (s in sd_probes(pscale[j])) { pp <- o$par; pp[j] <- s; dv <- fn(pp); ncall[1] <- ncall[1] + 1
        if (is.finite(dv) && dv < bestd - 1e-7 * (1 + abs(bestd))) { bestd <- dv; best <- pp } }
    }
    if (is.null(best)) break
    if (!is.null(restarted) && identical(best, restarted$par)) o <- restarted else { o <- run(best); ncall <- ncall + o$counts }
  }
  list(par = o$par, value = o$value, convergence = o$convergence, message = o$message, n_dev = ncall[1], n_grad = ncall[2])
}

# starting smoothing parameters as mgcv's initial.sp: each penalty's weight matches the size of the data's
# cross-product on the columns it penalizes (an edf about halfway between its extremes)
smooth_start <- function(r, st) {
  xx <- colSums(r$Xt^2)
  if (identical(st$type, "penalty")) {
    return(vapply(r$args$P, function(P) { d <- diag(P); ind <- d > .Machine$double.eps^0.8 * max(abs(P))
      -0.5 * log(max(mean(xx[ind]) / mean(d[ind]), 1e-12)) }, 0)) }
  if (identical(st$type, "homdiag")) return(1 / sqrt(max(mean(xx), 1e-12)))
  st$start
}

fit_lmm <- function(obj, ctrl, start) {
  ptr <- obj$ptr; map <- obj$map; rs <- obj$rs
  if (obj$nore && is.null(rs)) {
    d <- engine_dev(ptr, 0)
    return(list(ptr = ptr, psi = numeric(0), epar = 0, rs_par = NULL, deviance = d + obj$wconst, convergence = 0L,
                message = "closed form (no random effects)", n_dev = 1, n_grad = 0))
  }
  psi0 <- if (!is.null(start$psi)) start$psi else map$start
  psc <- sd_probe_scale(obj, map, map$npsi)
  if (map$identity && is.null(rs) && is.null(obj$pmap)) {
    o <- fit_engine_par(ptr, psi0, map$lower, ctrl, psc, ai = TRUE)
    return(list(ptr = ptr, psi = o$par, epar = o$par, rs_par = NULL, deviance = engine_dev(ptr, o$par) + obj$wconst,
                convergence = o$convergence, message = o$message, n_dev = o$n_dev, n_grad = o$n_grad))
  }
  np <- if (obj$nore) 0 else map$npsi; nr <- if (is.null(rs)) 0 else length(rs$start)
  # a residual structure with no free parameters (fixed variance weights): whiten once, a constant log-determinant
  ld0 <- 0
  if (!is.null(rs) && !nr) {
    if (!isTRUE(rs_apply(rs, ptr, numeric(0)))) stop("residual structure: the fixed variances are not usable")
    ld0 <- rs_logdet(rs, numeric(0))
    if (obj$nore) return(list(ptr = ptr, psi = numeric(0), epar = 0, rs_par = NULL, deviance = engine_dev(ptr, 0) + ld0 + obj$wconst,
                              convergence = 0L, message = "closed form (no random effects)", n_dev = 1, n_grad = 0))
  }
  thf <- function(psi) if (obj$nore) 0 else map$theta(psi)
  gmemo <- new.env(parent = emptyenv())
  cur_r <- NULL; cur_ok <- TRUE
  if (nr) rs$soft_fail <- TRUE
  set_r <- function(r) if (nr && (is.null(cur_r) || any(r != cur_r))) { cur_ok <<- isTRUE(rs_apply(rs, ptr, r)); cur_r <<- r }
  fn <- function(par) {
    psi <- par[seq_len(np)]
    if (nr) { set_r(par[np + seq_len(nr)]); if (!cur_ok) return(1e100) }
    d <- engine_dev(ptr, thf(psi))
    d <- d + if (nr) rs_logdet(rs, par[np + seq_len(nr)]) else ld0
    if (!is.finite(d)) 1e100 else d
  }
  gr <- function(par) {
    psi <- par[seq_len(np)]
    g <- numeric(length(par))
    if (nr) set_r(par[np + seq_len(nr)])
    th <- thf(psi)
    if (np) { gt <- engine_grad(ptr, th); gmemo$th <- th; gmemo$g <- gt
              g[seq_len(np)] <- if (map$identity) gt else drop(crossprod(map$jac(psi), gt)) }
    if (nr) {
      r0 <- par[np + seq_len(nr)]
      for (j in seq_len(nr)) {
        h <- 1e-5 * max(1, abs(r0[j])); a <- b <- r0
        a[j] <- min(r0[j] + h, rs$upper[j]); b[j] <- max(r0[j] - h, rs$lower[j])
        set_r(a); fa <- if (cur_ok) engine_dev(ptr, th) + rs_logdet(rs, a) else 1e100
        set_r(b); fb <- if (cur_ok) engine_dev(ptr, th) + rs_logdet(rs, b) else 1e100
        g[np + j] <- (fa - fb) / (a[j] - b[j])
      }
      set_r(r0)
    }
    g
  }
  lo <- c(if (np) map$lower, if (nr) rs$lower); up <- c(if (np) map$upper, if (nr) rs$upper)
  sdp <- c(if (np) map$sdpar, rep(FALSE, nr)); lsd <- c(if (np) map$logsd, rep(FALSE, nr)); psc <- c(if (np) psc, rep(1, nr))
  par0 <- c(if (np) psi0, if (nr) rs$start)
  vfast <- obj$nore && nr && is.null(obj$pmap) && visit_fast_ok(rs) && !isFALSE(ctrl$visit_fast)
  o <- if (vfast) { vf <- visit_fast_fit(rs, isTRUE(obj$eng$reml))
         list(par = vf$r, value = fn(vf$r), convergence = vf$convergence, message = paste("visit-covariance REML, exact gradient:", vf$message),
              n_dev = vf$evaluations[1], n_grad = vf$evaluations[2]) }
       else if (is.null(obj$pmap) && !nr && np && !identical(ctrl$optimizer, "lbfgsb"))
         opt_ai(fn, gr, function(par) ai_mapped(ptr, map, par, thf(par), gmemo), par0, lo, up, ctrl, sdp, lsd, psc, np)
       else if (is.null(obj$pmap)) opt_lbfgsb(fn, gr, par0, lo, up, ctrl, sdp, lsd, psc)
       else opt_mapped(fn, gr, par0, lo, up, ctrl, sdp, c(obj$pmap, if (nr) max(c(0, obj$pmap), na.rm = TRUE) + seq_len(nr)), lsd, psc)
  # correlation parameters: also try a coarse grid of starts, keep the best (the likelihood can be multimodal)
  if (nr && rs$type %in% c("ar1", "car1", "cs") && !vfast) {
    for (r1 in c(-0.5, 0.5, 0.9)) {
      if (r1 <= rs$lower[1] || r1 >= rs$upper[1]) next
      p1 <- o$par; p1[np + 1] <- r1
      o2 <- opt_lbfgsb(fn, gr, p1, lo, up, ctrl, sdp, lsd, psc)
      if (is.finite(o2$value) && o2$value < o$value - 1e-8) { o2$n_dev <- o2$n_dev + o$n_dev; o2$n_grad <- o2$n_grad + o$n_grad; o <- o2 }
    }
  }
  if (nr && identical(rs$type, "spatial") && length(rs$alt_starts)) {
    for (a0 in rs$alt_starts) for (nug0 in if (isTRUE(rs$nugget)) c(-3, 0) else 0) {
      p1 <- o$par; p1[np + 1] <- a0; if (isTRUE(rs$nugget)) p1[np + 2] <- nug0
      if (fn(p1) >= 1e99) next
      o2 <- opt_lbfgsb(fn, gr, p1, lo, up, ctrl, sdp, lsd, psc)
      if (is.finite(o2$value) && o2$value < o$value - 1e-8) { o2$n_dev <- o2$n_dev + o$n_dev; o2$n_grad <- o2$n_grad + o$n_grad; o <- o2 }
    }
  }
  # Newton polish over all parameters (numerical Hessian from the gradient): the residual-structure
  # parameters have numerical gradients, and L-BFGS-B can stop short on their flat directions
  if (nr && is.null(obj$pmap) && !vfast && max(abs(gr(o$par))) > 1e-3) {
    par <- o$par; dev <- o$value
    for (it in 1:4) {
      g <- gr(par); k <- length(par)
      free <- which(!(par <= lo + 1e-10 & g > 0) & !(par >= up - 1e-10 & g < 0))
      if (!length(free)) break
      H <- matrix(0, k, k)
      for (j in free) { h <- 1e-4 * max(1, abs(par[j])); a <- b <- par; a[j] <- min(par[j] + h, up[j]); b[j] <- max(par[j] - h, lo[j])
        H[, j] <- (gr(a) - gr(b)) / (a[j] - b[j]) }
      H <- (H + t(H)) / 2; Hf <- H[free, free, drop = FALSE]
      st <- tryCatch(solve(Hf, g[free]), error = function(e) NULL)
      if (is.null(st) || !all(is.finite(st)) || sum(g[free] * st) <= 0 || abs(sum(g[free] * st)) < 1e-9) break
      acc <- FALSE
      for (a in c(1, 0.5, 0.25)) { pn <- par; pn[free] <- pmin(pmax(par[free] - a * st, lo[free]), up[free]); dn <- fn(pn)
        if (is.finite(dn) && dn < dev - 1e-14 * (1 + abs(dev))) { par <- pn; dev <- dn; acc <- TRUE; break } }
      if (!acc) break
    }
    o$par <- par; o$value <- dev
  }
  psi <- o$par[seq_len(np)]; rpar <- if (nr) o$par[np + seq_len(nr)] else NULL
  if (nr) { set_r(rpar); rs$soft_fail <- NULL }
  ep <- thf(psi)
  d <- engine_dev(ptr, ep) + (if (nr) rs_logdet(rs, rpar) else ld0)
  list(ptr = ptr, psi = psi, epar = ep, rs_par = rpar, deviance = d + obj$wconst, convergence = o$convergence,
       message = o$message, n_dev = o$n_dev, n_grad = o$n_grad)
}

# starting values for the fixed effects and family extras from a model without random effects
# columns of X that are all ones (an intercept), checking only the columns whose first entry is one
ones_cols <- function(X) { if (!nrow(X)) return(integer(0)); cand <- which(X[1, ] == 1)
  cand[vapply(cand, function(j) all(X[, j] == 1), NA)] }

glmm_start <- function(fam, X, y, trials, off, pw, ylev, nx, Xz = NULL, Xd = NULL, iters = 8L) {
  n <- length(y); w0 <- if (is.null(pw)) rep(1, n) else pw
  if (is.null(off)) off <- rep(0, n)
  # a few IRLS steps with BLAS cross-products (starting values only), on the rows in 'keep'
  sfit <- function(fm, yy, ww, keep = rep(TRUE, n)) {
    allk <- all(keep)
    Xk <- if (allk) X else X[keep, , drop = FALSE]; ok0 <- off[keep]; yy <- yy[keep]; ww <- ww[keep]
    eta <- fm$linkfun(pmin(pmax((yy * ww + 0.5) / (ww + 1), 1e-4), if (fm$family %in% c("binomial", "quasibinomial")) 1 - 1e-4 else Inf))
    eta[!is.finite(eta)] <- 0
    beta <- rep(0, ncol(X)); eta_b <- FALSE                # eta_b: eta is X beta of the current beta
    for (it in seq_len(iters)) {
      mu <- fm$linkinv(eta + ok0); me <- fm$mu.eta(eta + ok0); va <- pmax(fm$variance(mu), 1e-10)
      wt <- ww * me^2 / va; z <- eta + (yy - mu) / me
      ok <- is.finite(wt) & is.finite(z) & wt > 0
      wt[!ok] <- 0; z[!ok] <- 0
      bnew <- wls_cpp(Xk, wt, z)                      # X'WX b = X'Wz (one weighted pass over X in C++)
      if (any(!is.finite(bnew))) { if (it == 1) beta <- rep(0, ncol(X)); break }
      conv <- max(abs(bnew - beta)) < 1e-6 * (1 + max(abs(bnew))); beta <- bnew; eta <- drop(Xk %*% beta); eta_b <- TRUE
      if (conv) break
    }
    mu_all <- fm$linkinv((if (allk && eta_b) eta else drop(X %*% beta)) + off)
    ok_mu <- function(m) all(is.finite(m)) && (is.null(fm$validmu) || fm$validmu(m))
    if (!ok_mu(mu_all)) {            # a constrained link that the IRLS fit leaves outside its range: intercept-only start
      b0 <- rep(0, ncol(X)); ii <- ones_cols(X)
      if (length(ii)) b0[ii[1]] <- fm$linkfun(sum(yy * ww) / sum(ww) + 1e-8)
      beta <- b0; mu_all <- fm$linkinv(drop(X %*% beta) + off)
    }
    list(coefficients = beta, fitted.values = mu_all)
  }
  intercept_only <- function(v) { b <- rep(0, ncol(X)); ii <- ones_cols(X); if (length(ii)) b[ii[1]] <- v; b }
  hurdle <- fam$zero == "hurdle" && !is.null(Xz)
  keep <- if (hurdle) y > 0 else rep(TRUE, n)
  dfr <- max(sum(keep) - ncol(X), 1)
  ld <- NULL; sp <- numeric(0); extra <- numeric(0); fam_nm <- fam$family
  pearson <- function(mu, V) sum((w0 * (y - mu)^2 / pmax(V, 1e-10))[keep]) / dfr
  if (fam$family %in% c("binomial", "cratio", "betabinomial")) {
    m <- if (is.null(trials)) rep(1, n) else trials
    if (fam$code == 28) { beta <- intercept_only(log(min(max(sum(y) / sum(m), 1e-4), 0.99))); mu <- exp(drop(X %*% beta) + off) }
    else { g0 <- sfit(stats::binomial(fam$link), y / m, m * w0); beta <- g0$coefficients; mu <- g0$fitted.values }
    if (fam$family == "betabinomial") {
      D <- pearson(m * mu, m * mu * (1 - mu)); mb <- mean(m)
      ld <- log(if (D > 1.01 && mb > 1) min(max((mb - D) / (D - 1), 0.5), 1e4) else 1e3)
    }
  } else if (fam$code %in% c(2L, 3L) || (fam$jet && fam$count)) {
    lk <- if (fam$code %in% c(2L, 3L)) "log" else fam$link
    g0 <- sfit(stats::poisson(lk), y, w0, keep); beta <- g0$coefficients; mu <- pmax(g0$fitted.values, 1e-8)
    D <- pearson(mu, mu); kk <- sum(mu[keep]^2) / max(sum(((y - mu)^2 - mu)[keep]), 1e-3 * sum(mu[keep]^2))
    kk <- min(max(kk, 0.05), 1e4)
    ld <- switch(as.character(fam$code), `3` = , `30` = log(kk), `20` = , `31` = log(max(D - 1, 0.05)),
                 `21` = , `32` = log(max(D, 0.2)), `33` = , `34` = log(min(max(D, 0.2), 20)), `38` = log(max((D - 1) / 2, 0.05)), NULL)
    if (fam$code == 38) sp <- log(kk)
  } else if (fam$family %in% c("Gamma", "lognormal")) {
    g0 <- sfit(stats::Gamma(fam$link), y, w0, keep); beta <- g0$coefficients; mu <- g0$fitted.values
    cv2 <- pearson(mu, mu^2)
    ld <- if (fam$family == "Gamma") -log(max(cv2, 1e-6)) else log(sqrt(max(cv2, 1e-8)) * mean(mu[keep]))
  } else if (fam$family == "beta") {
    g0 <- sfit(stats::quasibinomial(), y, w0); beta <- g0$coefficients; mu <- g0$fitted.values
    ph <- mean(mu * (1 - mu)) / max(mean((y - mu)^2), 1e-8) - 1; ld <- log(max(ph, 0.5))
  } else if (fam$family == "ordbeta") {
    g0 <- sfit(stats::quasibinomial(), y, w0); beta <- g0$coefficients; mu <- g0$fitted.values
    inn <- y > 0 & y < 1
    ph <- if (sum(inn) > 2) mean(mu[inn] * (1 - mu[inn])) / max(mean((y - mu)[inn]^2), 1e-8) - 1 else 2
    ld <- log(max(ph, 0.5)); eb <- mean(stats::qlogis(pmin(pmax(mu, 1e-4), 1 - 1e-4)))
    p0 <- min(max(mean(y == 0), 0.005), 0.45); p1 <- min(max(mean(y == 1), 0.005), 0.45)
    k1 <- eb - stats::qlogis(1 - p0); k2 <- eb - stats::qlogis(p1)
    sp <- if (k1 < k2) c(k1, k2) else c(-1, 1)
  } else if (isTRUE(fam$aft)) {
    yy <- if (fam$aft_log) log(y) else y
    g0 <- sfit(stats::gaussian(), yy, w0); beta <- g0$coefficients; mu <- g0$fitted.values
    ld <- if (fam$code == 47L) NULL else log(max(sqrt(sum(w0 * (yy - mu)^2) / dfr), 1e-3))
  } else if (fam$family %in% c("gaussian", "t", "skewnormal")) {
    g0 <- sfit(stats::gaussian(fam$link), y, w0); beta <- g0$coefficients; mu <- g0$fitted.values
    r <- (y - mu); ld <- log(max(sqrt(sum(w0 * r^2) / dfr), 1e-8))
    if (fam$family == "t") sp <- log(10)
    if (fam$family == "skewnormal") { sk <- mean(r^3) / max(mean(r^2), 1e-12)^1.5; sp <- if (is.finite(sk) && sk < 0) -1 else 1 }
  } else if (fam$family == "tweedie") {
    g0 <- sfit(stats::quasipoisson(fam$link), y, w0); beta <- g0$coefficients; mu <- pmax(g0$fitted.values, 1e-8)
    ld <- log(max(pearson(mu, mu^1.5), 1e-4)); sp <- 0
  } else if (fam$family == "cumulative") {
    K <- length(ylev); cp <- cumsum(tabulate(as.integer(y), K)) / n; cp <- pmin(pmax(cp[-K], 1e-4), 1 - 1e-4)
    th <- fam$linkfun(cp); th <- cummax(th + c(0, rep(1e-3, K - 2)))
    beta <- rep(0, ncol(X)); extra <- c(th[1], log(pmax(diff(th), 1e-3)))
  } else stop("internal: no start for family")
  beta[is.na(beta)] <- 0
  if (!fam$ordinal) {
    ex <- numeric(0)
    if (!is.null(Xz)) {             # zero model start: excess zeros over the count model, or the share of zeros (hurdle)
      if (hurdle) pi0 <- min(max(mean(y == 0), 0.02), 0.98)
      else {
        pz <- mean(resp_moments(fam, drop(X %*% beta) + off, ld, sp, trials)$p0)
        p0 <- mean(y == 0); pi0 <- min(max((p0 - pz) / max(1 - pz, 1e-6), 0.02), 0.9)
      }
      gz <- rep(0, ncol(Xz)); ii <- ones_cols(Xz)
      if (length(ii)) gz[ii[1]] <- stats::qlogis(pi0)
      ex <- c(ex, gz)
    }
    if (!is.null(Xd)) {
      gd <- rep(0, ncol(Xd)); ii <- ones_cols(Xd)
      if (length(ii) && length(ld)) gd[ii[1]] <- ld
      ex <- c(ex, gd)
    }
    extra <- c(ex, sp)
  }
  list(beta = as.numeric(beta), extra = extra)
}

# zero-inflation (logit) and log-dispersion design matrices
aux_designs <- function(ziformula, dispformula, fam, mf, discrete = FALSE) {
  none <- function(f) is.null(f) || (length(attr(stats::terms(f), "term.labels")) == 0 && attr(stats::terms(f), "intercept") == 0)
  plain <- function(f) length(attr(stats::terms(f), "term.labels")) == 0 && attr(stats::terms(f), "intercept") == 1
  out <- list(Xz = NULL, Xd = NULL, Xd_user = NULL, zi_terms = NULL, disp_terms = NULL, re = list())
  # fixed part (model matrix and terms for new data) and random-effects terms of a one-sided formula
  mk <- function(f, kind) {
    f <- stats::as.formula(f); env <- environment(f); if (is.null(env)) env <- mf$env
    pieces <- rhs_terms(f[[length(f)]])
    is_re <- vapply(pieces, function(p) is_re_term(p$expr), NA)
    is_sm <- vapply(pieces, function(p) is_smooth_term(p$expr), NA)
    ff <- stats::as.formula(paste("~", build_rhs(pieces[!is_re & !is_sm])), env = mf$env)
    tt <- stats::terms(ff)
    m <- stats::model.frame(tt, mf$data, na.action = stats::na.fail)
    re <- if (any(is_re)) build_re_terms(expand_re_specs(lapply(pieces[is_re], function(p) parse_re(p$expr))), mf$data, mf$env, kind) else list()
    X <- stats::model.matrix(tt, m)
    # smooths in this part: null-space columns join its fixed effects, penalized blocks are random terms of the part
    smooths <- list()
    if (any(is_sm)) {
      sml <- list(); suniq <- list()
      specs <- lapply(pieces[is_sm], function(p) sl_eval_spec(p$expr, mf$data, mf$env))
      svars <- lapply(specs, function(sp) c(sp$term, if (!is.null(sp$by) && sp$by != "NA") sp$by))
      shared <- length(specs) > 1 && anyDuplicated(unlist(lapply(svars, unique))) > 0
      for (spec in specs) {
        dz <- if (!isFALSE(discrete) && !shared && !inherits(spec, "t2.smooth.spec") && !(inherits(spec, "tensor.smooth.spec") && any(spec$mc)))
          discretize_smooth(spec, mf$data, discrete) else NULL
        if (!is.null(dz)) {           # as build_frame: built on the distinct binned rows, count-weighted constraint
          idx <- match(dz$key, dz$ukey); first <- which(!duplicated(idx))
          s1 <- smooth_con_counts(spec, dz$data[first, , drop = FALSE], tabulate(idx, length(first)))
        } else { idx <- NULL; s1 <- sl_smoothCon(spec, mf$data) }
        sml <- c(sml, s1); suniq <- c(suniq, rep(list(idx), length(s1)))
      }
      if (length(sml) > 1 && shared) sml <- sl_gam_side(sml, X, tol = .Machine$double.eps^0.5)
      fx <- list()
      for (jj in seq_along(sml)) { sb <- smooth_blocks(sml[[jj]], mf$data)
        if (!is.null(suniq[[jj]])) { idx <- suniq[[jj]]
          sb$smooths <- lapply(sb$smooths, function(b) { if (!is.null(b$Xr)) { b$ridx <- idx; b$Xu <- unname(b$Xr); b$Xr <- b$Xr[idx, , drop = FALSE] }; b })
          sb$fixed <- lapply(sb$fixed, function(xf) xf[idx, , drop = FALSE]) }
        smooths <- c(smooths, sb$smooths); fx <- c(fx, sb$fixed) }
      if (length(fx)) X <- cbind(X, do.call(cbind, fx))
      for (j in seq_along(smooths)) { s <- smooths[[j]]; if (is.null(s$Xr)) next
        re[[length(re) + 1]] <- list(kind = kind, group = paste0(kind, ":", s$label, if (!is.null(s$block) && s$block > 1) paste0(".r", s$block) else ""),
                                     group_expr = NULL, lhs = NULL, lhs_info = NULL,
                                     structure = if (is.null(s$penalties)) "homdiag" else "penalty", args = list(P = s$penalties),
                                     codes = integer(mf$n), levels = s$label, Xt = s$Xr, aux_smooth = j, ridx = s$ridx, Xu = s$Xu) }
    }
    list(X = X, terms = stats::delete.response(attr(m, "terms")), xlev = stats::.getXlevels(attr(m, "terms"), m), re = re, smooths = smooths)
  }
  if (!none(ziformula)) {
    if (fam$zero == "none") stop("ziformula: zero-inflation is available for count families and betabinomial; hurdle models for ",
                                 "truncated counts, Gamma and lognormal")
    z <- mk(ziformula, "zi"); out$Xz <- z$X; out$zi_terms <- z; out$re <- c(out$re, z$re)
  }
  if (isTRUE(fam$nx == 1L) || (fam$family == "gaussian" && !plain(dispformula))) {
    if (plain(dispformula)) out$Xd <- matrix(1, mf$n, 1, dimnames = list(NULL, "(Intercept)"))
    else { z <- mk(dispformula, "disp"); out$Xd <- z$X; out$Xd_user <- z$X; out$disp_terms <- z; out$re <- c(out$re, z$re) }
  } else if (!plain(dispformula)) stop("dispformula: ", fam$family, " has no dispersion parameter")
  out
}

# the jet-arithmetic code of a family, for models the closed-form codes do not cover (random effects in the
# zero or dispersion model; gaussian with a dispersion model)
jetify <- function(fam) {
  if (fam$jet) return(fam)
  if (fam$ordinal) stop("random effects or a dispersion model in this part of the model are not available for ordinal families")
  out <- fam
  jl <- function(l) match(l, c("identity", "log", "logit", "probit", "cloglog", "inverse", "sqrt")) - 1L
  sw <- switch(as.character(fam$code), `0` = list(25L, 0L, 1L), `1` = list(28L, jl(fam$link), 0L), `2` = list(27L, 1L, 0L),
               `3` = list(40L, 1L, 1L), `4` = list(26L, 1L, 1L), `5` = list(41L, 2L, 1L))
  out$code <- sw[[1]]; out$linkcode <- sw[[2]]; out$nx <- sw[[3]]; out$jet <- TRUE
  if (fam$code == 0) out$disp_name <- "sigma (SD)"
  out
}

fit_glmm <- function(obj, ctrl, st, start) {
  ptr <- obj$ptr; map <- obj$map; p <- obj$p; nx <- obj$nx
  np <- if (obj$nore) 0 else map$npsi
  firth <- obj$penalty == "firth"
  if (firth && !(obj$fam$family %in% c("binomial", "poisson"))) stop("penalty = 'firth': binomial and poisson families")
  if (firth && !obj$nore && (isTRUE(obj$fam$jet) || obj$nAGQ > 1))
    stop("penalty = 'firth' with random effects: Laplace fits of binomial and poisson models")
  to_eng <- function(par) c(if (obj$nore) 0 else map$theta(par[seq_len(np)]), par[np + seq_len(p + nx)])
  Xe <- obj$eng$X
  # Firth with random effects: Jeffreys penalty 1/2 log|I(beta)| with I the fixed-effect information of the
  # Laplace-approximated marginal likelihood, X'WX - X'WZ Lambda M^{-1} Lambda'Z'WX at the conditional modes
  # (the Schur complement of the penalized Hessian); on the deviance scale -log|I|. Its gradient by differences.
  firth_pen_re <- function(par) {
    ep <- to_eng(par); dv <- engine_dev(ptr, ep); if (!is.finite(dv)) return(Inf)
    w <- engine_weights(ptr); Xw <- Xe * w
    ZWX <- engine_lambda(ptr, engine_Zt(ptr, Xw), TRUE); A <- engine_solveM(ptr, ZWX)
    I <- crossprod(Xe, Xw) - crossprod(ZWX, A)
    ch <- tryCatch(chol((I + t(I)) / 2), error = function(e) NULL)
    if (is.null(ch)) return(Inf)
    -2 * sum(log(diag(ch)))
  }
  firth_pen <- function(par, grad = FALSE) {
    if (!obj$nore) {
      if (!grad) return(firth_pen_re(par))
      g <- vapply(seq_along(par), function(j) { h <- 1e-5 * max(1, abs(par[j])); a <- b <- par
        a[j] <- min(par[j] + h, uppr[j]); b[j] <- max(par[j] - h, lowr[j]); (firth_pen_re(a) - firth_pen_re(b)) / (a[j] - b[j]) }, 0)
      invisible(engine_dev(ptr, to_eng(par))); return(g)
    }
    ep <- to_eng(par); engine_dev(ptr, ep)
    eta <- drop(Xe %*% par[np + seq_len(p)]) + (if (is.null(obj$eng$offset)) 0 else obj$eng$offset)
    fd <- engine_family_derivs(ptr, eta); W <- -fd[, 3]
    I <- crossprod(Xe * sqrt(pmax(W, 0)))
    ch <- tryCatch(chol(I), error = function(e) NULL)
    if (is.null(ch)) return(if (grad) rep(0, length(par)) else Inf)
    if (!grad) return(-2 * sum(log(diag(ch))))
    Ii <- chol2inv(ch); h <- rowSums((Xe %*% Ii) * Xe)
    g <- numeric(length(par)); g[np + seq_len(p)] <- drop(crossprod(Xe, h * fd[, 4]))
    g
  }
  agq <- obj$nAGQ > 1
  fn <- function(par) {
    ep <- to_eng(par)
    d <- if (agq) agq_dev(ptr, ep, obj$nAGQ, obj$agq_d, obj$agq_gen, obj$agq_nested) else engine_dev(ptr, ep)
    if (firth && is.finite(d)) d <- d + firth_pen(par)
    d
  }
  gmemo <- new.env(parent = emptyenv())
  gr <- function(par) {
    if (agq) return(num_grad(fn, par, lower = lowr, upper = uppr))
    ep <- to_eng(par); g <- engine_grad(ptr, ep); gmemo$th <- ep; gmemo$g <- g[seq_len(map$ntheta)]
    out <- c(if (np) { if (map$identity) g[seq_len(np)] else drop(crossprod(map$jac(par[seq_len(np)]), g[seq_len(map$ntheta)])) },
             g[map$ntheta + seq_len(p + nx)])
    if (obj$nore) out <- g[1 + seq_len(p + nx)]
    if (firth) out <- out + firth_pen(par, TRUE)
    out
  }
  psi0 <- if (!is.null(start$psi)) start$psi else map$start
  par0 <- c(if (np) psi0, st$beta, st$extra)
  lowr <- c(if (np) map$lower, rep(-Inf, p + nx)); uppr <- c(if (np) map$upper, rep(Inf, p + nx))
  sdp <- c(if (np) map$sdpar, rep(FALSE, p + nx)); lsd <- c(if (np) map$logsd, rep(FALSE, p + nx))
  psc <- c(if (np) sd_probe_scale(obj, map, np), rep(1, p + nx))
  pm <- obj$pmap
  if (!is.null(pm) && length(pm) != length(par0)) stop("internal: map length")
  # no random effects: Newton's method in C++ with the exact observed information of the fixed effects (and
  # differences of the exact gradient for the extra parameters); its Hessian is the one reported. A deviance that
  # does not agree with the engine's, or no convergence, falls back to the general optimizer below.
  if (obj$nore && !firth && !agq && is.null(pm)) {
    nt <- tryCatch(engine_nore_newton(ptr, par0, 200L, 1e-10), error = function(e) NULL)
    if (!is.null(nt) && isTRUE(nt$converged) && all(is.finite(nt$par))) {
      par <- nt$par; ep <- to_eng(par); dev <- engine_dev(ptr, ep)
      if (is.finite(dev) && abs(dev - nt$deviance) <= 1e-8 * (1 + abs(dev))) {
        H <- (nt$H + t(nt$H)) / 2
        return(list(ptr = ptr, par = par, psi = numeric(0), beta = par[seq_len(p)], extra = par[p + seq_len(nx)], epar = ep,
                    deviance = dev, H = H, free = seq_along(par), np = 0, convergence = 0L,
                    message = sprintf("converged (Newton, %d iterations)", nt$iter), n_dev = NA_integer_, n_grad = NA_integer_, V = NULL,
                    grad = tryCatch(gr(par), error = function(e) NULL)))
      }
    }
  }
  if (!obj$nore && map$identity && !firth && !agq && is.null(pm)) {
    o <- fit_engine_par(ptr, par0, lowr, ctrl, psc, ai = nx == 0 && !isTRUE(obj$multi))
    o <- list(par = o$par, value = o$deviance, convergence = o$convergence, message = o$message, n_dev = o$n_dev, n_grad = o$n_grad)
  } else {
    if (agq) {   # start from the Laplace fit
      obj2 <- obj; obj2$nAGQ <- 1L
      o1 <- fit_glmm(obj2, ctrl, st, start); par0 <- o1$par
    }
    # (not with smoothing parameters: a smooth that is linear sends its log-SD to the bottom of its range, where the
    # Newton iterations stop and their work is lost)
    ai_ok <- !agq && !firth && nx == 0 && !obj$nore && np > 0 && !identical(ctrl$optimizer, "lbfgsb")
    aif <- function(par) { ep <- to_eng(par); ai_mapped(ptr, map, par[seq_len(np)], ep, gmemo) }
    o <- if (!is.null(pm)) opt_mapped(fn, gr, par0, lowr, uppr, ctrl, sdp, pm, lsd, psc)
         else if (ai_ok) opt_ai(fn, gr, aif, par0, lowr, uppr, ctrl, sdp, lsd, psc, np)
         else opt_lbfgsb(fn, gr, par0, lowr, uppr, ctrl, sdp, lsd, psc)
  }
  par <- o$par; ep <- to_eng(par)
  ib <- np + seq_len(p)
  if (firth && (is.null(pm) || (!anyNA(pm[ib]) && !anyDuplicated(pm[ib])))) {
    # Firth: Fisher scoring on the modified score (Firth 1993; Heinze & Schemper 2002), beta <- beta + I^{-1} U*,
    # from the quasi-Newton solution to full precision, the variance parameters held. The deviance-scale gradient
    # of the penalized objective is -2 U*; I = X'WX, or with random effects the fixed-effect information of the
    # Laplace-approximated likelihood (X'WX less the part the random effects take, as in the penalty itself)
    dcur <- fn(par)
    for (it in 1:100) {
      ep <- to_eng(par); engine_dev(ptr, ep)
      if (obj$nore) {
        eta <- drop(Xe %*% par[ib]) + (if (is.null(obj$eng$offset)) 0 else obj$eng$offset)
        W <- -engine_family_derivs(ptr, eta)[, 3]
        I <- crossprod(Xe * sqrt(pmax(W, 0)))
      } else {
        w <- engine_weights(ptr); Xw <- Xe * w
        ZWX <- engine_lambda(ptr, engine_Zt(ptr, Xw), TRUE); I <- crossprod(Xe, Xw) - crossprod(ZWX, engine_solveM(ptr, ZWX)); I <- (I + t(I)) / 2
      }
      st <- tryCatch(solve(I, -0.5 * gr(par)[ib]), error = function(e) NULL)
      if (is.null(st) || !all(is.finite(st))) break
      acc <- FALSE
      for (a in 2^-(0:10)) {
        pn <- par; pn[ib] <- par[ib] + a * st; dn <- fn(pn)
        if (is.finite(dn) && dn <= dcur + 1e-12 * (1 + abs(dcur))) { par <- pn; dcur <- dn; acc <- TRUE; break }
      }
      # without random effects the gradient is exact and the steps go to rounding; with them the penalty's gradient is
      # by differences, so the steps stop at its noise (and at most 20 of them)
      if (!acc || max(abs(a * st) / (1 + abs(par[ib]))) < (if (obj$nore) 1e-12 else 1e-9) || (!obj$nore && it >= 20)) break
    }
    ep <- to_eng(par)
  }
  dev <- fn(par); invisible(engine_dev(ptr, ep))
  # Hessian of the objective over the free parameters (central differences of the gradient)
  free <- which(!(sdp & par < 1e-6) & !(lsd & par < lowr + 0.5))
  H <- matrix(0, length(par), length(par))
  hh <- 1e-4 * pmax(abs(par), 0.1)
  if (isTRUE(obj$skip_hessian)) free <- integer(0)    # refits that need only the estimates (bootstrap)
  # with Firth's penalty the covariance is the inverse information of the unpenalized likelihood at the penalized
  # estimate (Heinze & Schemper 2002; as in logistf and brglm2), so the Hessian is of the unpenalized objective
  gr_h <- if (firth) function(par) { f0 <- firth; firth <<- FALSE; on.exit(firth <<- f0); gr(par) } else gr
  hess <- function(par) {
    H <- matrix(0, length(par), length(par)); hh <- 1e-4 * pmax(abs(par), 0.1)
    for (j in free) {
      a <- b <- par; a[j] <- min(a[j] + hh[j], uppr[j]); b[j] <- max(b[j] - hh[j], lowr[j])
      H[, j] <- (gr_h(a) - gr_h(b)) / (a[j] - b[j])
    }
    (H + t(H)) / 2
  }
  H <- hess(par)
  # Newton polish: L-BFGS-B stops on a small relative change of the objective, which can leave flat directions
  # (smoothing parameters next to well-determined fixed effects) short of the optimum
  if (length(free) && is.null(pm) && !isTRUE(obj$skip_hessian) && !agq && !firth) {
    par_h <- par                                         # the point where H was computed
    for (it in 1:6) {
      g <- gr(par)[free]; Hf <- H[free, free, drop = FALSE]
      st <- tryCatch(solve(Hf, g), error = function(e) NULL)
      if (is.null(st) || !all(is.finite(st)) || sum(g * st) <= 0) break
      if (abs(sum(g * st)) < 1e-9) break                     # predicted deviance decrease below 5e-10: converged
      acc <- FALSE
      for (a in c(1, 0.5, 0.25)) {
        pn <- par; pn[free] <- pmin(pmax(par[free] - a * st, lowr[free]), uppr[free])
        dn <- fn(pn)
        if (is.finite(dn) && dn < dev - 1e-14 * (1 + abs(dev))) { par <- pn; dev <- dn; acc <- TRUE; break }
      }
      if (!acc) break
      # a short step keeps the Hessian (its change is of the order of the step); a longer one recomputes it
      if (any(abs(par - par_h)[free] > 1e-5 * pmax(abs(par_h[free]), 0.1))) { H <- hess(par); par_h <- par }
    }
    if (!identical(par, par_h)) H <- hess(par)
    ep <- to_eng(par)
  }
  Vm <- NULL
  if (!is.null(pm)) {           # covariance of the full vector from the Hessian in the free parameters
    free <- setdiff(free, which(is.na(pm)))
    A <- o$A[free, , drop = FALSE]; keep <- colSums(A) > 0; A <- A[, keep, drop = FALSE]
    Hr <- crossprod(A, H[free, free, drop = FALSE] %*% A)
    Vr <- tryCatch(2 * solve(Hr), error = function(e) matrix(NA_real_, ncol(A), ncol(A)))
    Vm <- matrix(0, length(par), length(par)); Vm[free, free] <- A %*% Vr %*% t(A)
  }
  invisible(engine_dev(ptr, ep))
  # L-BFGS-B can stop with a line-search failure at the optimum itself; the Newton decrement there settles it
  if (!identical(o$convergence, 0L) && !identical(o$convergence, 0) && length(free) && !isTRUE(obj$skip_hessian)) {
    g <- gr(par)[free]; st <- tryCatch(solve(H[free, free, drop = FALSE], g), error = function(e) NULL)
    if (!is.null(st) && all(is.finite(st)) && abs(sum(g * st)) < 1e-6) { o$convergence <- 0L; o$message <- "converged (Newton decrement below 1e-6)" }
  }
  # the gradient at the solution, for the convergence diagnostics (reg_convergence())
  g_end <- if (isTRUE(obj$skip_hessian)) NULL else tryCatch(gr_h(par), error = function(e) NULL)
  invisible(engine_dev(ptr, ep))
  list(ptr = ptr, par = par, psi = par[seq_len(np)], beta = par[np + seq_len(p)], extra = par[np + p + seq_len(nx)],
       epar = ep, deviance = dev, H = H, free = free, np = np, convergence = o$convergence, message = o$message,
       n_dev = o$n_dev, n_grad = o$n_grad, V = Vm, grad = g_end)
}

num_grad <- function(fn, par, h0 = 1e-5, lower = rep(-Inf, length(par)), upper = rep(Inf, length(par))) {
  vapply(seq_along(par), function(j) {
    h <- h0 * max(1, abs(par[j])); a <- b <- par
    a[j] <- min(par[j] + h, upper[j]); b[j] <- max(par[j] - h, lower[j])
    (fn(a) - fn(b)) / (a[j] - b[j]) }, 0)
}

# L-BFGS-B can stop with a variance parameter on its bound at 0: the deviance is symmetric in the
# sign of that diagonal element, so the gradient there is exactly zero. Probe small positive values
# and restart when the deviance drops. (C++ optimizer; identity covariance map.)
# probe values for an SD parameter stuck at zero: fixed values plus values scaled to the term's
# information per coefficient (a smooth's best SD can lie far below 0.02 relative to sigma)
sd_probe_scale <- function(obj, map, ntot) {
  s <- rep(1, ntot)
  if (obj$nore || is.null(obj$eng$Xt)) return(s)
  Xt <- obj$eng$Xt; nl <- obj$eng$nlev; np <- diff(map$poff)
  for (i in seq_along(np)) if (np[i] && i <= length(Xt)) {
    info <- mean(colSums(Xt[[i]]^2)) / max(1, nl[i])
    s[map$poff[i] + seq_len(np[i])] <- 1 / sqrt(max(info, 1e-12)) }
  s
}
sd_probes <- function(sc) sort(unique(c(0.02, 0.1, 0.3, sc * c(0.1, 0.3, 1, 3))))

fit_engine_par <- function(ptr, par0, lower, ctrl, pscale = rep(1, length(par0)), ai = FALSE) {
  # linear mixed models: Newton iterations with the average-information matrix first; the quasi-Newton optimizer
  # takes over from where they stop if they do not converge (a standard deviation heading to zero)
  a <- if (ai && !identical(ctrl$optimizer, "lbfgsb")) tryCatch(engine_ai_newton(ptr, par0, lower, 20L, 1e-13), error = function(e) NULL)
  if (!is.null(a) && isTRUE(a$converged) && all(is.finite(a$par))) {
    o <- list(par = a$par, deviance = a$deviance, convergence = 0L, n_dev = a$n_dev, n_grad = a$n_grad,
              message = sprintf("converged (average-information Newton, %d iterations)", a$iter))
  } else {
    if (!is.null(a) && all(is.finite(a$par)) && is.finite(a$deviance)) par0 <- a$par
    o <- engine_optimize(ptr, par0, lower, ctrl$factr, ctrl$pgtol, as.integer(ctrl$maxit), as.integer(ctrl$m))
    if (!is.null(a)) { o$n_dev <- o$n_dev + a$n_dev; o$n_grad <- o$n_grad + a$n_grad }
  }
  nd <- o$n_dev; ng <- o$n_grad
  for (r in 1:5) {
    at0 <- which(is.finite(lower) & lower == 0 & o$par <= 1e-8)
    if (!length(at0)) break
    best <- NULL; bestd <- o$deviance
    for (j in at0) for (s in sd_probes(pscale[j])) { p <- o$par; p[j] <- s; dv <- engine_dev(ptr, p); nd <- nd + 1
      if (is.finite(dv) && dv < bestd - 1e-7 * (1 + abs(bestd))) { bestd <- dv; best <- p } }
    if (is.null(best)) break
    o <- engine_optimize(ptr, best, lower, ctrl$factr, ctrl$pgtol, as.integer(ctrl$maxit), as.integer(ctrl$m))
    nd <- nd + o$n_dev; ng <- ng + o$n_grad
  }
  invisible(engine_dev(ptr, o$par)); o$n_dev <- nd; o$n_grad <- ng
  o
}

# Gauss-Hermite nodes and weights for a standard normal weight (Golub-Welsch)
gh_normal <- function(k) {
  if (k == 1) return(list(z = 0, w = 1))
  b <- sqrt(seq_len(k - 1)); J <- matrix(0, k, k); J[cbind(1:(k - 1), 2:k)] <- b; J[cbind(2:k, 1:(k - 1))] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values); list(z = e$values[o], w = (e$vectors[1, o])^2)
}
agq_dev <- function(ptr, par, nAGQ, d = 1L, gen = FALSE, nested = NULL) {
  gh <- gh_normal(nAGQ)
  if (!is.null(nested)) {                    # nested grouping factors: a tensor grid per level (engine_agq_dev_nested)
    dl <- attr(nested, "dims"); grids <- lapply(dl, function(dd) {
      g <- as.matrix(expand.grid(rep(list(seq_len(nAGQ)), dd)))
      Zn <- t(matrix(gh$z[g], nrow(g), dd)); wk <- apply(matrix(gh$w[g], nrow(g), dd), 1, prod)
      keep <- wk > 1e-14 * max(wk); list(Zn = Zn[, keep, drop = FALSE], wk = wk[keep]) })
    return(engine_agq_dev_nested(ptr, par, lapply(nested, as.integer), lapply(grids, `[[`, "Zn"), lapply(grids, `[[`, "wk")))
  }
  if (!gen) return(engine_agq_dev_c(ptr, par, gh$z, gh$w))
  g <- as.matrix(expand.grid(rep(list(seq_len(nAGQ)), d)))
  Zn <- t(matrix(gh$z[g], nrow(g), d)); wk <- apply(matrix(gh$w[g], nrow(g), d), 1, prod)
  keep <- wk > 1e-14 * max(wk)                      # negligible tensor-grid corners
  engine_agq_dev_gen(ptr, par, Zn[, keep, drop = FALSE], wk[keep])
}

# y ~ . : the dot stands for every column of data not used elsewhere in the formula's response, random-effects
# terms, strata() / cluster() or smooth terms
expand_dot <- function(formula, data) {
  if (length(formula) < 3 || !("." %in% all.names(formula[[3]])) || !is.data.frame(data)) return(formula)
  rhs_parts <- function(e) if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) c(rhs_parts(e[[2]]), list(e[[3]])) else list(e)
  parts <- rhs_parts(formula[[3]])
  special <- vapply(parts, function(e) is.call(e) && (is_re_term(e) || is_smooth_term(e) ||
                    deparse(e[[1]]) %in% c("strata", "cluster", "survival::strata", "survival::cluster", "(")), NA)
  excl <- unique(c(all.vars(formula[[2]]), unlist(lapply(parts[special], all.vars))))
  vars <- setdiff(names(data), excl)
  if (!length(vars)) stop("the '.' in the formula matches no columns of data")
  dot <- str2lang(paste(sprintf("`%s`", vars), collapse = " + "))
  sub_dot <- function(e) { if (identical(e, as.name("."))) return(dot); if (is.call(e)) for (i in seq_along(e)[-1]) if (!is.null(e[[i]])) e[[i]] <- sub_dot(e[[i]]); e }
  formula[[3]] <- sub_dot(formula[[3]])
  formula
}

# Arguments given to reg() that the chosen kind of model does not use: an error, so that nothing the call asks
# for is silently dropped. How the fit is computed (start, control, factorization) is never an error; the
# sampler's settings count only with method = "bayes"; an argument given at its default value is no request.
reg_check_args <- function(cl, data, env, uses, what, method) {
  bayes <- c("prior", "chains", "iter", "warmup", "adapt_delta", "max_treedepth", "seed")
  given <- names(cl)[-1]; given <- given[nzchar(given)]
  skip <- c("formula", "data", "family", "start", "control", "factorization", uses,
            if (method == "bayes" && "method" %in% uses) bayes)
  fm <- formals(reg)
  bad <- Filter(function(a) !arg_is_default(cl[[a]], fm[[a]], data, env), setdiff(given, skip))
  if (!length(bad)) return(invisible())
  hint <- if (method != "bayes" && any(bad %in% bayes)) " (the sampler's settings apply with method = \"bayes\")" else ""
  stop(what, ": ", paste0("`", bad, "`", collapse = ", "), if (length(bad) == 1) " has" else " have",
       " no effect here and would be ignored", hint, "; remove ", if (length(bad) == 1) "it" else "them", call. = FALSE)
}

arg_is_default <- function(expr, def, data, env) {
  v <- tryCatch(eval(expr, data, env), error = function(e) e)
  if (inherits(v, "error")) return(FALSE)
  if (is.null(def)) return(is.null(v))
  if (is.call(def)) {
    h <- as.character(def[[1]])
    if (h == "c") return(identical(v, eval(def)[1]))
    if (h == "~") return(inherits(v, "formula") && identical(deparse(v), deparse(def)))
    if (h == "list") return(is.list(v) && !length(v))
    return(FALSE)
  }
  is.atomic(def) && is.atomic(v) && length(v) == length(def) && isTRUE(all.equal(as.vector(v), as.vector(def), check.attributes = FALSE))
}

# the fixed theta of nbinom2(theta = ) (NULL for anything else). A family object of another package's with the same
# name pattern ("Negative Binomial(theta)") is read the same way, so its theta is not silently re-estimated
# rows left out of the fit (missing values, zero weights), classed for naresid() / napredict(): "omit" leaves the
# residuals, fitted values and predictions at the rows used; "exclude" pads them with NA to one value per data row
na_info <- function(na.action, rows, n0, rn) {
  cls <- if (is.character(na.action)) match.arg(na.action, c("na.omit", "na.exclude", "na.fail"))
         else if (identical(na.action, stats::na.exclude)) "na.exclude" else if (identical(na.action, stats::na.fail)) "na.fail"
         else if (identical(na.action, stats::na.omit)) "na.omit" else stop("na.action: na.omit, na.exclude or na.fail")
  om <- if (length(rows) == n0) integer(0) else { k <- rep(TRUE, n0); k[rows] <- FALSE; which(k) }
  if (cls == "na.fail" && length(om)) stop("missing values in the model variables (", length(om), " row(s)) and na.action = na.fail", call. = FALSE)
  if (!length(om)) return(NULL)
  structure(om, names = rn[om], class = if (cls == "na.exclude") "exclude" else "omit")
}

# Grouping levels for adaptive quadrature: terms on the same grouping factor form one level; with several levels each
# must be nested in the one above (every group inside one group of the coarser level), ordered from the outermost.
# Returns 0-based engine term indices per level, with the levels' dimensions as attribute "dims".
agq_levels <- function(re, n_cond) {
  key <- vapply(re, function(r) paste(r$codes, collapse = ","), "")
  lv <- unname(split(seq_along(re) - 1L, factor(key, levels = unique(key))))
  if (length(lv) > 1L && length(re) > n_cond)
    stop("nAGQ > 1 with random effects in the zero or dispersion model needs every term on one grouping factor")
  ng <- vapply(lv, function(tt) length(unique(re[[tt[1] + 1L]]$codes)), 0)
  lv <- lv[order(ng)]; ng <- sort(ng)
  if (length(lv) > 1L) for (l in 2:length(lv)) {
    fine <- re[[lv[[l]][1] + 1L]]$codes; coarse <- re[[lv[[l - 1L]][1] + 1L]]$codes
    if (ng[l] == ng[l - 1L] || any(tapply(coarse, fine, function(z) length(unique(z))) > 1L))
      stop("nAGQ > 1 needs nested grouping factors: '", re[[lv[[l]][1] + 1L]]$group, "' is not nested in '",
           re[[lv[[l - 1L]][1] + 1L]]$group, "' (crossed factors use the Laplace approximation, nAGQ = 1)", call. = FALSE)
  }
  attr(lv, "dims") <- vapply(lv, function(tt) sum(vapply(re[tt + 1L], function(r) ncol(r$Xt), 0L)), 0)
  lv
}

# Fitted means at the edge of the parameter space (glm.fit's rule, 10 machine epsilons): in a binomial model a
# fitted probability of 0 or 1, in a Poisson model a fitted mean of 0. Such fits come from separated data, where
# the maximum likelihood estimate of some coefficient is infinite and the reported estimate and SE are artefacts of
# where the iterations stopped.
sep_check <- function(fit, penalty) {
  if (identical(penalty, "firth") || is.null(fit$family$family) || is.null(fit$fitted)) return(invisible())
  mu <- fit$fitted; eps <- 10 * .Machine$double.eps
  tr <- fit$eng$trials; if (!is.null(tr) && length(tr) == length(mu)) mu <- ifelse(tr > 0, mu / tr, NA)   # counts to proportions
  if (identical(fit$family$family, "binomial") && any(mu < eps | mu > 1 - eps, na.rm = TRUE))
    warning("fitted probabilities numerically 0 or 1 occurred: the data are probably separated (a combination of covariates ",
            "predicts the outcome perfectly), so some coefficients are infinite and their estimates and standard errors ",
            "are not meaningful. penalty = \"firth\" gives finite estimates", call. = FALSE)
  if (identical(fit$family$family, "poisson") && any(mu < eps, na.rm = TRUE))
    warning("fitted means numerically 0 occurred: a combination of covariates has only zero counts, so some coefficients ",
            "are infinite and their estimates and standard errors are not meaningful. penalty = \"firth\" gives finite estimates",
            call. = FALSE)
  invisible()
}

# Random-effect terms whose variance the data cannot identify stop the fit with a reason, rather than returning an
# arbitrary estimate: (a) in a Gaussian model with a free residual variance, a grouping factor with one level per
# observation (its variance and the residual variance enter only as their sum); (b) any term whose columns for some
# random-effect coefficient lie entirely in the span of the fixed effects (the group also appears as a fixed effect),
# so the fixed effects absorb those random effects. (b) needs at least as many fixed columns as groups, which makes
# the check free for ordinary models: it runs only when the number of groups does not exceed rank(X).
re_identifiable <- function(re, X, gauss_free_sigma) {
  n <- nrow(X); R <- NULL; rk <- NA
  for (r in re) {
    if (!identical(r$kind, "term")) next
    cd <- r$codes; ng <- length(unique(cd)); lab <- paste0("(", paste(deparse(r$lhs), collapse = ""), " | ", r$group, ")")
    if (gauss_free_sigma && ng == n && r$structure %in% c("us", "diag"))
      stop("in ", lab, " every level of ", r$group, " has a single observation, so its variance and the residual variance ",
           "enter the likelihood only as their sum and cannot be separated; drop the term", call. = FALSE)
    q <- ng * ncol(r$Xt)
    if (gauss_free_sigma && ng < n && q >= n && r$structure %in% c("us", "diag"))
      warning("in ", lab, " the random effects have ", q, " coefficients for ", n, " observations, so their variances and the ",
              "residual variance are not separately identifiable and their estimates are not meaningful", call. = FALSE)
    if (!ncol(X) || ng > ncol(X)) next          # more levels than fixed-effect columns: cannot lie in their span
    if (is.na(rk)) rk <- qr(X)$rank
    if (ng > rk) next
    if (is.null(R)) { R <- tryCatch(chol(crossprod(X)), error = function(e) NULL); if (is.null(R)) next }
    for (j in seq_len(ncol(r$Xt))) {
      z <- r$Xt[, j]; nz <- z != 0; if (!any(nz)) next
      g <- factor(cd[nz]); zz <- as.numeric(rowsum(z[nz]^2, g))
      v <- rowsum(X[nz, , drop = FALSE] * z[nz], g)                       # X'z for each group's column
      proj <- colSums(backsolve(R, t(v), transpose = TRUE)^2)              # squared length of its projection onto span(X)
      if (all(zz - proj <= 1e-8 * zz))
        stop("the random effects for ", colnames(r$Xt)[j], " in ", lab, " lie entirely in the span of the fixed effects ",
             "(", r$group, " also enters the fixed part), so their variance is not identifiable. Remove ", r$group,
             " from the fixed effects or drop the term", call. = FALSE)
    }
  }
  invisible(TRUE)
}

nb_fixed_theta <- function(family) {
  if (is.list(family) && identical(family$family, "nbinom2")) return(family$theta)
  if (!is.list(family) || is.null(family$family) || !grepl("^Negative Binomial\\(", family$family)) return(NULL)
  th <- tryCatch(get(".Theta", envir = environment(family$variance)), error = function(e) NULL)
  if (is.null(th)) th <- suppressWarnings(as.numeric(sub("^Negative Binomial\\((.*)\\)$", "\\1", family$family)))
  if (!is.numeric(th) || length(th) != 1 || !is.finite(th) || th <= 0) return(NULL)
  th
}

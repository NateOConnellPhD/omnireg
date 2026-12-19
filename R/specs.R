# ---------------------------------------------------------------------------------------------
# reg() as the single entry point: specifications for nonlinear mixed models, several responses, joint models and
# weighting estimators, each dispatched to its fitter.
# ---------------------------------------------------------------------------------------------

#' Specifications for reg(): nonlinear, multi-response, joint and causal models
#'
#' Arguments of [reg()] that turn the call into another model, so every model is fitted with `reg()`:
#' * `reg(y ~ expr, data, nonlinear = reg_nlspec(fixed, random, start))`: nonlinear mixed model ([reg_nl()]).
#' * `reg(list(y1 ~ x, y2 ~ x), data, multi = reg_mvspec(random = ~ 1 | id))`: several responses ([reg_multi()]).
#' * `reg(y ~ time + (1 + time | id), data, joint = reg_jmspec(Surv(t, d) ~ x, data_surv, id, time))`: joint model
#'   of the longitudinal fit and the event times ([reg_joint()]).
#' * `reg(y ~ a, data, causal = reg_causalspec(a ~ x1 + x2))` (IPW) or `reg(y ~ x1 + x2, data,
#'   causal = reg_causalspec(a ~ x1 + x2, method = "aipw"))` ([reg_ipw()], [reg_aipw()]).
#' @param fixed,random,start,cov,control see [reg_nl()]
#' @param residual see [reg_multi()]
#' @param surv,data_surv,id,time,association,baseline,knots,nK,nGL see [reg_joint()]
#' @param treatment treatment model `a ~ covariates`
#' @param method "ipw" or "aipw"
#' @param estimand,ps_link,trim,B see [reg_ipw()] and [reg_aipw()]
#' @param level confidence level (joint and AIPW fits)
#' @return a specification object for the corresponding argument of [reg()]
#' @examples
#' set.seed(1); n <- 300
#' d <- data.frame(x = rnorm(n)); d$a <- rbinom(n, 1, plogis(d$x)); d$y <- d$a + d$x + rnorm(n)
#' reg(y ~ a, d, causal = reg_causalspec(a ~ x))
#' @name reg_specs
NULL

#' @rdname reg_specs
#' @export
reg_nlspec <- function(fixed, random = NULL, start, cov = c("us", "diag"), control = list())
  structure(list(fixed = fixed, random = random, start = start, cov = match.arg(cov), control = control), class = "reg_nlspec")

#' @rdname reg_specs
#' @export
reg_mvspec <- function(random, residual = c("us", "diag")) structure(list(random = random, residual = match.arg(residual)), class = "reg_mvspec")

#' @rdname reg_specs
#' @export
reg_jmspec <- function(surv, data_surv, id, time, association = c("value", "slope", "both"), baseline = c("pwexp", "weibull"),
                       knots = 6, nK = NULL, nGL = 15, level = 0.95)
  structure(list(surv = surv, data_surv = data_surv, id = id, time = time, association = match.arg(association), baseline = match.arg(baseline),
                 knots = knots, nK = nK, nGL = nGL, level = level), class = "reg_jmspec")

#' @rdname reg_specs
#' @export
reg_causalspec <- function(treatment, method = c("ipw", "aipw"), estimand = "ATE", ps_link = "logit", trim = 0, level = 0.95, B = 0)
  structure(list(treatment = treatment, method = match.arg(method), estimand = estimand, ps_link = ps_link, trim = trim, level = level, B = B),
            class = "reg_causalspec")

reg_special_fit <- function(cl, sp, env) {
  sp <- sp[!vapply(sp, is.null, NA)]
  if (length(sp) > 1) stop("reg(): give one of nonlinear, multi, joint and causal")
  kind <- names(sp); s <- sp[[1]]
  arg <- function(nm) if (!is.null(cl[[nm]])) eval(cl[[nm]], env) else NULL
  used <- setdiff(names(cl)[-1], c("", "formula", "data", kind))
  allow <- switch(kind, nonlinear = "REML", multi = "REML", joint = NULL, causal = "family")
  if (!is.null(allow)) { bad <- setdiff(used, allow); if (length(bad)) stop("reg(): with ", kind, " = , these arguments do not apply: ", paste(bad, collapse = ", ")) }
  formula <- arg("formula"); data <- arg("data")
  switch(kind,
    nonlinear = { if (!inherits(s, "reg_nlspec")) stop("nonlinear must be reg_nlspec(...)")
      reg_nl(formula, data, s$fixed, s$random, s$start, REML = isTRUE(arg("REML")), cov = s$cov, control = s$control) },
    multi = { if (!inherits(s, "reg_mvspec")) stop("multi must be reg_mvspec(...)")
      if (!is.list(formula)) stop("reg(): with multi = , formula is a list of formulas, one per response")
      reg_multi(formula, data, s$random, residual = s$residual, REML = if (is.null(arg("REML"))) TRUE else arg("REML")) },
    joint = { if (!inherits(s, "reg_jmspec")) stop("joint must be reg_jmspec(...)")
      cy <- cl; cy$joint <- NULL; long <- eval(cy, env)
      reg_joint(long, s$surv, s$data_surv, s$id, s$time, association = s$association, baseline = s$baseline, knots = s$knots,
                nK = s$nK, nGL = s$nGL, level = s$level) },
    causal = { if (!inherits(s, "reg_causalspec")) stop("causal must be reg_causalspec(...)")
      fam <- arg("family"); if (is.null(fam)) fam <- stats::gaussian()
      if (s$method == "ipw") reg_ipw(formula, s$treatment, data, estimand = s$estimand, family = fam, ps_link = s$ps_link)
      else reg_aipw(formula, s$treatment, data, estimand = s$estimand, family = fam, trim = s$trim, level = s$level, B = s$B) })
}

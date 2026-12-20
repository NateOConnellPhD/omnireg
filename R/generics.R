# ---------------------------------------------------------------------------------------------
# Generics for the parts of a mixed model. omnireg defines its own; its methods are also registered on nlme's
# generics (which lme4 re-exports) whenever that package is loaded, so fixef(fit) works whichever is attached.
# ---------------------------------------------------------------------------------------------

#' Fixed effects, random effects and variance components
#'
#' `fixef(fit)` returns the fixed-effect estimates, `ranef(fit)` the predicted random effects (one matrix per
#' grouping factor) and `VarCorr(fit)` the estimated covariance matrices of the random effects. For omnireg fits,
#' `ranef(fit, condVar = TRUE)` adds to each matrix the attribute `"postVar"`, an array of the conditional
#' covariance matrices of each level's random effects given the data at the estimates (as lme4's `condVar`).
#' @param object,x a fitted model
#' @param sigma scale (kept for compatibility with other packages' methods)
#' @param ... passed to methods
#' @export
fixef <- function(object, ...) UseMethod("fixef")
#' @rdname fixef
#' @export
ranef <- function(object, ...) UseMethod("ranef")
#' @rdname fixef
#' @export
VarCorr <- function(x, sigma = 1, ...) UseMethod("VarCorr")

# other classes (lme4, nlme, glmmTMB fits) go to nlme's generics, where their packages register their methods
#' @export
fixef.default <- function(object, ...) other_generic("fixef", object, ...)
#' @export
ranef.default <- function(object, ...) other_generic("ranef", object, ...)
#' @export
VarCorr.default <- function(x, sigma = 1, ...) other_generic("VarCorr", x, sigma = sigma, ...)
other_generic <- function(name, object, ...) {
  if (!requireNamespace("nlme", quietly = TRUE)) stop("no ", name, "() method for class '", class(object)[1], "'")
  getExportedValue("nlme", name)(object, ...)
}

# the grouping and covariate parts of a structure's formula, form = ~ covariate | group: ~ group (NULL without a
# bar) and ~ covariate (~ 1 when the covariate part is 1)
form_groups <- function(fo) { r <- fo[[length(fo)]]
  if (is.call(r) && identical(r[[1]], as.name("|"))) stats::as.formula(call("~", r[[3]]), env = environment(fo)) else NULL }
form_covariates <- function(fo) { r <- fo[[length(fo)]]
  if (is.call(r) && identical(r[[1]], as.name("|"))) r <- r[[2]]
  stats::as.formula(call("~", r), env = environment(fo)) }

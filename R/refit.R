# ---------------------------------------------------------------------------------------------
# Refits to a new response with the design of an existing fit: the model frame, design matrices and
# random-effects codes are reused, so loops that only change the response (simulation power, permutation
# and simulation tests) skip the formula parsing and model-frame building that dominate small fits.
# The result is a complete fit: every method (summary, anova, effects, ...) works on it.
# ---------------------------------------------------------------------------------------------

# the model frame of a fit, rebuilt from the pieces it keeps
frame_of <- function(fit) {
  fr <- fit$frame
  keep <- vapply(fit$re, function(r) r$kind %in% c("term", "smooth"), NA)
  re <- Map(function(r, cd, xt) { r$codes <- cd; r$Xt <- xt; r }, fit$re[keep], fit$re_codes[keep], fit$re_Xt[keep])
  X <- fit$X; if (is.null(attr(X, "assign"))) attr(X, "assign") <- fr$assign
  list(formula = fit$formula, fixed_formula = fr$fixed_formula, terms = fr$terms, xlevels = fr$xlevels, contrasts = fr$contrasts,
       X = X, assign = fr$assign, yr = fr$yr, weights = fr$weights_raw, offset = fit$offset, re = unname(re), smooths = fit$smooths,
       data = fr$data, data_orig = fr$data_orig, rows = fr$rows, n = fit$nobs, dropped = fr$dropped, env = fr$env)
}

refit_fast_ok <- function(fit) !is.null(fit$refit_args) && !fit$type %in% c("gee", "cox", "categorical", "clm", "rq", "lqmm", "bayes") &&
  !isTRUE(fit$family$aft) && is.null(fit$nl)

# refit with a new response y_new (successes for binomial models with trials, category codes or a factor for
# ordinal models, the raw response otherwise); warm = TRUE starts the optimizer at the fit's estimates
refit_fast <- function(fit, y_new, warm = TRUE) {
  if (!refit_fast_ok(fit)) stop("refit_fast(): not available for this model")
  a <- fit$refit_args
  if (is.factor(y_new)) y_new <- as.integer(y_new)
  st <- if (!is.null(a$start)) a$start else NULL
  if (warm) {
    st <- list()
    if (!fit$nore && is.null(fit$pmap) && !is.null(fit$psi)) st$psi <- unlist(fit$psi, use.names = FALSE)
    if (fit$family$code != 0 && !isTRUE(fit$laplace_reml) && is.null(fit$Ab)) { st$beta <- unname(fit$beta); st$extra <- fit$extra }
    if (!is.null(a$map$beta)) st$beta <- unname(fit$beta)
  }
  out <- fit_model(fit$formula, fit$frame$data_orig, a$family, a$REML, a$weights, NULL, a$correlation, a$cov, a$penalty, a$nAGQ,
                   a$contrasts, a$control, a$factorization, st, fit$call, fit$frame$env, ziformula = a$ziformula,
                   dispformula = a$dispformula, pmap = a$map, select = a$select, discrete = a$discrete, pql = a$pql,
                   frame = frame_of(fit), y_new = y_new)
  out$refit_args <- a
  # design-only results computed on the base fit carry over (Type III hypothesis matrices)
  for (k in c("type3")) if (!is.null(fit$cache[[k]])) out$cache[[k]] <- fit$cache[[k]]
  out
}

# threads for the OpenMP loops: option omnireg.threads, else the physical cores (2 under R CMD check limits)
# the number of physical cores, counted once per session (detectCores(logical = FALSE) runs a system command)
.omni_cores <- new.env(parent = emptyenv())
physical_cores <- function() {
  if (is.null(.omni_cores$n)) {
    t <- tryCatch(parallel::detectCores(logical = FALSE), error = function(e) 1L)
    .omni_cores$n <- if (is.na(t)) 1L else as.integer(t)
  }
  .omni_cores$n
}
# dense linear algebra in the mixed-model engine: the linked BLAS/LAPACK or Eigen's kernels, chosen by timing
# unless options(omnireg.blas = "blas" | "eigen") says which
la_mode <- function() switch(as.character(getOption("omnireg.blas", "auto"))[1], blas = 1L, eigen = 0L, -1L)
omni_threads <- function() {
  t <- getOption("omnireg.threads")
  if (is.null(t)) t <- physical_cores()
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) t <- min(t, 2L)
  max(1L, as.integer(t))
}

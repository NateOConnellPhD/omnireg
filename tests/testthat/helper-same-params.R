# Objectives of the reference packages evaluated at omnireg's estimates: with a one-sided comparison of optima
# ("omnireg's is at least as good"), these show that the two objectives are the same function, so a higher
# optimum is better optimization and not a different likelihood.

# lme4's Laplace deviance of a GLMM at c(theta, beta), with its inner (PIRLS) tolerance tightened: at its
# default, 1e-7, lme4's own deviance at a given point can sit up to about 1e-3 above the converged value
glmer_dev_at <- function(formula, data, family, par, weights = NULL) {
  args <- list(formula, data = data, family = family, devFunOnly = TRUE, control = lme4::glmerControl(tolPwrss = 1e-12))
  if (!is.null(weights)) args$weights <- weights
  suppressMessages(suppressWarnings(do.call(lme4::glmer, args)))(par)
}

# mgcv's REML criterion at omnireg's smoothing parameters: sp = 1 / (SD relative to the scale)^2, in mgcv's
# order of smooths and penalties (a zero SD is capped at sp = 1e12). Both packages scale each penalty by the
# basis's max-row-sum norm, which depends on the parametrization; thin plate bases are the same function space
# and penalty in a different parametrization (their eigenvectors' signs are arbitrary), so their scales can differ
# by a constant, and their sp is converted by the ratio of the two scale factors.
mgcv_at <- function(a, b) {
  ps <- Filter(length, a$psi)
  sd_of <- function(v) if (all(startsWith(names(v), "log_sd"))) exp(v) else abs(v)
  ours <- list(); for (s in a$smooths) if (!is.null(s$sm$label) && is.null(ours[[s$sm$label]])) ours[[s$sm$label]] <- s$sm
  sp <- unlist(lapply(b$smooth, function(s) {
    nm <- if (inherits(s, "random.effect")) sub("^s\\((.*)\\)$", "\\1", s$label) else s$label
    v <- c(sd_of(ps[[nm]]), if (!is.null(ps[[paste0(nm, ".r2")]])) sd_of(ps[[paste0(nm, ".r2")]]))
    stopifnot(length(v) == length(s$S))
    r <- rep(1, length(v)); o <- ours[[s$label]]
    if (inherits(o, "tprs.smooth") && !is.null(o$S.scale) && !is.null(s$S.scale)) r[1] <- s$S.scale[1] / o$S.scale[1]
    v / sqrt(r)
  }))
  cl <- b$call; cl$sp <- pmin(1 / sp^2, 1e12)
  eval(cl, parent.frame())
}

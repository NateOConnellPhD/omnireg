# ---------------------------------------------------------------------------------------------
# R-squared (Nakagawa-Schielzeth with Johnson's extension for random slopes), ICC, and refits to a new response
# through the engine (refit_y, for the parametric bootstrap of reg_boot()).
# ---------------------------------------------------------------------------------------------

#' Marginal and conditional R-squared and intraclass correlations
#'
#' Nakagawa & Schielzeth (2013) with Johnson's (2014) extension to random slopes: the variance of
#' each random-effects term is averaged over the observations' design rows. Observation-level
#' variance: residual variance (gaussian), pi^2/3 (logit), 1 (probit), pi^2/6 (cloglog),
#' log(1 + 1/mu) (Poisson, lognormal approximation at the mean).
#' @param fit a model fitted by reg()
#' @seealso [reg_icc()] for confidence intervals of the ICCs
#' @export
reg_r2 <- function(fit) {
  fam <- fit$family
  if (!is.null(fit$zi) || identical(fit$type, "gee")) return(list(R2_marginal = NA_real_, R2_conditional = NA_real_, ICC = c(), variances = NULL))
  vf <- stats::var(smooth_eta(fit, drop(fit$X %*% fit$beta)))     # population level: fixed effects plus smooths
  vr <- 0; icc <- c()
  for (i in seq_along(fit$re)) {
    r <- fit$re[[i]]; if (r$kind != "term") next
    S <- fit$varcor[[r$group]]; xt <- fit$re_Xt[[i]][, colnames(S), drop = FALSE]
    v <- mean(rowSums((xt %*% S) * xt)); vr <- vr + v; icc[r$group] <- v
  }
  ve <- if (isTRUE(fam$aft)) {
    # latent (log-time for the log-time families) scale: the error distribution's variance times sigma^2
    s2 <- if (fam$code == 47L) 1 else mean(disp_vec(fit)^2)
    s2 * switch(as.character(fam$code), `42` = , `47` = pi^2 / 6, `43` = , `45` = 1, `44` = , `46` = pi^2 / 3)
  } else if (fam$jet) {
    if (fam$truncated) NA_real_ else {
      # distribution-specific variance at the mean (Nakagawa, Johnson and Schielzeth 2017): latent-scale constants
      # for logit links, log(1 + Var / mu^2) for log links, Var for identity links
      mo <- resp_moments(fam, fam$linkfun(mean(fam$linkinv(fit$eta))), if (is.null(fit$disp_coef)) NULL else mean(log(disp_vec(fit))),
                         fit$family_params$raw, if (is.null(fit$trials)) NULL else stats::median(fit$trials))
      switch(fam$link, logit = pi^2 / 3, probit = 1, cloglog = pi^2 / 6, log = log(1 + mo$var / mo$mean^2),
             identity = mo$var, NA_real_)
    }
  } else switch(fam$family,
    gaussian = fit$sigma^2,
    binomial = , cratio = , cumulative = switch(fam$link, logit = pi^2 / 3, probit = 1, cloglog = pi^2 / 6),
    poisson = log(1 + 1 / mean(fit$fitted)),
    nbinom2 = { mu <- mean(fit$fitted); log(1 + 1 / mu + 1 / mean(disp_vec(fit))) },
    NA_real_)
  tot <- vf + vr + ve
  list(R2_marginal = vf / tot, R2_conditional = (vf + vr) / tot, ICC = icc / (vr + ve),
       variances = c(fixed = vf, random = vr, residual = ve))
}

# internal: refit an existing model to a new response through the engine (same design)
# Refit with a new response. 'ptr' reuses an engine built for this design (the bootstrap builds one per
# worker): only the response-dependent pieces are recomputed.
refit_y <- function(fit, ynew, ctrl = list(factr = 1e5, pgtol = 0, maxit = 1000L, m = 5L), start = TRUE, ptr = NULL) {
  eng <- fit$eng; fam <- fit$family
  if (!is.null(fit$cratio)) stop("bootstrap is not available for continuation-ratio models")
  if (fam$code == 0) {
    yy <- ynew - fit$offset; if (!is.null(fit$weights)) yy <- yy * sqrt(fit$weights)
    eng$y <- yy
  } else eng$y <- as.numeric(if (fam$ordinal) as.integer(ynew) else ynew)
  rs <- fit$rs
  if (is.null(ptr)) ptr <- engine_new(eng)
  else if (is.null(rs)) engine_set_y(ptr, eng$y)
  if (!is.null(rs)) { rs$base$y <- eng$y; rs_apply(rs, ptr, fit$rs_par) }
  reml_lap <- isTRUE(fit$laplace_reml)
  obj <- list(fam = fam, map = fit$map, p = ncol(eng$X), nx = eng$nx, nore = fit$nore, wconst = fit$wconst, rs = rs, eng = eng,
              ptr = ptr, penalty = fit$penalty, nAGQ = fit$nAGQ, skip_hessian = TRUE, reml_lap = reml_lap, pmap = fit$pmap,
              agq_d = if (is.null(fit$agq)) 1L else fit$agq$d, agq_gen = isTRUE(fit$agq$gen), agq_nested = fit$agq$nested)
  st <- if (start || !is.null(fit$pmap)) list(psi = if (fit$nore) NULL else unlist(fit$psi, use.names = FALSE)) else NULL
  if (!is.null(fit$pmap) && !fit$nore) st$psi <- fit$opt_par[seq_len(fit$map$npsi)]
  full_beta <- function(b) { if (is.null(fit$Ab)) return(stats::setNames(b, names(fit$beta)))
    bf <- drop(fit$Ab %*% b); fx <- rowSums(fit$Ab) == 0; bf[fx] <- fit$beta[fx]; stats::setNames(bf, names(fit$beta)) }
  if (fam$code == 0) {
    fr <- fit_lmm(obj, ctrl, st)
    res <- engine_results(fr$ptr)
    out <- list(beta = full_beta(res$beta), sigma = res$sigma, theta = fr$epar, psi = fr$psi, deviance = fr$deviance)
  } else {
    b0 <- beta_free(fit)
    if (reml_lap) {                        # the fixed effects are the modes of the unpenalized first term
      qr_ <- sum(vapply(seq_along(fit$re), function(i) if (fit$re[[i]]$kind == "fixed") 0 else ncol(fit$re_Xt[[i]]) * length(fit$re[[i]]$levels), 0))
      engine_set_u0(ptr, c(b0, rep(0, qr_)))
      fr <- fit_glmm(obj, ctrl, list(beta = numeric(0), extra = fit$extra), st)
      bb <- engine_results(fr$ptr)$b[seq_along(b0)]
    } else { fr <- fit_glmm(obj, ctrl, list(beta = b0, extra = fit$extra), st); bb <- fr$beta }
    out <- list(beta = full_beta(bb), sigma = 1, theta = fr$epar[seq_len(fit$map$ntheta)], psi = fr$psi, extra = fr$extra, deviance = fr$deviance)
  }
  out
}


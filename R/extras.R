# ---------------------------------------------------------------------------------------------
# R-squared (Nakagawa-Schielzeth with Johnson's extension for random slopes), ICC, and a
# parametric bootstrap that refits through the engine.
# ---------------------------------------------------------------------------------------------

#' Marginal and conditional R-squared and intraclass correlations
#'
#' Nakagawa & Schielzeth (2013) with Johnson's (2014) extension to random slopes: the variance of
#' each random-effects term is averaged over the observations' design rows. Observation-level
#' variance: residual variance (gaussian), pi^2/3 (logit), 1 (probit), pi^2/6 (cloglog),
#' log(1 + 1/mu) (Poisson, lognormal approximation at the mean).
#' @param fit an regfit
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

#' Parametric bootstrap
#'
#' Simulates responses from the fitted model (new random effects each time), refits through the
#' engine with the original design, and returns percentile intervals for the fixed effects,
#' random-effect SDs and correlations, and the residual SD. Runs in parallel with future.apply
#' when a future plan is set.
#' @param fit an regfit
#' @param nsim number of bootstrap samples
#' @param seed random seed
#' @param level interval level
#' @param FUN optional function of a refit summary list(beta, sigma, varcor) returning a numeric vector
#' @export
reg_boot <- function(fit, nsim = 500, seed = NULL, level = 0.95, FUN = NULL) {
  if (!is.null(seed)) set.seed(seed)
  # responses are simulated in chunks inside the workers (memory n x chunk, not n x nsim), each chunk
  # from its own seed drawn here; one engine per chunk is reused for every refit
  nch <- if (requireNamespace("future.apply", quietly = TRUE)) max(1L, min(nsim, 4L * future::nbrOfWorkers())) else 1L
  chunks <- split(seq_len(nsim), rep(seq_len(nch), length.out = nsim))
  seeds <- sample.int(.Machine$integer.max, length(chunks))
  summ <- function(rf) {
    vc <- list(); k <- 0
    for (i in seq_along(fit$re)) { r <- fit$re[[i]]; kk <- ncol(fit$re_Xt[[i]]); nt <- kk * (kk + 1) / 2
      th <- rf$theta[fit$map$toff[i] + seq_len(nt)]
      if (r$kind == "term") { Tm <- matrix(0, kk, kk); Tm[lower.tri(Tm, diag = TRUE)] <- th; vc[[r$group]] <- rf$sigma^2 * tcrossprod(Tm) } }
    if (!is.null(FUN)) return(FUN(list(beta = rf$beta, sigma = rf$sigma, varcor = vc)))
    out <- stats::setNames(rf$beta, names(fit$beta))
    for (g in names(vc)) { S <- vc[[g]]; sd <- sqrt(pmax(diag(S), 0)); names(sd) <- paste0("sd(", g, ": ", colnames(fit$varcor[[g]]), ")")
      out <- c(out, sd)
      if (nrow(S) > 1) { R <- S / outer(pmax(sd, 1e-300), pmax(sd, 1e-300)); nm <- outer(colnames(fit$varcor[[g]]), colnames(fit$varcor[[g]]), function(a, b) paste(b, a, sep = ","))
        cr <- R[lower.tri(R)]; names(cr) <- paste0("cor(", g, ": ", nm[lower.tri(nm)], ")"); out <- c(out, cr) } }
    if (fit$family$code == 0) out <- c(out, sigma = rf$sigma)
    out
  }
  run_chunk <- function(ci) {
    set.seed(seeds[ci]); idx <- chunks[[ci]]
    sims <- stats::simulate(fit, length(idx))
    ptr <- if (is.null(fit$rs)) engine_new(fit$eng) else NULL
    lapply(seq_along(idx), function(j) tryCatch(summ(refit_y(fit, sims[[j]], ptr = ptr)), error = function(e) NULL))
  }
  res <- if (nch > 1) unlist(future.apply::future_lapply(seq_along(chunks), run_chunk, future.seed = TRUE), recursive = FALSE)
         else unlist(lapply(seq_along(chunks), run_chunk), recursive = FALSE)
  ok <- !vapply(res, is.null, NA)
  B <- do.call(rbind, res[ok])
  est <- summ(list(beta = fit$beta, sigma = fit$sigma, theta = fit$theta))
  a <- (1 - level) / 2
  ci <- t(apply(B, 2, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE))
  structure(list(estimate = est, ci = data.frame(term = names(est), estimate = unname(est), boot.se = apply(B, 2, stats::sd),
                                                 conf.low = ci[, 1], conf.high = ci[, 2], row.names = NULL),
                 replicates = B, n_ok = sum(ok), nsim = nsim, level = level), class = "reg_boot")
}

#' @export
print.reg_boot <- function(x, digits = 4, ...) {
  cat(sprintf("Parametric bootstrap: %d of %d refits succeeded; %g%% percentile intervals\n", x$n_ok, x$nsim, 100 * x$level))
  y <- x$ci; for (v in c("estimate", "boot.se", "conf.low", "conf.high")) y[[v]] <- signif(y[[v]], digits)
  print(y, row.names = FALSE)
  invisible(x)
}

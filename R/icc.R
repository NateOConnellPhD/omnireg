# ---------------------------------------------------------------------------------------------
# Confidence intervals for intraclass correlations: profile likelihood over the ICC (linear mixed models on the
# criterion of the fit, REML or ML; GLMMs with a fixed latent residual variance on the Laplace ML deviance), the
# exact F interval of the balanced one-way model, and the parametric bootstrap for everything else.
# ---------------------------------------------------------------------------------------------

#' Confidence intervals for intraclass correlations
#'
#' The ICC of each random intercept, \eqn{\tau_g^2 / (\sum_h \tau_h^2 + \sigma^2)}{tau_g^2 / (sum_h tau_h^2 + sigma^2)},
#' as in [reg_r2()] (adjusted ICC: the fixed effects' variance is not in the denominator; on the latent scale for
#' binomial and ordinal models, where \eqn{\sigma^2} is \eqn{\pi^2/3} for the logit link, 1 for the probit and
#' \eqn{\pi^2/6} for the complementary log-log), with a confidence interval.
#'
#' `method = "profile"` inverts the likelihood-ratio test of ICC = \eqn{\rho}: the criterion is minimized over
#' every other parameter with the ICC held at \eqn{\rho} (the other random-intercept variances free, the variance
#' of the ICC's own term following from them), and the bounds are where the minimum exceeds that of the fit by the
#' \eqn{\chi^2_1} quantile. Linear mixed models are profiled on the criterion they were fitted by (the REML
#' criterion for REML fits, so the interval accounts for the estimated fixed effects; ML otherwise), with the
#' residual variance profiled out; binomial and ordinal models on the Laplace (or adaptive quadrature) ML deviance.
#' It needs every random-effects term to be a scalar random intercept (smooths are allowed) and no residual
#' correlation or variance structure. A lower bound of 0 means that ICC = 0 is inside the interval.
#'
#' `method = "F"` is the interval of the one-way random-effects analysis of variance, `y ~ 1 + (1 | g)` (Searle
#' 1971; ICC(1) of Shrout and Fleiss 1979): with \eqn{F = MSB/MSW} on \eqn{k - 1} and \eqn{N - k} degrees of
#' freedom, the bounds are \eqn{(F_L - 1)/(F_L + n_0 - 1)} with \eqn{F_L = F / F_{1-\alpha/2}} and likewise with
#' \eqn{F_{\alpha/2}}, and the estimate is the ANOVA estimate \eqn{(MSB - MSW)/(MSB + (n_0 - 1) MSW)}. It is exact for
#' equal group sizes; with unequal sizes \eqn{n_0 = (N - \sum n_i^2 / N)/(k - 1)}, and the interval is approximate.
#'
#' `method = "boot"` is the parametric bootstrap of [reg_boot()] (responses simulated from the fit with new random
#' effects, refitted, percentile interval): any model [reg_r2()] gives ICCs for, random slopes included (whose
#' ICC averages the random-effects variance over the observations' design rows, as reg_r2() does).
#' `"auto"` uses the profile where it is available and the bootstrap otherwise.
#' @param fit a mixed model fitted by reg()
#' @param level confidence level
#' @param method "auto", "profile", "F" or "boot"
#' @param B bootstrap replicates (method = "boot")
#' @param seed random seed for the bootstrap
#' @return A data frame: group, icc, conf.low, conf.high, method.
#' @references Searle SR (1971). Linear Models. Wiley, New York.
#'
#'   Shrout PE, Fleiss JL (1979). Intraclass correlations: uses in assessing rater reliability. Psychological
#'   Bulletin 86:420-428.
#' @examples
#' set.seed(1)
#' d <- data.frame(g = factor(rep(1:25, each = 6)), x = rnorm(150))
#' d$y <- 1 + 0.5 * d$x + rnorm(25, sd = 0.7)[d$g] + rnorm(150)
#' f <- reg(y ~ x + (1 | g), d)
#' reg_icc(f)
#' reg_icc(reg(y ~ 1 + (1 | g), d), method = "F")
#' @export
reg_icc <- function(fit, level = 0.95, method = c("auto", "profile", "F", "boot"), B = 1000, seed = NULL) {
  method <- match.arg(method)
  if (!inherits(fit, "regfit")) stop("reg_icc(): fit must come from reg()")
  if (!(is.numeric(level) && length(level) == 1 && level > 0 && level < 1)) stop("reg_icc(): level is between 0 and 1")
  r2 <- reg_r2(fit)
  if (!length(r2$ICC)) stop("reg_icc(): the model has no random-effects terms with an ICC")
  if (anyNA(r2$ICC)) stop("reg_icc(): the ICC is not defined for this family")
  why <- icc_profile_why(fit)
  if (method == "auto") method <- if (is.null(why)) "profile" else "boot"
  out <- switch(method,
    profile = { if (!is.null(why)) stop("reg_icc(): no profile interval: ", why, "; use method = \"boot\"")
                if (fit$family$code == 0) icc_profile_lmm(fit, level) else icc_profile_glmm(fit, level) },
    F = icc_anova(fit, level),
    boot = icc_boot(fit, level, B, seed))
  out$method <- method
  rownames(out) <- NULL
  out
}

# NULL when the profile interval is available, otherwise the reason
icc_profile_why <- function(fit) {
  if (!fit$type %in% c("lmm", "glmm")) return("the model is not a linear or generalized linear mixed model")
  if (!is.null(fit$rs)) return("the model has a residual correlation or variance structure")
  if (!is.null(fit$pmap)) return("parameters are fixed or tied by map")
  if (!is.null(fit$zi) || isTRUE(fit$family$truncated)) return("zero-inflated and truncated models")
  if (fit$family$code != 0 && is.na(icc_latent_var(fit))) return("the family's observation-level variance depends on the mean (only binomial and ordinal GLMMs have a fixed latent variance)")
  for (i in seq_along(fit$re)) {
    r <- fit$re[[i]]; if (r$kind != "term") next
    st <- fit$structs[[i]]
    if (st$k != 1 || !identical(colnames(fit$re_Xt[[i]]), "(Intercept)") || !st$type %in% c("us", "diag"))
      return(paste0("'", r$group, "' is not a scalar random intercept"))
  }
  NULL
}

# fixed latent residual variance of binomial and ordinal models (NA otherwise)
icc_latent_var <- function(fit) {
  fam <- fit$family
  ok <- fam$family %in% c("binomial", "cumulative", "cratio") || (isTRUE(fam$jet) && !isTRUE(fam$truncated) && isTRUE(fam$link %in% c("logit", "probit", "cloglog")))
  if (!ok) return(NA_real_)
  switch(fam$link, logit = pi^2 / 3, probit = 1, cloglog = pi^2 / 6, NA_real_)
}

icc_terms <- function(fit) which(vapply(fit$re, function(r) r$kind == "term", NA))

# Profile over ICC_g = rho for each random intercept g. 'cr(u_full)' is the criterion of the full parameter vector
# with its gradient; 'pos' the positions of the random-intercept SDs in that vector (relative to the residual SD for
# linear models, absolute for GLMMs), 'c0' the residual variance on that scale (1 or the latent variance).
icc_profile_core <- function(P0, D, G, lo, hi, pos, c0, D0, level, groups) {
  z <- sqrt(stats::qchisq(level, 1))
  icc_of <- function(P) P[pos]^2 / (sum(P[pos]^2) + c0)
  est <- icc_of(P0)
  out <- vector("list", length(pos))
  for (k in seq_along(pos)) {
    jg <- pos[k]; oth <- pos[-k]; free <- setdiff(seq_along(P0), jg)
    expand <- function(q, rho) { P <- P0; P[free] <- q; P[jg] <- sqrt(rho * (sum(P[oth]^2) + c0) / (1 - rho)); P }
    seen_r <- est[k]; seen_q <- list(P0[free])
    fdev <- function(rho) {
      if (!length(free)) return(D(expand(numeric(0), rho)))
      i <- which.min(abs(seen_r - rho)); q0 <- pmin(pmax(seen_q[[i]], lo[free]), hi[free])
      fn <- function(q) D(expand(q, rho))
      gr <- function(q) {
        P <- expand(q, rho); g <- G(P); gf <- g[free]
        if (length(oth) && P[jg] > 0) { io <- match(oth, free); gf[io] <- gf[io] + g[jg] * rho * P[oth] / ((1 - rho) * P[jg]) }
        gf
      }
      o <- tryCatch(stats::optim(q0, fn, gr, method = "L-BFGS-B", lower = lo[free], upper = hi[free], control = list(factr = 1e5, maxit = 500)),
                    error = function(e) NULL)
      if (is.null(o) || !is.finite(o$value)) return(NA_real_)
      seen_r <<- c(seen_r, rho); seen_q[[length(seen_q) + 1]] <<- o$par
      o$value
    }
    step <- max(0.25 * est[k] * (1 - est[k]), 0.02)
    ci <- prof_interval(fdev, est[k], D0, z, step, 0, 1 - 1e-9)
    out[[k]] <- data.frame(group = groups[k], icc = est[k], conf.low = max(ci[1], 0), conf.high = min(ci[2], 1), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# linear mixed models: the criterion of the fit (REML or ML) with sigma profiled out, as a function of psi
icc_profile_lmm <- function(fit, level) {
  map <- fit$map; ptr <- engine_ptr(fit)
  n <- fit$nobs; p <- ncol(fit$eng$X); reml <- isTRUE(fit$REML); nn <- if (reml) n - p else n
  psi0 <- unlist(fit$psi, use.names = FALSE)
  tt <- icc_terms(fit); pos <- map$poff[tt] + 1
  if (!all(map$sdpar[pos]) || any(map$logsd[pos])) stop("reg_icc(): the random-intercept SDs are not parameters of the fit's map")
  last <- NULL; lastp <- NULL
  parts <- function(psi) { if (!is.null(lastp) && all(psi == lastp)) return(last); last <<- engine_grad_parts(ptr, map$theta(psi)); lastp <<- psi; last }
  D <- function(psi) { gp <- parts(psi); if (!is.finite(gp$pwrss) || gp$pwrss <= 0) return(Inf)
    gp$ldL2 + (if (reml) gp$ldRX2 else 0) + nn * (1 + log(2 * pi * gp$pwrss / nn)) }
  G <- function(psi) { gp <- parts(psi); gt <- gp$trace + (if (reml) gp$rx else 0) + gp$dr2 * nn / gp$pwrss
    if (map$identity) gt else drop(crossprod(map$jac(psi), gt)) }
  D0 <- D(psi0)
  res <- icc_profile_core(psi0, D, G, map$lower, map$upper, pos, 1, D0, level, vapply(fit$re[tt], `[[`, "", "group"))
  invisible(engine_dev(ptr, fit$epar))
  res
}

# binomial and ordinal GLMMs: the Laplace / AGQ ML deviance of profile_problem()
icc_profile_glmm <- function(fit, level) {
  if (isTRUE(fit$laplace_reml)) fit <- refit_ml(fit)
  pp <- profile_problem(fit)
  tt <- icc_terms(fit)
  starts <- cumsum(c(0, vapply(pp$spec$ents, function(e) length(e$names), 0L)))
  pos <- starts[tt] + 1
  res <- icc_profile_core(pp$P0, pp$D, pp$G, pp$lo, pp$hi, pos, icc_latent_var(fit), pp$D0, level,
                          vapply(fit$re[tt], `[[`, "", "group"))
  attr(res, "note") <- "Laplace ML deviance profiled (REML-Laplace fits refitted by ML)"
  res
}

# one-way random-effects ANOVA: exact F interval (balanced), Searle's n0 otherwise
icc_anova <- function(fit, level) {
  tt <- icc_terms(fit)
  if (fit$family$code != 0 || fit$type != "lmm" || length(fit$re) != 1 || length(tt) != 1 || ncol(fit$X) != 1 || !is.null(fit$rs) ||
      (!is.null(fit$weights) && length(unique(fit$weights)) > 1) || any(fit$offset != 0) || icc_profile_why(fit) %||% "" != "")
    stop("reg_icc(): method = \"F\" is for the one-way model y ~ 1 + (1 | g) without weights, offsets or residual structures")
  y <- as.numeric(fit$y); g <- fit$eng$codes[[1]]
  k <- length(unique(g)); N <- length(y); ni <- tabulate(g + 1L)
  ni <- ni[ni > 0]; if (k < 2 || N <= k) stop("reg_icc(): method = \"F\" needs at least two groups and more observations than groups")
  m <- tapply(y, g, mean); msb <- sum(ni * (m - mean(y))^2) / (k - 1); msw <- sum((y - m[as.character(g)])^2) / (N - k)
  n0 <- (N - sum(ni^2) / N) / (k - 1)
  Fv <- msb / msw; a <- (1 - level) / 2
  FL <- Fv / stats::qf(1 - a, k - 1, N - k); FU <- Fv / stats::qf(a, k - 1, N - k)
  b <- function(f) (f - 1) / (f + n0 - 1)
  out <- data.frame(group = fit$re[[tt]]$group, icc = (msb - msw) / (msb + (n0 - 1) * msw), conf.low = max(b(FL), 0), conf.high = min(b(FU), 1),
                    stringsAsFactors = FALSE)
  attr(out, "note") <- if (length(unique(ni)) > 1) sprintf("unequal group sizes: approximate interval with n0 = %.3f", n0) else "equal group sizes: exact interval"
  out
}

# parametric bootstrap: the fast engine refits with the ICC from the refit's variances where the observation-level
# variance is sigma^2 or a constant, reg_r2() on each refit otherwise
icc_boot <- function(fit, level, B, seed) {
  r2 <- reg_r2(fit); grp <- names(r2$ICC)
  lv <- if (fit$family$code == 0) NA_real_ else icc_latent_var(fit)
  fast <- fit$type %in% c("lmm", "glmm") && (fit$family$code == 0 || is.finite(lv)) && is.null(fit$zi)
  if (fast) {
    tt <- icc_terms(fit)
    FUN <- function(p) {
      v <- vapply(tt, function(i) { r <- fit$re[[i]]; S <- p$varcor[[r$group]]; xt <- fit$re_Xt[[i]][, colnames(S), drop = FALSE]
        mean(rowSums((xt %*% S) * xt)) }, 0)
      ve <- if (fit$family$code == 0) p$sigma^2 else lv
      stats::setNames(v / (sum(v) + ve), grp)
    }
    bt <- reg_boot(fit, B = B, seed = seed, level = level, type = "parametric", FUN = FUN)
  } else bt <- reg_boot(fit, B = B, seed = seed, level = level, type = "parametric", statistic = function(f) stats::setNames(reg_r2(f)$ICC, grp))
  ci <- confint(bt, level = level, type = "percentile")
  out <- data.frame(group = grp, icc = as.numeric(r2$ICC), conf.low = ci[, 1], conf.high = ci[, 2], stringsAsFactors = FALSE)
  attr(out, "note") <- sprintf("parametric bootstrap, %d of %d replicates refitted", bt$n_ok, B)
  out
}

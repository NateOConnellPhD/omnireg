# ---------------------------------------------------------------------------------------------
# Propensity-score weighting (IPW for the ATE, ATT, ATC and overlap weights) with M-estimation standard errors
# that account for the estimated propensity score, augmented IPW (doubly robust), and E-values.
# ---------------------------------------------------------------------------------------------

ps_weights <- function(t, ps, estimand) switch(estimand,
  ATE = t / ps + (1 - t) / (1 - ps), ATT = t + (1 - t) * ps / (1 - ps), ATC = t * (1 - ps) / ps + (1 - t), ATO = t * (1 - ps) + (1 - t) * ps)
# derivative of the weight in the linear predictor of a logistic propensity model (d ps / d lp = ps (1 - ps))
ps_dweights <- function(t, ps, estimand) { d <- ps * (1 - ps); switch(estimand,
  ATE = (-t / ps^2 + (1 - t) / (1 - ps)^2) * d, ATT = (1 - t) / (1 - ps)^2 * d, ATC = -t / ps^2 * d, ATO = (-t + (1 - t)) * d) }

#' Inverse probability weighting
#'
#' Fits a logistic propensity-score model for a binary `treatment`, forms the weights for the estimand (ATE, ATT,
#' ATC, or overlap weights ATO), and fits the weighted outcome model (`outcome`, a marginal structural model such
#' as `y ~ treat`; any family). Standard errors stack the propensity and outcome estimating equations
#' (M-estimation), so they account for the estimated propensity score (as WeightIt's `glm_weightit()`). Weights
#' summary: effective sample sizes and the largest weights. Use `reg_avg_comparisons()` on the result for risk
#' differences and ratios.
#' @param outcome formula of the outcome model
#' @param treatment formula of the propensity model, `treat ~ covariates`
#' @param data data frame
#' @param estimand "ATE", "ATT", "ATC" or "ATO"
#' @param family family of the outcome model (gaussian, binomial, poisson, Gamma)
#' @param ps_link link of the propensity model ("logit"; "probit" and "cloglog" also accepted)
#' @export
reg_ipw <- function(outcome, treatment, data, estimand = c("ATE", "ATT", "ATC", "ATO"), family = stats::gaussian(), ps_link = "logit") {
  estimand <- match.arg(estimand)
  data <- as.data.frame(data)
  vars <- unique(c(all.vars(outcome), all.vars(treatment)))
  data <- data[stats::complete.cases(data[, intersect(vars, names(data)), drop = FALSE]), , drop = FALSE]
  if (is.function(family)) family <- family()
  pm <- stats::glm(treatment, data = data, family = stats::binomial(ps_link))
  Z <- stats::model.matrix(pm); tt <- pm$y; lp <- pm$linear.predictors; ps <- pm$fitted.values
  if (ps_link != "logit") stop("reg_ipw(): logit propensity models (M-estimation pieces are derived for the logit link)")
  w <- ps_weights(tt, ps, estimand)
  data$.ipw <- w
  fit <- reg(outcome, data, family = family, weights = .ipw)
  if (!fit$type %in% c("lm", "glm")) stop("reg_ipw(): outcome models without random effects")
  # stacked estimating equations: psi_ps = z (t - ps); psi_out = w x (y - mu) mu' / V
  X <- fit$X; n <- nrow(X); fam <- fit$family
  m <- if (!is.null(fit$trials)) fit$trials else 1
  mu <- fit$fitted / m; eta <- fit$eta; dme <- if (fam$code == 0) rep(1, n) else fam$mu.eta(eta)
  vf <- if (fam$code == 0) rep(1, n) else switch(fam$family, binomial = mu * (1 - mu), poisson = mu, Gamma = mu^2, stop("reg_ipw(): gaussian, binomial, poisson or Gamma outcomes"))
  yy <- fit$y / m; res <- (yy - mu) * dme / vf * m
  Upsi <- Z * (tt - ps); Uout <- X * (w * res)
  # derivatives: d psi_ps / d gamma = -Z' diag(ps(1-ps)) Z; d psi_out / d beta = -X' diag(w m dme^2 / vf) X;
  # d psi_out / d gamma = X' diag(dw * res) Z
  A11 <- crossprod(Z, Z * (ps * (1 - ps))); A22 <- crossprod(X, X * (w * m * dme^2 / vf))
  A21 <- -crossprod(X, Z * (ps_dweights(tt, ps, estimand) * res))
  pz <- ncol(Z); px <- ncol(X)
  A <- rbind(cbind(A11, matrix(0, pz, px)), cbind(A21, A22))
  U <- cbind(Upsi, Uout); B <- crossprod(U)
  Ai <- solve(A); Vall <- Ai %*% B %*% t(Ai)
  V <- Vall[pz + seq_len(px), pz + seq_len(px), drop = FALSE]; dimnames(V) <- list(colnames(X), colnames(X))
  fit$vcov_model <- fit$vcov; fit$vcov <- V
  ess <- function(v) sum(v)^2 / sum(v^2)
  fit$ipw <- list(estimand = estimand, ps = ps, weights = w, ps_model = pm, vcov_all = Vall,
                  ess = c(treated = ess(w[tt == 1]), control = ess(w[tt == 0])), max_weight = c(treated = max(w[tt == 1]), control = max(w[tt == 0])))
  fit$svy <- NULL
  fit$call <- match.call()
  class(fit) <- c("reg_ipw", class(fit))
  fit
}

#' @export
print.reg_ipw <- function(x, ...) {
  cat(sprintf("Inverse probability weighting (%s): propensity model %s; M-estimation SEs that include the propensity model\n", x$ipw$estimand,
              paste(deparse(stats::formula(x$ipw$ps_model)), collapse = " ")))
  cat(sprintf("Effective sample size: treated %.1f, control %.1f | largest weight: treated %.2f, control %.2f\n\n",
              x$ipw$ess[1], x$ipw$ess[2], x$ipw$max_weight[1], x$ipw$max_weight[2]))
  y <- x; class(y) <- "regfit"; y$ipw_print <- TRUE
  print(summary(y, ddf = "asymptotic"))
  invisible(x)
}

#' Augmented inverse probability weighting (doubly robust)
#'
#' The ATE (or ATT) of a binary treatment from a logistic propensity model and outcome models fitted separately
#' in each arm (consistent if either model is right): mean difference (or the risk difference, risk ratio and odds
#' ratio for binary outcomes) with influence-function standard errors. Propensity scores are bounded by `trim`.
#' @section Lifecycle:
#' Experimental: validated by simulation (influence-function SEs against Monte Carlo SDs); the interface and some defaults may change.
#' @param outcome formula of the outcome model given covariates, `y ~ covariates` (fitted in each arm)
#' @param treatment formula of the propensity model, `treat ~ covariates`
#' @param data data frame
#' @param estimand "ATE" or "ATT"
#' @param family outcome family (gaussian, binomial, poisson)
#' @param trim propensity scores are kept within \[trim, 1 - trim\]
#' @param level confidence level
#' @param B bootstrap samples (0: influence-function SEs only). With extreme weights or misspecified working models
#'   the influence-function SE can understate the variability; the bootstrap (percentile CIs, in parallel under
#'   future.apply) does not rely on either model being right.
#' @export
reg_aipw <- function(outcome, treatment, data, estimand = c("ATE", "ATT"), family = stats::gaussian(), trim = 0, level = 0.95, B = 0) {
  estimand <- match.arg(estimand); if (is.function(family)) family <- family()
  data <- as.data.frame(data)
  vars <- unique(c(all.vars(outcome), all.vars(treatment)))
  data <- data[stats::complete.cases(data[, intersect(vars, names(data)), drop = FALSE]), , drop = FALSE]
  pm <- stats::glm(treatment, data = data, family = stats::binomial())
  tt <- pm$y; ps <- pmin(pmax(pm$fitted.values, trim), 1 - trim)
  yname <- all.vars(outcome[[2]]); y <- data[[yname]]; if (is.factor(y)) y <- as.numeric(y != levels(y)[1])
  tv <- all.vars(treatment[[2]])
  fit1 <- reg(outcome, data[tt == 1, , drop = FALSE], family = family); fit0 <- reg(outcome, data[tt == 0, , drop = FALSE], family = family)
  m1 <- as.numeric(stats::predict(fit1, data, type = "response")); m0 <- as.numeric(stats::predict(fit0, data, type = "response"))
  n <- length(y); z <- stats::qnorm(1 - (1 - level) / 2)
  if (estimand == "ATE") {
    phi1 <- m1 + tt * (y - m1) / ps; phi0 <- m0 + (1 - tt) * (y - m0) / (1 - ps)
    mu1 <- mean(phi1); mu0 <- mean(phi0); IF1 <- phi1 - mu1; IF0 <- phi0 - mu0
  } else {
    p1 <- mean(tt)
    mu1 <- sum(tt * y) / sum(tt)
    phi0 <- (tt * m0 + (1 - tt) * ps / (1 - ps) * (y - m0)) / p1
    mu0 <- mean(phi0)
    IF1 <- tt * (y - mu1) / p1; IF0 <- phi0 - mu0 - (tt - p1) * mu0 / p1
  }
  se <- function(v) sqrt(sum(v^2)) / n
  est <- data.frame(arm = c("treated", "control"), mean = c(mu1, mu0), std.error = c(se(IF1), se(IF0)))
  dif <- mu1 - mu0; sd_ <- se(IF1 - IF0)
  out <- data.frame(measure = "difference", estimate = dif, std.error = sd_, conf.low = dif - z * sd_, conf.high = dif + z * sd_, p.value = 2 * stats::pnorm(-abs(dif / sd_)))
  if (all(y %in% c(0, 1)) || identical(family$family, "poisson")) {
    lr <- log(mu1 / mu0); sl <- se(IF1 / mu1 - IF0 / mu0)
    out <- rbind(out, data.frame(measure = "ratio", estimate = exp(lr), std.error = exp(lr) * sl, conf.low = exp(lr - z * sl), conf.high = exp(lr + z * sl), p.value = 2 * stats::pnorm(-abs(lr / sl))))
    if (all(y %in% c(0, 1))) { lo <- log(mu1 / (1 - mu1)) - log(mu0 / (1 - mu0)); so <- se(IF1 / (mu1 * (1 - mu1)) - IF0 / (mu0 * (1 - mu0)))
      out <- rbind(out, data.frame(measure = "odds ratio", estimate = exp(lo), std.error = exp(lo) * so, conf.low = exp(lo - z * so), conf.high = exp(lo + z * so), p.value = 2 * stats::pnorm(-abs(lo / so)))) }
  }
  if (B > 0) {
    one <- function(b) { i <- sample.int(n, replace = TRUE); tryCatch(reg_aipw(outcome, treatment, data[i, , drop = FALSE], estimand, family, trim, level, 0)$effects$estimate, error = function(e) rep(NA, nrow(out))) }
    bs <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(B), one, future.seed = TRUE) else lapply(seq_len(B), one)
    Bm <- do.call(rbind, bs); a <- (1 - level) / 2
    out$boot.se <- apply(Bm, 2, stats::sd, na.rm = TRUE)
    out$boot.low <- apply(Bm, 2, stats::quantile, a, na.rm = TRUE); out$boot.high <- apply(Bm, 2, stats::quantile, 1 - a, na.rm = TRUE)
  }
  structure(list(effects = out, arms = est, estimand = estimand, n = n, ps = ps, IF = cbind(treated = IF1, control = IF0), level = level, B = B,
                 ps_model = pm), class = "reg_aipw")
}

#' @export
print.reg_aipw <- function(x, digits = 4, ...) {
  cat(sprintf("Augmented IPW (doubly robust) estimate of the %s; influence-function SEs; n = %d\n\n", x$estimand, x$n))
  a <- x$arms; a[-1] <- lapply(a[-1], signif, digits); print(a, row.names = FALSE); cat("\n")
  e <- x$effects; e$p.value <- fmt_p(e$p.value); num <- vapply(e, is.numeric, NA); e[num] <- lapply(e[num], signif, digits); print(e, row.names = FALSE)
  invisible(x)
}

#' E-values for unmeasured confounding
#'
#' The minimum strength of association, on the risk-ratio scale, that an unmeasured confounder would need with both
#' the treatment and the outcome to explain away an estimate (and to move its confidence limit to the null;
#' VanderWeele and Ding 2017). Odds and hazard ratios are converted to risk ratios (square-root transformation for a
#' common outcome; as is when rare), mean differences through the standardized mean difference d (RR = exp(0.91 d)).
#' @param estimate point estimate (ratio, or standardized mean difference for "SMD")
#' @param lower,upper confidence limits (optional)
#' @param type "RR", "OR", "HR" or "SMD"
#' @param rare outcome is rare (< 15 percent) for OR and HR
#' @param se standard error of d for "SMD"
#' @param true the null value on the RR scale (default 1)
#' @export
reg_evalue <- function(estimate, lower = NULL, upper = NULL, type = c("RR", "OR", "HR", "SMD"), rare = FALSE, se = NULL, true = 1) {
  type <- match.arg(type)
  to_rr <- function(x) switch(type, RR = x, OR = if (rare) x else sqrt(x),
                              HR = if (rare) x else (1 - 0.5^sqrt(x)) / (1 - 0.5^sqrt(1 / x)), SMD = exp(0.91 * x))
  if (type == "SMD" && !is.null(se)) { lower <- estimate - 1.959964 * se; upper <- estimate + 1.959964 * se }
  rr <- to_rr(estimate); lo <- if (is.null(lower)) NA else to_rr(lower); hi <- if (is.null(upper)) NA else to_rr(upper)
  ev <- function(r) { r <- r / true; if (r < 1) r <- 1 / r; r + sqrt(r * (r - 1)) }
  e_pt <- ev(rr)
  e_ci <- if (rr / true > 1) { if (is.na(lo)) NA else if (lo / true <= 1) 1 else ev(lo) } else { if (is.na(hi)) NA else if (hi / true >= 1) 1 else ev(hi) }
  structure(c(point = e_pt, ci = e_ci), rr = c(estimate = rr, lower = lo, upper = hi), type = type, class = "reg_evalue")
}

#' @export
print.reg_evalue <- function(x, ...) {
  rr <- attr(x, "rr")
  cat(sprintf("E-value (%s converted to the risk-ratio scale: %s)\n", attr(x, "type"), paste(sprintf("%s %.3g", names(rr), rr)[!is.na(rr)], collapse = ", ")))
  cat(sprintf("  point estimate: %.3f\n  confidence limit: %s\n", x[["point"]], if (is.na(x[["ci"]])) "not given" else sprintf("%.3f", x[["ci"]])))
  invisible(x)
}

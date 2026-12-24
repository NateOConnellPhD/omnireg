# ---------------------------------------------------------------------------------------------
# Linear quantile regression (Koenker and Bassett 1978): Frisch-Newton interior point in C++
# (src/rq.cpp) purified to the exact vertex; standard errors as quantreg's summary.rq ("iid", "nid",
# "ker") or by the (cluster) bootstrap.
# ---------------------------------------------------------------------------------------------

#' Quantile regression family
#'
#' `reg(y ~ x, data, family = quantile_family(0.5))` fits the conditional tau-quantile by minimizing the check
#' loss, as quantreg's rq(). `summary(fit, vcov = )` chooses the standard errors: "nid" (default; Hendricks-
#' Koenker sandwich with a local sparsity estimate), "iid", "ker" (Powell kernel), "boot" (xy-pairs bootstrap)
#' or, with a cluster, the cluster bootstrap. `reg_quantiles()` fits several quantiles and plots the
#' coefficients across them.
#'
#' With one random-effects term, `reg(y ~ x + (1 | g), data, family = quantile_family(tau))` fits a linear quantile
#' mixed model (Geraci and Bottai 2014; lqmm): asymmetric Laplace errors at quantile tau and Gaussian random effects,
#' so the coefficients are conditional tau-quantile effects given the random effects. One random effect per group
#' (a random intercept, or a single random slope) has an exact marginal likelihood (no quadrature). With several
#' random effects per group the random intercept is still integrated exactly given the others, which leaves a smooth
#' integrand for an `nK`-point Gauss-Hermite rule in the remaining dimensions, centred and scaled at each group's
#' posterior (lqmm applies a fixed rule to the non-smooth integrand in every dimension). `summary(fit, vcov = )`: "sandwich"
#' (default; cluster-robust sandwich of the working likelihood), "model" or "boot" (cluster bootstrap).
#' @param tau the quantile, in (0, 1)
#' @param nK Gauss-Hermite nodes per random-effect dimension (quantile mixed models with several random effects)
#' @export
quantile_family <- function(tau = 0.5, nK = 9L) {
  if (length(tau) != 1 || tau <= 0 || tau >= 1) stop("tau must be one number in (0, 1); use reg_quantiles() for several")
  structure(list(family = "quantile", link = "identity", tau = tau, nK = as.integer(nK)), class = "family")
}

# bandwidth for the sparsity (difference-quotient) estimate at quantile tau (Koenker 2005, section 3.4.2): Hall and
# Sheather (1988), h = n^(-1/3) z^(2/3) [1.5 phi(q)^2 / (2 q^2 + 1)]^(1/3) with z the (1 - alpha/2) normal quantile, or
# Bofinger (1975), h = n^(-1/5) [4.5 phi(q)^4 / (2 q^2 + 1)^2]^(1/5); q = Phi^{-1}(tau)
rq_bandwidth <- function(tau, n, hs = TRUE, alpha = 0.05) {
  q <- stats::qnorm(tau); dens <- stats::dnorm(q); shape <- 2 * q^2 + 1
  if (hs) { z <- stats::qnorm(1 - alpha / 2); n^(-1 / 3) * z^(2 / 3) * (1.5 * dens^2 / shape)^(1 / 3) }
  else n^(-1 / 5) * (4.5 * dens^4 / shape^2)^(1 / 5)
}

rq_coef <- function(X, y, tau, w) drop(rq_fit_fn(X, y, tau, w)$coefficients)

rq_vcov <- function(X, y, b, tau, w, se = "nid", hs = TRUE, R = 500, cluster = NULL, seed = NULL) {
  n <- nrow(X); p <- ncol(X); eps <- .Machine$double.eps^(1/2)
  Xw <- X * w; yw <- y * w                                    # quantreg's weighted fit: rows scaled by the weights
  resid <- drop(yw - Xw %*% b)
  if (se == "iid") {
    xxinv <- chol2inv(qr.R(qr(Xw)))
    pz <- sum(abs(resid) < eps)
    h <- max(p + 1, ceiling(n * rq_bandwidth(tau, n, hs)))
    ir <- (pz + 1):(h + pz + 1)
    ord <- sort(resid[order(abs(resid))][ir]); xt <- ir / (n - p)
    sp <- rq_coef(cbind(1, xt), ord, 0.5, rep(1, length(xt)))[2]
    return(sp^2 * xxinv * tau * (1 - tau))
  }
  if (se %in% c("nid", "ker")) {
    h <- rq_bandwidth(tau, n, hs); while (tau - h < 0 || tau + h > 1) h <- h / 2
    if (se == "nid") {
      bhi <- rq_coef(X, y, tau + h, w); blo <- rq_coef(X, y, tau - h, w)
      dyhat <- drop(Xw %*% (bhi - blo))
      if (any(dyhat <= 0)) warning(sum(dyhat <= 0), " non-positive local densities in the nid standard errors")
      f <- pmax(0, (2 * h) / (dyhat - eps))
    } else {
      hk <- (stats::qnorm(tau + h) - stats::qnorm(tau - h)) * min(stats::sd(resid), (stats::quantile(resid, 0.75) - stats::quantile(resid, 0.25)) / 1.34)
      f <- stats::dnorm(resid / hk) / hk
    }
    fxxinv <- chol2inv(qr.R(qr(sqrt(f) * Xw)))
    return(tau * (1 - tau) * fxxinv %*% crossprod(Xw) %*% fxxinv)
  }
  if (se == "boot") {
    if (!is.null(seed)) set.seed(seed)
    ids <- if (is.null(cluster)) seq_len(n) else split(seq_len(n), cluster)
    B <- t(vapply(seq_len(R), function(r) {
      idx <- if (is.null(cluster)) sample.int(n, n, TRUE) else unlist(ids[sample.int(length(ids), length(ids), TRUE)], use.names = FALSE)
      rq_coef(X[idx, , drop = FALSE], y[idx], tau, w[idx]) }, numeric(p)))
    return(stats::cov(B))
  }
  stop("quantile regression: vcov is 'nid', 'iid', 'ker' or 'boot'")
}

fit_rq <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  t0 <- as.numeric(Sys.time())
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) return(fit_lqmm(mf, family$tau, cl, formula, nK = family$nK, t0 = t0))
  X <- mf$X; y <- as.numeric(mf$yr) - mf$offset; n <- mf$n; tau <- family$tau
  w <- if (is.null(mf$weights)) rep(1, n) else mf$weights
  fr <- rq_fit_fn(X, y, tau, w)
  b <- stats::setNames(drop(fr$coefficients), colnames(X))
  V <- rq_vcov(X, y, b, tau, w, "nid"); dimnames(V) <- list(colnames(X), colnames(X))
  fam <- list(family = "quantile", link = "identity", code = -5L, tau = tau, linkfun = identity, linkinv = identity, mu.eta = function(x) rep(1, length(x)),
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  eta <- drop(X %*% b) + mf$offset
  out <- list(call = cl, formula = formula, family = fam, type = "rq", beta = b, vcov = V, sigma = 1,
              rq = list(tau = tau, objective = fr$objective, iterations = fr$iterations, vertex = fr$vertex, w = w, y = y, V = list(nid = V)),
              varcor = list(), ranef = list(), smooth_coef = list(), smooth_var = list(), thresholds = NULL, extra = numeric(0),
              REML = FALSE, deviance = NA_real_, logLik = NA_real_, npar = ncol(X), nobs = n, ngrps = integer(0),
              y = as.numeric(mf$yr), trials = NULL, weights = mf$weights, offset = mf$offset, X = X, eta = eta, eta_fixed = eta, fitted = eta,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, penalty = "none", nAGQ = 1L,
              convergence = 0L, message = "Frisch-Newton", time = c(total = as.numeric(Sys.time()) - t0), cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

rq_V <- function(fit, vtype, cluster = NULL) {
  vt <- if (is.null(vtype) || vtype == "model") "nid" else vtype
  key <- paste0(vt, if (!is.null(cluster)) "_cl")
  if (!is.null(fit$cache[[key]])) return(fit$cache[[key]])
  cl <- if (is.null(cluster)) NULL else resolve_cluster(fit, cluster)
  V <- rq_vcov(fit$X, fit$rq$y, fit$beta, fit$rq$tau, fit$rq$w, vt, cluster = cl, seed = 1)
  dimnames(V) <- list(names(fit$beta), names(fit$beta)); fit$cache[[key]] <- V
  V
}

#' Quantile regression at several quantiles
#'
#' Fits `reg(formula, data, family = quantile_family(tau))` for each tau and returns the fits with a table of the
#' coefficients and their confidence intervals; `plot()` of the result draws each coefficient against tau
#' (as quantreg's plot of summary.rqs) with the least-squares estimate for reference.
#' @param formula,data as in reg()
#' @param taus the quantiles
#' @param vcov standard errors: "nid", "iid", "ker" or "boot"
#' @param level confidence level
#' @param ... further arguments to reg()
#' @export
reg_quantiles <- function(formula, data, taus = c(0.1, 0.25, 0.5, 0.75, 0.9), vcov = "nid", level = 0.95, ...) {
  fits <- lapply(taus, function(t) reg(formula, data, family = quantile_family(t), ...))
  z <- stats::qnorm(1 - (1 - level) / 2)
  tab <- do.call(rbind, lapply(seq_along(taus), function(i) { f <- fits[[i]]; V <- rq_V(f, vcov); se <- sqrt(diag(V))
    data.frame(tau = taus[i], term = names(f$beta), estimate = unname(f$beta), std.error = unname(se), conf.low = unname(f$beta - z * se), conf.high = unname(f$beta + z * se)) }))
  ols <- stats::lm(formula, data)
  structure(list(fits = stats::setNames(fits, paste0("tau=", taus)), table = tab, ols = stats::coef(ols), ols_ci = stats::confint(ols, level = level), level = level),
            class = "reg_quantiles")
}

#' @export
print.reg_quantiles <- function(x, digits = 4, ...) {
  cat("Quantile regression coefficients across quantiles [omnireg]\n")
  tb <- x$table; tb[, 3:6] <- signif(tb[, 3:6], digits); print(tb, row.names = FALSE); invisible(x)
}

#' @export
plot.reg_quantiles <- function(x, ...) {
  tb <- x$table
  ol <- data.frame(term = names(x$ols), est = unname(x$ols), lo = x$ols_ci[, 1], hi = x$ols_ci[, 2])
  ggplot2::ggplot(tb, ggplot2::aes(x = .data$tau, y = .data$estimate)) +
    ggplot2::geom_rect(data = ol, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$lo, ymax = .data$hi), inherit.aes = FALSE, fill = "grey85", alpha = 0.6) +
    ggplot2::geom_hline(data = ol, ggplot2::aes(yintercept = .data$est), linetype = "dashed", colour = "grey35") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), fill = "#4C72B0", alpha = 0.25) +
    ggplot2::geom_line(colour = "#4C72B0") + ggplot2::geom_point(colour = "#4C72B0", size = 1.6) +
    ggplot2::facet_wrap(~ term, scales = "free_y") +
    ggplot2::labs(x = expression(tau), y = "Coefficient", caption = "Dashed line and grey band: least squares estimate and CI") +
    ggplot2::theme_bw()
}

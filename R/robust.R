# ---------------------------------------------------------------------------------------------
# Robust linear regression: M-estimation by IRLS with the MAD scale (Huber 1981) and MM-estimation (Yohai 1987; fast-S
# start of Salibian-Barrera and Yohai 2006). Validated against MASS::rlm and robustbase::lmrob.
# ---------------------------------------------------------------------------------------------

#' Robust linear regression
#'
#' `reg(y ~ x, data, family = robust())` fits an MM-estimator (default; Yohai 1987): a fast-S
#' estimate of the coefficients and scale (bisquare chi, 50% breakdown) followed by a bisquare M-step at that scale
#' with 95% efficiency at the normal, and the asymptotic covariance of Croux, Dhaene and Hoorelbeke (2003), which
#' allows for the estimated scale and asymmetric errors. `method = "M"` gives Huber, bisquare or Hampel M-estimation by IRLS with the MAD scale,
#' with Huber's (1981) covariance correction. Robustness weights are in `fit$robust$weights`.
#' @param method "MM" or "M"
#' @param psi for method "M": "huber", "bisquare" or "hampel"
#' @param tuning tuning constants (defaults 1.345 Huber, 4.685 bisquare, c(2, 4, 8) Hampel; MM: c(chi = 1.54764, psi = 4.685061))
#' @param nresample fast-S subsamples
#' @param seed optional seed for the subsampling
#' @param family binomial() or poisson() for robust generalized linear models: Huber quasi-likelihood on Pearson
#'   residuals with the Fisher-consistency correction (Cantoni and Ronchetti 2001), tuning constant 1.345,
#'   sandwich covariance
#' @export
robust <- function(method = c("MM", "M"), psi = c("huber", "bisquare", "hampel"), tuning = NULL, nresample = 500, seed = NULL, family = NULL) {
  if (is.function(family)) family <- family()
  structure(list(family = "robust", link = "identity", method = match.arg(method), psi = match.arg(psi), tuning = tuning, nresample = nresample,
                 seed = seed, glm_family = family), class = "family")
}

fit_robust <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  if (!is.null(family$glm_family)) return(fit_robust_glm(formula, data, family, weights, offset, contrasts, control, cl, env))
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("robust(): random effects are not available")
  X <- mf$X; y <- as.numeric(mf$yr) - (if (is.null(mf$offset)) 0 else mf$offset); n <- nrow(X); p <- ncol(X)
  w0 <- if (is.null(mf$weights)) rep(1, n) else mf$weights
  if (family$method == "MM") {
    if (!is.null(mf$weights)) stop("robust(method = 'MM'): weights are not supported")
    tun <- if (is.null(family$tuning)) c(chi = 1.54764, psi = 4.685061) else family$tuning
    if (!is.null(family$seed)) set.seed(family$seed)
    # M-scale equation mean chi(r / s) = b with b = 0.5 (n - p) / n (the small-sample convention robustbase also uses)
    S <- rob_fast_s(X, y, tun[[1]], 0.5 * (n - p) / n, as.integer(family$nresample), 1L, 2L, 200L, 1e-7, 200L, 2000L)
    M <- rob_mstep_bs(X, y, S$coefficients, S$scale, tun[[2]], 1e-7, 500L)
    beta <- drop(M$coefficients); s <- S$scale
    r <- drop(y - X %*% beta); r0 <- drop(y - X %*% S$coefficients)
    V <- rob_mm_vcov(X, r, r0, s, tun[[2]], tun[[1]])
    z <- r / s / tun[[2]]
    rw <- ifelse(abs(z) < 1, (1 - z^2)^2, 0)
    info <- list(method = "MM", init = list(coefficients = drop(S$coefficients), scale = S$scale), iterations = M$iterations, converged = M$converged,
                 tuning = tun, weights = rw)
  } else {
    tun <- if (!is.null(family$tuning)) family$tuning else switch(family$psi, huber = 1.345, bisquare = 4.685, hampel = c(2, 4, 8))
    M <- rob_m_irls(X, y, w0, match(family$psi, c("huber", "bisquare", "hampel")), as.numeric(tun), 1e-10, 500L)
    beta <- drop(M$coefficients); s <- M$scale; r <- drop(y - X %*% beta); u <- r / s
    psiw <- switch(family$psi, huber = pmin(1, tun / abs(u)), bisquare = ifelse(abs(u / tun) < 1, (1 - (u / tun)^2)^2, 0),
                   hampel = { au <- abs(u); ifelse(au <= tun[1], 1, ifelse(au <= tun[2], tun[1] / au, ifelse(au <= tun[3], tun[1] * (tun[3] - au) / ((tun[3] - tun[2]) * au), 0))) })
    dpsi <- switch(family$psi, huber = as.numeric(abs(u) <= tun), bisquare = ifelse(abs(u / tun) < 1, (1 - (u / tun)^2) * (1 - 5 * (u / tun)^2), 0),
                   hampel = { au <- abs(u); ifelse(au <= tun[1], 1, ifelse(au <= tun[2], 0, ifelse(au <= tun[3], -tun[1] / (tun[3] - tun[2]), 0))) })
    # Huber's (1981, sec. 7.6) small-sample correction: residual variance s^2 sum psi(u)^2 / (n - p) inflated by
    # K^2 / m^2, m the mean of psi'(u) and K = 1 + (p / n) var(psi') / m^2
    psiu <- u * psiw; m1 <- mean(dpsi); K <- 1 + p * stats::var(dpsi) / (n * m1^2)
    sdv <- s * sqrt(sum(psiu^2) / (n - p)) * K / m1
    Xw <- X * sqrt(w0); V <- sdv^2 * solve(crossprod(Xw))
    info <- list(method = "M", psi = family$psi, tuning = tun, iterations = M$iterations, converged = M$converged, weights = psiw)
  }
  dimnames(V) <- list(colnames(X), colnames(X)); beta <- stats::setNames(beta, colnames(X))
  fitted <- drop(X %*% beta) + (if (is.null(mf$offset)) 0 else mf$offset)
  fam <- list(family = "gaussian", link = "identity", code = -8L, linkfun = identity, linkinv = identity, mu.eta = function(e) rep(1, length(e)),
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L, robust = TRUE)
  out <- list(call = cl, formula = formula, family = fam, type = "rlm", beta = beta, vcov = V, sigma = s, robust = info,
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = NA_real_, deviance = NA_real_, npar = p + 1L,
              nobs = n, ngrps = integer(0), y = as.numeric(mf$yr), weights = mf$weights, offset = mf$offset, X = X, eta = fitted, eta_fixed = fitted,
              fitted = fitted, frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig,
                                             rows = mf$rows, assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = if (isTRUE(info$converged)) 0L else 1L, message = "", cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

# Robust quasi-likelihood for binomial and Poisson GLMs (Cantoni and Ronchetti 2001). With Pearson residuals
# r_i, Huber's psi_c and the weight v_i = mu_i' / sqrt(Var_i) (per trial for binomial proportions), the estimator
# solves sum_i [psi_c(r_i) - E psi_c(r_i)] v_i x_i = 0; subtracting the expectation makes it Fisher consistent. The
# slope of the equation is M = (1/n) sum_i E[psi_c(r_i) d log f / d mu_i] mu_i' v_i x_i x_i' and the variance of
# its terms Q = (1/n) sum_i E[psi_c(r_i)^2] v_i^2 x_i x_i' - alpha alpha', alpha = (1/n) sum_i E[psi_c(r_i)] v_i x_i;
# Fisher scoring from the ML fit, covariance M^-1 Q M^-1 / n, all in rglm_fit; the expectations are exact.
fit_robust_glm <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  gf <- family$glm_family; fname <- gf$family
  if (!fname %in% c("binomial", "poisson")) stop("robust(family = ): binomial or poisson")
  mf <- build_frame(formula, data, family_info(gf), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("robust(family = ): random effects are not available")
  X <- mf$X; n <- nrow(X); yr <- mf$yr; binom <- fname == "binomial"
  if (binom) {
    if (is.matrix(yr)) { ni <- yr[, 1] + yr[, 2]; y <- yr[, 1] / ni }
    else { y <- if (is.factor(yr)) as.numeric(yr != levels(yr)[1]) else as.numeric(yr); ni <- if (is.null(mf$weights)) rep(1, n) else mf$weights }
  } else { y <- as.numeric(yr); ni <- rep(1, n) }
  off <- if (is.null(mf$offset)) rep(0, n) else mf$offset
  cc <- if (is.null(family$tuning)) 1.345 else family$tuning[1]
  lk <- match(gf$link, c("logit", "probit", "cauchit", "cloglog", "log", "identity", "sqrt"))
  if (is.na(lk)) stop("robust(family = ): link ", gf$link, " is not available")
  f <- rglm_fit(X, as.numeric(y), as.numeric(ni), as.numeric(off), binom, lk - 1L, cc, 1e-12, 200L)
  theta <- f$coefficients; V <- f$vcov; it <- f$iterations; conv <- f$converged
  q <- list(eta = f$eta, mu = f$mu, r = f$resid)
  dimnames(V) <- list(colnames(X), colnames(X)); beta <- stats::setNames(drop(theta), colnames(X))
  fam <- family_info(gf); fam$robust <- TRUE
  out <- list(call = cl, formula = formula, family = fam, type = "rglm", beta = beta, vcov = V, sigma = 1,
              robust = list(method = "Mqle", psi = "huber", tuning = cc, iterations = it, converged = conv, weights = pmin(1, cc / abs(q$r))),
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = NA_real_, deviance = NA_real_, npar = ncol(X),
              nobs = n, ngrps = integer(0), y = y * (if (binom) ni else 1), trials = if (binom) ni else NULL,
              weights = NULL, offset = mf$offset, X = X, eta = q$eta, eta_fixed = q$eta, fitted = q$mu * (if (binom) ni else 1),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig,
                           rows = mf$rows, assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = if (conv) 0L else 1L, message = "", cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

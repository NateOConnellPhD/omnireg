# ---------------------------------------------------------------------------------------------
# Robust linear regression: M-estimation by IRLS with the MAD scale (Huber 1981) and MM-estimation (Yohai 1987; fast-S
# start of Salibian-Barrera and Yohai 2006). Validated against MASS::rlm and robustbase::lmrob.
# ---------------------------------------------------------------------------------------------

#' Robust linear regression and robust linear mixed models
#'
#' `reg(y ~ x, data, family = robust())` fits an MM-estimator (default; Yohai 1987): a fast-S
#' estimate of the coefficients and scale (bisquare chi, 50% breakdown) followed by a bisquare M-step at that scale
#' with 95% efficiency at the normal, and the asymptotic covariance of Croux, Dhaene and Hoorelbeke (2003), which
#' allows for the estimated scale and asymmetric errors. `method = "M"` gives Huber, bisquare or Hampel M-estimation by IRLS with the MAD scale,
#' with Huber's (1981) covariance correction. Robustness weights are in `fit$robust$weights`.
#'
#' With random effects in the formula, `family = robust()` fits a robust linear mixed model by the design-adaptive
#' scale estimating equations of Koller (2016; method "DAStau"): fixed and random effects from Huberized Henderson
#' equations (smoothed Huber psi on the residuals and on the spherical random effects), and the residual SD and each
#' variance component from design-adaptive scale equations with Proposal II weights. Random-effect terms need a
#' diagonal covariance: scalar terms, `diag()` terms and `homdiag()` terms on any grouping factors, crossed or nested.
#' The covariance of the fixed effects is the sandwich of the linearized estimating equations; tests are Wald z tests.
#' There is no likelihood, so no logLik, AIC or likelihood-ratio tests. Robustness weights of the observations and of
#' the random effects are in `fit$robust$weights` and `fit$robust$re_weights`.
#' @param method "MM" or "M" (no random effects); "DAStau" with random effects (the default there)
#' @param psi for method "M": "huber", "bisquare" or "hampel"
#' @param tuning tuning constants (defaults 1.345 Huber, 4.685 bisquare, c(2, 4, 8) Hampel; MM: c(chi = 1.54764, psi = 4.685061));
#'   with random effects the smoothed Huber constant k for the residuals and the random effects (default 1.345, 95%
#'   efficiency for the fixed effects), one value or c(residuals, random effects)
#' @param scale_tuning with random effects: k of the Proposal II weights in the equations for the residual SD and the
#'   variance components (default `tuning`, as robustlmm); one value, or the residual SD's followed by one per variance
#'   component (in the order of `fit$varcor`, a `diag()` term contributing one per column). k = 2.28 gives the scale
#'   estimates 95% efficiency (Koller 2016, Table 2)
#' @param maxit,tol with random effects: passes and relative tolerance of the outer (scale) iteration, accelerated by SQUAREM
#' @param nresample fast-S subsamples
#' @param seed optional seed for the subsampling
#' @param family binomial() or poisson() for robust generalized linear models: Huber quasi-likelihood on Pearson
#'   residuals with the Fisher-consistency correction (Cantoni and Ronchetti 2001), tuning constant 1.345,
#'   sandwich covariance
#' @export
robust <- function(method = c("MM", "M", "DAStau"), psi = c("huber", "bisquare", "hampel"), tuning = NULL, nresample = 500, seed = NULL, family = NULL,
                   scale_tuning = NULL, maxit = 500, tol = 1e-10) {
  if (is.function(family)) family <- family()
  structure(list(family = "robust", link = "identity", method = match.arg(method), psi = match.arg(psi), tuning = tuning, nresample = nresample,
                 seed = seed, glm_family = family, scale_tuning = scale_tuning, maxit = maxit, tol = tol,
                 given = c(method = !missing(method), psi = !missing(psi), nresample = !missing(nresample), seed = !missing(seed),
                           scale_tuning = !missing(scale_tuning), maxit = !missing(maxit), tol = !missing(tol))), class = "family")
}

fit_robust <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  if (!is.null(family$glm_family)) return(fit_robust_glm(formula, data, family, weights, offset, contrasts, control, cl, env))
  if (length(find_bars(formula[[length(formula)]]))) return(fit_rlmm(formula, data, family, weights, offset, contrasts, cl, env))
  if (family$method == "DAStau") stop("robust(method = 'DAStau') is the robust mixed model: the formula has no random effects")
  if (any(family$given[c("scale_tuning", "maxit", "tol")])) stop("robust(): scale_tuning, maxit and tol apply to models with random effects")
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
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

# ---------------------------------------------------------------------------------------------
# Robust linear mixed models: Koller's (2016) DAS-tau estimating equations (src/rlmm.cpp), started from the REML fit.
# ---------------------------------------------------------------------------------------------
rlmm_consts <- function(k) {             # smoothed Huber (s = 10): lambda = E psi', E psi^2, and kappa of the Proposal II weights
  s <- 10; c0 <- k - s^(-s / (s + 1)); d <- c0 - s^(1 / (s + 1))
  psi <- function(x) ifelse(abs(x) <= c0, x, sign(x) * (k - 1 / (abs(x) - d)^s))
  dpsi <- function(x) ifelse(abs(x) <= c0, 1, s / (abs(x) - d)^(s + 1))
  w2 <- function(x) ifelse(x == 0, 1, (psi(x) / x)^2)
  c1 <- min(c0, 12)
  E <- function(f) 2 * (stats::integrate(function(z) f(z) * stats::dnorm(z), 0, c1, rel.tol = 1e-13)$value +
                        stats::integrate(function(z) f(z) * stats::dnorm(z), c1, Inf, rel.tol = 1e-13)$value)
  list(lambda = E(dpsi), Epsi2 = E(function(z) psi(z)^2), kappa = E(function(z) w2(z) * z^2) / E(w2))
}

fit_rlmm <- function(formula, data, family, weights, offset, contrasts, cl, env) {
  if (!is.null(family$glm_family)) stop("robust(family = ): random effects are not available for robust GLMs")
  if (family$given[["method"]] && family$method != "DAStau") stop("robust(): with random effects the method is 'DAStau' (Koller 2016)")
  if (any(family$given[c("psi", "nresample", "seed")])) stop("robust() with random effects: psi, nresample and seed do not apply (smoothed Huber psi)")
  rw <- weights; ro <- offset
  fit0 <- reg(formula, data, weights = rw, offset = ro, contrasts = contrasts, REML = TRUE)
  if (!is.null(fit0$rs)) stop("robust mixed models: residual correlation or variance structures are not available")
  nt <- length(fit0$re); kt <- vapply(fit0$re_Xt, ncol, 0L); Lt <- vapply(fit0$re, function(r) length(r$levels), 0L)
  types <- vapply(fit0$structs, function(s) s$type, "")
  ok <- types %in% c("diag", "homdiag") | (types == "us" & kt == 1L) | kt == 1L
  if (!all(ok)) stop("robust mixed models: random-effect terms need a diagonal covariance (scalar, diag() or homdiag() terms); ",
                     paste(sprintf("'%s' is %s", names(fit0$varcor)[!ok], types[!ok]), collapse = ", "))
  # variance components: one per column, or one per homdiag() term
  ncomp <- ifelse(types == "homdiag" & kt > 1L, 1L, kt); coff <- c(0L, cumsum(ncomp)); nc <- sum(ncomp)
  comp_of <- lapply(seq_len(nt), function(t) coff[t] + if (ncomp[t] == 1L) rep(0L, kt[t]) else seq_len(kt[t]) - 1L)
  cnames <- unlist(lapply(seq_len(nt), function(t) { g <- names(fit0$varcor)[t]; cn <- colnames(fit0$re_Xt[[t]])
    if (ncomp[t] == 1L && kt[t] > 1L) g else paste(g, cn) }))
  ke <- if (is.null(family$tuning)) c(1.345, 1.345) else rep_len(family$tuning, 2)
  ks <- if (is.null(family$scale_tuning)) c(ke[1], rep(ke[2], nc)) else {
    st <- family$scale_tuning; if (length(st) == 1L) rep(st, nc + 1L) else if (length(st) == nc + 1L) st
    else stop(sprintf("robust(): scale_tuning has one value, or %d (the residual SD and %d variance components: %s)", nc + 1L, nc, paste(cnames, collapse = ", "))) }
  if (any(c(ke, ks) <= 0)) stop("robust(): tuning constants are positive")
  ce <- rlmm_consts(ke[1]); cb <- rlmm_consts(ke[2]); cs <- lapply(ks, rlmm_consts)
  nd <- as.integer(getOption("omnireg.rlmm_nodes", c(10L, 10L)))      # Gauss-Legendre nodes per piece (eps or b; remainder)
  # design scaled by the prior weights (U_e = diag(1 / sqrt(w))), response net of offsets
  n <- fit0$nobs; sw <- if (is.null(fit0$weights)) rep(1, n) else sqrt(as.numeric(fit0$weights))
  X <- fit0$X * sw; y <- (as.numeric(fit0$y) - (if (length(fit0$offset)) as.numeric(fit0$offset) else 0)) * sw
  qoff <- c(0L, cumsum(Lt * kt)); q <- qoff[nt + 1L]; K <- sum(kt)
  rj <- rc <- integer(0); rz <- numeric(0)
  RJ <- matrix(0L, n, K); RC <- matrix(0L, n, K); RZ <- matrix(0, n, K); col <- 0L
  for (t in seq_len(nt)) { cd <- as.integer(fit0$re_codes[[t]]); Xt <- as.matrix(fit0$re_Xt[[t]])
    for (a in seq_len(kt[t])) { col <- col + 1L; RJ[, col] <- qoff[t] + cd * kt[t] + a - 1L; RC[, col] <- comp_of[[t]][a]; RZ[, col] <- Xt[, a] * sw } }
  compj <- unlist(lapply(seq_len(nt), function(t) rep(comp_of[[t]], times = Lt[t])))
  # every term on the same groups: the C++ side uses the block structure (Schur complement on the fixed effects)
  cd1 <- as.integer(fit0$re_codes[[1]]); grp <- if (all(vapply(fit0$re_codes, function(cd) identical(as.integer(cd), cd1), NA))) cd1 else integer(0)
  if (!isTRUE(getOption("omnireg.rlmm_schur", TRUE))) grp <- integer(0)          # (testing: the general sparse path)
  # starting values: the REML fit; zero components restart at one (Koller 2016, appendix C)
  s0 <- fit0$sigma
  th0 <- unlist(lapply(seq_len(nt), function(t) { v <- diag(as.matrix(fit0$varcor[[t]])); if (ncomp[t] == 1L) sqrt(mean(v)) / s0 else sqrt(v) / s0 }))
  zero <- !(th0 > 1e-6); th0[zero] <- 1
  b0 <- unlist(lapply(seq_len(nt), function(t) { r <- as.matrix(fit0$ranef[[t]]); as.numeric(t(r)) }))
  b0 <- b0 / th0[compj + 1L]; b0[zero[compj + 1L]] <- 0
  r <- rlmm_das_cpp(X, y, as.integer(t(RJ)), as.integer(t(RC)), as.numeric(t(RZ)), K, q, as.integer(compj), th0, s0, as.numeric(fit0$beta), b0,
                    ke[1], ke[2], ks[1], ks[-1], ce$lambda, cb$lambda, ce$Epsi2, cb$Epsi2, cs[[1]]$kappa, vapply(cs[-1], `[[`, 0, "kappa"),
                    as.integer(family$maxit), family$tol, nd[1], nd[2], grp, omni_threads())
  if (!r$converged) warning("robust mixed model: the scale iteration did not converge in ", family$maxit, " iterations")
  th <- r$theta; sig <- r$sigma; bvec <- r$bstar * th[compj + 1L]
  # results in the shape of a mixed-model fit
  out <- fit0
  beta <- stats::setNames(drop(r$beta), names(fit0$beta)); V <- sig^2 * r$V; dimnames(V) <- dimnames(fit0$vcov)
  varcor <- lapply(seq_len(nt), function(t) { v <- (th[comp_of[[t]] + 1L] * sig)^2; m <- diag(v, kt[t]); dimnames(m) <- dimnames(as.matrix(fit0$varcor[[t]])); m })
  names(varcor) <- names(fit0$varcor)
  ranef <- lapply(seq_len(nt), function(t) { m <- matrix(bvec[qoff[t] + seq_len(Lt[t] * kt[t])], Lt[t], kt[t], byrow = TRUE); dimnames(m) <- dimnames(as.matrix(fit0$ranef[[t]])); m })
  names(ranef) <- names(fit0$ranef)
  rew <- lapply(seq_len(nt), function(t) { m <- matrix(r$wb[qoff[t] + seq_len(Lt[t] * kt[t])], Lt[t], kt[t], byrow = TRUE); dimnames(m) <- dimnames(ranef[[t]]); m })
  names(rew) <- names(ranef)
  eta_fixed <- drop(fit0$X %*% beta) + (if (length(fit0$offset)) as.numeric(fit0$offset) else 0)
  zb <- numeric(n); for (t in seq_len(nt)) { cd <- as.integer(fit0$re_codes[[t]]) + 1L; zb <- zb + rowSums(as.matrix(fit0$re_Xt[[t]]) * ranef[[t]][cd, , drop = FALSE]) }
  out$beta <- beta; out$vcov <- V; out$sigma <- sig; out$varcor <- varcor; out$ranef <- ranef
  out$eta_fixed <- eta_fixed; out$eta <- out$fitted <- eta_fixed + zb
  out$logLik <- NA_real_; out$deviance <- NA_real_; out$REML <- FALSE; out$type <- "rlmm"; out$call <- cl; out$formula <- formula
  out$family$robust <- TRUE
  out$robust <- list(method = "DAStau", tuning = c(residuals = ke[1], random = ke[2]), scale_tuning = stats::setNames(ks, c("sigma", cnames)),
                     weights = drop(r$we), re_weights = rew, theta = stats::setNames(th, cnames), tau = drop(r$tau_e), tau_b = drop(r$tau_b),
                     iterations = r$iterations, converged = r$converged, components = cnames)
  out$convergence <- if (r$converged) 0L else 1L
  out$cache <- new.env(parent = emptyenv())
  out
}

print_rlmm <- function(fit, x, digits) {
  rb <- fit$robust
  cat(sprintf("Robust linear mixed model (DAS-tau; Koller 2016) [omnireg]\nFormula: %s\n", paste(deparse(fit$formula, width.cutoff = 500L), collapse = " ")))
  cat(sprintf("n = %d; %s | %d iterations%s\n", fit$nobs, paste(sprintf("%s: %d groups", names(fit$ranef), vapply(fit$ranef, nrow, 0L)), collapse = ", "),
              rb$iterations, if (rb$converged) "" else " (not converged)"))
  cat("\nRandom effects:\n")
  vc <- do.call(rbind, lapply(names(fit$varcor), function(g) { v <- diag(as.matrix(fit$varcor[[g]])); data.frame(Group = g, Name = rownames(as.matrix(fit$varcor[[g]])), Variance = v, SD = sqrt(v)) }))
  vc <- rbind(vc, data.frame(Group = "Residual", Name = "", Variance = fit$sigma^2, SD = fit$sigma))
  vc$Variance <- signif(vc$Variance, digits); vc$SD <- signif(vc$SD, digits); print(vc, row.names = FALSE)
  w <- rb$weights; lo <- w < 0.999
  cat(sprintf("\nRobustness weights of the residuals: %d of %d below 0.999", sum(lo), length(w)))
  if (any(lo)) { cat("; those:\n"); print(signif(summary(w[lo]), 3)) } else cat("\n")
  wb <- unlist(lapply(names(rb$re_weights), function(g) { m <- rb$re_weights[[g]]; stats::setNames(as.numeric(m), paste0(g, ":", rep(rownames(m), ncol(m)), if (ncol(m) > 1) paste0(":", rep(colnames(m), each = nrow(m))))) }))
  lb <- wb < 0.999
  cat(sprintf("Robustness weights of the random effects: %d of %d below 0.999%s\n", sum(lb), length(wb), if (any(lb)) ":" else ""))
  if (any(lb)) print(signif(wb[lb], 3))
  cat(sprintf("Smoothed Huber k = %s (residuals, random effects); Proposal II scale k = %s\n", paste(rb$tuning, collapse = ", "),
              paste(sprintf("%s %s", names(rb$scale_tuning), rb$scale_tuning), collapse = ", ")))
  if (is.null(x)) { cat("\nFixed effects:\n"); print(round(fit$beta, digits)); return(invisible(fit)) }
  fx <- x$fixed
  cat(sprintf("\nFixed effects (Wald z tests; sandwich SE of the estimating equations; %g%% CI)\n", 100 * x$level))
  print(data.frame(Estimate = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), z = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value),
                   Lower = signif(fx$conf.low, digits), Upper = signif(fx$conf.high, digits), row.names = fx$term, check.names = FALSE))
  invisible(x)
}

# ---------------------------------------------------------------------------------------------
# Diagnostics: simulation-based (DHARMa-type) residuals and tests, influence (closed form and
# leave-one-cluster-out refits), collinearity (GVIF), binned residuals, prediction performance with
# bootstrap optimism, and Bayesian checks (pointwise log-likelihood, LOO / WAIC, Bayes R2, posterior
# predictive checks).
# ---------------------------------------------------------------------------------------------

#' Simulation-based (scaled quantile) residuals
#'
#' Simulates `nsim` responses from the fitted model (new random effects by default, as DHARMa) and returns
#' each observation's quantile in its simulated distribution: uniform on (0, 1) under a correctly specified
#' model, whatever the family. Discrete responses get the randomized probability integral transform.
#' `reg_simtests()` tests uniformity, dispersion, zero-inflation and outliers; `plot()` draws the uniform QQ
#' plot and the residuals against the predictions with quantile regression lines.
#' @param fit a fitted model
#' @param nsim number of simulations
#' @param seed random seed
#' @param re.form NA (new random effects, default) or NULL (the estimated ones)
#' @param integer treat the response as discrete; default from the simulations
#' @export
reg_simres <- function(fit, nsim = 250, seed = NULL, re.form = NA, integer = NULL) {
  if (!is.null(seed)) set.seed(seed)
  S <- sim_draws(fit, nsim = nsim, re.form = re.form)
  if (!is.matrix(S)) { S <- as.matrix(as.data.frame(S)); storage.mode(S) <- "double" }
  y <- as.numeric(fit$y)
  if (!is.null(fit$trials) && fit$family$family %in% c("binomial", "betabinomial") && max(y) <= 1 && max(S) > 1) y <- y * fit$trials
  fp <- tryCatch(as.numeric(stats::predict(fit, type = "response", re.form = NA)), error = function(e) as.numeric(fit$fitted))
  st <- sim_stats(S, y, fp)                       # one C++ pass: ranks, per-simulation spread and zeros, outliers
  if (is.null(integer)) integer <- st$integer
  res <- if (integer) stats::runif(length(y), st$lo, st$hi) else st$lo + (st$hi - st$lo) * stats::runif(length(y))
  structure(list(residuals = res, simulated = S, observed = y, fitted = fp, nsim = nsim, integer = integer, fit_class = fit$type,
                 stats = st[c("spread", "zeros", "outliers")]), class = "reg_simres")
}

#' @export
print.reg_simres <- function(x, ...) { cat(sprintf("Simulated quantile residuals: %d observations, %d simulations%s\n", length(x$residuals), x$nsim,
                                                    if (x$integer) " (randomized for a discrete response)" else "")); invisible(x) }

# DHARMa's generic simulation test: two-sided p from the rank of the observed statistic among the simulated ones
sim_ptest <- function(obs, sims, alternative = "two.sided") {
  nS <- length(sims)
  pl <- sum(sims <= obs) / nS; pg <- sum(sims >= obs) / nS
  switch(alternative, two.sided = min(min(pl, pg) * 2, 1), greater = pg, less = pl)
}

#' Tests on simulated quantile residuals
#'
#' Uniformity (Kolmogorov-Smirnov), dispersion (observed variance of y - prediction against the simulated
#' ones; ratio > 1 is overdispersion), zero-inflation (observed against simulated numbers of zeros) and
#' outliers (binomial test of observations beyond every simulation), as DHARMa's testUniformity,
#' testDispersion, testZeroInflation and testOutliers.
#' @param sr the result of reg_simres()
#' @export
reg_simtests <- function(sr) {
  r <- sr$residuals; n <- length(r)
  ks <- suppressWarnings(stats::ks.test(r, "punif"))
  spread <- function(v) stats::var(v - sr$fitted)
  od <- spread(sr$observed); oz <- sum(sr$observed == 0)
  if (!is.null(sr$stats)) { ed <- sr$stats$spread; ez <- sr$stats$zeros; outl <- sr$stats$outliers }
  else { ed <- apply(sr$simulated, 2, spread); ez <- colSums(sr$simulated == 0)
    outl <- sum(rowSums(sr$simulated < sr$observed) == sr$nsim | rowSums(sr$simulated > sr$observed) == sr$nsim) }
  bt <- stats::binom.test(outl, n, p = 2 / (sr$nsim + 1))
  data.frame(test = c("uniformity (KS)", "dispersion", "zero-inflation", "outliers"),
             statistic = c(unname(ks$statistic), od / mean(ed), if (mean(ez) > 0) oz / mean(ez) else NA, outl),
             p.value = c(ks$p.value, sim_ptest(od, ed), if (any(c(oz, ez) > 0)) sim_ptest(oz, ez) else NA, bt$p.value),
             note = c("D", "observed / simulated variance", "observed / simulated zeros", sprintf("%d of %d outside the simulations", outl, n)))
}

#' @export
plot.reg_simres <- function(x, ...) {
  r <- x$residuals; n <- length(r)
  qq <- data.frame(expected = (seq_len(n) - 0.5) / n, observed = sort(r))
  p1 <- ggplot2::ggplot(qq, ggplot2::aes(.data$expected, .data$observed)) + ggplot2::geom_abline(colour = "grey40", linetype = "dashed") +
    ggplot2::geom_point(size = 0.8, colour = "#4C72B0") + ggplot2::labs(x = "Expected (uniform)", y = "Observed", title = "QQ plot of simulated quantile residuals") + ggplot2::theme_bw()
  pr <- rank(x$fitted, ties.method = "average") / n
  d2 <- data.frame(pred = pr, res = r)
  qlines <- do.call(rbind, lapply(c(0.25, 0.5, 0.75), function(t) {
    b <- tryCatch(rq_coef(cbind(1, splines::ns(pr, df = 3)), r, t, rep(1, n)), error = function(e) NULL)
    if (is.null(b)) return(NULL); o <- order(pr)
    data.frame(pred = pr[o], fit = drop(cbind(1, splines::ns(pr, df = 3)) %*% b)[o], tau = factor(t)) }))
  p2 <- ggplot2::ggplot(d2, ggplot2::aes(.data$pred, .data$res)) + ggplot2::geom_hline(yintercept = c(0.25, 0.5, 0.75), colour = "grey70", linetype = "dashed") +
    ggplot2::geom_point(size = 0.8, alpha = 0.5) +
    (if (!is.null(qlines)) ggplot2::geom_line(data = qlines, ggplot2::aes(.data$pred, .data$fit, group = .data$tau), colour = "#C44E52", linewidth = 0.8)) +
    ggplot2::labs(x = "Model prediction (rank transformed)", y = "Simulated quantile residual", title = "Residuals against predictions (quantile regression lines)") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw()
  structure(list(qq = p1, vs_fitted = p2), class = "reg_plots")
}

# ---- influence ---------------------------------------------------------------------------------

#' Influence diagnostics
#'
#' For models without random effects: leverages (hat values), Cook's distances and DFBETAS from the
#' weighted design, as stats' influence measures for lm / glm. For GLMs, DFBETA is the one-step change
#' from deleting a case, from the working residuals, and DFBETAS scale it by the model's dispersion where
#' that is fixed (binomial, Poisson): the definitions stats uses from R 4.6 (earlier versions used
#' deviance residuals and a leave-one-out scale for every family). With random effects: the model is refitted
#' without each level of a grouping factor (`groups`, default the first) and Cook's distance and the
#' DFBETAS of the fixed effects are computed from the refits, as lme4's influence() / car.
#' @param fit a fitted model
#' @param groups for mixed models, the grouping factor whose levels are deleted one at a time
#' @return a list with hat, cooks and dfbetas (per observation or per level)
#' @export
reg_influence <- function(fit, groups = NULL) {
  if (fit$nore && fit$type %in% c("lm", "glm")) return(influence_closed(fit))
  if (!fit$type %in% c("lmm", "glmm")) stop("reg_influence(): linear or generalized linear (mixed) models")
  if (is.null(groups)) groups <- fit$re[[which(vapply(fit$re, function(r) r$kind == "term", NA))[1]]]$group
  d <- fit$frame$data_orig; rows <- fit$frame$rows
  g <- if (groups %in% names(d)) d[[groups]] else eval(str2lang(groups), d)
  lev <- unique(as.character(g[rows]))
  V <- fit$vcov; b <- fit$beta
  # warm starts at the full-data estimates; the refits run in parallel under future.apply when workers are set
  st <- list(beta = b)
  if (!is.null(fit$map) && length(fit$opt_par) >= fit$map$npsi) st$psi <- unname(fit$opt_par[seq_len(fit$map$npsi)])
  # refits from the kept model frame (rows of the deleted group taken out, its level dropped), without rebuilding
  # the frame from the data; models with smooths, residual structures or zero / dispersion parts are refitted by update()
  fr0 <- if (influence_frame_ok(fit)) frame_of(fit) else NULL
  one <- function(l) {
    keep <- as.character(g) != l | is.na(g)
    f2 <- if (!is.null(fr0)) tryCatch(refit_rows(fit, fr0, keep[rows], st), error = function(e) NULL)
    if (is.null(f2)) f2 <- tryCatch(stats::update(fit, data = d[keep, , drop = FALSE], start = st), error = function(e) NULL)
    if (is.null(f2)) return(list(beta = rep(NA_real_, length(b)), se = rep(NA_real_, length(b))))
    list(beta = f2$beta[names(b)], se = sqrt(diag(f2$vcov))[names(b)])
  }
  par <- requireNamespace("future.apply", quietly = TRUE) && requireNamespace("future", quietly = TRUE) && future::nbrOfWorkers() > 1
  refits <- if (par) future.apply::future_lapply(lev, one, future.seed = TRUE) else lapply(lev, one)
  B <- t(vapply(refits, `[[`, numeric(length(b)), "beta")); SE <- t(vapply(refits, `[[`, numeric(length(b)), "se"))
  dimnames(B) <- dimnames(SE) <- list(lev, names(b))
  D <- sweep(B, 2, b)        # beta(-i) - beta, as lme4's dfbeta
  ng <- nrow(D); pp <- length(b)
  cooks <- rowSums((D %*% solve(V)) * D) * (ng - pp) / (ng * pp)   # lme4 / car's scaling
  dfbetas <- D / SE
  structure(list(groups = groups, cooks = cooks, dfbetas = dfbetas, beta_deleted = B, se_deleted = SE), class = "reg_influence")
}

influence_closed <- function(fit) {
  X <- fit$X; fam <- fit$family; n <- nrow(X); p <- ncol(X)
  pw <- if (is.null(fit$weights)) rep(1, n) else fit$weights
  if (fit$type == "lm") { w <- pw; r <- fit$y - fit$fitted; phi <- fit$sigma^2; rp <- r * sqrt(w) }
  else {
    mu <- fit$fitted / (if (!is.null(fit$trials)) fit$trials else 1); eta <- fit$eta
    me <- fam$mu.eta(eta); m <- if (!is.null(fit$trials)) fit$trials else 1
    vf <- switch(fam$family, binomial = mu * (1 - mu) / m, poisson = mu, Gamma = mu^2, gaussian = rep(1, n), nbinom2 = mu + mu^2 / fit$dispersion[1],
                 stop("closed-form influence: lm, binomial, poisson, Gamma or NB2 models"))
    w <- pw * me^2 / vf
    yy <- fit$y / (if (!is.null(fit$trials) && max(fit$y) > 1) fit$trials else 1)
    rp <- sqrt(pw) * (yy - mu) / sqrt(vf)
    phi <- if (fam$family %in% c("binomial", "poisson")) 1 else if (fam$family == "Gamma") 1 / fit$dispersion[1] else sum(rp^2) / (n - p)
  }
  Xw <- X * sqrt(w); Q <- qr.Q(qr(Xw)); h <- rowSums(Q^2)
  cooks <- rp^2 * h / (phi * p * (1 - h)^2)
  XtWXi <- chol2inv(qr.R(qr(Xw)))
  # DFBETA, the one-step change from deleting case i (Pregibon 1981): (X'WX)^{-1} x_i w_i r_i / (1 - h_i),
  # r the working residual; for a GLM w_i r_i is the case's score, so this is the step of one Newton
  # iteration without it. DFBETAS scale it by the coefficient's standard error: with the leave-one-out
  # scale estimate (from the weighted working, i.e. Pearson, residuals) where the dispersion is estimated,
  # with the model's dispersion where it is fixed (binomial, Poisson). R's stats uses the same definitions
  # for GLMs from version 4.6 (earlier versions used deviance residuals).
  rw <- if (fit$type == "lm") fit$y - fit$fitted else (yy - mu) / me
  e <- rw * sqrt(w)
  omh <- ifelse(h >= 1 - 10 * .Machine$double.eps, Inf, 1 - h)
  db <- (X * (w * rw / omh)) %*% XtWXi
  fixed <- fit$type == "glm" && fam$family %in% c("binomial", "poisson")
  s_i <- if (fixed) rep(1, n) else sqrt((sum(e^2) - e^2 / omh) / (n - p - 1))
  dfbetas <- db / outer(s_i, sqrt(diag(XtWXi)))
  colnames(dfbetas) <- colnames(X)
  structure(list(hat = h, cooks = cooks, dfbetas = dfbetas), class = "reg_influence")
}

#' @export
print.reg_influence <- function(x, n = 5, ...) {
  if (!is.null(x$groups)) cat(sprintf("Influence of the levels of %s (leave-one-level-out refits)\n", x$groups))
  else cat("Influence diagnostics (hat values, Cook's distance, DFBETAS)\n")
  o <- order(x$cooks, decreasing = TRUE)[seq_len(min(n, length(x$cooks)))]
  cat("Largest Cook's distances:\n"); print(round(x$cooks[o], 4))
  invisible(x)
}

#' Generalized variance inflation factors
#'
#' GVIF and GVIF^(1/(2 df)) for each term of the fixed-effects model, from the correlation matrix of the
#' coefficient estimates (Fox and Monette 1992; as car::vif, for mixed models too).
#' @param fit a fitted model
#' @export
reg_vif <- function(fit) {
  V <- fit$vcov; asg <- fit$frame$assign; cn <- names(fit$beta)
  keep <- cn != "(Intercept)"; V <- V[keep, keep, drop = FALSE]; asg <- asg[if (length(asg) == length(cn)) keep else seq_len(sum(keep))]
  tl <- attr(fit$frame$terms, "term.labels")
  if (length(unique(asg)) < 2) stop("reg_vif(): the model needs at least two terms")
  R <- stats::cov2cor(V); dR <- det(R)
  out <- do.call(rbind, lapply(sort(unique(asg)), function(a) { j <- which(asg == a)
    gv <- det(R[j, j, drop = FALSE]) * det(R[-j, -j, drop = FALSE]) / dR
    data.frame(term = tl[a], GVIF = gv, df = length(j), GVIF_adj = gv^(1 / (2 * length(j)))) }))
  rownames(out) <- NULL; out
}

#' Binned residuals
#'
#' Average residual (response scale) within bins of the fitted values, with +/- 2 SE bounds (Gelman and
#' Hill 2007), for binary and binomial models; `plot()` draws them.
#' @param fit a fitted model
#' @param nbins number of bins (default sqrt(n) for n >= 100, else 10)
#' @export
reg_binned <- function(fit, nbins = NULL) {
  p <- as.numeric(fit$fitted / (if (!is.null(fit$trials)) fit$trials else 1))
  y <- as.numeric(fit$y / (if (!is.null(fit$trials) && max(fit$y) > 1) fit$trials else 1))
  n <- length(y); if (is.null(nbins)) nbins <- if (n >= 100) floor(sqrt(n)) else 10
  b <- cut(rank(p, ties.method = "first"), nbins, labels = FALSE)
  out <- do.call(rbind, lapply(sort(unique(b)), function(k) { i <- b == k; r <- y[i] - p[i]
    data.frame(bin = k, fitted = mean(p[i]), residual = mean(r), se = stats::sd(r) / sqrt(sum(i)), n = sum(i)) }))
  out$lower <- -2 * out$se; out$upper <- 2 * out$se; out$outside <- out$residual < out$lower | out$residual > out$upper
  structure(out, class = c("reg_binned", "data.frame"))
}

#' @export
plot.reg_binned <- function(x, ...) {
  x <- as.data.frame(x)
  ggplot2::ggplot(x, ggplot2::aes(.data$fitted, .data$residual)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$upper), colour = "grey50", linetype = "dashed") + ggplot2::geom_line(ggplot2::aes(y = .data$lower), colour = "grey50", linetype = "dashed") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") + ggplot2::geom_point(ggplot2::aes(colour = .data$outside)) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#4C72B0", `TRUE` = "#C44E52"), guide = "none") +
    ggplot2::labs(x = "Average fitted probability", y = "Average residual", title = "Binned residuals (+/- 2 SE)") + ggplot2::theme_bw()
}

# ---- prediction performance ---------------------------------------------------------------------

perf_indices <- function(y, p, binary) {
  if (binary) {
    lp <- stats::qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12))
    n1 <- sum(y == 1); n0 <- sum(y == 0); rk <- rank(p)
    C <- (sum(rk[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    cal <- stats::glm.fit(cbind(1, lp), y, family = stats::binomial())$coefficients
    citl <- stats::glm.fit(matrix(1, length(y), 1), y, family = stats::binomial(), offset = lp)$coefficients
    c(C = C, Dxy = 2 * C - 1, Brier = mean((y - p)^2), cal_intercept = cal[[1]], cal_slope = cal[[2]], cal_in_the_large = citl[[1]])
  } else {
    cs <- stats::coef(stats::lm(y ~ p))
    c(R2 = 1 - sum((y - p)^2) / sum((y - mean(y))^2), RMSE = sqrt(mean((y - p)^2)), MAE = mean(abs(y - p)), cal_intercept = cs[[1]], cal_slope = cs[[2]])
  }
}

#' Prediction performance with bootstrap optimism correction
#'
#' Binary outcomes: C statistic (AUC), Somers' Dxy, Brier score, calibration intercept and slope (logistic
#' recalibration on the linear predictor) and calibration-in-the-large; continuous outcomes: R2, RMSE, MAE,
#' calibration intercept and slope. With `B > 0`, Harrell's bootstrap optimism: the model is refitted on
#' each bootstrap sample and the indices on the bootstrap sample minus those on the original data estimate
#' the optimism, subtracted from the apparent indices (as rms::validate). Population-level predictions
#' (random effects set to zero) unless `re.form = NULL`.
#' @param fit a fitted model
#' @param B number of bootstrap refits (0: apparent indices only)
#' @param newdata optional external data (indices on it instead)
#' @param re.form NA (population level) or NULL (with the random effects)
#' @param seed random seed
#' @export
reg_performance <- function(fit, B = 0, newdata = NULL, re.form = NA, seed = NULL) {
  pred <- function(f, nd) as.numeric(stats::predict(f, nd, type = "response", re.form = if (f$nore) NULL else re.form))
  getY <- function(f, nd) { if (is.null(nd)) { y <- as.numeric(f$y); if (!is.null(f$trials) && max(y) > 1) y <- y / f$trials; return(y) }
    yv <- eval(f$formula[[2]], nd, f$frame$env); if (is.factor(yv)) as.numeric(yv != levels(yv)[1]) else as.numeric(yv) }
  y0 <- getY(fit, newdata); p0 <- if (is.null(newdata)) { p <- as.numeric(fit$fitted); if (!is.null(fit$trials)) p / fit$trials else p } else pred(fit, newdata)
  if (!is.null(re.form) && is.null(newdata) && !fit$nore) p0 <- pred(fit, fit$frame$data_orig[fit$frame$rows, , drop = FALSE])
  binary <- all(y0 %in% c(0, 1))
  app <- perf_indices(y0, p0, binary)
  if (B <= 0 || !is.null(newdata)) return(structure(list(apparent = app, binary = binary), class = "reg_performance"))
  if (!is.null(seed)) set.seed(seed)
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]; n <- nrow(d)
  opt <- t(vapply(seq_len(B), function(b) {
    i <- sample.int(n, n, TRUE); db <- d[i, , drop = FALSE]
    fb <- tryCatch(suppressWarnings(stats::update(fit, data = db)), error = function(e) NULL)
    if (is.null(fb)) return(rep(NA_real_, length(app)))
    perf_indices(getY(fb, db), pred(fb, db), binary) - perf_indices(y0, pred(fb, d), binary) }, numeric(length(app))))
  colnames(opt) <- names(app)
  o <- colMeans(opt, na.rm = TRUE)
  structure(list(apparent = app, optimism = o, corrected = app - o, B = sum(stats::complete.cases(opt)), binary = binary), class = "reg_performance")
}

#' @export
print.reg_performance <- function(x, digits = 4, ...) {
  cat("Prediction performance [omnireg]\n")
  tab <- rbind(apparent = x$apparent, optimism = x$optimism, corrected = x$corrected)
  print(round(tab, digits))
  if (!is.null(x$B)) cat(sprintf("Bootstrap optimism from %d refits\n", x$B))
  invisible(x)
}

# ---- Bayesian checks ----------------------------------------------------------------------------

# draws x observations linear predictor (with the random-effect draws)
bayes_eta_draws <- function(fit) {
  if (is.null(fit$bayes$b_draws) && length(fit$varcor)) stop("the fit did not keep random-effect draws (options(omnireg.save_ranef_draws = FALSE) or too many random effects)")
  Bd <- reg_draws(fit, names(fit$beta))
  E <- Bd %*% t(fit$X) + matrix(if (is.null(fit$offset)) 0 else fit$offset, nrow(Bd), nrow(fit$X), byrow = TRUE)
  if (!is.null(fit$bayes$b_draws)) {
    off <- 0
    for (i in seq_along(fit$re)) { r <- fit$re[[i]]; Xt <- as.matrix(fit$re_Xt[[i]]); k <- ncol(Xt); L <- length(r$levels); cd <- fit$re_codes[[i]]
      for (c in seq_len(k)) { idx <- off + (cd) * k + c; E <- E + fit$bayes$b_draws[, idx, drop = FALSE] * rep(Xt[, c], each = nrow(E)) }
      off <- off + k * L }
  }
  E
}

#' Pointwise log-likelihood of a Bayesian fit
#'
#' Draws x observations matrix of log p(y_i | parameters), conditional on the random effects (each draw's
#' own), for loo / WAIC. Gaussian, binomial, Poisson, negative binomial (NB2), Gamma and beta models.
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a Bayesian fit (method = "bayes")
#' @export
reg_loglik_draws <- function(fit) {
  if (!identical(fit$type, "bayes")) stop("for Bayesian fits")
  E <- bayes_eta_draws(fit); fam <- fit$family; y <- as.numeric(fit$y); n <- length(y)
  dr <- reg_draws(fit)
  if (!is.null(fit$zi) || isTRUE(fit$aux$user_disp)) stop("pointwise log-likelihood: models without zero-inflation or dispersion models")
  mu <- fam$linkinv(E)
  Y <- matrix(y, nrow(E), n, byrow = TRUE)
  switch(fam$family,
    gaussian = stats::dnorm(Y, E, dr[, "sigma"], log = TRUE),
    binomial = { m <- if (is.null(fit$trials)) 1 else matrix(fit$trials, nrow(E), n, byrow = TRUE); yc <- if (max(y) <= 1 && !is.null(fit$trials)) Y * m else Y
      stats::dbinom(round(yc), m, mu, log = TRUE) },
    poisson = stats::dpois(Y, mu, log = TRUE),
    nbinom2 = stats::dnbinom(Y, size = dr[, intersect(colnames(dr), c("k", "size"))[1]], mu = mu, log = TRUE),
    Gamma = { sh <- dr[, "shape"]; stats::dgamma(Y, shape = sh, rate = sh / mu, log = TRUE) },
    beta = { ph <- dr[, "phi"]; stats::dbeta(Y, mu * ph, (1 - mu) * ph, log = TRUE) },
    stop("pointwise log-likelihood is not available for the ", fam$family, " family"))
}

#' Leave-one-out cross-validation and WAIC for Bayesian fits
#'
#' Pareto-smoothed importance-sampling LOO (PSIS-LOO; Vehtari, Gelman and Gabry 2017; Vehtari et al. 2024) from the
#' pointwise log-likelihood conditional on the random effects, computed in C++ (one thread per block of
#' observations): elpd_loo, p_loo and looic with their standard errors, and per observation the elpd, its Monte Carlo
#' SE, the Pareto k diagnostic, the effective sample size and the relative efficiency of the draws.
#' `reg_waic()` gives the widely applicable information criterion.
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a Bayesian fit
#' @export
reg_loo <- function(fit) {
  ll <- reg_loglik_draws(fit); S <- nrow(ll); n <- ncol(ll)
  r <- psis_loo_cpp(ll, as.integer(fit$bayes$chains))
  pl <- r$lpd - r$elpd_loo
  est <- rbind(elpd_loo = c(sum(r$elpd_loo), sqrt(n * stats::var(r$elpd_loo))), p_loo = c(sum(pl), sqrt(n * stats::var(pl))),
               looic = c(-2 * sum(r$elpd_loo), 2 * sqrt(n * stats::var(r$elpd_loo))))
  colnames(est) <- c("Estimate", "SE")
  pw <- cbind(elpd_loo = r$elpd_loo, mcse_elpd_loo = r$mcse_elpd_loo, p_loo = pl, looic = -2 * r$elpd_loo, influence_pareto_k = r$pareto_k)
  structure(list(estimates = est, pointwise = pw, diagnostics = list(pareto_k = r$pareto_k, n_eff = r$n_eff, r_eff = r$r_eff),
                 dims = c(S, n), k_threshold = min(1 - 1 / log10(S), 0.7)), class = "reg_loo")
}
#' @export
print.reg_loo <- function(x, digits = 1, ...) {
  cat(sprintf("Computed from %d by %d log-likelihood matrix (PSIS-LOO)\n\n", x$dims[1], x$dims[2]))
  print(round(x$estimates, digits))
  k <- x$diagnostics$pareto_k; th <- x$k_threshold
  cat(sprintf("\nPareto k: %d of %d above %.2f (max %.2f)\n", sum(k > th), length(k), th, max(k)))
  invisible(x)
}
#' @rdname reg_loo
#' @export
reg_waic <- function(fit) {
  ll <- reg_loglik_draws(fit)
  lpd <- log(colMeans(exp(ll - matrix(apply(ll, 2, max), nrow(ll), ncol(ll), byrow = TRUE)))) + apply(ll, 2, max)
  pw <- apply(ll, 2, stats::var)
  elpd <- lpd - pw
  c(elpd_waic = sum(elpd), p_waic = sum(pw), waic = -2 * sum(elpd), se_waic = 2 * sqrt(length(elpd) * stats::var(elpd)))
}

#' Bayesian R2
#'
#' Gelman, Goodrich, Gabry and Vehtari (2019): per draw, the variance of the predicted means over the sum
#' of that variance and the expected residual variance; summarized by its posterior mean and interval.
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a Bayesian fit
#' @param re_form include the random effects (TRUE, conditional R2) or not (marginal)
#' @export
reg_bayes_r2 <- function(fit, re_form = TRUE) {
  E <- if (re_form) bayes_eta_draws(fit) else reg_draws(fit, names(fit$beta)) %*% t(fit$X)
  fam <- fit$family; dr <- reg_draws(fit); mu <- fam$linkinv(E)
  m <- if (is.null(fit$trials)) 1 else matrix(fit$trials, nrow(E), ncol(E), byrow = TRUE)
  vres <- switch(fam$family, gaussian = dr[, "sigma"]^2, binomial = rowMeans(m * mu * (1 - mu)), poisson = rowMeans(mu),
                 nbinom2 = rowMeans(mu + mu^2 / dr[, intersect(colnames(dr), c("k", "size"))[1]]), Gamma = rowMeans(mu^2 / dr[, "shape"]),
                 beta = rowMeans(mu * (1 - mu) / (1 + dr[, "phi"])), stop("Bayes R2: gaussian, binomial, Poisson, NB2, Gamma or beta models"))
  vf <- apply(if (fam$family == "binomial" && !is.null(fit$trials)) m * mu else mu, 1, stats::var)
  r2 <- vf / (vf + vres)
  c(estimate = mean(r2), sd = stats::sd(r2), conf.low = unname(stats::quantile(r2, 0.025)), conf.high = unname(stats::quantile(r2, 0.975)))
}

#' Posterior predictive check
#'
#' Overlays the density (continuous) or the frequencies (discrete) of the observed response on those of
#' responses simulated from `ndraws` posterior draws (random effects at each draw's values).
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a Bayesian fit
#' @param ndraws number of replicated data sets
#' @param seed random seed
#' @export
reg_ppcheck <- function(fit, ndraws = 50, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  E <- bayes_eta_draws(fit); dr <- reg_draws(fit); fam <- fit$family
  idx <- sample.int(nrow(E), min(ndraws, nrow(E))); n <- ncol(E)
  m <- if (is.null(fit$trials)) rep(1, n) else fit$trials
  yrep <- lapply(idx, function(s) { mu <- fam$linkinv(E[s, ])
    switch(fam$family, gaussian = stats::rnorm(n, E[s, ], dr[s, "sigma"]), binomial = stats::rbinom(n, m, mu), poisson = stats::rpois(n, mu),
           nbinom2 = stats::rnbinom(n, size = dr[s, intersect(colnames(dr), c("k", "size"))[1]], mu = mu),
           Gamma = stats::rgamma(n, shape = dr[s, "shape"], rate = dr[s, "shape"] / mu), beta = stats::rbeta(n, mu * dr[s, "phi"], (1 - mu) * dr[s, "phi"]),
           stop("posterior predictive check: gaussian, binomial, Poisson, NB2, Gamma or beta models")) })
  y <- as.numeric(fit$y); if (fam$family == "binomial" && !is.null(fit$trials) && max(y) <= 1) y <- y * fit$trials
  discrete <- fam$family %in% c("binomial", "poisson", "nbinom2")
  if (discrete) {
    vals <- sort(unique(c(y, unlist(yrep)))); vals <- vals[vals <= stats::quantile(c(y, unlist(yrep)), 0.99)]
    rep_tab <- do.call(rbind, lapply(seq_along(yrep), function(j) data.frame(value = vals, freq = vapply(vals, function(v) mean(yrep[[j]] == v), 0), draw = j)))
    obs <- data.frame(value = vals, freq = vapply(vals, function(v) mean(y == v), 0))
    ggplot2::ggplot(rep_tab, ggplot2::aes(.data$value, .data$freq)) + ggplot2::geom_point(ggplot2::aes(group = .data$draw), colour = "#9DB9D9", alpha = 0.4, size = 0.8) +
      ggplot2::geom_point(data = obs, colour = "#1F3A5F", size = 2) + ggplot2::labs(x = "y", y = "Proportion", title = "Posterior predictive check (dark: observed)") + ggplot2::theme_bw()
  } else {
    rep_d <- do.call(rbind, lapply(seq_along(yrep), function(j) data.frame(y = yrep[[j]], draw = j)))
    ggplot2::ggplot() + ggplot2::geom_density(data = rep_d, ggplot2::aes(.data$y, group = .data$draw), colour = "#9DB9D9", alpha = 0.3) +
      ggplot2::geom_density(data = data.frame(y = y), ggplot2::aes(.data$y), colour = "#1F3A5F", linewidth = 1) +
      ggplot2::labs(x = "y", y = "Density", title = "Posterior predictive check (dark: observed)") + ggplot2::theme_bw()
  }
}

#' One-page model check
#'
#' Gathers the diagnostics that fit the model into one page of panels: residuals against fitted values,
#' normal QQ and scale-location plots (linear models), simulated quantile residuals (QQ and against the
#' predictions) for every likelihood model, Cook's distances (per observation, or per cluster with
#' `influence = TRUE` for mixed models), collinearity (GVIF) and, for Bayesian fits, the posterior
#' predictive check. The tests on the simulated residuals are returned as the "tests" attribute.
#' @param fit a fitted model
#' @param nsim simulations for the quantile residuals
#' @param influence compute leave-one-cluster-out influence for mixed models (refits)
#' @param seed random seed
#' @export
reg_check <- function(fit, nsim = 250, influence = FALSE, seed = 1) {
  pl <- list(); tests <- NULL
  if (identical(fit$type, "bayes")) { pl$ppc <- reg_ppcheck(fit, seed = seed) ; return(structure(pl, class = "reg_plots")) }
  if (fit$type %in% c("lm", "lmm", "gls")) { dg <- tryCatch(plot(fit, "diagnostics"), error = function(e) NULL); if (!is.null(dg)) pl <- c(pl, unclass(dg)[1:min(2, length(dg))]) }
  sr <- tryCatch(reg_simres(fit, nsim = nsim, seed = seed), error = function(e) NULL)
  if (!is.null(sr)) { sp <- plot(sr); pl$sim_qq <- sp$qq; pl$sim_fitted <- sp$vs_fitted; tests <- reg_simtests(sr) }
  inf <- if (fit$nore && fit$type %in% c("lm", "glm")) tryCatch(reg_influence(fit), error = function(e) NULL)
         else if (influence) tryCatch(reg_influence(fit), error = function(e) NULL) else NULL
  if (!is.null(inf)) {
    cd <- data.frame(unit = if (is.null(names(inf$cooks))) seq_along(inf$cooks) else factor(names(inf$cooks), levels = names(inf$cooks)), cooks = unname(inf$cooks))
    thr <- if (is.null(inf$groups)) 4 / length(inf$cooks) else 4 / length(inf$cooks)
    pl$cooks <- ggplot2::ggplot(cd, ggplot2::aes(.data$unit, .data$cooks)) + ggplot2::geom_segment(ggplot2::aes(xend = .data$unit, yend = 0), colour = "#4C72B0", linewidth = 1.1) + ggplot2::geom_point(colour = "#4C72B0", size = 1.6) +
      ggplot2::geom_hline(yintercept = thr, linetype = "dashed", colour = "#C44E52") +
      ggplot2::labs(x = if (is.null(inf$groups)) "Observation" else inf$groups, y = "Cook's distance", title = "Influence") + ggplot2::theme_bw() +
      (if (!is.null(inf$groups)) ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, size = 7)))
  }
  vf <- tryCatch(reg_vif(fit), error = function(e) NULL)
  if (!is.null(vf)) pl$vif <- ggplot2::ggplot(vf, ggplot2::aes(stats::reorder(.data$term, .data$GVIF_adj^2), .data$GVIF_adj^2)) + ggplot2::geom_col(fill = "#4C72B0") +
    ggplot2::geom_hline(yintercept = c(5, 10), linetype = "dashed", colour = c("#DD8452", "#C44E52")) + ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "GVIF^(1/df) squared (comparable to VIF)", title = "Collinearity") + ggplot2::theme_bw()
  structure(pl, class = "reg_plots", tests = tests)
}

# refits on a subset of the rows of a fit's model frame (cluster deletion)
influence_frame_ok <- function(fit) {
  a <- fit$refit_args
  refit_fast_ok(fit) && fit$type %in% c("lmm", "glmm") && is.null(fit$rs) && length(fit$smooths) == 0 &&
    all(vapply(fit$re, function(r) r$kind == "term" && is.null(r$ridx), NA)) && is.null(a$correlation) &&
    (is.null(a$ziformula) || identical(deparse(a$ziformula), "~0")) && (is.null(a$dispformula) || identical(deparse(a$dispformula), "~1"))
}
frame_rows <- function(fr, kf) {
  out <- fr
  X <- fr$X[kf, , drop = FALSE]; attr(X, "assign") <- attr(fr$X, "assign"); attr(X, "contrasts") <- attr(fr$X, "contrasts")
  if (ncol(X) && qr(X)$rank < ncol(X)) stop("the design loses rank without these rows")
  out$X <- X
  out$yr <- if (is.matrix(fr$yr)) fr$yr[kf, , drop = FALSE] else fr$yr[kf]
  if (!is.null(fr$weights)) out$weights <- fr$weights[kf]
  if (!is.null(fr$offset)) out$offset <- fr$offset[kf]
  out$re <- lapply(fr$re, function(r) {
    cd <- r$codes[kf]; used <- tabulate(cd + 1L, length(r$levels)) > 0L
    r$codes <- as.integer((cumsum(used) - 1L)[cd + 1L]); r$levels <- r$levels[used]; r$Xt <- r$Xt[kf, , drop = FALSE]; r })
  df_rows <- function(D, i) { o <- lapply(D, function(v) if (is.matrix(v)) v[i, , drop = FALSE] else v[i])
    attributes(o) <- list(names = names(D), class = "data.frame", row.names = .set_row_names(length(if (is.logical(i)) which(i) else i))); o }
  out$data <- df_rows(fr$data, kf); out$data_orig <- df_rows(fr$data_orig, fr$rows[kf])
  out$rows <- seq_len(sum(kf)); out$n <- sum(kf)
  out
}
refit_rows <- function(fit, fr0, kf, start) {
  a <- fit$refit_args; fr <- frame_rows(fr0, kf)
  fit_model(fit$formula, fr$data_orig, a$family, a$REML, NULL, NULL, a$correlation, a$cov, a$penalty, a$nAGQ,
            a$contrasts, a$control, a$factorization, start, fit$call, fit$frame$env, ziformula = a$ziformula,
            dispformula = a$dispformula, pmap = a$map, select = a$select, discrete = a$discrete, pql = a$pql, frame = fr)
}

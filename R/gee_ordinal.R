# ---------------------------------------------------------------------------------------------
# GEE for clustered ordinal responses: reg(y ~ x, data, family = cumulative(), id = , corstr = ). The marginal
# model is the cumulative link model; the working association between two responses of a cluster is a global
# odds ratio (Plackett), common to all pairs ("exchangeable") or one per pair of waves ("unstructured"), estimated
# by moment equations (Lipsitz, Kim and Zhao 1994; Williamson, Kim and Lipsitz 1995). With "independence" the
# estimates are the cumulative-link ML estimates and only the covariance changes. Engine: src/ordgee.cpp.
# ---------------------------------------------------------------------------------------------

fit_ordgee <- function(formula, data, family, weights, offset, id, waves, corstr, control, contrasts, cl, env) {
  t0 <- as.numeric(Sys.time())
  if (!is.null(offset)) stop("ordinal GEE: offsets are not available")
  cs <- match.arg(tolower(corstr), c("independence", "exchangeable", "unstructured"))
  ctrl <- utils::modifyList(list(maxit = 100L, tol = 1e-9, nthreads = omni_threads()), control)
  f0 <- reg(formula, data, family = family, weights = weights, contrasts = contrasts)   # marginal ML fit: starting values, frame
  if (length(id) != nrow(data)) stop("id must have one value per row of data")
  rows <- f0$frame$rows; n <- f0$nobs
  idv <- id[rows]; if (anyNA(idv)) stop("id has missing values")
  wv <- if (is.null(waves)) NULL else { if (length(waves) != nrow(data)) stop("waves must have one value per row of data"); waves[rows] }
  idc <- as.integer(factor(idv, levels = unique(idv)))
  wnum <- if (is.null(wv)) stats::ave(seq_len(n), idc, FUN = seq_along) else as.integer(factor(wv, levels = sort(unique(wv))))
  o <- order(idc, wnum); G <- max(idc); start <- c(0L, cumsum(tabulate(idc[o], G)))
  wave0 <- wnum[o] - 1L; Tm <- max(wave0) + 1L
  if (any(duplicated(cbind(idc[o], wave0)))) stop("ordinal GEE: repeated waves within a cluster")
  X <- f0$X; K <- length(f0$thresholds) + 1L; y <- as.integer(f0$y)
  w <- if (is.null(f0$weights)) rep(1, n) else as.numeric(f0$weights)
  lk <- switch(f0$family$link, logit = 2L, probit = 3L, cloglog = 4L, stop("ordinal GEE: link must be logit, probit or cloglog"))
  assoc <- match(cs, c("independence", "exchangeable", "unstructured")) - 1L
  np <- switch(cs, independence = 1L, exchangeable = 1L, unstructured = Tm * (Tm - 1L) / 2L)
  t1 <- as.numeric(Sys.time())
  res <- ordgee_core(X[o, , drop = FALSE], y[o], w[o], as.integer(start), as.integer(wave0), K, lk, assoc, Tm,
                     c(f0$thresholds, f0$beta), rep(0, np), as.integer(ctrl$maxit), ctrl$tol, as.integer(ctrl$nthreads))
  t2 <- as.numeric(Sys.time())
  K1 <- K - 1L; p <- ncol(X); gnm <- c(names(f0$thresholds), names(f0$beta))
  th <- stats::setNames(res$gam[seq_len(K1)], names(f0$thresholds)); beta <- stats::setNames(res$gam[K1 + seq_len(p)], names(f0$beta))
  Vf <- list(model = res$V_model, robust = res$V_robust, CR1 = res$V_robust * G / (G - 1))
  Vf <- lapply(Vf, function(V) { dimnames(V) <- list(gnm, gnm); V })
  bi <- K1 + seq_len(p)
  Vs <- lapply(Vf, function(V) V[bi, bi, drop = FALSE]); Vth <- lapply(Vf, function(V) V[seq_len(K1), seq_len(K1), drop = FALSE])
  psi <- exp(res$lpsi)
  if (cs == "unstructured") { pr <- utils::combn(sort(unique(wnum)), 2); names(psi) <- paste(pr[1, ], pr[2, ], sep = ":") }
  else if (cs == "exchangeable") names(psi) <- "global odds ratio"
  tr <- sum(diag(res$Iind %*% res$V_robust))
  qic <- c(QIC = -2 * res$loglik + 2 * tr, QICu = -2 * res$loglik + 2 * (K1 + p), quasi_lik = res$loglik, CIC = tr)
  eta <- drop(X %*% beta); csize <- diff(start)
  fit <- f0
  fit$call <- cl; fit$type <- "gee"; fit$beta <- beta; fit$thresholds <- th; fit$vcov <- Vs$robust; fit$vcov_thresholds <- Vth$robust
  fit$eta <- eta; fit$eta_fixed <- eta
  fit$fitted <- if (!is.null(f0$fitted)) drop(ordinal_probs(fit, eta) %*% seq_len(K)) else NULL
  fit$gee <- list(corstr = cs, alpha = if (cs == "independence") numeric(0) else psi, odds_ratio = cs != "independence", phi = 1, scale_fix = TRUE,
                  V = Vs, Vth = Vth, Vfull = Vf, clusters = G, cluster_sizes = c(min = min(csize), mean = mean(csize), max = max(csize)),
                  iterations = res$iter, converged = res$converged, qic = qic, id = idv, waves = wnum, ordinal = TRUE)
  fit$logLik <- NA_real_; fit$deviance <- NA_real_; fit$ngrps <- c(clusters = G); fit$sigma <- 1
  fit$convergence <- if (res$converged) 0L else 1L; fit$message <- if (res$converged) "converged" else "iteration limit reached"
  fit$time <- c(frontend = t1 - t0, setup = 0, optimize = t2 - t1, finish = as.numeric(Sys.time()) - t2, total = as.numeric(Sys.time()) - t0)
  fit$cache <- new.env(parent = emptyenv())
  if (!res$converged) warning("ordinal GEE did not converge in ", ctrl$maxit, " iterations")
  fit
}

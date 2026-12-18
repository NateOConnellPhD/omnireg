# ---------------------------------------------------------------------------------------------
# Linear quantile mixed models (Geraci and Bottai 2014): y = X beta + Z u + e, e asymmetric Laplace at quantile
# tau, u ~ N(0, Psi), one grouping factor. A single random effect has an exact marginal likelihood (src/lqmm.cpp);
# several use a Gauss-Hermite product rule. Standard errors: cluster sandwich of the working likelihood (default),
# model-based, or the cluster bootstrap.
# ---------------------------------------------------------------------------------------------

# parameters: beta, log sigma, then for one random effect log psi; for several, the Cholesky factor of Psi in the
# order (other effects, exactly integrated effect): log s, l1r, lower triangle of Lrr with log diagonal
lqmm_unpack <- function(par, p, q, first = 1L) {
  beta <- par[seq_len(p)]; sigma <- exp(par[p + 1])
  if (q == 1) return(list(beta = beta, sigma = sigma, L = matrix(exp(par[p + 2]), 1, 1), Psi = matrix(exp(2 * par[p + 2]), 1, 1)))
  q1 <- q - 1; o <- p + 1; sd1 <- exp(par[o + 1]); l1r <- par[o + 1 + seq_len(q1)]
  Lrr <- matrix(0, q1, q1); Lrr[lower.tri(Lrr, diag = TRUE)] <- par[o + 1 + q1 + seq_len(q1 * (q1 + 1) / 2)]; diag(Lrr) <- exp(diag(Lrr))
  Lp <- rbind(cbind(Lrr, 0), c(l1r, sd1)); Pp <- tcrossprod(Lp)
  perm <- c(setdiff(seq_len(q), first), first); Psi <- matrix(0, q, q); Psi[perm, perm] <- Pp
  list(beta = beta, sigma = sigma, s = sd1, l1r = l1r, Lrr = Lrr, Psi = Psi, perm = perm)
}

# log-likelihood and per-group scores
lqmm_eval <- function(par, d, scores = FALSE) {
  u <- lqmm_unpack(par, d$p, d$q, d$first); r <- d$y - drop(d$X %*% u$beta)
  if (d$q == 1) {
    o <- lqmm_exact_cpp(r, d$Z[, 1], d$gstart, d$tau, u$sigma, u$L[1, 1])
    Sp <- cbind(o$dlsigma, o$dlpsi)
  } else {
    q1 <- d$q - 1
    o <- lqmm_mix_cpp(r, d$Z[, d$first], d$Z[, u$perm[seq_len(q1)], drop = FALSE], d$gstart, d$tau, u$sigma, u$s, u$Lrr, u$l1r, d$V, d$w, d$C, d$S, d$nth)
    if (isTRUE(d$want_post)) return(o$post)
    li <- which(lower.tri(u$Lrr, diag = TRUE)); dL <- o$dLrr[, li, drop = FALSE]
    isd <- li %in% diag(matrix(seq_len(q1^2), q1)); dL[, isd] <- dL[, isd] * rep(diag(u$Lrr), each = nrow(dL))
    Sp <- cbind(o$dlsigma, o$dls, o$dl1r, dL)
  }
  if (!scores) return(list(ll = sum(o$ll), grad = c(-crossprod(d$X, o$dr), colSums(Sp))))
  Sb <- -rowsum(d$X * o$dr, d$grp, reorder = FALSE)
  list(ll = sum(o$ll), S = cbind(Sb, Sp))
}

fit_lqmm <- function(mf, tau, cl, formula, nK = 9L, t0) {
  if (length(mf$re) != 1 || mf$re[[1]]$kind != "term") stop("quantile mixed models: one random-effects term with one grouping factor")
  if (!is.null(mf$weights)) stop("quantile mixed models: weights are not available")
  re <- mf$re[[1]]
  ord <- order(re$codes); X <- mf$X[ord, , drop = FALSE]; y <- (as.numeric(mf$yr) - mf$offset)[ord]
  Z <- re$Xt[ord, , drop = FALSE]; grp <- re$codes[ord]
  gstart <- as.integer(c(0, cumsum(tabulate(grp + 1L, length(re$levels)))))
  p <- ncol(X); q <- ncol(Z)
  first <- if ("(Intercept)" %in% colnames(Z)) which(colnames(Z) == "(Intercept)") else 1L
  gh <- if (q > 1) { g1 <- gh_normal(nK); V <- as.matrix(expand.grid(rep(list(g1$z), q - 1))); w <- Reduce(`*`, expand.grid(rep(list(g1$w), q - 1)))
    list(V = V, w = w) } else list(V = matrix(0, 1, 1), w = 1)
  G <- length(re$levels)
  d <- list(X = X, y = y, Z = Z, grp = grp, gstart = gstart, tau = tau, p = p, q = q, V = gh$V, w = gh$w, nth = omni_threads(), first = first,
            C = matrix(0, G, max(q - 1, 1)), S = matrix(diag(max(q - 1, 1)), G, max(q - 1, 1)^2, byrow = TRUE))
  # starts: fixed-effects quantile regression, its mean check loss, spread of the group medians of its residuals
  b0 <- rq_coef(X, y, tau, rep(1, length(y))); r0 <- y - drop(X %*% b0)
  s0 <- mean(r0 * (tau - (r0 < 0)))
  gm <- vapply(split(r0, grp), stats::median, 0); ps0 <- max(stats::sd(gm), 0.1 * s0, 1e-3)
  par0 <- c(b0, log(s0), if (q == 1) log(ps0) else {
    q1 <- q - 1; zs <- apply(Z[, setdiff(seq_len(q), first), drop = FALSE], 2, stats::sd); Lr <- diag(log(0.5 * ps0 / pmax(zs, 1e-8)), q1)
    c(log(ps0), rep(0, q1), Lr[lower.tri(Lr, diag = TRUE)]) })
  memo <- new.env(parent = emptyenv())
  # (gradient NaN or infinite values make the optimizer back off: the objective is then treated as +Inf)       # optim asks for the value and the gradient at the same point: one evaluation
  ev <- function(par) { if (!identical(par, memo$par) || !identical(memo$C, d$C)) { memo$par <- par; memo$C <- d$C; memo$e <- lqmm_eval(par, d) }; memo$e }
  fn <- function(par) { e <- ev(par); if (!is.finite(e$ll)) return(1e300); -e$ll }
  gr <- function(par) { g <- -ev(par)$grad; g[!is.finite(g)] <- 0; g }
  hess <- function(par) { k <- length(par); H <- matrix(0, k, k); h <- 1e-5 * pmax(abs(par), 0.1)
    for (j in seq_len(k)) { a <- b <- par; a[j] <- a[j] + h[j]; b[j] <- b[j] - h[j]; H[, j] <- (gr(a) - gr(b)) / (2 * h[j]) }; (H + t(H)) / 2 }
  bfgs <- function(par) { o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000, eval.max = 2000, rel.tol = 1e-13, x.tol = 1e-10))
    if (isTRUE(getOption("omnireg.lqmm_trace"))) message(sprintf("nlminb: %d iterations, %d evaluations, -logLik %.8f", o$iterations, o$evaluations[1], o$objective))
    list(par = o$par, value = o$objective, convergence = o$convergence, counts = o$evaluations) }
  recentre <- function(par) {   # adaptive rule: each group's nodes at its posterior mean and covariance of v
    q1 <- q - 1; d$want_post <<- TRUE; P <- lqmm_eval(par, d); d$want_post <<- NULL
    bad <- !apply(is.finite(P), 1, all); P[bad, ] <- rep(c(rep(0, q1), diag(q1)), each = sum(bad))
    d$C <<- P[, seq_len(q1), drop = FALSE]
    S <- t(apply(P[, q1 + seq_len(q1^2), drop = FALSE], 1, function(cv) { M <- matrix(cv, q1); M <- (M + t(M)) / 2
      ch <- tryCatch(t(chol(M + diag(1e-10, q1))), error = function(e) diag(sqrt(pmax(diag(M), 1e-10)), q1)); as.numeric(ch) }))
    d$S <<- if (q1 == 1) matrix(S, ncol = 1) else S
  }
  newton <- function(par, H, maxit = 30) {   # Newton steps with the Hessian held fixed (the likelihood is smooth)
    for (it in seq_len(maxit)) {
      g <- gr(par); st <- tryCatch(solve(H, g), error = function(e) NULL)
      if (is.null(st) || !all(is.finite(st)) || sum(g * st) < 1e-12) break
      a <- 1; f0 <- fn(par); repeat { pn <- par - a * st; if (fn(pn) <= f0) break; a <- a / 2; if (a < 1e-6) break }
      if (a < 1e-6) break; par <- pn
    }
    par
  }
  if (q > 1) recentre(par0)
  o <- bfgs(par0); par <- o$par; H <- hess(par); par1 <- par
  if (q > 1) { llold <- -fn(par)
    for (ad in 1:10) { recentre(par); par <- newton(par, H); ll <- -fn(par)
      if (abs(ll - llold) < 1e-7) break; llold <- ll } }
  par <- newton(par, H)
  if (!identical(par, par1)) H <- hess(par)
  res <- list(par = par, H = H)
  par <- res$par; H <- res$H
  e <- lqmm_eval(par, d, scores = TRUE); u <- lqmm_unpack(par, p, q, first)
  Hi <- tryCatch(solve(H), error = function(e) pinv(H))
  Vs <- Hi %*% (crossprod(e$S) * G / max(G - 1, 1)) %*% Hi
  nm <- colnames(X); bi <- seq_len(p)
  Vm <- Hi[bi, bi, drop = FALSE]; Vsw <- Vs[bi, bi, drop = FALSE]; dimnames(Vm) <- dimnames(Vsw) <- list(nm, nm)
  Psi <- u$Psi; rn <- colnames(Z); dimnames(Psi) <- list(rn, rn)
  beta <- stats::setNames(u$beta, nm)
  inv <- order(ord); eta <- drop(mf$X %*% beta) + mf$offset
  fam <- list(family = "quantile", link = "identity", code = -5L, tau = tau, linkfun = identity, linkinv = identity, mu.eta = function(x) rep(1, length(x)),
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  vc <- list(Psi); names(vc) <- re$group; attr(vc[[1]], "stddev") <- sqrt(diag(Psi))
  out <- list(call = cl, formula = formula, family = fam, type = "lqmm", beta = beta, vcov = Vsw, sigma = u$sigma,
              lqmm = list(tau = tau, Psi = Psi, sigma = u$sigma, par = par, H = H, V = list(sandwich = Vsw, model = Vm), Vall = Vs,
                          q = q, nK = if (q > 1) nK else NA, exact = q == 1, first = first, group = re$group, ngroups = G, iterations = o$counts),
              varcor = vc, ranef = list(), smooth_coef = list(), smooth_var = list(), thresholds = NULL, extra = numeric(0),
              REML = FALSE, deviance = -2 * e$ll, logLik = e$ll, npar = length(par), nobs = mf$n, ngrps = stats::setNames(G, re$group),
              y = as.numeric(mf$yr), trials = NULL, weights = NULL, offset = mf$offset, X = mf$X, eta = eta, eta_fixed = eta, fitted = eta,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, penalty = "none", nAGQ = 1L,
              convergence = o$convergence, message = if (q == 1) "BFGS + Newton on the exact marginal likelihood" else sprintf("BFGS + Newton; exact in %s, %d-point adaptive Gauss-Hermite rule in the others", colnames(Z)[first], nK),
              time = c(total = as.numeric(Sys.time()) - t0), cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

lqmm_V <- function(fit, vtype, R = 200, seed = 1) {
  vt <- if (is.null(vtype)) "sandwich" else vtype
  if (vt %in% c("sandwich", "robust")) return(fit$lqmm$V$sandwich)
  if (vt == "model") return(fit$lqmm$V$model)
  if (vt != "boot") stop("quantile mixed models: vcov is 'sandwich', 'model' or 'boot'")
  if (!is.null(fit$cache$boot)) return(fit$cache$boot)
  dat <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]; gname <- fit$lqmm$group
  if (!gname %in% names(dat)) stop("cluster bootstrap: the grouping factor must be a variable in the data")
  ids <- split(seq_len(nrow(dat)), dat[[gname]], drop = TRUE); G <- length(ids)
  one <- function(b) { dr <- sample.int(G, G, TRUE); i <- unlist(ids[dr], use.names = FALSE)
    bd <- dat[i, , drop = FALSE]; bd[[gname]] <- factor(rep(seq_len(G), lengths(ids[dr])))   # a cluster drawn twice enters twice
    tryCatch(refit_on(fit, bd)$beta, error = function(e) rep(NA_real_, length(fit$beta))) }
  if (!is.null(seed)) set.seed(seed)
  B <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(R), one, future.seed = TRUE) else lapply(seq_len(R), one)
  B <- do.call(rbind, B); V <- stats::cov(B, use = "complete.obs"); dimnames(V) <- list(names(fit$beta), names(fit$beta))
  fit$cache$boot <- V; V
}

print_lqmm <- function(fit, x, digits) {
  l <- fit$lqmm
  cat(sprintf("Linear quantile mixed model, tau = %g [omnireg]\nFormula: %s\n", l$tau, paste(deparse(fit$formula, width.cutoff = 500L), collapse = " ")))
  cat(sprintf("Asymmetric Laplace working likelihood; %s | logLik %.3f | n = %d, %s groups = %d\n",
              if (l$exact) "exact marginal likelihood" else sprintf("exact in %s, %d-point adaptive Gauss-Hermite rule in the other random effects", rownames(l$Psi)[l$first], l$nK), fit$logLik, fit$nobs, l$group, l$ngroups))
  cat("\nRandom effects (SD; correlations below):\n")
  Ps <- l$Psi; sd <- sqrt(diag(Ps)); out <- data.frame(Group = c(rep(l$group, length(sd)), "Residual"), Name = c(names(sd), ""),
    SD = signif(c(sd, NA), digits), check.names = FALSE); out$SD[nrow(out)] <- NA
  print(out[-nrow(out), ], row.names = FALSE)
  cat(sprintf("Asymmetric Laplace scale: %s\n", signif(l$sigma, digits)))
  if (length(sd) > 1) { R <- stats::cov2cor(Ps); print(round(R, 3)) }
  if (is.null(x)) { cat("\nFixed effects:\n"); print(round(fit$beta, digits)); return(invisible(fit)) }
  fx <- x$fixed
  vl <- c(sandwich = "cluster sandwich", robust = "cluster sandwich", model = "model-based", boot = "cluster bootstrap")[attr(fx, "vcov")]
  cat(sprintf("\nFixed effects (z tests; %s SE; %g%% CI)\n", vl, 100 * x$level))
  print(data.frame(Estimate = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), z = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value),
                   Lower = signif(fx$conf.low, digits), Upper = signif(fx$conf.high, digits), row.names = fx$term, check.names = FALSE))
  invisible(x)
}

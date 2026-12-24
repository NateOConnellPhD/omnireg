# ---------------------------------------------------------------------------------------------
# Penalized generalized linear mixed models on the Laplace likelihood, with optional selection of random effects.
#
# Minimizes   F = dev(theta, beta) / 2 + n sum_j pen_j(beta_j) + n lambda sum_k r_k tau_k
# with dev the Laplace-approximated deviance of the model (the engine of reg(): conditional modes by penalized IRLS,
# exact gradient), pen the lasso, elastic net, adaptive lasso, MCP or SCAD on the standardized fixed effects, and,
# when `ranef = TRUE`, a linear penalty on the variances tau_k >= 0 of the independent random-effect components
# (scalar terms and diagonal terms), with adaptive weights r_k = 1 / tau~_k from the unpenalized fit. A variance is
# zero exactly when its one-sided score at zero is below its penalty: the penalized analogue of the boundary score
# test. The deviance is smooth in tau on tau >= 0 (it is even in the standard deviation), so the variance coordinates
# are bound-constrained smooth coordinates.
#
# Proximal Newton (Lee, Sun and Saunders 2014): the quadratic model has the Laplace fixed-effect information (the
# Schur complement X'WX - X'WZ Lambda M^-1 Lambda'Z'WX at the conditional modes) for the fixed effects and
# differences of the exact gradient for the covariance and family parameters; its penalized minimizer comes from
# coordinate descent (src/penglmm.cpp) and an Armijo search on F accepts the step. Each penalty of the path starts at
# the previous solution.
# ---------------------------------------------------------------------------------------------

fit_penalized_glmm_laplace <- function(formula, data, family, pen, tune, weights, offset, contrasts, cl, env) {
  if (!pen$type %in% c("enet", "mcp", "scad")) stop("penalized mixed models: lasso, ridge, elastic net, adaptive lasso, MCP and SCAD penalties")
  for (a in c("exclude", "lower_limits", "upper_limits"))
    if (!is.null(pen[[a]])) stop("penalized mixed models: '", a, "' is not available")
  ob <- fit_model(formula, data, family, FALSE, weights, offset, NULL, NULL, "none", 1L, contrasts, list(), "auto", NULL, cl, env,
                  devFunOnly = TRUE)
  if (ob$nore) stop("penalized mixed models need random-effects terms")
  if (!is.null(ob$Ab)) stop("penalized mixed models: map is not available")
  map <- ob$map; ptr <- ob$ptr; p <- ob$p; nx <- ob$nx; np <- map$npsi; Xe <- ob$eng$X; n <- nrow(Xe)
  re <- ob$mf$re; mf <- ob$mf
  if (any(vapply(re, function(r) !identical(r$kind, "term"), NA))) stop("penalized mixed models: random-effects terms only (no smooths)")
  cn <- colnames(mf$X); if (length(cn) != p) cn <- colnames(Xe)
  ic <- which(cn == "(Intercept)"); pen_cols <- setdiff(seq_len(p), ic)
  if (!length(pen_cols)) stop("penalized mixed models: no penalized columns")
  pf <- rep(1, p); pf[ic] <- 0
  if (!is.null(pen$penalty_factor)) {
    if (length(pen$penalty_factor) != length(pen_cols)) stop("penalty_factor: one value per penalized column (", length(pen_cols), ")")
    pf[pen_cols] <- pen$penalty_factor
  }
  sdx <- rep(1, p)
  if (isTRUE(pen$standardize %||% TRUE)) { mu <- colMeans(Xe); sd0 <- sqrt(pmax(colMeans(Xe^2) - mu^2, 0))
    sdx[pen_cols] <- ifelse(sd0[pen_cols] > 1e-12 * pmax(1, abs(mu[pen_cols])), sd0[pen_cols], 1) }
  pcode <- switch(pen$type, enet = 0L, mcp = 1L, scad = 2L)
  gam <- pen$gamma %||% (if (pcode == 2L) 3.7 else 3)
  if (pcode == 1L && gam <= 1) stop("MCP needs gamma > 1")
  if (pcode == 2L && gam <= 2) stop("SCAD needs gamma > 2")
  alpha <- pen$alpha
  scale_pf <- function(pf) { out <- pf; s <- sum(pf[pen_cols]); if (s > 0) out[pen_cols] <- pf[pen_cols] * length(pen_cols) / s; out }
  # random-effect components that can be selected: the standard deviations of scalar and diagonal terms
  sel_re <- isTRUE(pen$ranef)
  strs <- vapply(re, `[[`, "", "structure"); kk <- vapply(re, function(r) ncol(r$Xt), 0L)
  sel <- integer(0)
  if (sel_re) {
    bad <- which(!(strs == "diag" | (strs == "us" & kk == 1L)))
    if (length(bad)) stop("random-effect selection: terms with independent components only ((1 | g), (x || g), diag(x | g)); ",
                          "not available for ", paste(vapply(re[bad], `[[`, "", "group"), collapse = ", "),
                          " (", paste(strs[bad], collapse = ", "), ")")
    sel <- which(map$sdpar)
  }
  # coordinates: psi (selected standard deviations replaced by their variances), standardized beta, family parameters
  dimx <- np + p + nx; ib <- np + seq_len(p); ix <- np + p + seq_len(nx)
  kind <- integer(dimx); kind[ib[pen_cols]] <- 1L; kind[sel] <- 2L
  lower <- c(map$lower, rep(-Inf, p + nx)); upper <- c(map$upper, rep(Inf, p + nx)); lower[sel] <- 0; upper[sel] <- Inf
  psi_of <- function(x) { ps <- x[seq_len(np)]; if (length(sel)) ps[sel] <- sqrt(x[sel] + 1e-14); ps }
  to_eng <- function(x) c(map$theta(psi_of(x)), x[ib] / sdx, x[ix])
  devf <- function(x) { d <- engine_dev(ptr, to_eng(x)); if (is.finite(d)) d else Inf }
  gradf <- function(x) {                                     # gradient of dev / 2 in x
    ps <- psi_of(x); g <- engine_grad(ptr, c(map$theta(ps), x[ib] / sdx, x[ix]))
    gt <- g[seq_len(map$ntheta)]
    gp <- if (map$identity) gt else drop(crossprod(map$jac(ps), gt))
    if (length(sel)) gp[sel] <- gp[sel] / (2 * ps[sel])
    c(gp, g[map$ntheta + seq_len(p)] / sdx, g[map$ntheta + p + seq_len(nx)]) / 2
  }
  info_beta <- function(x) {                                 # Laplace fixed-effect information at the modes (after devf(x))
    w <- engine_weights(ptr); Xw <- Xe * w
    ZWX <- engine_lambda(ptr, engine_Zt(ptr, Xw), TRUE); A <- engine_solveM(ptr, ZWX)
    I <- crossprod(Xe, Xw) - crossprod(ZWX, A); I <- (I + t(I)) / 2
    I / outer(sdx, sdx)
  }
  hessf <- function(x, g) {
    H <- matrix(0, dimx, dimx)
    d0 <- devf(x); H[ib, ib] <- info_beta(x)
    oth <- c(seq_len(np), ix)
    for (j in oth) {
      h <- 1e-5 * max(1, abs(x[j])); xa <- x
      if (x[j] + h > upper[j]) h <- -h
      xa[j] <- x[j] + h; ga <- gradf(xa); H[, j] <- (ga - g) / h
    }
    invisible(devf(x))                                       # leave the engine's modes at x
    H[oth, ib] <- t(H[ib, oth])
    H <- (H + t(H)) / 2
    # saddle-free: absolute eigenvalues (the Laplace deviance need not be convex in the covariance parameters)
    e <- eigen(H, symmetric = TRUE); ev <- pmax(abs(e$values), 1e-8 * max(1, abs(e$values)))
    H <- e$vectors %*% (ev * t(e$vectors)); H <- (H + t(H)) / 2
    H
  }
  pen_val <- function(x, lam, pfs, rpen) {
    b <- abs(x[ib]); l1 <- lam * pfs * alpha; l2 <- lam * pfs * (1 - alpha)
    pv <- switch(pcode + 1L, l1 * b,
                 ifelse(b <= gam * l1, l1 * b - b^2 / (2 * gam), gam * l1^2 / 2),
                 ifelse(b <= l1, l1 * b, ifelse(b <= gam * l1, (2 * gam * l1 * b - b^2 - l1^2) / (2 * (gam - 1)), l1^2 * (gam + 1) / 2)))
    pv[pfs == 0] <- 0
    n * (sum(pv + l2 * b^2 / 2) + if (length(sel)) lam * sum(rpen[sel] * x[sel]) else 0)
  }
  solve_at <- function(lam, x, pfs, rpen, hold = integer(0), maxit = 200L) {
    l1 <- l2 <- numeric(dimx); l1[ib] <- lam * pfs * alpha; l2[ib] <- lam * pfs * (1 - alpha)
    rp <- numeric(dimx); rp[sel] <- lam * rpen[sel]
    kd <- kind; kd[ib][pfs == 0] <- 0L; kd[hold] <- 3L
    f <- devf(x) / 2 + pen_val(x, lam, pfs, rpen); conv <- FALSE
    for (it in seq_len(maxit)) {
      g <- gradf(x); H <- hessf(x, g)
      y <- pglmm_sub(H, g, x, kd, lower, upper, l1, l2, rp, n, pcode, gam, 1e-12, 10000L)$y
      dx <- y - x
      if (max(abs(dx) / (1 + abs(x))) < 1e-10) { conv <- TRUE; break }
      Delta <- sum(g * dx) + pen_val(y, lam, pfs, rpen) - pen_val(x, lam, pfs, rpen)
      t <- 1; ok <- FALSE
      for (k in 1:40) {
        xt <- x + t * dx; xt[sel] <- pmax(xt[sel], 0)
        ft <- devf(xt) / 2 + pen_val(xt, lam, pfs, rpen)
        if (is.finite(ft) && ft <= f + 1e-4 * t * min(Delta, 0) + 1e-12 * abs(f)) { ok <- TRUE; break }
        t <- t / 2
      }
      if (!ok) { invisible(devf(x)); conv <- max(abs(dx) / (1 + abs(x))) < 1e-6
        if (isTRUE(getOption("omnireg.pglmm.trace"))) cat(sprintf("lam %.4g it %d: line search failed, step %.3g, Delta %.3g, f %.12g\n", lam, it, max(abs(dx) / (1 + abs(x))), Delta, f))
        break }
      df <- f - ft; x <- xt; f <- ft
      if (t == 1 && df < 1e-13 * (1 + abs(f)) && max(abs(dx) / (1 + abs(x))) < 1e-7) { conv <- TRUE; break }
    }
    invisible(devf(x))
    if (isTRUE(getOption("omnireg.pglmm.trace")) && !conv) cat(sprintf("lam %.4g: %d iterations, last step %.3g, t %.3g, x %s\n", lam, it, max(abs(dx) / (1 + abs(x))), t, paste(signif(x, 4), collapse = " ")))
    list(x = x, F = f, converged = conv, iterations = it)
  }
  finish <- function(x) {
    dev <- devf(x); res <- engine_results(ptr); ps <- psi_of(x); ps[sel][x[sel] == 0] <- 0
    th <- map$theta(ps); o <- 0
    Tl <- lapply(kk, function(k) { m <- matrix(0, k, k); m[lower.tri(m, diag = TRUE)] <- th[o + seq_len(k * (k + 1) / 2)]; o <<- o + k * (k + 1) / 2; m })
    list(beta = x[ib], T = Tl, sigma = 1, b = res$b, deviance = dev, psi = ps, extra = x[ix], x = x)
  }
  # the unpenalized Laplace fit: adaptive weights and the variance weights
  x0 <- c(ob$par0[seq_len(np)], ob$par0[np + seq_len(p)] * sdx, ob$par0[np + p + seq_len(nx)])
  if (length(sel)) x0[sel] <- x0[sel]^2
  need_full <- !is.null(pen$adaptive) || sel_re
  pfs <- scale_pf(pf); rpen <- numeric(dimx)
  if (need_full) {
    s0 <- solve_at(0, x0, pfs * 0, rpen)
    if (!is.null(pen$adaptive)) {
      b_init <- if (!is.null(pen$adaptive$weights)) pen$adaptive$weights * sdx[pen_cols] else s0$x[ib][pen_cols]
      pf[pen_cols] <- 1 / pmax(abs(b_init), 1e-10)^pen$adaptive$power
      if (!is.null(pen$penalty_factor)) pf[pen_cols] <- pf[pen_cols] * pen$penalty_factor
      pfs <- scale_pf(pf)
    }
    if (sel_re) rpen[sel] <- (pen$ranef_factor %||% 1) / pmax(s0$x[sel], 1e-10)^(pen$adaptive$power %||% 1)
    x0 <- s0$x
  }
  xun <- x0
  # start: penalized coefficients at zero, the rest (variances unpenalized) at their optimum; the largest penalty
  x0[ib][pfs > 0] <- 0
  st <- solve_at(0, x0, pfs * 0, rpen * 0, hold = ib[pfs > 0])
  g0 <- gradf(st$x); ok <- pfs > 0
  lam_max <- max(abs(g0[ib][ok]) / pfs[ok]) / max(alpha, 1e-3) / n
  nl <- pen$nlambda %||% 50
  lam <- if (!is.null(pen[["lambda"]])) sort(pen[["lambda"]], decreasing = TRUE) else
    lam_max * exp(seq(0, log(pen$lambda_min_ratio %||% (if (n < p) 0.05 else 1e-4)), length.out = nl))
  sols <- vector("list", length(lam)); x <- st$x; conv <- logical(length(lam))
  for (k in seq_along(lam)) { s <- solve_at(lam[k], x, pfs, rpen); x <- s$x; conv[k] <- s$converged; sols[[k]] <- finish(x) }
  B <- vapply(sols, function(s) s$beta / sdx, numeric(p)); if (!is.matrix(B)) B <- matrix(B, nrow = p)
  dimnames(B) <- list(cn, paste0("s", seq_along(lam) - 1L))
  nz_re <- vapply(sols, function(s) sum(s$x[sel] > 0), 0)
  df <- colSums(abs(B[pen_cols, , drop = FALSE]) > 0) + length(ic)
  npsi <- (np - length(sel)) + nz_re + nx
  dev <- vapply(sols, `[[`, 0, "deviance")
  tab <- data.frame(lambda = lam, df = df, deviance = dev, aic = dev + 2 * (df + npsi), bic = dev + log(n) * (df + npsi))
  if (sel_re) tab$ranef <- nz_re
  # relaxed fits: the unpenalized fit on each support of the path (active fixed effects, nonzero variances). With
  # random-effect selection the criteria use them (the shrinkage of the variances would otherwise drive the choice of
  # penalty) and the selected support is reported by its relaxed fit.
  relax <- if (is.null(pen$relax)) sel_re else isTRUE(pen$relax)
  tune <- as_reg_tune(tune)
  method <- if (tune$method %in% c("auto", "oconnell")) "bic" else tune$method
  if (method == "cv") stop("penalized GLMMs: tune by information criteria (reg_tune(\"bic\") or \"aic\")")
  if (relax) {
    # candidates: every pair of a fixed-effect support and a random-effect support met on the path (one penalty orders
    # both; pairing them lets the criterion choose each on its own)
    fkey <- vapply(sols, function(s) paste(which(s$x[ib] != 0), collapse = ","), "")
    rkey <- vapply(sols, function(s) paste(which(s$x[sel] > 0), collapse = ","), "")
    cand <- if (sel_re) expand.grid(f = unique(fkey), r = unique(rkey), stringsAsFactors = FALSE)
            else unique(data.frame(f = fkey, r = rkey, stringsAsFactors = FALSE))
    ints <- function(k) if (nzchar(k)) as.integer(strsplit(k, ",")[[1]]) else integer(0)
    rfit <- vector("list", nrow(cand))
    for (i in seq_len(nrow(cand))) {
      fa <- ints(cand$f[i]); ra <- sel[ints(cand$r[i])]; xs <- sols[[which(fkey == cand$f[i])[1]]]$x
      off_b <- ib[setdiff(seq_len(p), fa)]; off_r <- setdiff(sel, ra)
      xs[off_b] <- 0; xs[off_r] <- 0; if (length(ra)) xs[ra] <- ifelse(xs[ra] > 0, xs[ra], pmax(xun[ra], 1e-4))
      rfit[[i]] <- finish(solve_at(0, xs, pfs * 0, rpen * 0, hold = c(off_b, off_r))$x)
      cand$df[i] <- length(fa) + (np - length(sel)) + length(ra) + nx
    }
    cand$deviance <- vapply(rfit, `[[`, 0, "deviance")
    cand$aic <- cand$deviance + 2 * cand$df; cand$bic <- cand$deviance + log(n) * cand$df
    ci <- match(paste(fkey, rkey), paste(cand$f, cand$r))
    tab$deviance_relaxed <- cand$deviance[ci]; tab$aic <- cand$aic[ci]; tab$bic <- cand$bic[ci]
  }
  if (relax && method %in% c("aic", "bic")) {
    best <- which.min(cand[[method]]); cand$selected <- seq_len(nrow(cand)) == best
    sel_k <- which(fkey == cand$f[best] & rkey == cand$r[best])[1]; if (is.na(sel_k)) sel_k <- which(fkey == cand$f[best])[1]
  } else sel_k <- if (method == "none") { if (length(lam) == 1) 1L else NA_integer_ } else which.min(tab[[method]])
  if (any(!conv)) warning(sprintf("penalized GLMM: %d of %d penalties did not reach the convergence tolerance", sum(!conv), length(conv)))
  nlev <- vapply(re, function(r) length(r$levels), 0L); offs <- c(0L, cumsum(nlev * kk))
  fam <- if (is.function(family)) family() else family
  out <- list(call = cl, formula = formula, family = fam$family, link = fam$link, penalty = pen, tune = method, path = tab, path_coef = B,
              solutions = sols, selected = sel_k, nobs = n, nblock = NA_integer_, map = map, groups = vapply(re, `[[`, "", "group"),
              re_names = lapply(re, function(r) colnames(r$Xt)), levels = lapply(re, `[[`, "levels"), kk = kk, offs = offs,
              re_spec = lapply(re, function(r) list(group_expr = r$group_expr, lhs = r$lhs, lhs_info = r$lhs_info)),
              y = ob$eng$y, offset = if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset),
              prior_weights = if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights), method = "laplace",
              weights_used = list(fixed = stats::setNames(pfs, cn), ranef = if (length(sel)) stats::setNames(rpen[sel], map$names[sel]) else NULL,
                                  sdx = sdx, sel = sel, alpha = alpha, gamma = gam, pcode = pcode),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, fixed_formula = mf$fixed_formula, env = mf$env))
  out$relaxed <- relax; if (relax) out$supports <- cand
  if (!is.na(sel_k)) {
    s <- if (relax) rfit[[if (method %in% c("aic", "bic")) best else ci[sel_k]]] else sols[[sel_k]]
    out$beta <- if (relax) stats::setNames(s$beta / sdx, cn) else B[, sel_k]; out$lambda <- lam[sel_k]; out$sigma <- 1
    if (relax) out$relaxed_solution <- s
    out$varcor <- lapply(seq_along(re), function(t) { S <- tcrossprod(s$T[[t]]); dimnames(S) <- list(colnames(re[[t]]$Xt), colnames(re[[t]]$Xt)); S })
    names(out$varcor) <- out$groups
    out$ranef <- lapply(seq_along(re), function(t) matrix(s$b[offs[t] + seq_len(kk[t] * nlev[t])], ncol = kk[t], byrow = TRUE,
                                                          dimnames = list(re[[t]]$levels, colnames(re[[t]]$Xt))))
    names(out$ranef) <- out$groups
    out$logLik <- -s$deviance / 2
    out$df <- tab$df[sel_k] + npsi[sel_k]
    out$fixed.predictors <- drop(Xe %*% out$beta) + out$offset
    out$linear.predictors <- out$fixed.predictors + pmm_blup_sum(out, re)
  }
  class(out) <- "reg_penmm"
  out
}

# ---------------------------------------------------------------------------------------------
# Penalized mixed models: lasso, elastic net, adaptive lasso, MCP and SCAD on the fixed effects of linear and
# generalized linear mixed models (Schelldorfer, Buhlmann and van de Geer 2011; Groll and Tutz 2014; Schelldorfer,
# Meier and Buhlmann 2014; Hui, Muller and Welsh 2017).
#
# Linear mixed models minimize the penalized marginal likelihood -l(beta, theta, sigma^2) / n + lambda P(beta)
# exactly. Two steps alternate, each exact:
#   * fixed effects at fixed covariance parameters: coordinate descent in Gram form (src/penmm.cpp), where
#     H = X'V^-1 X and c = X'V^-1 y come block by block from the connected components of observations and levels,
#     so a sweep costs nothing in n;
#   * covariance parameters on the pattern the fixed effects found (active set, signs, and the piece of an MCP or
#     SCAD penalty each coefficient is on): there the penalty is quadratic, the fixed effects and the residual variance
#     have closed forms given the covariance parameters, and their profile is minimized with its analytic gradient.
# The two stop when coordinate descent at the new covariance parameters keeps the pattern and the coefficients: the
# Karush-Kuhn-Tucker conditions in the fixed effects and stationarity in the covariance parameters then hold together.
# A pattern is usually found in one or two rounds.
# Generalized linear mixed models use penalized quasi-likelihood (Breslow and Clayton 1993): the working linear mixed
# model with weights and residual variance 1 is solved exactly as above at each update of the working response, as in
# glmmLasso and rPQL; information criteria use the Laplace likelihood at the solution.
# Each penalty of the path starts from the solution at the previous one.
# ---------------------------------------------------------------------------------------------

fit_penalized_mm <- function(formula, data, family, pen, tune, weights, offset, contrasts, cl, env) {
  if (is.character(family)) family <- get(family, mode = "function", envir = parent.frame())
  if (is.function(family)) family <- family()
  fname <- family$family
  if (!fname %in% c("gaussian", "binomial", "poisson")) stop("penalized mixed models: gaussian, binomial and poisson families")
  if (!pen$type %in% c("enet", "mcp", "scad")) stop("penalized mixed models: lasso, ridge, elastic net, adaptive lasso, MCP and SCAD penalties")
  glmm <- fname != "gaussian"
  for (a in c("exclude", "lower.limits", "upper.limits"))
    if (!is.null(pen[[a]])) stop("penalized mixed models: '", a, "' is not available")
  fi <- family_info(family)
  mf <- build_frame(formula, data, fi, weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
  re <- mf$re
  if (!length(re)) stop("penalized mixed models need random-effects terms")
  if (any(vapply(re, function(r) !identical(r$kind, "term"), NA))) stop("penalized mixed models: random-effects terms only (no smooths)")
  n <- mf$n; X <- mf$X; yr <- mf$yr
  y <- if (fname == "binomial") { if (is.factor(yr)) as.numeric(yr != levels(yr)[1]) else as.numeric(yr) } else as.numeric(yr)
  if (fname == "binomial" && any(y < 0 | y > 1)) stop("binomial penalized mixed models: a 0/1 response")
  if (fname == "poisson" && any(y < 0)) stop("poisson penalized mixed models: counts")
  pw <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights)
  off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  cn <- colnames(X); p <- ncol(X); ic <- which(cn == "(Intercept)"); pen_cols <- setdiff(seq_len(p), ic)
  if (!length(pen_cols)) stop("penalized mixed models: no penalized columns")
  pf <- rep(1, p); pf[ic] <- 0
  if (!is.null(pen$penalty.factor)) {
    if (length(pen$penalty.factor) != length(pen_cols)) stop("penalty.factor: one value per penalized column (", length(pen_cols), ")")
    pf[pen_cols] <- pen$penalty.factor
  }
  # columns on a common scale: the penalty acts on coefficients of standardized columns, as in the fixed-effects fits
  sdx <- rep(1, p)
  if (isTRUE(pen$standardize %||% TRUE)) { mu <- colMeans(X); sd0 <- sqrt(pmax(colMeans(X^2) - mu^2, 0))
    sdx[pen_cols] <- ifelse(sd0[pen_cols] > 1e-12 * pmax(1, abs(mu[pen_cols])), sd0[pen_cols], 1) }
  # random effects: covariance structures, blocks
  structs <- lapply(re, function(r) cov_struct(r$structure, ncol(r$Xt), colnames(r$Xt), r$args, env = mf$env, lhs_info = r$lhs_info))
  map <- make_map(structs)
  # random-effect selection (linear mixed models): the relative variances theta_k^2 of independent components get the
  # linear penalty n lambda r_k theta_k^2 on theta_k^2 >= 0; those coordinates enter the Newton iteration as variances
  selc <- integer(0); rpen <- numeric(map$npsi)
  if (isTRUE(pen$ranef)) {
    if (glmm) stop("random-effect selection for GLMMs uses the Laplace fit (pql = FALSE)")
    strs <- vapply(re, `[[`, "", "structure")
    bad <- which(!(strs == "diag" | (strs == "us" & vapply(re, function(r) ncol(r$Xt), 0L) == 1L)))
    if (length(bad)) stop("random-effect selection: terms with independent components only ((1 | g), (x || g), diag(x | g)); not available for ",
                          paste(vapply(re[bad], `[[`, "", "group"), collapse = ", "), " (", paste(strs[bad], collapse = ", "), ")")
    selc <- which(map$sdpar)
  }
  q_of <- function(psi) { q <- psi; q[selc] <- psi[selc]^2; q }
  psi_of <- function(q) { ps <- q; ps[selc] <- sqrt(q[selc] + 1e-14); ps }
  lowq <- map$lower; lowq[selc] <- 0
  codes <- lapply(re, function(r) as.integer(r$codes)); Xt <- lapply(re, function(r) unname(as.matrix(r$Xt)))
  nlev <- vapply(re, function(r) length(r$levels), 0L); kk <- vapply(Xt, ncol, 0L); offs <- c(0L, cumsum(nlev * kk))
  bl <- pmm_blocks(codes, nlev, n); nb <- attr(bl, "nblock")
  qb <- vapply(split(seq_len(n), bl), function(i) sum(vapply(seq_along(re), function(t) length(unique(codes[[t]][i])) * kk[t], 0)), 0)
  if (max(qb) > 4000) stop("penalized mixed models: the random effects link more than 4,000 random effects into one block (crossed designs); not available")
  Tlist <- function(theta) { o <- 0
    lapply(kk, function(k) { m <- matrix(0, k, k); m[lower.tri(m, diag = TRUE)] <- theta[o + seq_len(k * (k + 1) / 2)]; o <<- o + k * (k + 1) / 2; m }) }
  # the fixed-effects engine
  pm <- pmm_new(X, sdx, codes, Xt, nlev, bl, nb)
  pcode <- switch(pen$type, enet = 0L, mcp = 1L, scad = 2L)
  gam <- pen$gamma %||% (if (pcode == 2L) 3.7 else 3)
  if (pcode == 1L && gam <= 1) stop("MCP needs gamma > 1")
  if (pcode == 2L && gam <= 2) stop("SCAD needs gamma > 2")
  alpha <- pen$alpha
  # penalty factors rescaled to sum to the number of non-intercept columns (the fixed-effects fits' scale)
  scale_pf <- function(pf) { out <- pf; s <- sum(pf[pen_cols]); if (s > 0) out[pen_cols] <- pf[pen_cols] * length(pen_cols) / s; out }
  pfs <- scale_pf(pf)
  thresh <- pen$thresh %||% 1e-14; maxit_cd <- as.integer(pen$maxit %||% 1e5)
  sfix <- if (glmm) 1 else 0
  ycur <- y - off; y_cur <- function() ycur
  if (!glmm) { pmm_set_weights(pm, pw); pmm_set_y(pm, ycur) }
  famf <- stats::make.link(family$link)
  work <- function(eta) {
    mu <- famf$linkinv(eta); d <- famf$mu.eta(eta)
    mu <- pmin(pmax(mu, 1e-10), if (fname == "binomial") 1 - 1e-10 else Inf)
    v <- pmax(if (fname == "binomial") mu * (1 - mu) else mu, 1e-10); d[abs(d) < 1e-12] <- 1e-12
    list(z = eta - off + (y - mu) / d, w = pw * d^2 / v)
  }
  # the pattern of a coefficient vector: active set, signs and penalty piece, as the penalty's linear and quadratic
  # coefficients there (in units of the penalty, before the residual variance)
  pattern <- function(b, lam) {
    A <- which(b != 0 | pfs == 0); l1 <- lam * pfs[A] * alpha; l2 <- lam * pfs[A] * (1 - alpha)
    sg <- sign(b[A]); ab <- abs(b[A]); e <- l1 * sg; D <- l2; piece <- rep(1L, length(A))
    if (pcode == 1L) { r3 <- ab > gam * l1; e[r3] <- 0; D[!r3] <- l2[!r3] - 1 / gam; piece[r3] <- 3L }
    if (pcode == 2L) { r2 <- ab > l1 & ab <= gam * l1; r3 <- ab > gam * l1
      e[r2] <- gam * l1[r2] / (gam - 1) * sg[r2]; D[r2] <- l2[r2] - 1 / (gam - 1); e[r3] <- 0; piece[r2] <- 2L; piece[r3] <- 3L }
    u <- pfs[A] == 0; e[u] <- 0; D[u] <- 0
    # the region where this quadratic is the penalty: signs, and the piece's range of |b|
    lo <- rep(0, length(A)); hi <- rep(Inf, length(A))
    if (pcode == 1L) { hi[piece == 1L] <- gam * l1[piece == 1L]; lo[piece == 3L] <- gam * l1[piece == 3L] }
    if (pcode == 2L) { hi[piece == 1L] <- l1[piece == 1L]; lo[piece == 2L] <- l1[piece == 2L]; hi[piece == 2L] <- gam * l1[piece == 2L]
      lo[piece == 3L] <- gam * l1[piece == 3L] }
    inside <- function(bA) all(u | (sign(bA) == sg & abs(bA) >= lo & abs(bA) <= hi))
    # constants of the pieces (the quadratic on a piece is the penalty up to these)
    cst <- 0
    if (pcode == 1L) cst <- sum((gam * l1^2 / 2)[piece == 3L & !u])
    if (pcode == 2L) cst <- sum((-l1^2 / (2 * (gam - 1)))[piece == 2L & !u]) + sum((l1^2 * (gam + 1) / 2)[piece == 3L & !u])
    list(A = A, e = e, D = D, inside = inside, const = cst, key = paste(A, sg, piece, collapse = ","))
  }
  # The working (or linear) mixed model at one penalty. Its profile in the covariance parameters,
  #   F(psi) = min over (b, s) of (n/2) log s + (1/2) log|I + Lambda'Z'WZ Lambda| + Q(b) / (2 s) + n lambda P(b),
  # is continuously differentiable (the minimizer moves continuously), with gradient the partial derivative at the
  # minimizer (envelope theorem; pmm_profile). One evaluation: coordinate descent at the current residual variance
  # finds the pattern (active set, signs, MCP/SCAD piece); on the pattern the penalty is quadratic and (b, s) have a
  # closed form (pmm_profile); coordinate descent at the new s confirms the pattern or the two repeat. F is minimized
  # by newton_box, whose Hessian carries over from the previous penalty (the profile changes little along the path).
  Hcar <- new.env(parent = emptyenv()); Hcar$H <- NULL
  solve_lmm <- function(lam, b, psi, s, maxit = 100L) {
    cur <- new.env(parent = emptyenv()); cur$b <- b; cur$s <- s
    ev_at <- function(q) {
      th <- map$theta(q)
      ok <- tryCatch({ pmm_set_theta(pm, Tlist(th)); TRUE }, error = function(e) FALSE)
      if (!ok) return(list(F = Inf, grad = rep(NA_real_, length(th))))
      bb <- cur$b; ss <- cur$s; key <- ""
      for (k in 1:30) {
        cdr <- pmm_cd(pm, lam, pfs, alpha, gam, pcode, bb, ss, thresh, maxit_cd)
        pt <- pattern(cdr$beta, lam)
        if (k > 1 && identical(pt$key, key)) break       # the pattern holds at the new residual variance
        r <- pmm_profile(pm, th, pt$A - 1L, pt$D, pt$e, sfix, ss, TRUE); key <- pt$key
        if (sfix > 0) { bb <- cdr$beta; break }
        if (pt$inside(r$beta)) { bb <- numeric(p); bb[pt$A] <- r$beta; ss <- r$s }
        else { bb <- cdr$beta; ss <- pmm_profile(pm, th, pt$A - 1L, pt$D, pt$e, ss, ss, FALSE)$Q / n
          key <- "" }
      }
      cur$b <- bb; cur$s <- ss
      list(F = r$F + n * pt$const, grad = r$grad, beta = bb, s = ss, cd = cdr, pattern = pt)
    }
    memo <- new.env(parent = emptyenv())
    ev <- function(q) { if (!identical(memo$q, q)) { memo$q <- q; memo$r <- ev_at(q) }; memo$r }
    rl <- n * lam * rpen
    fn <- function(qq) { ps <- psi_of(qq); ev(ps)$F + sum(rl[selc] * qq[selc]) }
    gr <- function(qq) { ps <- psi_of(qq); g <- ev(ps)$grad; g <- if (map$identity) g else drop(crossprod(map$jac(ps), g))
      if (length(selc)) g[selc] <- g[selc] / (2 * ps[selc]) + rl[selc]; g }
    o <- newton_box(fn, gr, q_of(psi), lowq, map$upper, Hcar$H, maxit = maxit, probe = maxit > 2L)
    if (all(is.finite(o$H))) Hcar$H <- o$H
    if (isTRUE(getOption("omnireg.pmm.trace"))) cat(sprintf("  newton: evals %d iterations %d fd %d\n", o$evals, o$iterations, o$fd))
    ps <- psi_of(o$par); ps[selc][o$par[selc] <= 0] <- 0
    r <- ev(psi_of(o$par))
    # leave the engine's factors at the solution (the BLUPs read them)
    pmm_set_theta(pm, Tlist(map$theta(ps)))
    list(beta = r$beta, psi = ps, s = r$s, grad = r$cd$grad, rounds = o$evals, pattern = r$pattern, exact = maxit > 2L)
  }
  # one penalty: PQL updates of the working response around the exact working-model solution (one pass for gaussian)
  solve_at <- function(lam, st) {
    b <- st$beta; psi <- st$psi; s <- st$s; Zb <- st$Zb
    db <- dp <- Inf
    for (it in seq_len(if (glmm) 200L else 1L)) {
      if (glmm) { wk <- work(pmm_xb(pm, b) + off + Zb); pmm_set_weights(pm, wk$w); ycur <<- wk$z; pmm_set_y(pm, wk$z) }
      # while the working response still moves, one or two Newton steps in the covariance parameters per update (an
      # inexact inner solve); exact once it settles, so the fixed point is the exact PQL solution
      sl <- solve_lmm(lam, b, psi, s, maxit = if (glmm && (db > 1e-5 || dp > 1e-4)) 2L else 100L)
      Zn <- if (glmm) pmm_blup(pm, nlev, sl$beta, TRUE)$Zb else Zb
      db <- max(abs(sl$beta - b)) / (1 + max(abs(b))); dp <- max(c(0, abs(sl$psi - psi)))
      b <- sl$beta; psi <- sl$psi; s <- sl$s; Zb <- Zn
      if (isTRUE(getOption("omnireg.pmm.trace"))) cat(sprintf("lam %.4g it %d evals %d db %.3g dp %.3g\n", lam, it, sl$rounds, db, dp))
      if (glmm && db < 1e-10 && dp < 1e-8 && sl$exact) break
    }
    list(beta = b, psi = psi, s = s, Zb = Zb, grad = sl$grad, pattern = sl$pattern)
  }
  # final quantities at a solution: deviance (exact for gaussian, Laplace for GLMMs), factors, random effects
  finish <- function(sol) {
    th <- map$theta(sol$psi); Tl <- Tlist(th)
    if (glmm) { wk <- work(pmm_xb(pm, sol$beta) + off + sol$Zb); pmm_set_weights(pm, wk$w); ycur <<- wk$z; pmm_set_y(pm, wk$z) }
    pmm_set_theta(pm, Tl)
    bb <- pmm_blup(pm, nlev, sol$beta, FALSE)$b
    dev <- if (!glmm) {
      pr <- pmm_profile(pm, th, sol$pattern$A - 1L, sol$pattern$D, sol$pattern$e, sol$s, sol$s, FALSE)
      n * log(2 * pi * sol$s) + pr$logdet + pr$Q / sol$s - sum(log(pw))
    } else {
      # Laplace deviance at the mode: -2 log f(y | eta) + log|I + Lambda'Z'WZ Lambda| + |u|^2
      eta <- pmm_xb(pm, sol$beta) + off + sol$Zb; mu <- famf$linkinv(eta)
      ll <- if (fname == "binomial") sum(pw * ifelse(y > 0, y * log(mu), 0) + pw * ifelse(y < 1, (1 - y) * log1p(-mu), 0))
            else sum(pw * stats::dpois(y, mu, log = TRUE))
      lp <- pmm_laplace(pm, sol$beta)
      -2 * ll + lp$logdet + lp$uu
    }
    list(beta = sol$beta, T = Tl, sigma = sqrt(sol$s), b = bb, deviance = dev, psi = sol$psi)
  }
  # adaptive lasso: weights from the unpenalized mixed-model fit (lambda = 0), ridge-stabilized when p >= n
  s_init <- if (glmm) 1 else stats::var(y - off) / 2
  st0 <- list(beta = numeric(p), psi = map$start, s = s_init, Zb = numeric(n))
  if (glmm && length(ic)) st0$beta[ic] <- famf$linkfun(if (fname == "binomial") min(max(mean(y), 0.01), 0.99) else max(mean(y), 0.01))
  if (!is.null(pen$adaptive)) {
    b_init <- if (!is.null(pen$adaptive$weights)) pen$adaptive$weights * sdx[pen_cols] else {
      keep <- list(pfs, alpha, pcode)
      if (n > p) { pfs <- pf * 0; lam0 <- 0 } else { pfs <- scale_pf(pf); alpha <- 0; pcode <- 0L; lam0 <- 1e-3 }
      si <- solve_at(lam0, st0)
      pfs <- keep[[1]]; alpha <- keep[[2]]; pcode <- keep[[3]]
      si$beta[pen_cols] }
    pf[pen_cols] <- 1 / pmax(abs(b_init), 1e-10)^pen$adaptive$power
    if (!is.null(pen$penalty.factor)) pf[pen_cols] <- pf[pen_cols] * pen$penalty.factor
    pfs <- scale_pf(pf)
  }
  if (length(selc)) {
    keep <- list(pfs, alpha, pcode); pfs <- pf * 0
    s_un <- solve_at(0, st0); pfs <- keep[[1]]; alpha <- keep[[2]]; pcode <- keep[[3]]
    rpen[selc] <- (pen$ranef.factor %||% 1) / pmax(s_un$psi[selc]^2, 1e-10)^(pen$adaptive$power %||% 1)
  }
  # start: the unpenalized columns only; the largest penalty is where every penalized coefficient stays at zero
  rsave <- rpen; rpen <- rpen * 0
  st <- solve_at(1e10, st0); rpen <- rsave
  ok <- pfs > 0
  lam_max <- max(abs(st$grad[ok]) / pfs[ok]) / max(alpha, 1e-3) / st$s
  nl <- pen$nlambda %||% 50
  lam <- if (!is.null(pen[["lambda"]])) sort(pen[["lambda"]], decreasing = TRUE) else
    lam_max * exp(seq(0, log(pen$lambda.min.ratio %||% (if (n < p) 0.05 else 0.01)), length.out = nl))
  sols <- vector("list", length(lam))
  for (k in seq_along(lam)) { st <- solve_at(lam[k], st); sols[[k]] <- finish(st) }
  B <- vapply(sols, function(s) s$beta / sdx, numeric(p)); if (!is.matrix(B)) B <- matrix(B, nrow = p)
  dimnames(B) <- list(cn, paste0("s", seq_along(lam) - 1L))
  df <- colSums(abs(B[pen_cols, , drop = FALSE]) > 0) + length(ic)
  nz_re <- vapply(sols, function(s) sum(s$psi[selc] > 0), 0)
  npsi <- length(map$start) - length(selc) + nz_re + (!glmm)
  dev <- vapply(sols, `[[`, 0, "deviance")
  tab <- data.frame(lambda = lam, df = df, deviance = dev, aic = dev + 2 * (df + npsi), bic = dev + log(n) * (df + npsi))
  if (length(selc)) tab$ranef <- nz_re
  # relaxed fits (the unpenalized fit on each support of the path); with random-effect selection the information
  # criteria use them and the selected support is reported by its relaxed fit
  relax <- if (is.null(pen$relax)) length(selc) > 0 else isTRUE(pen$relax)
  if (relax && glmm) stop("relaxed fits: not available with PQL; use the Laplace fit (pql = FALSE)")
  if (relax) {
    # candidates: every pair of a fixed-effect support and a random-effect support met on the path
    fkey <- vapply(sols, function(s) paste(which(s$beta != 0), collapse = ","), "")
    rkey <- vapply(sols, function(s) paste(which(s$psi[selc] > 0), collapse = ","), "")
    cand <- if (length(selc)) expand.grid(f = unique(fkey), r = unique(rkey), stringsAsFactors = FALSE)
            else unique(data.frame(f = fkey, r = rkey, stringsAsFactors = FALSE))
    ints <- function(k) if (nzchar(k)) as.integer(strsplit(k, ",")[[1]]) else integer(0)
    psi_un <- if (length(selc)) s_un$psi else NULL
    rfit <- vector("list", nrow(cand)); keep <- list(pfs, rpen, alpha, pcode); Hkeep <- Hcar$H
    for (i in seq_len(nrow(cand))) {
      fa <- ints(cand$f[i]); ra <- selc[ints(cand$r[i])]; s0 <- sols[[which(fkey == cand$f[i])[1]]]
      pfs <- ifelse(seq_len(p) %in% fa | keep[[1]] == 0, 0, 1e30); rpen <- numeric(length(keep[[2]])); rpen[setdiff(selc, ra)] <- 1e30
      alpha <- 1; pcode <- 0L; ps0 <- s0$psi; ps0[setdiff(selc, ra)] <- 0
      if (length(ra)) ps0[ra] <- ifelse(ps0[ra] > 0, ps0[ra], pmax(psi_un[ra], 1e-2))
      b0 <- s0$beta; b0[setdiff(seq_len(p), fa)] <- 0
      Hcar$H <- NULL
      rfit[[i]] <- finish(solve_at(1, list(beta = b0, psi = ps0, s = s0$sigma^2, Zb = numeric(n))))
      cand$df[i] <- length(fa) + length(map$start) - length(selc) + length(ra) + (!glmm)
    }
    pfs <- keep[[1]]; rpen <- keep[[2]]; alpha <- keep[[3]]; pcode <- keep[[4]]; Hcar$H <- Hkeep
    cand$deviance <- vapply(rfit, `[[`, 0, "deviance")
    cand$aic <- cand$deviance + 2 * cand$df; cand$bic <- cand$deviance + log(n) * cand$df
    ci <- match(paste(fkey, rkey), paste(cand$f, cand$r))
    tab$deviance_relaxed <- cand$deviance[ci]; tab$aic <- cand$aic[ci]; tab$bic <- cand$bic[ci]
  }
  tune <- as_reg_tune(tune)
  method <- if (tune$method %in% c("auto", "oconnell")) "bic" else tune$method
  if (method == "cv") {
    if (glmm) stop("penalized GLMMs: tune by information criteria (reg_tune(\"bic\") or \"aic\")")
    K <- tune$nfolds %||% 5
    fold <- if (!is.null(tune$foldid)) tune$foldid[mf$rows] else sample(rep_len(seq_len(K), nb))[bl + 1L]
    cvl <- matrix(NA_real_, length(lam), max(fold))
    for (f in sort(unique(fold))) {
      tr <- fold != f
      sub <- fit_penalized_mm(formula, data[mf$rows[tr], , drop = FALSE], family, utils::modifyList(pen, list(lambda = lam)),
                              reg_tune("none"), if (is.null(mf$weights)) NULL else pw[tr], if (is.null(mf$offset)) NULL else off[tr], contrasts, cl, env)
      # held-out marginal deviance of whole blocks under each fitted model
      te <- which(!tr); blt <- as.integer(factor(bl[te])) - 1L; nbt <- max(blt) + 1L
      cvl[, f] <- vapply(seq_along(lam), function(k) {
        s <- sub$solutions[[k]]
        whk <- pmm_whiten(blt, nbt, lapply(codes, `[`, te), lapply(Xt, function(m) m[te, , drop = FALSE]), s$T, nlev, sqrt(pw[te]),
                          X[te, , drop = FALSE], y[te] - off[te])
        r <- whk$y - drop(whk$X %*% sub$path_coef[, k]); s2 <- s$sigma^2
        length(te) * log(2 * pi * s2) + whk$logdet - sum(log(pw[te])) + sum(r^2) / s2 }, 0)
    }
    tab$cv <- rowSums(cvl) / n
    sel <- if (identical(tune$rule, "1se")) { se <- apply(cvl, 1, stats::sd) / sqrt(ncol(cvl)) * ncol(cvl) / n; m <- which.min(tab$cv); which(tab$cv <= tab$cv[m] + se[m])[1] } else which.min(tab$cv)
  } else if (method == "none") sel <- if (length(lam) == 1) 1L else NA_integer_
  else if (relax && method %in% c("aic", "bic")) {
    best <- which.min(cand[[method]]); cand$selected <- seq_len(nrow(cand)) == best
    sel <- which(fkey == cand$f[best] & rkey == cand$r[best])[1]; if (is.na(sel)) sel <- which(fkey == cand$f[best])[1]
  } else sel <- which.min(tab[[method]])
  out <- list(call = cl, formula = formula, family = fname, link = family$link, penalty = pen, tune = method, path = tab, path_coef = B,
              solutions = sols, selected = sel, nobs = n, nblock = nb, map = map, groups = vapply(re, `[[`, "", "group"),
              re_names = lapply(re, function(r) colnames(r$Xt)), levels = lapply(re, `[[`, "levels"), kk = kk, offs = offs,
              re_spec = lapply(re, function(r) list(group_expr = r$group_expr, lhs = r$lhs, lhs_info = r$lhs_info)),
              y = y, offset = off, prior_weights = pw,
              weights_used = list(fixed = stats::setNames(pfs / sdx * sdx, cn), ranef = if (length(selc)) stats::setNames(rpen[selc], map$names[selc]) else NULL,
                                  sdx = sdx, sel = selc),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, fixed_formula = mf$fixed_formula, env = mf$env))
  out$relaxed <- relax; if (relax) out$supports <- cand
  if (!is.na(sel)) {
    s <- if (relax) rfit[[if (method %in% c("aic", "bic")) best else ci[sel]]] else sols[[sel]]
    out$beta <- if (relax) stats::setNames(s$beta / sdx, cn) else B[, sel]; out$lambda <- lam[sel]; out$sigma <- s$sigma
    if (relax) out$relaxed_solution <- s
    out$varcor <- lapply(seq_along(re), function(t) { S <- s$sigma^2 * tcrossprod(s$T[[t]]); dimnames(S) <- list(colnames(re[[t]]$Xt), colnames(re[[t]]$Xt)); S })
    names(out$varcor) <- out$groups
    out$ranef <- lapply(seq_along(re), function(t) matrix(s$b[offs[t] + seq_len(kk[t] * nlev[t])], ncol = kk[t], byrow = TRUE,
                                                          dimnames = list(re[[t]]$levels, colnames(re[[t]]$Xt))))
    names(out$ranef) <- out$groups
    out$logLik <- -s$deviance / 2
    out$df <- tab$df[sel] + npsi[sel]
    out$fixed.predictors <- drop(X %*% out$beta) + off
    out$linear.predictors <- out$fixed.predictors + pmm_blup_sum(out, re)
  }
  class(out) <- "reg_penmm"
  out
}

# Bounded Newton minimization for a few smooth parameters. The Hessian is H0 when given (carried from the previous
# problem), else forward differences of the gradient; it is refreshed by differences whenever a step needed
# backtracking or cut the gradient by less than ten times, and BFGS-updated otherwise. Steps are saddle-free (absolute
# eigenvalues), limited by a trust radius on the relative change of each coordinate, projected on the bounds
# (coordinates on a bound with the gradient pointing out held there), and accepted by Armijo backtracking; below the
# rounding of the objective, a step is accepted when it lowers the gradient. A coordinate that ends on a lower bound is
# probed inside (as opt_ai does): a better point there restarts the iteration. Stops when the Newton step is below
# 1e-10 (relative) in every coordinate, or when backtracking has shrunk the trust radius below 1e-7 (the iterate is
# against the edge of the objective's domain, where the caller changes the problem).
newton_box <- function(fn, gr, x, lower, upper, H0 = NULL, maxit = 100L, probe = TRUE) {
  d <- length(x); ne <- 0L; nfd <- 0L
  F <- function(z) { ne <<- ne + 1L; v <- fn(z); if (is.finite(v)) v else Inf }
  fdH <- function(x, g) { nfd <<- nfd + 1L; H <- matrix(0, d, d)
    for (j in seq_len(d)) { h <- 1e-6 * max(1, abs(x[j])); hj <- numeric(d) + NA
      for (sg in c(1, -1)) { xj <- x; xj[j] <- x[j] + sg * h
        if (xj[j] < lower[j] || xj[j] > upper[j] || !is.finite(F(xj))) next
        hj <- (gr(xj) - g) / (xj[j] - x[j]); break }
      H[, j] <- if (all(is.finite(hj))) hj else { v <- numeric(d); v[j] <- 1; v } }
    (H + t(H)) / 2 }
  bfgs <- function(H, sv, yv) { if (sum(sv * yv) > 1e-12 * sqrt(sum(sv^2) * sum(yv^2))) {
    Hs <- drop(H %*% sv); H - tcrossprod(Hs) / sum(sv * Hs) + tcrossprod(yv) / sum(sv * yv) } else H }
  tr <- isTRUE(getOption("omnireg.newton.trace"))
  f <- F(x); g <- gr(x)
  if (!is.finite(f)) return(list(par = x, value = f, H = H0, evals = ne, iterations = 0L, fd = nfd))
  warm <- !is.null(H0) && all(dim(H0) == d) && all(is.finite(H0))
  H <- if (warm) H0 else fdH(x, g)
  r <- if (warm) 1 else 0.25; fresh <- !warm; it <- 0L
  while (it < maxit) {
    it <- it + 1L
    free <- !((x <= lower & g > 0) | (x >= upper & g < 0))
    if (!any(free)) break
    e <- eigen(H[free, free, drop = FALSE], symmetric = TRUE)
    ev <- pmax(abs(e$values), 1e-10 * max(abs(e$values), 1e-300))
    step <- numeric(d); step[free] <- -drop(e$vectors %*% (crossprod(e$vectors, g[free]) / ev))
    rel <- max(abs(step) / pmax(1, abs(x))); capped <- rel > r; if (capped) step <- step * (r / rel)
    step <- pmin(pmax(x + step, lower), upper) - x
    if (sum(g * step) >= 0) {             # projection spoiled the direction: the projected gradient, scaled by the curvature
      step <- numeric(d); step[free] <- -g[free] / max(abs(diag(H)[free]), 1e-300)
      rel <- max(abs(step) / pmax(1, abs(x))); if (rel > r) step <- step * (r / rel)
      step <- pmin(pmax(x + step, lower), upper) - x
    }
    if (tr) cat(sprintf("   it %d f %.12g r %.3g x %s g %s step %s\n", it, f, r, paste(signif(x, 5), collapse = ","), paste(signif(g, 3), collapse = ","), paste(signif(step, 3), collapse = ",")))
    if (max(abs(step) / (1 + abs(x))) < 1e-10) break
    if (-sum(g * step) < 1e-10 * (1 + abs(f))) {
      # the predicted decrease is below the rounding of the objective: accept the full step on the gradient instead
      xn <- x + step; fn_new <- F(xn); gn <- gr(xn)
      if (!is.finite(fn_new) || !(max(abs(gn[free])) < max(abs(g[free])))) break
      H <- bfgs(H, xn - x, gn - g); x <- xn; f <- min(f, fn_new); g <- gn
      next
    }
    t <- 1; ok <- FALSE
    for (bt in 1:40) {
      xn <- pmin(pmax(x + t * step, lower), upper); fn_new <- F(xn)
      if (fn_new <= f + 1e-4 * sum(g * (xn - x))) { ok <- TRUE; break }
      t <- t / 2
    }
    if (!ok) {
      if (fresh) break
      H <- fdH(x, g); fresh <- TRUE; r <- r / 4; next
    }
    gn <- gr(xn); if (!all(is.finite(gn))) break
    sv <- xn - x; yv <- gn - g
    r <- if (t == 1) { if (capped) min(4 * r, 10) else r } else t * r
    slow <- t < 1 || max(abs(gn[free])) > 0.1 * max(abs(g[free]))
    x <- xn; f <- fn_new; g <- gn; fresh <- FALSE
    if (slow && max(abs(sv) / (1 + abs(x))) > 1e-7) { H <- fdH(x, g); fresh <- TRUE } else H <- bfgs(H, sv, yv)
    if (r < 1e-7) break                    # stalled against the edge of the domain (the caller's region): stop here
  }
  if (probe) {
    held <- which(is.finite(lower) & x <= lower & g >= 0)
    best <- NULL; fb <- f
    for (j in held) {
      # just inside the bound: a gradient pointing in (zero at the bound by symmetry, negative curvature) starts there
      xj <- x; xj[j] <- lower[j] + 1e-4 * max(1, abs(lower[j])); v <- F(xj)
      if (is.finite(v) && (gr(xj)[j] < 0 || v < fb)) { if (is.null(best) || v < fb) { fb <- min(fb, v); best <- xj } }
      for (cc in c(0.05, 0.3, 1)) { xj <- x; xj[j] <- lower[j] + cc * max(1, abs(lower[j])); v <- F(xj); if (v < fb - 1e-10 * (1 + abs(fb))) { fb <- v; best <- xj } }
    }
    if (!is.null(best)) { o <- newton_box(fn, gr, best, lower, upper, NULL, maxit, probe = FALSE)
      if (o$value < f) return(list(par = o$par, value = o$value, H = o$H, evals = ne + o$evals, iterations = it + o$iterations, fd = nfd + o$fd)) }
  }
  list(par = x, value = f, H = H, evals = ne, iterations = it, fd = nfd)
}

#' @export
print.reg_penmm <- function(x, digits = 4, ...) {
  cat(sprintf("Penalized %s mixed model (%s penalty%s%s)\n", if (x$family == "gaussian") "linear" else paste0("generalized linear (", x$family, if (identical(x$method, "laplace")) ", Laplace" else ", PQL", ")"),
              trimws(pen_label(x$penalty)), if (!is.null(x$weights_used$ranef)) " with random-effect selection" else "",
              if (is.na(x$selected)) "" else sprintf(", %s-selected lambda = %s", toupper(x$tune), format(signif(x$lambda, digits)))))
  cat(sprintf("%d observations%s; random effects by %s\n", x$nobs, if (is.na(x$nblock)) "" else sprintf(" in %d independent blocks", x$nblock), paste(unique(x$groups), collapse = ", ")))
  if (isTRUE(x$relaxed) && !is.na(x$selected)) cat("Estimates: the unpenalized refit on the selected support (relaxed)\n")
  if (is.na(x$selected)) { cat("Path of", nrow(x$path), "penalties (no penalty selected)\n"); return(invisible(x)) }
  b <- x$beta; nz <- b != 0
  cat("\nFixed effects (", sum(nz), " of ", length(b), " nonzero):\n", sep = "")
  print(round(b[nz], digits))
  cat("\nRandom effects:\n")
  for (g in seq_along(x$varcor)) { cat(" ", names(x$varcor)[g], ": SD ", paste(format(signif(sqrt(diag(x$varcor[[g]])), digits)), collapse = ", "), "\n", sep = "") }
  if (x$family == "gaussian") cat("  Residual SD:", format(signif(x$sigma, digits)), "\n")
  invisible(x)
}

# Z b for the rows of a fitted model's random-effects terms
pmm_blup_sum <- function(object, re) {
  out <- 0
  for (t in seq_along(re)) { B <- object$ranef[[t]]; out <- out + rowSums(re[[t]]$Xt * B[re[[t]]$codes + 1L, , drop = FALSE]) }
  out
}

# design rows of new data: the fixed-effects columns, and each random-effects term's columns and levels (NA: unseen)
pmm_newdesign <- function(object, newdata) {
  tt <- stats::delete.response(object$frame$terms)
  mf <- stats::model.frame(tt, newdata, xlev = object$frame$xlevels, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf, contrasts.arg = object$frame$contrasts)
  re <- lapply(seq_along(object$re_spec), function(t) {
    sp <- object$re_spec[[t]]; nd <- nrow(newdata)
    xt <- if (is.null(sp$lhs_info)) matrix(1, nd, 1) else {
      mfl <- stats::model.frame(stats::delete.response(sp$lhs_info$terms), newdata, xlev = sp$lhs_info$xlevels, na.action = stats::na.pass)
      stats::model.matrix(stats::delete.response(sp$lhs_info$terms), mfl, contrasts.arg = sp$lhs_info$contrasts) }
    list(Xt = unname(xt), level = match(group_labels(sp$group_expr, newdata), object$levels[[t]]))
  })
  list(X = X, re = re)
}

#' Predictions from a penalized mixed model
#'
#' @param object a `reg_penmm` fit (from [reg()] with random-effects terms and a penalty).
#' @param newdata optional data frame; the fitted rows when missing.
#' @param type `"link"` (linear predictor) or `"response"`.
#' @param re.form `NULL` (the default) adds the predicted random effects, zero for levels not in the fit; `NA` or
#'   `~0` gives the population-level prediction.
#' @param lambda optional penalty from the path (nearest one used); the selected penalty by default. With `lambda`,
#'   the random effects are those of that solution.
#' @param newoffset offset for `newdata`.
#' @param ... unused.
#' @return A numeric vector.
#' @export
predict.reg_penmm <- function(object, newdata = NULL, type = c("link", "response"), re.form = NULL, lambda = NULL, newoffset = NULL, ...) {
  type <- match.arg(type)
  k <- if (is.null(lambda)) object$selected else which.min(abs(object$path$lambda - lambda))
  if (is.na(k)) stop("no penalty selected: give lambda")
  b <- object$path_coef[, k]; sol <- object$solutions[[k]]
  if (is.null(lambda) && isTRUE(object$relaxed)) { b <- object$beta; sol <- object$relaxed_solution }
  pop <- !is.null(re.form) && (identical(re.form, NA) || (inherits(re.form, "formula") && identical(deparse(re.form[[length(re.form)]]), "0")))
  if (is.null(newdata)) {
    if (k != object$selected) stop("for another lambda give newdata")
    eta <- if (pop) object$fixed.predictors else object$linear.predictors
  } else {
    nd <- pmm_newdesign(object, newdata)
    eta <- drop(nd$X %*% b) + (if (is.null(newoffset)) 0 else newoffset)
    if (!pop) eta <- eta + pmm_ranef_rows(object, sol, nd$re)
  }
  if (type == "link" || object$family == "gaussian") return(eta)
  if (object$family == "binomial") stats::plogis(eta) else exp(eta)
}

# Z b at a solution's random effects for new rows (levels not in the fit contribute zero)
pmm_ranef_rows <- function(object, sol, re) {
  kk <- object$kk; offs <- object$offs; out <- 0
  for (t in seq_along(kk)) {
    nl <- length(object$levels[[t]]); B <- matrix(sol$b[offs[t] + seq_len(kk[t] * nl)], ncol = kk[t], byrow = TRUE)
    lv <- re[[t]]$level; ok <- !is.na(lv); v <- numeric(length(lv))
    v[ok] <- rowSums(re[[t]]$Xt[ok, , drop = FALSE] * B[lv[ok], , drop = FALSE]); out <- out + v
  }
  out
}

#' @export
fitted.reg_penmm <- function(object, ...) predict.reg_penmm(object, type = "response")
#' @export
residuals.reg_penmm <- function(object, type = c("response", "pearson"), ...) {
  type <- match.arg(type); mu <- fitted.reg_penmm(object); r <- object$y - mu
  if (type == "response") return(r)
  v <- switch(object$family, gaussian = object$sigma^2, binomial = mu * (1 - mu), poisson = mu)
  r / sqrt(v / object$prior_weights)
}
#' @export
logLik.reg_penmm <- function(object, ...) structure(object$logLik, df = object$df, nobs = object$nobs, class = "logLik")
#' @export
nobs.reg_penmm <- function(object, ...) object$nobs
#' @export
ranef.reg_penmm <- function(object, ...) object$ranef
#' @export
VarCorr.reg_penmm <- function(x, sigma = 1, ...) x$varcor

#' @export
coef.reg_penmm <- function(object, lambda = NULL, ...) {
  if (is.null(lambda)) { if (is.na(object$selected)) return(object$path_coef); return(object$beta) }
  k <- vapply(lambda, function(l) which.min(abs(object$path$lambda - l)), 0L)
  object$path_coef[, k, drop = length(k) > 1]
}

#' @export
plot.reg_penmm <- function(x, ...) {
  B <- x$path_coef; ic <- rownames(B) == "(Intercept)"; B <- B[!ic, , drop = FALSE]
  df <- data.frame(loglam = rep(log(x$path$lambda), each = nrow(B)), coef = as.vector(B), term = rep(rownames(B), ncol(B)))
  g <- ggplot2::ggplot(df, ggplot2::aes(.data$loglam, .data$coef, group = .data$term, colour = .data$term)) + ggplot2::geom_line() +
    ggplot2::labs(x = "log(lambda)", y = "coefficient", colour = NULL) + ggplot2::theme_minimal()
  if (!is.na(x$selected)) g <- g + ggplot2::geom_vline(xintercept = log(x$lambda), linetype = 2)
  g
}

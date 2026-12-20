# ---------------------------------------------------------------------------------------------
# Joint models for longitudinal and time-to-event data (shared random effects; Rizopoulos 2012): a linear mixed
# model for the marker and a proportional hazards model whose log hazard depends on the marker's current value
# (and/or slope). Maximum likelihood with a Gauss-Hermite rule centred and scaled at each subject's posterior.
# ---------------------------------------------------------------------------------------------

gauss_legendre <- function(K) {
  k <- seq_len(K - 1); J <- matrix(0, K, K); J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- k / sqrt(4 * k^2 - 1)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = 2 * e$vectors[1, ]^2)
}

#' Joint model of a longitudinal marker and a time to event
#'
#' Shared-random-effects joint model: the longitudinal model is a fitted Gaussian linear mixed model (`reg()`, one
#' random-effects term grouped by subject), and the hazard is h_i(t) = h0(t) exp(W_i gamma + alpha m_i(t)), where
#' m_i(t) is the subject's true marker value at t (fixed plus random part of the mixed model; with
#' `association = "slope"` its time derivative, with "both" the two). The baseline hazard is piecewise constant (knots
#' at quantiles of the event times, as JM) or Weibull. The marginal likelihood integrates the random effects with a
#' Gauss-Hermite rule centred and scaled at each subject's posterior (re-centred at the joint fit until the likelihood
#' settles) and the cumulative hazard with Gauss-Legendre points on each baseline interval; gradients are analytic.
#' @param long fitted longitudinal model: Gaussian LMM from `reg()` with one random-effects term (subject)
#' @param surv survival formula `Surv(time, status) ~ baseline covariates`
#' @param data_surv one row per subject, with the subject identifier
#' @param id name of the subject identifier (the grouping variable of the mixed model)
#' @param time name of the time variable in the longitudinal model
#' @param association "value", "slope" or "both"
#' @param baseline "pwexp" (piecewise constant) or "weibull"
#' @param knots number of internal knots of the piecewise-constant baseline
#' @param nK Gauss-Hermite nodes per random-effect dimension (default 15, 9, 7 for 1, 2, 3+ dimensions)
#' @param nGL Gauss-Legendre points per baseline interval
#' @param level confidence level
#' @export
reg_joint <- function(long, surv, data_surv, id, time, association = c("value", "slope", "both"), baseline = c("pwexp", "weibull"),
                      knots = 6, nK = NULL, nGL = 15, level = 0.95) {
  association <- match.arg(association); baseline <- match.arg(baseline); t0 <- Sys.time()
  if (!identical(long$type, "lmm") || long$family$family != "gaussian" || length(long$re) != 1 || !is.null(long$rs) || !is.null(long$weights))
    stop("reg_joint(): the longitudinal model is a Gaussian LMM with one random-effects term and no weights or residual structures")
  if (any(long$offset != 0)) stop("reg_joint(): longitudinal models with offsets are not available")
  re <- long$re[[1]]; if (re$group != id) stop("reg_joint(): the random-effects term must be grouped by '", id, "'")
  # longitudinal pieces sorted by subject
  codes <- long$re_codes[[1]]; ord <- order(codes, seq_along(codes))
  X <- long$X[ord, , drop = FALSE]; y <- long$y[ord]; Z <- long$re_Xt[[1]][ord, , drop = FALSE]; grp <- codes[ord]
  lev <- re$levels; N <- length(lev); p <- ncol(X); q <- ncol(Z)
  lstart <- as.integer(c(0, cumsum(tabulate(grp + 1L, N))))
  ldat <- long$frame$data_orig[long$frame$rows, , drop = FALSE][ord, , drop = FALSE]
  base <- ldat[lstart[-(N + 1)] + 1, , drop = FALSE]
  # survival data
  ds <- as.data.frame(data_surv); m <- match(lev, as.character(ds[[id]]))
  if (anyNA(m)) stop("reg_joint(): ", sum(is.na(m)), " subjects of the longitudinal model are missing from data_surv")
  ds <- ds[m, , drop = FALSE]
  mfs <- stats::model.frame(surv, ds, na.action = stats::na.fail); S <- stats::model.response(mfs)
  Tm <- S[, 1]; dl <- S[, 2]
  W <- stats::model.matrix(surv, mfs); W <- W[, colnames(W) != "(Intercept)", drop = FALSE]
  if (any(ldat[[time]] > Tm[grp + 1] + 1e-8)) warning("reg_joint(): some measurements are after the subject's event or censoring time")
  # baseline intervals and Gauss-Legendre points
  kn <- if (baseline == "pwexp") c(0, if (knots > 0) unique(stats::quantile(Tm[dl == 1], seq(0, 1, length.out = knots + 2)[-c(1, knots + 2)], names = FALSE)), max(Tm) + 1)
        else c(0, stats::quantile(Tm, c(0.25, 0.5, 0.75), names = FALSE), max(Tm) + 1)
  gl <- gauss_legendre(nGL)
  pts <- lapply(seq_len(N), function(i) {
    a <- kn[-length(kn)]; b <- pmin(kn[-1], Tm[i]); k <- which(b > a)
    list(s = as.numeric(outer(gl$x, (b[k] - a[k]) / 2) + rep((a[k] + b[k]) / 2, each = nGL)), w = as.numeric(outer(gl$w, (b[k] - a[k]) / 2)), piece = rep(k, each = nGL)) })
  nqi <- vapply(pts, function(z) length(z$s), 0L); qstart <- as.integer(c(0, cumsum(nqi)))
  sq <- unlist(lapply(pts, `[[`, "s")); wq <- unlist(lapply(pts, `[[`, "w")); pq <- unlist(lapply(pts, `[[`, "piece")); iq <- rep(seq_len(N), nqi)
  pieceT <- findInterval(Tm, kn, left.open = TRUE, rightmost.closed = TRUE); pieceT[pieceT < 1] <- 1
  # designs of the marker at the quadrature points and at the event times (and their time derivatives)
  des <- function(rows, tt) { nd <- base[rows, , drop = FALSE]; nd[[time]] <- tt
    list(X = fixed_design(long, nd)$X, Z = re_design(long, nd, which = 1)[[1]]$Xt) }
  dd <- function(rows, tt) { h <- 1e-5 * pmax(1, abs(tt)); a <- des(rows, tt + h); b <- des(rows, pmax(tt - h, 0)); dt <- tt + h - pmax(tt - h, 0)
    list(X = (a$X - b$X) / dt, Z = (a$Z - b$Z) / dt) }
  dQ <- des(iq, sq); dT <- des(seq_len(N), Tm)
  slope <- association != "value"; val <- association != "slope"
  dQd <- if (slope) dd(iq, sq) else list(X = matrix(0, length(sq), p), Z = matrix(0, length(sq), q))
  dTd <- if (slope) dd(seq_len(N), Tm) else list(X = matrix(0, N, p), Z = matrix(0, N, q))
  # Gauss-Hermite nodes on the standard-normal scale
  if (is.null(nK)) nK <- c(15L, 9L, 7L)[min(q, 3)]
  g1 <- gh_normal(nK); nodes <- as.matrix(expand.grid(rep(list(g1$z), q))); wk <- Reduce(`*`, expand.grid(rep(list(g1$w), q)))
  lw <- log(wk) + 0.5 * rowSums(nodes^2) + 0.5 * q * log(2 * pi)
  nb <- if (baseline == "pwexp") length(kn) - 1 else 2L
  r <- ncol(W); na <- if (association == "both") 2L else 1L
  ix <- list(beta = seq_len(p), ls = p + 1, L = p + 1 + seq_len(q * (q + 1) / 2)); o <- p + 1 + q * (q + 1) / 2
  ix$gamma <- o + seq_len(r); o <- o + r; ix$alpha <- o + seq_len(na); o <- o + na; ix$base <- o + seq_len(nb)
  unpack <- function(th) { L <- matrix(0, q, q); L[lower.tri(L, diag = TRUE)] <- th[ix$L]; diag(L) <- exp(diag(L))
    a <- th[ix$alpha]; list(beta = th[ix$beta], sigma = exp(th[ix$ls]), L = L, gamma = th[ix$gamma],
                             a1 = if (val) a[1] else 0, a2 = if (slope) a[na] else 0, base = th[ix$base]) }
  logh0 <- function(u, s, piece) if (baseline == "pwexp") u$base[piece] else u$base[1] + u$base[2] + (exp(u$base[2]) - 1) * log(s)
  Wg <- function(u) if (r) drop(W %*% u$gamma) else rep(0, N)
  st <- list(C = NULL, bhat = NULL)
  evalj <- function(th) {
    u <- unpack(th); wg <- Wg(u)
    jc <- joint_cpp(y - drop(X %*% u$beta), Z, lstart, u$sigma, dl, logh0(u, Tm, pieceT) + wg, drop(dT$X %*% u$beta), dT$Z,
                    drop(dTd$X %*% u$beta), dTd$Z, log(wq) + logh0(u, sq, pq) + wg[iq], drop(dQ$X %*% u$beta), dQ$Z,
                    drop(dQd$X %*% u$beta), dQd$Z, qstart, u$a1, u$a2, u$L, nodes, lw, st$bhat, st$C, omni_threads())
    jc$u <- u; jc
  }
  gradj <- function(jc) {
    u <- jc$u; s2 <- u$sigma^2
    Er <- (y - drop(X %*% u$beta)) - rowSums(Z * jc$Eb[grp + 1, , drop = FALSE])
    gb <- crossprod(X, Er) / s2 + u$a1 * (crossprod(dT$X, dl) - crossprod(dQ$X, jc$Eh)) + u$a2 * (crossprod(dTd$X, dl) - crossprod(dQd$X, jc$Eh))
    gs <- sum(-diff(lstart) + jc$Er2 / s2)
    Li <- backsolve(t(u$L), diag(q), upper.tri = TRUE)              # L^{-T}... computed as (L')^{-1}
    Linv <- t(Li); Ebb <- matrix(colSums(jc$Ebb), q)
    GL <- t(Linv) %*% (Linv %*% Ebb %*% t(Linv) - N * diag(q)); GL <- GL * lower.tri(GL, diag = TRUE)
    diag(GL) <- diag(GL) * diag(u$L); gL <- GL[lower.tri(GL, diag = TRUE)]
    Hi <- rowsum(jc$Eh, iq, reorder = FALSE)[, 1]
    gg <- if (r) crossprod(W, dl - Hi) else numeric(0)
    ga <- c(if (val) sum(dl * jc$EmT) - sum(jc$Ehm), if (slope) sum(dl * jc$EdmT) - sum(jc$Ehd))
    gbase <- if (baseline == "pwexp") tabulate(pieceT[dl == 1], nb) - vapply(seq_len(nb), function(k) sum(jc$Eh[pq == k]), 0)
             else { rho <- exp(u$base[2]); c(sum(dl) - sum(jc$Eh), sum(dl * (1 + rho * log(Tm))) - sum(jc$Eh * (1 + rho * log(sq)))) }
    c(gb, gs, gL, gg, ga, gbase)
  }
  # centres and scales from the longitudinal fit
  sig <- long$sigma; D0 <- if (length(long$varcor)) long$varcor[[1]] else NULL; if (is.null(D0)) stop("reg_joint(): random-effects covariance not found")
  D0 <- as.matrix(D0); Di <- solve(D0); bh <- matrix(0, N, q); Cs <- matrix(0, N, q * q)
  for (i in seq_len(N)) { rr <- (lstart[i] + 1):lstart[i + 1]; Zi <- Z[rr, , drop = FALSE]
    V <- solve(crossprod(Zi) / sig^2 + Di); bh[i, ] <- V %*% crossprod(Zi, y[rr] - X[rr, , drop = FALSE] %*% long$beta) / sig^2; Cs[i, ] <- t(chol(V)) }
  st$bhat <- bh; st$C <- Cs
  # starting values: longitudinal fit, and the survival part with the marker at its empirical Bayes trajectory
  L0 <- t(chol(D0)); lp <- L0; diag(lp) <- log(diag(L0))
  th0 <- c(long$beta, log(sig), lp[lower.tri(lp, diag = TRUE)], rep(0, r), rep(0, na), if (baseline == "pwexp") rep(log(sum(dl) / sum(Tm)), nb) else c(log(sum(dl) / sum(Tm)), 0))
  mQ <- drop(dQ$X %*% long$beta) + rowSums(dQ$Z * bh[iq, , drop = FALSE]); mTT <- drop(dT$X %*% long$beta) + rowSums(dT$Z * bh)
  dQm <- drop(dQd$X %*% long$beta) + rowSums(dQd$Z * bh[iq, , drop = FALSE]); dTm <- drop(dTd$X %*% long$beta) + rowSums(dTd$Z * bh)
  sv <- c(ix$gamma, ix$alpha, ix$base)
  f2 <- function(ps) { th <- th0; th[sv] <- ps; u <- unpack(th); wg <- Wg(u)
    lh <- logh0(u, sq, pq) + wg[iq] + u$a1 * mQ + u$a2 * dQm
    -(sum(dl * (logh0(u, Tm, pieceT) + wg + u$a1 * mTT + u$a2 * dTm)) - sum(wq * exp(lh))) }
  o2 <- stats::nlminb(th0[sv], f2, control = list(iter.max = 300))
  th0[sv] <- o2$par
  # joint maximum likelihood
  memo <- new.env(parent = emptyenv())
  ev <- function(th) { if (!identical(th, memo$th) || !identical(memo$C, st$C)) { memo$th <- th; memo$C <- st$C; memo$jc <- evalj(th) }; memo$jc }
  fn <- function(th) { v <- -sum(ev(th)$ll); if (is.finite(v)) v else 1e300 }
  gr <- function(th) { g <- -gradj(ev(th)); g[!is.finite(g)] <- 0; g }
  hess <- function(th) { k <- length(th); H <- matrix(0, k, k); h <- 1e-5 * pmax(abs(th), 0.1)
    for (j in seq_len(k)) { a <- b <- th; a[j] <- a[j] + h[j]; b[j] <- b[j] - h[j]; H[, j] <- (gr(a) - gr(b)) / (2 * h[j]) }; (H + t(H)) / 2 }
  newton <- function(th, H, maxit = 30) { for (it in seq_len(maxit)) { g <- gr(th); s <- tryCatch(solve(H, g), error = function(e) NULL)
      if (is.null(s) || !all(is.finite(s)) || sum(g * s) < 1e-12) break
      a <- 1; f0 <- fn(th); repeat { tn <- th - a * s; if (fn(tn) <= f0) break; a <- a / 2; if (a < 1e-6) break }
      if (a < 1e-6) break; th <- tn }; th }
  recentre <- function(th) { jc <- ev(th); Eb <- jc$Eb; Cn <- matrix(0, N, q * q)
    for (i in seq_len(N)) { V <- matrix(jc$Ebb[i, ], q) - tcrossprod(Eb[i, ]); V <- (V + t(V)) / 2
      Cn[i, ] <- tryCatch(t(chol(V + diag(1e-12, q))), error = function(e) diag(sqrt(pmax(diag(V), 1e-12)), q)) }
    st$bhat <<- Eb; st$C <<- Cn }
  o <- stats::nlminb(th0, fn, gr, control = list(iter.max = 1000, eval.max = 2000, rel.tol = 1e-12))
  th <- o$par; H <- hess(th); llold <- -fn(th)
  for (ad in 1:10) { recentre(th); th <- newton(th, H); ll <- -fn(th); if (abs(ll - llold) < 1e-7) break; llold <- ll }
  th <- newton(th, H); H <- hess(th)
  V <- tryCatch(solve(H), error = function(e) pinv(H))
  jc <- ev(th); u <- jc$u
  # results
  z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(pmax(diag(V), 0))
  mk <- function(i, nm) data.frame(term = nm, estimate = th[i], std.error = se[i], conf.low = th[i] - z * se[i], conf.high = th[i] + z * se[i],
                                   p.value = 2 * stats::pnorm(-abs(th[i] / se[i])), row.names = NULL)
  anames <- c(if (val) "value", if (slope) "slope")
  tab_long <- mk(ix$beta, colnames(X)); tab_surv <- rbind(if (r) mk(ix$gamma, colnames(W)), mk(ix$alpha, paste0("Association (", anames, ")")))
  D <- tcrossprod(u$L); dimnames(D) <- list(colnames(Z), colnames(Z))
  bnames <- if (baseline == "pwexp") sprintf("log h0 [%.3g, %.3g)", kn[-length(kn)], kn[-1]) else c("log lambda", "log shape")
  out <- list(long = tab_long, surv = tab_surv, baseline = mk(ix$base, bnames), sigma = u$sigma, D = D, coefficients = th, vcov = V, index = ix,
              logLik = sum(jc$ll), npar = length(th), n = N, nobs = length(y), events = sum(dl), knots = kn, baseline_type = baseline,
              association = association, ranef = stats::setNames(as.data.frame(jc$Eb), colnames(Z)), id = id, time = time, nK = nK, nGL = nGL,
              level = level, convergence = o$convergence, time_taken = as.numeric(difftime(Sys.time(), t0, units = "secs")),
              call = match.call())
  rownames(out$ranef) <- lev
  class(out) <- "reg_joint"
  out
}

#' @export
print.reg_joint <- function(x, digits = 4, ...) {
  cat(sprintf("Joint model of a longitudinal marker and a time to event [omnireg]\n%d subjects, %d measurements, %d events | logLik %.3f | AIC %.2f\n",
              x$n, x$nobs, x$events, x$logLik, -2 * x$logLik + 2 * x$npar))
  cat(sprintf("Association: %s; baseline hazard: %s; %d-point adaptive Gauss-Hermite rule per random effect\n\n", x$association,
              if (x$baseline_type == "pwexp") sprintf("piecewise constant (%d intervals)", length(x$knots) - 1) else "Weibull", x$nK))
  f <- function(t) { t$p.value <- fmt_p(t$p.value); num <- vapply(t, is.numeric, NA); t[num] <- lapply(t[num], signif, digits); print(t, row.names = FALSE) }
  cat("Longitudinal process:\n"); f(x$long)
  cat(sprintf("Residual SD %s; random-effects SD %s\n\nEvent process (log hazard ratios):\n", signif(x$sigma, digits),
              paste(sprintf("%s %s", rownames(x$D), signif(sqrt(diag(x$D)), digits)), collapse = ", ")))
  f(x$surv)
  invisible(x)
}

#' @export
coef.reg_joint <- function(object, ...) object$coefficients
#' @export
vcov.reg_joint <- function(object, ...) object$vcov
#' @export
logLik.reg_joint <- function(object, ...) structure(object$logLik, df = object$npar, nobs = object$n, class = "logLik")

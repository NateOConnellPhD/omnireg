# ---------------------------------------------------------------------------------------------
# Joint models for longitudinal and time-to-event data (shared random effects; Rizopoulos 2012): mixed models for
# one or more markers (Gaussian, binomial, Poisson) with jointly normal random effects, and a proportional hazards
# model whose log hazard depends on each marker's current value (and/or slope). Maximum likelihood with a
# Gauss-Hermite rule centred and scaled at each subject's posterior.
# ---------------------------------------------------------------------------------------------

gauss_legendre <- function(K) {
  k <- seq_len(K - 1); J <- matrix(0, K, K); J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- k / sqrt(4 * k^2 - 1)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = 2 * e$vectors[1, ]^2)
}

#' Joint model of longitudinal markers and a time to event
#'
#' Shared-random-effects joint model. Each marker is a fitted mixed model from `reg()` with one random-effects term
#' grouped by subject: a Gaussian LMM, a binomial GLMM (logit link) or a Poisson GLMM (log link). The random effects
#' of all markers are jointly normal with an unstructured covariance, and the hazard is
#' h_i(t) = h0(t) exp(W_i gamma + sum_k alpha_k m_ik(t)), where m_ik(t) is marker k's linear predictor at t (fixed
#' plus random part: the true value of a Gaussian marker, the logit or log mean of a binomial or Poisson one); with
#' `association = "slope"` its time derivative, with "both" the two. The baseline hazard is piecewise constant (knots
#' at quantiles of the event times, as JM) or Weibull. The marginal likelihood integrates the random effects with a
#' Gauss-Hermite rule centred and scaled at each subject's posterior (re-centred at the joint fit until the likelihood
#' settles) and the cumulative hazard with Gauss-Legendre points on each baseline interval; gradients are analytic.
#' @section Lifecycle:
#' Experimental: validated against direct numerical integration of the likelihood and against JMbayes2 (approximate agreement only); the interface and some defaults may change.
#' @param long fitted longitudinal model, or a list of them (one per marker; names label the markers). Each has one
#'   random-effects term grouped by `id`, no weights, offsets or residual structures
#' @param surv survival formula `Surv(time, status) ~ baseline covariates`
#' @param data_surv one row per subject, with the subject identifier
#' @param id name of the subject identifier (the grouping variable of the mixed models)
#' @param time name of the time variable in the longitudinal models
#' @param association "value", "slope" or "both"; one for all markers or one per marker
#' @param baseline "pwexp" (piecewise constant) or "weibull"
#' @param knots number of internal knots of the piecewise-constant baseline
#' @param nK Gauss-Hermite nodes per random-effect dimension (default 15, 9, 7, 5, 4, 3 for 1, 2, 3, 4, 5, 6+
#'   dimensions in all)
#' @param nGL Gauss-Legendre points per baseline interval
#' @param level confidence level
#' @export
reg_joint <- function(long, surv, data_surv, id, time, association = "value", baseline = c("pwexp", "weibull"),
                      knots = 6, nK = NULL, nGL = 15, level = 0.95) {
  baseline <- match.arg(baseline); t0 <- Sys.time()
  if (inherits(long, "regfit")) long <- list(long)
  K <- length(long); if (!K) stop("reg_joint(): no longitudinal model")
  mnames <- names(long)
  if (is.null(mnames) || any(!nzchar(mnames))) mnames <- vapply(long, function(f) paste(deparse(f$formula[[2]]), collapse = ""), "")
  if (anyDuplicated(mnames)) mnames <- make.unique(mnames)
  association <- rep_len(vapply(association, function(a) match.arg(a, c("value", "slope", "both")), ""), K)
  fams <- integer(K)
  for (k in seq_len(K)) { f <- long[[k]]; fm <- f$family
    ok <- (identical(f$type, "lmm") && fm$family == "gaussian") ||
      (identical(f$type, "glmm") && ((fm$family == "binomial" && fm$link == "logit") || (fm$family == "poisson" && fm$link == "log")))
    if (!ok || length(f$re) != 1 || !is.null(f$rs) || !is.null(f$weights) || length(f$zi) || length(f$disp_coef))
      stop("reg_joint(): each longitudinal model is a Gaussian LMM, a binomial (logit) or a Poisson (log) GLMM with one random-effects term and no weights or residual structures")
    if (any(f$offset != 0)) stop("reg_joint(): longitudinal models with offsets are not available")
    if (f$re[[1]]$group != id) stop("reg_joint(): the random-effects term must be grouped by '", id, "'")
    fams[k] <- if (fm$family == "gaussian") 0L else if (fm$family == "binomial") 1L else 2L }
  # subjects, and each marker's pieces sorted by subject
  lev <- unique(unlist(lapply(long, function(f) f$re[[1]]$levels))); N <- length(lev)
  mk_list <- lapply(seq_len(K), function(k) { f <- long[[k]]
    sid <- match(f$re[[1]]$levels[f$re_codes[[1]] + 1L], lev); ord <- order(sid, seq_along(sid))
    if (length(unique(sid)) < N) stop("reg_joint(): every subject needs measurements of every marker ('", mnames[k], "' lacks ", N - length(unique(sid)), ")")
    tr <- if (fams[k] == 1L && !is.null(f$trials)) as.numeric(f$trials)[ord] else rep(1, length(ord))
    yk <- as.numeric(f$y)[ord]; if (fams[k] == 1L) yk <- yk * tr
    dat <- f$frame$data_orig[f$frame$rows, , drop = FALSE][ord, , drop = FALSE]
    list(X = f$X[ord, , drop = FALSE], y = yk, ntr = tr, Z = as.matrix(f$re_Xt[[1]])[ord, , drop = FALSE], sid = sid[ord], dat = dat,
         base = dat[match(seq_len(N), sid[ord]), , drop = FALSE]) })
  pk <- vapply(mk_list, function(m) ncol(m$X), 0L); qk <- vapply(mk_list, function(m) ncol(m$Z), 0L)
  boff <- c(0L, cumsum(qk))[seq_len(K)]; Q <- sum(qk); bcol <- lapply(seq_len(K), function(k) boff[k] + seq_len(qk[k]))
  # all observations, by subject then marker
  allsid <- unlist(lapply(mk_list, `[[`, "sid")); allmk <- rep(seq_len(K), vapply(mk_list, function(m) length(m$y), 0L))
  oo <- order(allsid, allmk, unlist(lapply(mk_list, function(m) seq_along(m$y))))
  pos <- integer(length(oo)); pos[oo] <- seq_along(oo); posk <- split(pos, allmk)
  lstart <- as.integer(c(0, cumsum(tabulate(allsid, N))))
  ycat <- unlist(lapply(mk_list, `[[`, "y"))[oo]; ntrcat <- unlist(lapply(mk_list, `[[`, "ntr"))[oo]; mkcat <- (allmk - 1L)[oo]
  Zcat <- matrix(0, length(oo), max(qk)); for (k in seq_len(K)) Zcat[posk[[k]], seq_len(qk[k])] <- mk_list[[k]]$Z
  lcat <- numeric(length(oo))
  for (k in seq_len(K)) { m <- mk_list[[k]]
    lcat[posk[[k]]] <- if (fams[k] == 1L) lchoose(m$ntr, m$y) else if (fams[k] == 2L) -lgamma(m$y + 1) else 0 }
  nobs_k <- vapply(mk_list, function(m) length(m$y), 0L)
  # survival data
  ds <- as.data.frame(data_surv); mm <- match(lev, as.character(ds[[id]]))
  if (anyNA(mm)) stop("reg_joint(): ", sum(is.na(mm)), " subjects of the longitudinal model are missing from data_surv")
  ds <- ds[mm, , drop = FALSE]
  mfs <- stats::model.frame(surv, ds, na.action = stats::na.fail); S <- stats::model.response(mfs)
  Tm <- S[, 1]; dl <- S[, 2]
  W <- stats::model.matrix(surv, mfs); W <- W[, colnames(W) != "(Intercept)", drop = FALSE]
  if (any(vapply(mk_list, function(m) any(m$dat[[time]] > Tm[m$sid] + 1e-8), NA)))
    warning("reg_joint(): some measurements are after the subject's event or censoring time")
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
  # association terms: each marker's linear predictor (value) or its time derivative (slope) at the quadrature points
  # and at the event times
  des <- function(k, rows, tt) { nd <- mk_list[[k]]$base[rows, , drop = FALSE]; nd[[time]] <- tt
    list(X = fixed_design(long[[k]], nd)$X, Z = re_design(long[[k]], nd, which = 1)[[1]]$Xt) }
  dd <- function(k, rows, tt) { h <- 1e-5 * pmax(1, abs(tt)); a <- des(k, rows, tt + h); b <- des(k, rows, pmax(tt - h, 0)); dt <- tt + h - pmax(tt - h, 0)
    list(X = (a$X - b$X) / dt, Z = (a$Z - b$Z) / dt) }
  assoc <- list()
  for (k in seq_len(K)) for (ty in c("value", "slope")) if (association[k] %in% c(ty, "both")) {
    fq <- if (ty == "value") des(k, iq, sq) else dd(k, iq, sq); fT <- if (ty == "value") des(k, seq_len(N), Tm) else dd(k, seq_len(N), Tm)
    assoc[[length(assoc) + 1]] <- list(k = k, type = ty, Xq = fq$X, Zq = as.matrix(fq$Z), XT = fT$X, ZT = as.matrix(fT$Z),
                                       name = if (K == 1) ty else paste(mnames[k], ty)) }
  A <- length(assoc)
  # Gauss-Hermite nodes on the standard-normal scale
  if (is.null(nK)) nK <- c(15L, 9L, 7L, 5L, 4L, 3L)[min(Q, 6)]
  g1 <- gh_normal(nK); nodes <- as.matrix(expand.grid(rep(list(g1$z), Q))); wk <- Reduce(`*`, expand.grid(rep(list(g1$w), Q)))
  lw <- log(wk) + 0.5 * rowSums(nodes^2) + 0.5 * Q * log(2 * pi)
  nb <- if (baseline == "pwexp") length(kn) - 1 else 2L
  r <- ncol(W); gk <- which(fams == 0L)
  # parameters: beta_1..beta_K, log sigma of the Gaussian markers, Cholesky factor of the random-effects covariance
  # (log diagonal), gamma, alpha, baseline
  ix <- list(); o <- 0
  ix$beta_k <- lapply(pk, function(p) { v <- o + seq_len(p); o <<- o + p; v }); ix$beta <- unlist(ix$beta_k)
  ix$ls <- o + seq_along(gk); o <- o + length(gk); ix$L <- o + seq_len(Q * (Q + 1) / 2); o <- o + Q * (Q + 1) / 2
  ix$gamma <- o + seq_len(r); o <- o + r; ix$alpha <- o + seq_len(A); o <- o + A; ix$base <- o + seq_len(nb)
  unpack <- function(th) { L <- matrix(0, Q, Q); L[lower.tri(L, diag = TRUE)] <- th[ix$L]; diag(L) <- exp(diag(L))
    sg <- rep(1, K); sg[gk] <- exp(th[ix$ls])
    list(beta = lapply(ix$beta_k, function(i) th[i]), sigma = sg, L = L, gamma = th[ix$gamma], alpha = th[ix$alpha], base = th[ix$base]) }
  logh0 <- function(u, s, piece) if (baseline == "pwexp") u$base[piece] else u$base[1] + u$base[2] + (exp(u$base[2]) - 1) * log(s)
  Wg <- function(u) if (r) drop(W %*% u$gamma) else rep(0, N)
  st <- list(C = NULL, bhat = NULL)
  evalj <- function(th) {
    u <- unpack(th); wg <- Wg(u)
    eta0 <- numeric(length(oo)); for (k in seq_len(K)) eta0[posk[[k]]] <- drop(mk_list[[k]]$X %*% u$beta[[k]])
    lc <- log(wq) + logh0(u, sq, pq) + wg[iq]; lT <- logh0(u, Tm, pieceT) + wg
    Zs <- matrix(0, length(sq), Q); ZT <- matrix(0, N, Q)
    for (a in seq_len(A)) { s <- assoc[[a]]; al <- u$alpha[a]; bk <- bcol[[s$k]]
      lc <- lc + al * drop(s$Xq %*% u$beta[[s$k]]); lT <- lT + al * drop(s$XT %*% u$beta[[s$k]])
      Zs[, bk] <- Zs[, bk] + al * s$Zq; ZT[, bk] <- ZT[, bk] + al * s$ZT }
    jc <- joint_cpp(lstart, mkcat, fams, u$sigma, as.integer(boff), as.integer(qk), ycat, eta0, ntrcat, Zcat, lcat,
                    dl, lT, ZT, lc, Zs, qstart, u$L, nodes, lw, st$bhat, st$C, g1$z, omni_threads())
    jc$u <- u; jc$eta0 <- eta0; jc
  }
  gradj <- function(jc) {
    u <- jc$u
    gb <- lapply(seq_len(K), function(k) { m <- mk_list[[k]]
      g <- if (fams[k] == 0L) crossprod(m$X, m$y - jc$eta0[posk[[k]]] - rowSums(m$Z * jc$Eb[m$sid, bcol[[k]], drop = FALSE])) / u$sigma[k]^2
           else crossprod(m$X, m$y - m$ntr * jc$Emu[posk[[k]]])
      for (a in seq_len(A)) if (assoc[[a]]$k == k) g <- g + u$alpha[a] * (crossprod(assoc[[a]]$XT, dl) - crossprod(assoc[[a]]$Xq, jc$Eh))
      drop(g) })
    gs <- vapply(gk, function(k) -nobs_k[k] + sum(jc$Er2[, k]) / u$sigma[k]^2, 0)
    Li <- backsolve(t(u$L), diag(Q), upper.tri = TRUE)
    Linv <- t(Li); Ebb <- matrix(colSums(jc$Ebb), Q)
    GL <- t(Linv) %*% (Linv %*% Ebb %*% t(Linv) - N * diag(Q)); GL <- GL * lower.tri(GL, diag = TRUE)
    diag(GL) <- diag(GL) * diag(u$L); gL <- GL[lower.tri(GL, diag = TRUE)]
    Hi <- rowsum(jc$Eh, iq, reorder = FALSE)[, 1]
    gg <- if (r) crossprod(W, dl - Hi) else numeric(0)
    ga <- vapply(seq_len(A), function(a) { s <- assoc[[a]]; bk <- bcol[[s$k]]
      EmT <- drop(s$XT %*% u$beta[[s$k]]) + rowSums(s$ZT * jc$Eb[, bk, drop = FALSE])
      Ehm <- drop(s$Xq %*% u$beta[[s$k]]) * jc$Eh + rowSums(s$Zq * jc$Ehb[, bk, drop = FALSE])
      sum(dl * EmT) - sum(Ehm) }, 0)
    gbase <- if (baseline == "pwexp") tabulate(pieceT[dl == 1], nb) - vapply(seq_len(nb), function(k) sum(jc$Eh[pq == k]), 0)
             else { rho <- exp(u$base[2]); c(sum(dl) - sum(jc$Eh), sum(dl * (1 + rho * log(Tm))) - sum(jc$Eh * (1 + rho * log(sq)))) }
    c(unlist(gb), gs, gL, gg, ga, gbase)
  }
  # centres and scales from the longitudinal fits (posterior of each marker's random effects given its own data)
  D0 <- matrix(0, Q, Q); bh <- matrix(0, N, Q); Cs <- matrix(0, N, Q * Q); Cfull <- array(0, c(N, Q, Q))
  for (k in seq_len(K)) { f <- long[[k]]; m <- mk_list[[k]]; Dk <- f$varcor[[1]]
    if (is.null(Dk)) stop("reg_joint(): random-effects covariance not found")
    Dk <- as.matrix(Dk); D0[bcol[[k]], bcol[[k]]] <- Dk; Di <- solve(Dk); bk <- bcol[[k]]
    st0 <- c(0L, cumsum(tabulate(m$sid, N))); eb <- if (fams[k]) as.matrix(f$ranef[[1]])[match(lev, f$re[[1]]$levels), , drop = FALSE] else NULL
    for (i in seq_len(N)) { rr <- (st0[i] + 1):st0[i + 1]; Zi <- m$Z[rr, , drop = FALSE]
      if (fams[k] == 0L) { V <- solve(crossprod(Zi) / f$sigma^2 + Di); bh[i, bk] <- V %*% crossprod(Zi, m$y[rr] - m$X[rr, , drop = FALSE] %*% f$beta) / f$sigma^2 }
      else { b <- eb[i, ]; eta <- drop(m$X[rr, , drop = FALSE] %*% f$beta + Zi %*% b); mu <- if (fams[k] == 1L) stats::plogis(eta) else exp(eta)
        w <- if (fams[k] == 1L) m$ntr[rr] * mu * (1 - mu) else mu
        V <- solve(crossprod(Zi * w, Zi) + Di); bh[i, bk] <- b }
      Cfull[i, bk, bk] <- t(chol((V + t(V)) / 2)) } }
  for (i in seq_len(N)) Cs[i, ] <- Cfull[i, , ]
  st$bhat <- bh; st$C <- Cs
  # starting values: the longitudinal fits, and the survival part with each marker at its empirical Bayes trajectory
  L0 <- t(chol(D0)); lp <- L0; diag(lp) <- log(diag(L0))
  th0 <- c(unlist(lapply(long, `[[`, "beta")), log(vapply(long[gk], `[[`, 0, "sigma")), lp[lower.tri(lp, diag = TRUE)], rep(0, r), rep(0, A),
           if (baseline == "pwexp") rep(log(sum(dl) / sum(Tm)), nb) else c(log(sum(dl) / sum(Tm)), 0))
  mQ <- lapply(assoc, function(s) drop(s$Xq %*% long[[s$k]]$beta) + rowSums(s$Zq * bh[iq, bcol[[s$k]], drop = FALSE]))
  mTT <- lapply(assoc, function(s) drop(s$XT %*% long[[s$k]]$beta) + rowSums(s$ZT * bh[, bcol[[s$k]], drop = FALSE]))
  sv <- c(ix$gamma, ix$alpha, ix$base)
  f2 <- function(ps) { th <- th0; th[sv] <- ps; u <- unpack(th); wg <- Wg(u)
    lh <- logh0(u, sq, pq) + wg[iq]; lt <- logh0(u, Tm, pieceT) + wg
    for (a in seq_len(A)) { lh <- lh + u$alpha[a] * mQ[[a]]; lt <- lt + u$alpha[a] * mTT[[a]] }
    -(sum(dl * lt) - sum(wq * exp(lh))) }
  o2 <- stats::nlminb(th0[sv], f2, control = list(iter.max = 300))
  th0[sv] <- o2$par
  # joint maximum likelihood
  memo <- new.env(parent = emptyenv())
  ev <- function(th) { if (!identical(th, memo$th) || !identical(memo$C, st$C)) { memo$th <- th; memo$C <- st$C; memo$jc <- evalj(th) }; memo$jc }
  fn <- function(th) { v <- -sum(ev(th)$ll); if (is.finite(v)) v else 1e300 }
  gr <- function(th) { g <- -gradj(ev(th)); g[!is.finite(g)] <- 0; g }
  hess <- function(th, central = TRUE) { k <- length(th); H <- matrix(0, k, k); h <- 1e-5 * pmax(abs(th), 0.1); g0 <- if (!central) gr(th)
    for (j in seq_len(k)) { a <- b <- th; a[j] <- a[j] + h[j]
      H[, j] <- if (central) { b[j] <- b[j] - h[j]; (gr(a) - gr(b)) / (2 * h[j]) } else (gr(a) - g0) / h[j] }; (H + t(H)) / 2 }
  newton <- function(th, H, maxit = 30) { for (it in seq_len(maxit)) { g <- gr(th); s <- tryCatch(solve(H, g), error = function(e) NULL)
      if (is.null(s) || !all(is.finite(s)) || sum(g * s) < 1e-12) break
      a <- 1; f0 <- fn(th); repeat { tn <- th - a * s; if (fn(tn) <= f0) break; a <- a / 2; if (a < 1e-6) break }
      if (a < 1e-6) break; th <- tn }; th }
  recentre <- function(th) { jc <- ev(th); Eb <- jc$Eb; Cn <- matrix(0, N, Q * Q)
    for (i in seq_len(N)) { V <- matrix(jc$Ebb[i, ], Q) - tcrossprod(Eb[i, ]); V <- (V + t(V)) / 2
      Cn[i, ] <- tryCatch(t(chol(V + diag(1e-12, Q))), error = function(e) diag(sqrt(pmax(diag(V), 1e-12)), Q)) }
    st$bhat <<- Eb; st$C <<- Cn }
  if (any(fams != 0L)) for (ad in 1:3) recentre(th0)                   # binomial / Poisson centres: refine before fitting
  o <- stats::nlminb(th0, fn, gr, control = list(iter.max = 1000, eval.max = 2000, rel.tol = 1e-10))
  th <- o$par; H <- hess(th, central = FALSE); llold <- -fn(th)                # Newton steps; the final Hessian is central
  for (ad in 1:10) { recentre(th); th <- newton(th, H); ll <- -fn(th); if (abs(ll - llold) < 1e-7) break; llold <- ll }
  th <- newton(th, H); H <- hess(th)
  V <- tryCatch(solve(H), error = function(e) pinv(H))
  jc <- ev(th); u <- jc$u
  # results
  z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(pmax(diag(V), 0))
  mkt <- function(i, nm) data.frame(term = nm, estimate = th[i], std.error = se[i], conf.low = th[i] - z * se[i], conf.high = th[i] + z * se[i],
                                    p.value = 2 * stats::pnorm(-abs(th[i] / se[i])), row.names = NULL)
  bn <- unlist(lapply(seq_len(K), function(k) { cn <- colnames(mk_list[[k]]$X); if (K == 1) cn else paste0(mnames[k], ": ", cn) }))
  tab_long <- mkt(ix$beta, bn)
  if (K > 1) tab_long <- cbind(marker = rep(mnames, pk), tab_long)
  anames <- vapply(assoc, `[[`, "", "name")
  tab_surv <- rbind(if (r) mkt(ix$gamma, colnames(W)), mkt(ix$alpha, paste0("Association (", anames, ")")))
  zn <- unlist(lapply(seq_len(K), function(k) { cn <- colnames(mk_list[[k]]$Z); if (K == 1) cn else paste0(mnames[k], ": ", cn) }))
  D <- tcrossprod(u$L); dimnames(D) <- list(zn, zn)
  bnames <- if (baseline == "pwexp") sprintf("log h0 [%.3g, %.3g)", kn[-length(kn)], kn[-1]) else c("log lambda", "log shape")
  sig_out <- if (K == 1) u$sigma[1] else stats::setNames(u$sigma[gk], mnames[gk])
  out <- list(long = tab_long, surv = tab_surv, baseline = mkt(ix$base, bnames), sigma = sig_out, D = D, coefficients = th, vcov = V, index = ix,
              logLik = sum(jc$ll), npar = length(th), n = N, nobs = length(ycat), events = sum(dl), knots = kn, baseline_type = baseline,
              association = if (K == 1) association else stats::setNames(association, mnames), markers = mnames,
              families = c("gaussian", "binomial", "poisson")[fams + 1L],
              ranef = stats::setNames(as.data.frame(jc$Eb), zn), id = id, time = time, nK = nK, nGL = nGL,
              level = level, convergence = o$convergence, time_taken = as.numeric(difftime(Sys.time(), t0, units = "secs")),
              call = match.call())
  if (K == 1 && fams[1] != 0L) out$sigma <- NULL
  rownames(out$ranef) <- lev
  class(out) <- "reg_joint"
  out
}

#' @export
print.reg_joint <- function(x, digits = 4, ...) {
  K <- length(x$markers)
  cat(sprintf("Joint model of %s and a time to event [omnireg]\n%d subjects, %d measurements, %d events | logLik %.3f | AIC %.2f\n",
              if (K == 1) "a longitudinal marker" else sprintf("%d longitudinal markers", K), x$n, x$nobs, x$events, x$logLik, -2 * x$logLik + 2 * x$npar))
  cat(sprintf("Association: %s; baseline hazard: %s; %d-point adaptive Gauss-Hermite rule per random effect\n\n",
              paste(if (K == 1) x$association else sprintf("%s %s", names(x$association), x$association), collapse = ", "),
              if (x$baseline_type == "pwexp") sprintf("piecewise constant (%d intervals)", length(x$knots) - 1) else "Weibull", x$nK))
  f <- function(t) { t$p.value <- fmt_p(t$p.value); num <- vapply(t, is.numeric, NA); t[num] <- lapply(t[num], signif, digits); print(t, row.names = FALSE) }
  cat(if (K == 1) "Longitudinal process:\n" else sprintf("Longitudinal processes (%s):\n", paste(sprintf("%s %s", x$markers, x$families), collapse = ", "))); f(x$long)
  sd <- if (length(x$sigma)) sprintf("Residual SD %s; ", paste(if (K == 1) signif(x$sigma, digits) else sprintf("%s %s", names(x$sigma), signif(x$sigma, digits)), collapse = ", ")) else ""
  cat(sprintf("%srandom-effects SD %s\n\nEvent process (log hazard ratios):\n", sd,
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

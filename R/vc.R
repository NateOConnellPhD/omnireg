# ---------------------------------------------------------------------------------------------
# Covariance of the fixed effects and smooth coefficients corrected for smoothing-parameter
# uncertainty (Wood, Pya and Saefken 2016, JASA 111, 1548-1563; mgcv's Vc):
#   Vc = Vp + J V_rho J' + V''
# J = d(coefficient estimates)/d rho (rho = log smoothing parameters), V_rho the inverse Hessian of the
# REML criterion in rho (scale parameter marginalized), and V'' the second-order term from the
# dependence of the Cholesky factor of the penalized Hessian on rho, with mgcv's regularized V_rho
# (eigenvalues + 0.1) and penalty-only Hessian derivatives. The factor is taken in mgcv's coefficient
# basis and order (parametric terms, then each smooth), so the result is the one vcov.gam(unconditional
# = TRUE) reports for the same model.
# ---------------------------------------------------------------------------------------------

smooth_vc <- function(fit) {
  if (!is.null(fit$cache$vc)) return(fit$cache$vc)
  gauss <- fit$family$code == 0
  if (isTRUE(fit$multi)) stop("the corrected covariance is not available with random effects in the zero or dispersion model")
  if (!length(smooth_index(fit))) stop("the model has no smooth terms")
  lap_ml <- !gauss && !isTRUE(fit$laplace_reml)       # Laplace ML: the fixed effects are outer parameters
  map <- fit$map; ptr <- engine_ptr(fit); psi0 <- fit$opt_par[seq_len(map$npsi)]
  pX <- ncol(fit$eng$X); beta0 <- if (lap_ml) fit$opt_par[map$npsi + seq_len(pX)] else numeric(0)
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); qq <- sum(k * nl); off <- c(0, cumsum(k * nl))
  kinds <- vapply(fit$re, `[[`, "", "kind")
  # ---- variance parameters: smoothing parameters rho = log precision (as mgcv) for smooths and scalar / homogeneous
  # terms; the SDs of diagonal structures likewise; any other structure's parameters on their own scale
  rho <- list()
  for (i in seq_along(fit$re)) {
    if (kinds[i] %in% c("fixed", "dummy")) next
    st <- fit$structs[[i]]; j0 <- map$poff[i]
    if (identical(st$type, "penalty")) { for (l in seq_len(st$npar)) rho[[length(rho) + 1]] <- list(term = i, psi = j0 + l, type = "logsd", pen = l) }
    else if (k[i] == 1 || identical(st$type, "homdiag")) rho[[length(rho) + 1]] <- list(term = i, psi = j0 + 1, type = "sd")
    else if (identical(st$type, "diag")) { for (l in seq_len(st$npar)) rho[[length(rho) + 1]] <- list(term = i, psi = j0 + l, type = "sdn") }
    else for (l in seq_len(st$npar)) rho[[length(rho) + 1]] <- list(term = i, psi = j0 + l, type = "raw")
  }
  is_sd <- function(r) r$type %in% c("sd", "sdn")
  rv <- vapply(rho, function(r) if (is_sd(r)) -2 * log(max(psi0[r$psi], 1e-300)) else if (r$type == "logsd") -2 * psi0[r$psi] else psi0[r$psi], 0)
  active <- vapply(rho, function(r) if (is_sd(r)) psi0[r$psi] > 1e-8 else if (r$type == "logsd") psi0[r$psi] > map$lower[r$psi] + 0.5 else
    psi0[r$psi] > map$lower[r$psi] + 1e-6 && psi0[r$psi] < map$upper[r$psi] - 1e-6, NA)
  rho <- rho[active]; rv <- rv[active]; m <- length(rho)
  dpsi <- function(r, x) if (is_sd(r)) -exp(-x / 2) / 2 else if (r$type == "logsd") -0.5 else 1
  psi_of <- function(r) { p <- psi0; for (j in seq_len(m)) p[rho[[j]]$psi] <- if (is_sd(rho[[j]])) exp(-r[j] / 2) else if (rho[[j]]$type == "logsd") -r[j] / 2 else r[j]; p }
  ep_of <- function(r, b = beta0) { th <- map$theta(psi_of(r)); if (gauss) th else if (lap_ml) c(th, b, fit$epar[-seq_len(map$ntheta + pX)]) else
    c(th, fit$epar[-seq_len(map$ntheta)]) }
  lam_of <- function(th) lapply(seq_along(fit$re), function(i) { if (kinds[i] == "fixed") return(diag(k[i]))
    Tm <- matrix(0, k[i], k[i]); Tm[lower.tri(Tm, diag = TRUE)] <- th[map$toff[i] + seq_len(k[i] * (k[i] + 1) / 2)]; Tm })
  # coefficient estimates (beta, b of every term) at rho (and, under Laplace ML, at given fixed effects)
  est_of <- function(r, b = beta0) {
    ep <- ep_of(r, b); engine_dev(ptr, ep); th <- ep[seq_len(map$ntheta)]; Tl <- lam_of(th)
    u <- if (gauss) engine_results(ptr)$u else engine_glmm_parts(ptr, ep)$u
    bb <- unlist(lapply(seq_along(fit$re), function(i) { if (kinds[i] %in% c("dummy")) return(NULL)
      U <- matrix(u[off[i] + seq_len(k[i] * nl[i])], k[i]); as.vector(Tl[[i]] %*% U) }))
    c(if (gauss) engine_results(ptr)$beta, if (lap_ml) b, bb)
  }
  # REML criterion (mgcv's scale: minus the log restricted likelihood) in rho and, for Gaussian fits, log scale
  crit <- function(r, lphi = NULL) {
    ep <- ep_of(r); d <- engine_dev(ptr, ep)
    if (!gauss) return(d / 2)
    res <- engine_results(ptr); nn <- if (fit$REML) fit$nobs - ncol(fit$eng$X) else fit$nobs
    0.5 * (res$ldL2 + (if (fit$REML) res$ldRX2 else 0) + nn * (log(2 * pi) + lphi) + res$pwrss / exp(lphi))
  }
  lphi0 <- if (gauss) log(fit$sigma^2) else NULL
  # ---- Hessian of the criterion, first-order term. Gaussian: second differences of the closed-form
  # criterion; Laplace: differences of the analytic gradient (PIRLS tolerance would swamp second differences).
  # Laplace ML: over (rho, beta); the covariance of rho-hat is its block of the inverse (beta profiled out)
  x0 <- c(rv, lphi0, beta0); nh <- length(x0)
  if (gauss) {
    h <- 1e-3; fx <- function(x) crit(x[seq_len(m)], x[m + 1])
    Hs <- matrix(0, nh, nh); f0 <- fx(x0)
    for (a in seq_len(nh)) for (b in a:nh) {
      if (a == b) { xp <- xm <- x0; xp[a] <- xp[a] + h; xm[a] <- xm[a] - h; Hs[a, a] <- (fx(xp) - 2 * f0 + fx(xm)) / h^2 }
      else { e <- function(sa, sb) { x <- x0; x[a] <- x[a] + sa * h; x[b] <- x[b] + sb * h; fx(x) }
        Hs[a, b] <- Hs[b, a] <- (e(1, 1) - e(1, -1) - e(-1, 1) + e(-1, -1)) / (4 * h^2) }
    }
  } else {
    gx <- function(x) {
      r <- x[seq_len(m)]; b <- x[m + seq_len(length(beta0))]
      ps <- psi_of(r); ep <- ep_of(r, b); g <- engine_grad(ptr, ep)
      gp <- drop(crossprod(map$jac(ps), g[seq_len(map$ntheta)]))
      c(vapply(seq_len(m), function(j) 0.5 * gp[rho[[j]]$psi] * dpsi(rho[[j]], r[j]), 0), if (lap_ml) 0.5 * g[map$ntheta + seq_len(pX)])
    }
    Hs <- matrix(0, nh, nh)
    for (a in seq_len(nh)) { h <- 1e-4 * max(1, abs(x0[a])); xp <- xm <- x0; xp[a] <- xp[a] + h; xm[a] <- xm[a] - h; Hs[, a] <- (gx(xp) - gx(xm)) / (2 * h) }
    Hs <- (Hs + t(Hs)) / 2
  }
  # d estimates / d rho: under Laplace ML along the profile beta-hat(rho), d beta-hat / d rho = -H_bb^{-1} H_b,rho
  J <- matrix(0, length(est_of(rv)), m); hj <- 1e-4
  for (j in seq_len(m)) { rp <- rm <- rv; rp[j] <- rp[j] + hj; rm[j] <- rm[j] - hj; J[, j] <- (est_of(rp) - est_of(rm)) / (2 * hj) }
  if (lap_ml) {
    bi <- m + seq_len(pX); dbr <- -solve(Hs[bi, bi, drop = FALSE], Hs[bi, seq_len(m), drop = FALSE])
    Jb <- matrix(0, nrow(J), pX)
    for (j in seq_len(pX)) { h <- 1e-4 * max(1, abs(beta0[j])); bp <- bm <- beta0; bp[j] <- bp[j] + h; bm[j] <- bm[j] - h
      Jb[, j] <- (est_of(rv, bp) - est_of(rv, bm)) / (2 * h) }
    J <- J + Jb %*% dbr
  }
  ev <- eigen((Hs + t(Hs)) / 2, symmetric = TRUE); d <- ev$values; pos <- d > 0
  dd <- ifelse(pos, 1 / d, 0); Vrho <- (ev$vectors %*% (dd * t(ev$vectors)))[seq_len(m), seq_len(m), drop = FALSE]
  dr <- 1 / (pmax(d, 0) + 0.1); Vr <- (ev$vectors %*% (dr * t(ev$vectors)))[seq_len(m), seq_len(m), drop = FALSE]
  # ---- joint covariance of (beta, b) at the estimate
  engine_dev(ptr, fit$epar); th0 <- fit$epar[seq_len(map$ntheta)]; Tl <- lam_of(th0)
  Lam <- blockdiag(lapply(seq_along(fit$re), function(i) if (nl[i] == 1) Tl[[i]] else kronecker(diag(nl[i]), Tl[[i]])))
  Ci <- engine_solveM(ptr, diag(qq))
  s2 <- if (gauss) fit$sigma^2 else 1
  if ((gauss || lap_ml) && pX) {
    Xe <- fit$eng$X; if (!is.null(fit$rs)) Xe <- rs_whiten(fit$rs, fit$rs_par, Xe)
    if (gauss) { A <- engine_solveM(ptr, engine_lambda(ptr, engine_Zt(ptr, Xe), TRUE)); Vb <- fit$vcov }
    else {                       # the penalized Hessian's fixed-effect block at the mode, W the PIRLS weights
      w <- engine_glmm_parts(ptr, fit$epar)$w
      ZWX <- engine_lambda(ptr, engine_Zt(ptr, Xe * w), TRUE); A <- engine_solveM(ptr, ZWX)
      Vb <- solve(crossprod(Xe, Xe * w) - crossprod(ZWX, A))
    }
    Cuu <- s2 * Ci + A %*% Vb %*% t(A); Cbu <- -Vb %*% t(A)
    Vfull <- rbind(cbind(Vb, Cbu %*% t(Lam)), cbind(Lam %*% t(Cbu), Lam %*% Cuu %*% t(Lam)))
  } else Vfull <- s2 * Lam %*% Ci %*% t(Lam)
  pb <- if (gauss || lap_ml) pX else 0
  # ---- penalty derivatives dH/drho_j in the (beta, b) basis (unscaled penalized Hessian); structured terms by
  # central differences of the precision (T T')^{-1}
  bpos <- function(i) pb + off[i] + seq_len(k[i] * nl[i])
  ncf <- nrow(Vfull)
  prec_of <- function(i, ps) { th <- map$theta(ps); Tm <- lam_of(th)[[i]]; chol2inv(chol(tcrossprod(Tm))) }
  sing <- vapply(seq_len(m), function(j) { r <- rho[[j]]; if (r$type %in% c("sd", "logsd")) return(FALSE)
    ev <- eigen(tcrossprod(lam_of(fit$epar[seq_len(map$ntheta)])[[r$term]]), symmetric = TRUE, only.values = TRUE)$values
    min(ev) <= 1e-10 * max(ev) }, NA)
  if (any(sing)) stop("the corrected covariance needs non-singular random-effect covariance matrices ('",
                      fit$re[[rho[[which(sing)[1]]]$term]]$group, "' is singular)")
  dH <- lapply(seq_len(m), function(j) { r <- rho[[j]]; i <- r$term; D <- matrix(0, ncf, ncf); TT <- tcrossprod(Tl[[i]])
    blk <- if (r$type == "sd") solve(TT) else if (r$type == "logsd") { P <- fit$re[[i]]$args$P[[r$pen]]; exp(-2 * psi0[r$psi]) * P } else {
      h <- 1e-5 * max(1, abs(rv[j])); rp <- rm <- rv; rp[j] <- rp[j] + h; rm[j] <- rm[j] - h
      (prec_of(i, psi_of(rp)) - prec_of(i, psi_of(rm))) / (2 * h) }
    D[bpos(i), bpos(i)] <- if (nl[i] == 1) blk else kronecker(diag(nl[i]), blk); D })
  # ---- mgcv's coefficient basis and order: parametric, then each smooth (null space and penalized parts)
  cnb <- c(if (gauss || lap_ml) colnames(fit$eng$X), unlist(lapply(seq_along(fit$re), function(i) if (kinds[i] == "fixed") colnames(fit$re_Xt[[i]]) else
    if (kinds[i] == "smooth") colnames(fit$re_Xt[[i]]) else
      sprintf("re%04d#%06d#%08d", i, rep(seq_len(k[i]), nl[i]), rep(seq_len(nl[i]), each = k[i])))))
  if (lap_ml && !is.null(fit$Ab)) cnb[seq_len(pX)] <- colnames(fit$eng$X)
  Amap <- diag(ncf); dimnames(Amap) <- list(NULL, cnb)
  si <- smooth_index(fit); ok_map <- TRUE; rows <- list(); used <- character(0)
  for (lab in names(si)) { cm <- smooth_coef_map(fit, lab)
    if (length(si[[lab]]$fixnames) != cm$s1$nfix || !all(cm$nm %in% cnb)) { ok_map <- FALSE; break }
    kt <- cm$ktot; Mt <- (if (is.null(cm$s1$trans.U)) diag(kt) else cm$s1$trans.U) %*% diag(if (is.null(cm$s1$trans.D)) rep(1, kt) else cm$s1$trans.D, kt)
    R1 <- matrix(0, kt, ncf); R1[, match(cm$nm, cnb)] <- Mt %*% cm$P; rows[[lab]] <- R1; used <- c(used, cm$nm) }
  if (ok_map) {
    keep <- setdiff(cnb, used); Ik <- diag(ncf)[match(keep, cnb), , drop = FALSE]
    par_rows <- Ik[!grepl("#", keep), , drop = FALSE]
    rk <- keep[grepl("#", keep)]; re_rows <- Ik[grepl("#", keep), , drop = FALSE]
    re_rows <- re_rows[order(rk), , drop = FALSE]     # random-effect coefficients term by term, column by column (as mgcv's "re" smooths)
    Amap <- rbind(par_rows, do.call(rbind, rows), re_rows)
    if (nrow(Amap) != ncf || qr(Amap)$rank < ncf) Amap <- diag(ncf)
  }
  Ainv <- solve(Amap)
  # coefficients of a term with zero variance (a smooth penalized to its null space) have zero posterior variance:
  # a tiny one keeps the penalized Hessian finite (they carry no smoothing parameter of their own)
  Vreg <- Vfull; dz <- diag(Vreg) <= 1e-12 * max(diag(Vreg)); if (any(dz)) diag(Vreg)[dz] <- 1e-8 * max(diag(Vreg))
  Hg <- s2 * solve(Amap %*% Vreg %*% t(Amap)); Hg <- (Hg + t(Hg)) / 2
  R <- chol(Hg); Ri <- backsolve(R, diag(ncf))
  dRi <- lapply(dH, function(D) { Dg <- t(Ainv) %*% D %*% Ainv
    At <- t(Ri) %*% Dg %*% Ri; Psi <- At; Psi[lower.tri(Psi)] <- 0; diag(Psi) <- diag(At) / 2
    -Ri %*% (Psi %*% R) %*% Ri })
  V2g <- matrix(0, ncf, ncf)
  for (a in seq_len(m)) for (b in seq_len(m)) V2g <- V2g + Vr[a, b] * dRi[[a]] %*% t(dRi[[b]])
  V2 <- s2 * Ainv %*% V2g %*% t(Ainv)
  V1 <- J %*% Vrho %*% t(J)
  Vc <- Vfull + V1 + V2
  invisible(engine_dev(ptr, fit$epar))
  # the (beta, smooth) block, named as beta_smooth_cov
  bsc <- beta_smooth_cov(fit)
  idx <- match(names(bsc$est), cnb)
  out <- Vc[idx, idx, drop = FALSE]; dimnames(out) <- list(names(bsc$est), names(bsc$est))
  fit$cache$vc <- out
  out
}

#' Joint covariance of the fixed effects and smooth coefficients
#'
#' The Bayesian posterior covariance of the fixed effects and penalized smooth coefficients (mgcv's
#' Vp), or with \code{unconditional = TRUE} that covariance corrected for the uncertainty of the
#' smoothing parameters (Wood, Pya and Saefken 2016; mgcv's Vc), for REML and ML fits of every family.
#' Random terms other than smooths count their variance parameters as smoothing parameters (scalar and
#' diagonal terms through their log precisions, other structures on their own parameter scale).
#' @param fit a model fitted by reg() with smooth terms
#' @param unconditional apply the smoothing-parameter correction
#' @return a covariance matrix named by coefficient (fixed effects, then smooth basis coefficients)
#' @export
reg_vcov_smooth <- function(fit, unconditional = FALSE) {
  if (!length(smooth_index(fit))) stop("the model has no smooth terms")
  if (unconditional) smooth_vc(fit) else beta_smooth_cov(fit)$V
}

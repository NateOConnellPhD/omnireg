# Rank of a hypothesis matrix and an orthonormal basis of its row space, from the singular values. qr()'s rank uses
# LINPACK's limited pivoting, which can count a row that is a combination of the others when the columns differ in
# scale (the effect contrasts of k means, whose rows sum to zero, came out with rank k).
lrank <- function(L, tol = 1e-10) {
  L <- rbind(L); if (!length(L) || !any(L != 0)) return(0L)
  d <- svd(L, 0, 0)$d; sum(d > tol * d[1])
}
row_basis <- function(L, tol = 1e-10) {
  L <- rbind(L); if (!length(L) || !any(L != 0)) return(L)
  s <- svd(L, 0, ncol(L)); r <- sum(s$d > tol * s$d[1]); t(s$v[, seq_len(r), drop = FALSE])
}

# ---------------------------------------------------------------------------------------------
# Inference for fixed effects: Satterthwaite and Kenward-Roger denominator degrees of freedom,
# between-within (containment) df, cluster-robust (sandwich) covariance.
# ---------------------------------------------------------------------------------------------

# ---- variance-parameter machinery for linear mixed models ------------------------------------
# vp = (psi, residual-structure parameters, sigma). D(vp) is the (RE)ML deviance with sigma explicit.
lmm_vp <- function(fit, blocks = TRUE, cache = TRUE) {
  if (cache && !is.null(fit$cache$vp)) return(fit$cache$vp)
  if (blocks && !is.null(out <- lmm_vp_blocks(fit))) { fit$cache$vp <- out; return(out) }
  ptr <- engine_ptr(fit)
  map <- fit$map; np <- if (fit$nore) 0 else map$npsi; rs <- fit$rs
  nr <- if (is.null(rs)) 0 else length(fit$rs_par)
  n <- fit$nobs; p <- ncol(fit$eng$X); reml <- fit$REML || fit$type == "gls"
  nn <- if (reml) n - p else n
  psi_hat <- if (np) unlist(fit$psi, use.names = FALSE) else numeric(0)
  r_hat <- if (nr) as.numeric(fit$rs_par) else numeric(0)
  vp_hat <- c(psi_hat, r_hat, fit$sigma)
  thf <- function(psi) if (fit$nore) 0 else map$theta(psi)
  cur_r <- r_hat
  set_r <- function(r) if (nr && any(r != cur_r)) { rs_apply(rs, ptr, r); cur_r <<- r }
  Dfun <- function(vp) {           # deviance and its pieces at vp
    psi <- vp[seq_len(np)]; r <- vp[np + seq_len(nr)]; s <- vp[length(vp)]
    if (nr) set_r(r)
    gp <- engine_grad_parts(ptr, thf(psi))
    d <- gp$ldL2 + (if (reml) gp$ldRX2 else 0) + nn * log(2 * pi * s^2) + gp$pwrss / s^2 + (if (nr) rs_logdet(rs, r) else 0)
    list(d = d, gp = gp)
  }
  grad <- function(vp) {
    psi <- vp[seq_len(np)]; r <- vp[np + seq_len(nr)]; s <- vp[length(vp)]
    a <- Dfun(vp); gp <- a$gp
    g <- numeric(length(vp))
    if (np) {
      gt <- gp$trace + (if (reml) gp$rx else 0) + gp$dr2 / s^2
      g[seq_len(np)] <- if (map$identity) gt else drop(crossprod(map$jac(psi), gt))
    }
    if (nr) for (j in seq_len(nr)) {
      h <- 1e-5 * max(1, abs(r[j])); aa <- bb <- vp
      aa[np + j] <- min(r[j] + h, rs$upper[j]); bb[np + j] <- max(r[j] - h, rs$lower[j])
      g[np + j] <- (Dfun(aa)$d - Dfun(bb)$d) / (aa[np + j] - bb[np + j])
    }
    g[length(vp)] <- 2 * nn / s - 2 * gp$pwrss / s^3
    g
  }
  # unscaled covariance C(psi, r) = (X'V^{-1}X)^{-1} / sigma^2
  Cfun <- function(vp) {
    psi <- vp[seq_len(np)]; r <- vp[np + seq_len(nr)]
    if (nr) set_r(r)
    engine_dev(ptr, thf(psi)); res <- engine_results(ptr); res$vcov / res$sigma^2
  }
  nv <- length(vp_hat)
  lo <- c(if (np) map$lower, if (nr) rs$lower, 0); up <- c(if (np) map$upper, if (nr) rs$upper, Inf)
  at_bound <- c(if (np) ((map$sdpar & psi_hat < 1e-6) | (map$logsd & psi_hat < map$lower + 0.5)), rep(FALSE, nr), FALSE)
  free <- which(!at_bound)
  # Hessian of D: differences of the analytic gradient in psi and r; the sigma row and column are analytic
  # (d g_psi / d sigma = -2 J' dr2 / sigma^3, d^2 D / d sigma^2 = -2 nn / s^2 + 6 pwrss / s^4). Forward differences
  # (one gradient per parameter, from the gradient at the estimate) with a step of 1e-6 relative; central differences
  # (two per parameter) with options(omnireg.vp_hessian = "central"), and always with a residual correlation or
  # variance structure, whose gradient components are themselves difference quotients of D (a forward step of
  # 1e-6 on those would carry their rounding error into H)
  H <- matrix(0, nv, nv)
  central <- nr > 0 || identical(getOption("omnireg.vp_hessian"), "central")
  g0 <- if (!central) grad(vp_hat)
  for (j in setdiff(free, nv)) {
    if (central) {
      h <- 1e-4 * max(abs(vp_hat[j]), 0.05); a <- b <- vp_hat
      a[j] <- min(a[j] + h, up[j]); b[j] <- max(b[j] - h, lo[j])
      H[, j] <- (grad(a) - grad(b)) / (a[j] - b[j])
    } else {
      h <- 1e-6 * max(abs(vp_hat[j]), 0.05); a <- vp_hat
      a[j] <- if (vp_hat[j] + h <= up[j]) vp_hat[j] + h else vp_hat[j] - h
      H[, j] <- (grad(a) - g0) / (a[j] - vp_hat[j])
    }
  }
  s0 <- fit$sigma
  if (nr) set_r(r_hat)
  gp0 <- engine_grad_parts(ptr, thf(psi_hat))
  H[nv, nv] <- -2 * nn / s0^2 + 6 * gp0$pwrss / s0^4
  if (np) H[seq_len(np), nv] <- if (map$identity) -2 * gp0$dr2 / s0^3 else drop(crossprod(map$jac(psi_hat), -2 * gp0$dr2 / s0^3))
  if (nr) H[np + seq_len(nr), nv] <- H[nv, np + seq_len(nr)]
  H[nv, seq_len(np)] <- H[seq_len(np), nv]
  H <- (H + t(H)) / 2
  A <- matrix(0, nv, nv)
  Hf <- H[free, free, drop = FALSE]
  A[free, free] <- tryCatch(2 * solve(Hf), error = function(e) 2 * pinv(Hf))
  # Jacobian of vcov(beta) = sigma^2 C(psi, r): analytic in theta (engine), chain rule to psi; r by differences
  vj <- engine_vcov_jac(ptr, thf(psi_hat))
  C0 <- vj$C
  Jac <- vector("list", nv)
  if (np) {
    dCt <- matrix(vj$dC, p * p)                       # (p*p) x ntheta
    Jt <- if (map$identity) dCt else dCt %*% map$jac(psi_hat)
    for (j in seq_len(np)) Jac[[j]] <- if (j %in% free) s0^2 * matrix(Jt[, j], p, p) else matrix(0, p, p)
  }
  for (j in np + seq_len(nr)) {
    if (!(j %in% free)) { Jac[[j]] <- matrix(0, p, p); next }
    h <- 1e-4 * max(abs(vp_hat[j]), 0.05); a <- b <- vp_hat
    a[j] <- min(a[j] + h, up[j]); b[j] <- max(b[j] - h, lo[j])
    Jac[[j]] <- s0^2 * (Cfun(a) - Cfun(b)) / (a[j] - b[j])
  }
  Jac[[nv]] <- 2 * s0 * C0
  set_r(r_hat); invisible(engine_dev(ptr, fit$epar))
  if (!is.null(fit$Ab)) { Jac <- lapply(Jac, function(J) fit$Ab %*% J %*% t(fit$Ab)); C0 <- fit$Ab %*% C0 %*% t(fit$Ab) }   # map$beta: full coefficients
  out <- list(vp = vp_hat, names = c(if (np) map$names, if (nr) names(fit$rs_par), "sigma"), H = H, A = A, Jac = Jac,
              free = free, V = s0^2 * C0, g = grad(vp_hat), lower = lo, upper = up)
  set_r(r_hat); invisible(engine_dev(ptr, fit$epar))
  if (cache) fit$cache$vp <- out
  out
}

# The same pieces from the observed REML information of the block Kenward-Roger algebra (residual structures whose V
# splits into blocks): H = 2 J' I J and d vcov / d vp_j = -sum_a J_aj Phi P_a Phi, J = d theta / d vp by differences of
# the cheap map from (psi, r, sigma) to theta (the gradient term of the chain rule vanishes at the REML optimum).
# lmm_vp's own route differentiates the deviance twice numerically, re-whitening the data at every step.
lmm_vp_blocks <- function(fit) {
  if (is.null(fit$rs) || !(isTRUE(fit$REML) || fit$type == "gls") || isTRUE(fit$mapped) || !is.null(fit$pmap)) return(NULL)
  if (!fit$nore && (!all(vapply(fit$re, `[[`, "", "kind") %in% c("term", "smooth")) || !isTRUE(fit$map$identity))) return(NULL)
  kr <- if (!is.null(fit$cache$kr_obs)) fit$cache$kr_obs else tryCatch(kr_dense(fit, max_n = 0, info = "observed"), error = function(e) NULL)
  if (is.null(kr) || is.null(kr$Info)) return(NULL)
  fit$cache$kr_obs <- kr
  e <- kr_setup(fit); map <- fit$map
  np <- if (fit$nore) 0 else map$npsi; nr <- length(fit$rs_par)
  plen <- if (fit$nore) integer(0) else vapply(fit$psi, length, 0L); poff <- c(0L, cumsum(plen))
  vp_hat <- c(if (np) unlist(fit$psi, use.names = FALSE), as.numeric(fit$rs_par), fit$sigma); nv <- length(vp_hat)
  thv <- function(vp) e$th_of(lapply(e$terms, function(i) vp[poff[i] + seq_len(plen[i])]), vp[np + seq_len(nr)], vp[nv]^2)
  if (max(abs(thv(vp_hat) - e$th0)) > 1e-10 * max(1, abs(e$th0))) return(NULL)
  J <- vapply(seq_len(nv), function(j) { h <- 1e-6 * max(1, abs(vp_hat[j])); a <- b <- vp_hat; a[j] <- a[j] + h; b[j] <- b[j] - h
    (thv(a) - thv(b)) / (2 * h) }, numeric(length(e$th0)))
  J <- matrix(J, length(e$th0))
  H <- 2 * crossprod(J, kr$Info %*% J); H <- (H + t(H)) / 2
  psi_hat <- vp_hat[seq_len(np)]
  at_bound <- c(if (np) ((map$sdpar & psi_hat < 1e-6) | (map$logsd & psi_hat < map$lower + 0.5)), rep(FALSE, nr), FALSE)
  free <- which(!at_bound)
  A <- matrix(0, nv, nv); Hf <- H[free, free, drop = FALSE]
  A[free, free] <- tryCatch(2 * solve(Hf), error = function(err) 2 * pinv(Hf))
  Phi <- unname(kr$Phi); p <- ncol(Phi)
  dPhi <- lapply(kr$P, function(Pa) -Phi %*% Pa %*% Phi)
  Jac <- lapply(seq_len(nv), function(j) if (j %in% free) Reduce(`+`, Map(`*`, dPhi, J[, j])) else matrix(0, p, p))
  V <- Phi
  if (!is.null(fit$Ab)) { Jac <- lapply(Jac, function(M) fit$Ab %*% M %*% t(fit$Ab)); V <- fit$Ab %*% V %*% t(fit$Ab) }
  list(vp = vp_hat, names = c(if (np) map$names, names(fit$rs_par), "sigma"), H = H, A = A, Jac = Jac, free = free, V = V)
}

# Moore-Penrose inverse (pinv_cpp)
pinv <- function(X, tol = sqrt(.Machine$double.eps)) { X <- as.matrix(X); out <- pinv_cpp(X, tol); dimnames(out) <- rev(dimnames(X)); out }

# Satterthwaite df for each row of L (single-df contrasts)
satt_df <- function(fit, L) {
  vp <- lmm_vp(fit); L <- rbind(L)
  v <- rowSums((L %*% fit$vcov) * L)
  g <- vapply(vp$Jac, function(J) rowSums((L %*% J) * L), numeric(nrow(L)))
  g <- matrix(g, nrow(L))
  den <- rowSums((g %*% vp$A) * g)
  ifelse(den <= 0, Inf, 2 * v^2 / den)
}

# multi-df F test with Satterthwaite df (Fai and Cornelius, as in lmerTest). Their df depend on the basis in which
# the hypothesis is written (the eigen-directions of L V L' change under a non-orthogonal change of the rows of L), so
# the rows are first made orthonormal: the df then depend on the hypothesis alone, and equal lmerTest's whenever its
# own rows are orthonormal (as for a treatment-coded term)
satt_F <- function(fit, L, V = fit$vcov) {
  vp <- lmm_vp(fit)
  L <- row_basis(L)
  VL <- L %*% V %*% t(L); e <- eigen((VL + t(VL)) / 2, symmetric = TRUE)
  tol <- max(sqrt(.Machine$double.eps) * e$values[1], 0); pos <- e$values > tol; q <- sum(pos)
  PtL <- crossprod(e$vectors, L)[seq_len(q), , drop = FALSE]
  t2 <- drop(PtL %*% fit$beta)^2 / e$values[seq_len(q)]
  Fv <- sum(t2) / q
  nu <- vapply(seq_len(q), function(m) {
    g <- vapply(vp$Jac, function(J) drop(PtL[m, ] %*% J %*% PtL[m, ]), 0)
    2 * e$values[m]^2 / drop(t(g) %*% vp$A %*% g) }, 0)
  ddf <- if (q == 1) nu else if (all(abs(diff(nu)) < 1e-8)) mean(nu) else if (any(nu <= 2)) 2 else { E <- sum(nu / (nu - 2)); 2 * E / (E - q) }
  list(F = Fv, numdf = q, dendf = ddf)
}

# ---- Kenward-Roger -------------------------------------------------------------------------
# linear covariance parameterization per term (elements for us, variances for diag/homdiag,
# scale for propto, numerical derivatives for other structures); residual variance last.
kr_pieces <- function(fit, max_q = 6000, info = "expected", use_blocks = TRUE) {
  key <- if (info == "observed") "kr_obs" else "kr"
  if (!is.null(fit$cache[[key]])) return(fit$cache[[key]])
  if (info == "observed") {
    if (!(fit$type %in% c("lmm", "gls"))) stop("Kenward-Roger is available for linear (mixed) models")
    out <- kr_dense(fit, info = "observed"); fit$cache[[key]] <- out; return(out)
  }
  if (!(fit$type %in% c("lmm", "gls"))) stop("Kenward-Roger is available for linear (mixed) models")
  if (!fit$REML && fit$type == "lmm") stop("Kenward-Roger needs a REML fit")
  if (!is.null(fit$rs) || isTRUE(fit$mapped) || fit$type == "gls") { out <- kr_dense(fit); fit$cache[[key]] <- out; return(out) }
  # V block diagonal (levels nested in one another), or made so by Woodbury on a few columns: kr_blocks; otherwise the
  # engine's dense q x q algebra
  if (use_blocks && !is.null(out <- tryCatch(kr_dense(fit, max_n = 0), error = function(e) NULL))) { fit$cache[[key]] <- out; return(out) }
  ptr <- engine_ptr(fit)
  q <- sum(vapply(fit$re_Xt, ncol, 0L) * vapply(fit$re, function(r) length(r$levels), 0L))
  if (q > max_q) stop(sprintf("Kenward-Roger: %d random effects in crossed factors exceeds max_q = %d (dense q x q algebra); use Satterthwaite", q, max_q))
  s2 <- fit$sigma^2
  # covariance-derivative blocks per term: elements for us, variances for diag/homdiag, numerical for other structures
  re <- fit$re; k <- vapply(fit$re_Xt, ncol, 0L)
  dlist <- list()
  for (t in seq_along(re)) {
    st <- fit$structs[[t]]; kt <- k[t]
    if (st$type == "us") {
      for (b in seq_len(kt)) for (a in b:kt) { E <- matrix(0, kt, kt); E[a, b] <- E[b, a] <- 1; dlist[[length(dlist) + 1]] <- list(t = t, dS = E) }
    } else if (st$type == "diag") {
      for (a in seq_len(kt)) { E <- matrix(0, kt, kt); E[a, a] <- 1; dlist[[length(dlist) + 1]] <- list(t = t, dS = E) }
    } else if (st$type == "homdiag") {
      dlist[[length(dlist) + 1]] <- list(t = t, dS = diag(kt))
    } else {
      psi <- fit$psi[[t]]
      for (j in seq_along(psi)) { h <- 1e-6 * max(1, abs(psi[j])); a <- b <- psi; a[j] <- a[j] + h; b[j] <- b[j] - h
        ca <- tryCatch(st$cov(a), error = function(e) NULL); cb <- tryCatch(st$cov(b), error = function(e) NULL); c0 <- st$cov(psi)
        dS <- if (!is.null(ca) && !is.null(cb)) (ca - cb) / (2 * h) else if (!is.null(ca)) (ca - c0) / h else (c0 - cb) / h   # one-sided at a bound
        dlist[[length(dlist) + 1]] <- list(t = t, dS = s2 * dS) }
    }
  }
  kr <- engine_kr(ptr, fit$epar, s2, lapply(dlist, function(d) list(t = as.integer(d$t), dS = as.matrix(d$dS))))
  PhiA <- kr$PhiA; dimnames(PhiA) <- dimnames(fit$vcov)
  out <- list(Phi = kr$Phi, PhiA = PhiA, P = lapply(seq_len(dim(kr$P)[3]), function(i) kr$P[, , i]), W = kr$W)
  invisible(engine_dev(ptr, fit$epar))
  fit$cache$kr <- out
  out
}

# the parameters of V for Kenward-Roger and the pieces of V they give (shared by the dense and block algebra)
kr_setup <- function(fit) {
  n <- fit$nobs
  s2 <- fit$sigma^2; rs <- fit$rs; r0 <- if (is.null(rs)) numeric(0) else as.numeric(fit$rs_par)
  X <- fit$X; if (!is.null(fit$Ab)) X <- X %*% fit$Ab
  kinds <- vapply(fit$re, `[[`, "", "kind"); terms <- if (fit$nore) integer(0) else which(kinds %in% c("term", "smooth"))
  k <- vapply(terms, function(i) ncol(fit$re_Xt[[i]]), 0L); L <- vapply(terms, function(i) length(fit$re[[i]]$levels), 0L)
  # ---- parameters theta and the pieces of V they give: C_t (absolute), sigma^2, residual-structure parameters
  pm <- fit$pmap; mapped <- !is.null(pm) && length(terms)
  psi_all <- unlist(lapply(terms, function(i) fit$psi[[i]]))
  lin <- !mapped
  blocks <- list(); th0 <- numeric(0); nonlin <- logical(0)
  for (j in seq_along(terms)) { i <- terms[j]; st <- fit$structs[[i]]
    if (lin && st$type %in% c("us", "diag", "homdiag")) {
      C0 <- s2 * st$cov(fit$psi[[i]])
      idx <- switch(st$type, us = which(lower.tri(C0, diag = TRUE)), diag = which(diag(k[j]) == 1), homdiag = 1L)
      blocks[[j]] <- list(kind = st$type, pos = length(th0) + seq_along(idx), idx = idx); th0 <- c(th0, C0[idx]); nonlin <- c(nonlin, rep(FALSE, length(idx)))
    } else { blocks[[j]] <- list(kind = "psi", pos = length(th0) + seq_along(fit$psi[[i]])); th0 <- c(th0, fit$psi[[i]]); nonlin <- c(nonlin, rep(TRUE, length(fit$psi[[i]]))) }
  }
  # unstructured residuals with variances by the same visits: the covariance elements are the parameters (V linear, as SAS)
  any_psi <- any(vapply(blocks, function(b) b$kind == "psi", NA))
  symm_lin <- !is.null(rs) && identical(rs$type, "symm") && !any_psi && !mapped &&
    (length(rs$vlist) == 0 || (length(rs$vlist) == 1 && rs$vlist[[1]]$type == "ident" &&
      all(tapply(rs$vlist[[1]]$vg, rs$vis, function(x) length(unique(x))) == 1)))
  if (symm_lin) {
    Tn <- rs$Tn; sv <- rep(1, Tn); sd_r <- rs_sd(rs, r0); if (!is.null(sd_r)) sv <- tapply(sd_r, rs$vis, `[`, 1)
    Sig0 <- s2 * outer(sv, sv) * rs_cor_matrix(rs, r0); vech_i <- which(lower.tri(Sig0, diag = TRUE))
    ps2 <- NA_integer_
    prs <- length(th0) + seq_along(vech_i); th0 <- c(th0, Sig0[vech_i]); nonlin <- c(nonlin, rep(FALSE, length(vech_i)))
  } else {
  ps2 <- length(th0) + 1L; th0 <- c(th0, s2); nonlin <- c(nonlin, any_psi)
  # compound-symmetric residuals on the linear scale (variance, covariance), as a random intercept: V is linear in them
  cs_lin <- !is.null(rs) && identical(rs$type, "cs")
  prs <- length(th0) + seq_along(r0); th0 <- c(th0, if (cs_lin) c(s2 * r0[1], r0[-1]) else r0)
  nonlin <- c(nonlin, if (cs_lin) c(FALSE, rep(TRUE, length(r0) - 1)) else rep(TRUE, length(r0)))
  }
  # map$cov: free (tied) psi groups replace the psi positions
  A <- diag(length(th0))
  if (mapped) {
    ppos <- unlist(lapply(blocks, `[[`, "pos")); pmc <- pm[seq_along(psi_all)]
    keep <- setdiff(seq_along(th0), ppos)
    g <- unique(stats::na.omit(pmc))
    A <- cbind(sapply(g, function(gg) { v <- numeric(length(th0)); v[ppos[which(pmc == gg)]] <- 1; v }), diag(length(th0))[, keep, drop = FALSE])
    if (!length(g)) A <- diag(length(th0))[, keep, drop = FALSE]
  }
  C_of <- function(th) lapply(seq_along(terms), function(j) { b <- blocks[[j]]; st <- fit$structs[[terms[j]]]; v <- th[b$pos]
    switch(b$kind, us = { C <- matrix(0, k[j], k[j]); C[b$idx] <- v; C[upper.tri(C)] <- t(C)[upper.tri(C)]; C },
           diag = diag(v, k[j]), homdiag = diag(v, k[j]), psi = th[ps2] * st$cov(v)) })
  # prior weights: residual variance sigma^2 / w_i (the residual covariance is scaled by w^{-1/2} on both sides)
  iw <- if (is.null(fit$weights)) NULL else 1 / sqrt(as.numeric(fit$weights))
  wscale <- function(R) { if (is.null(iw)) return(R)
    if (!is.null(R$d)) { R$d <- R$d * iw^2; return(R) }
    R$B <- lapply(seq_along(R$B), function(b) R$B[[b]] * outer(iw[R$rows[[b]]], iw[R$rows[[b]]])); R }
  SRS <- function(r) wscale(rs_cov_dense(rs, r, n))
  Rsp <- if (symm_lin) {
    o1 <- rs$ord + 1L; cst <- rs$cstart
    blk_rows <- lapply(seq_len(length(cst) - 1), function(cc) o1[(cst[cc] + 1):cst[cc + 1]])
    function(th) { S <- matrix(0, Tn, Tn); S[vech_i] <- th[prs]; S[upper.tri(S)] <- t(S)[upper.tri(S)]
      wscale(bd_new(blk_rows, lapply(blk_rows, function(rr) { v <- rs$vis[rr] + 1L; S[v, v, drop = FALSE] }), n)) }
  } else function(th) { r <- th[prs]; if (cs_lin) r[1] <- r[1] / th[ps2]; bd_lin(SRS(r), th[ps2]) }
  # the parameters theta as a function of the fitted (psi by term, residual-structure parameters, sigma^2)
  th_of <- function(psil, r, s2) {
    th <- numeric(0)
    for (j in seq_along(terms)) { b <- blocks[[j]]
      th <- c(th, if (b$kind == "psi") psil[[j]] else (s2 * fit$structs[[terms[j]]]$cov(psil[[j]]))[b$idx]) }
    if (symm_lin) { sv <- rep(1, Tn); sd_r <- rs_sd(rs, r); if (!is.null(sd_r)) sv <- tapply(sd_r, rs$vis, `[`, 1)
      return(c(th, (s2 * outer(sv, sv) * rs_cor_matrix(rs, r))[vech_i])) }
    c(th, s2, if (cs_lin) c(s2 * r[1], r[-1]) else r)
  }
  # the same residual covariance in compact form (entries formed in src/krblock.cpp) and its clusters
  rlay <- rs_layout(rs, n)
  wpt <- function(pt) { if (!is.null(iw)) pt$s <- if (length(pt$s)) pt$s * iw else iw; pt }
  Rpt <- if (symm_lin) function(th) { S <- matrix(0, Tn, Tn); S[vech_i] <- th[prs]; S[upper.tri(S)] <- t(S)[upper.tri(S)]
      wpt(list(scale = 1, s = numeric(0), T = S)) }
    else function(th) { r <- th[prs]; if (cs_lin) r[1] <- r[1] / th[ps2]; wpt(c(rs_compact(rs, r), scale = th[ps2])) }
  as.list(environment())
}

# Kenward-Roger with residual correlation / variance structures or a parameter map: dense in the observations
# (KR is a small-sample method). V = sum_t Z_t (I x C_t) Z_t' + sigma^2 S R S. Covariance elements are the parameters
# of unstructured / diagonal terms (V linear in them), the structure's own parameters otherwise, with the
# second-derivative terms R_ij of Kenward and Roger (1997) for every nonlinear pair (as SAS's default KR):
# Phi_A = Phi + 2 Phi [sum_ij W_ij (Q_ij - P_i Phi P_j - R_ij / 4)] Phi, W the inverse expected REML information.
kr_dense <- function(fit, max_n = 4000, info = "expected", max_block = 2000, max_link = 500) {
  n <- fit$nobs
  e <- kr_setup(fit)
  X <- e$X; terms <- e$terms; k <- e$k; L <- e$L; rlay <- e$rlay; C_of <- e$C_of; Rsp <- e$Rsp; th0 <- e$th0; A <- e$A; nonlin <- e$nonlin
  # V is block diagonal over the components that the residual clusters and the random-effect levels connect; with
  # components of moderate size the algebra runs block by block (kr_blocks). Random-effect terms that join the blocks
  # (a site effect over subjects, crossed factors, smooths) go through the Woodbury identity: the set of terms with the
  # fewest columns (at most max_link) whose removal leaves blocks of at most max_block observations.
  nt <- length(terms); none <- rep(FALSE, nt)
  comp <- kr_components(fit, terms, rlay$rows, n)
  if (max(tabulate(comp)) <= max_block) return(kr_blocks(fit, info, comp, none, e))
  if (nt) {
    qs <- L * k
    sets <- unlist(lapply(seq_len(min(nt, 6)), function(r) utils::combn(nt, r, simplify = FALSE)), recursive = FALSE)
    sets <- sets[order(vapply(sets, function(S) sum(qs[S]), 0), lengths(sets))]
    for (S in sets) {
      if (sum(qs[S]) > max_link) next
      cs <- kr_components(fit, terms[-S], rlay$rows, n)
      if (max(tabulate(cs)) <= max_block) return(kr_blocks(fit, info, cs, seq_len(nt) %in% S, e))
    }
  }
  if (n > max_n) stop(sprintf("Kenward-Roger: the random effects and residual structure link %d observations into one block, and no set of random-effect terms with at most %d columns separates them; dense %d x %d algebra exceeds max_n = %d. Use Satterthwaite",
                              max(tabulate(comp)), max_link, n, n, max_n))
  Zs <- lapply(seq_along(terms), function(j) { i <- terms[j]; cd <- fit$re_codes[[i]]; Xt <- as.matrix(fit$re_Xt[[i]])
    Z <- matrix(0, n, L[j] * k[j]); for (a in seq_len(k[j])) Z[cbind(seq_len(n), cd * k[j] + a)] <- Xt[, a]; Z })
  Z <- if (length(Zs)) do.call(cbind, Zs) else matrix(0, n, 0); qoff <- c(0, cumsum(L * k))
  # ---- V and its inverse
  C0 <- C_of(th0)
  ZCZ <- if (length(terms)) Reduce(`+`, lapply(seq_along(terms), function(j) { Zj <- Zs[[j]]; Zj %*% kronecker(diag(L[j]), C0[[j]]) %*% t(Zj) })) else 0
  V <- as.matrix(ZCZ + bd_dense(Rsp(th0))); V <- (V + t(V)) / 2
  Vi <- chol2inv(chol(V))
  Xt_ <- Vi %*% X; Phi <- solve(crossprod(X, Xt_)); P <- Vi - Xt_ %*% Phi %*% t(Xt_)
  PZ <- P %*% Z; G <- crossprod(Z, PZ)
  # ---- derivatives in the free parameters (columns of A): D (q x q, random part) and R (n x n sparse, residual part)
  nf <- ncol(A); hstep <- function(v) 1e-4 * max(1, abs(v))
  thr <- function(dir) th0 + dir
  dpart <- function(thp, thm, h) {
    Cp <- C_of(thp); Cm <- C_of(thm)
    D <- if (length(terms)) dense_bdiag(lapply(seq_along(terms), function(j) kronecker(diag(L[j]), (Cp[[j]] - Cm[[j]]) / h))) else matrix(0, 0, 0)
    list(D = D, R = bd_lin(Rsp(thp), 1 / h, Rsp(thm), -1 / h))
  }
  first <- lapply(seq_len(nf), function(f) { h <- hstep(sum(abs(A[, f] * th0)) / max(1, sum(A[, f])))
    dpart(th0 + h * A[, f], th0 - h * A[, f], 2 * h) })
  applyV <- function(d, M) (if (ncol(Z)) Z %*% (d$D %*% crossprod(Z, M)) else 0) + bd_mul(d$R, M)
  U <- lapply(first, function(d) applyV(d, Xt_))
  Pl <- lapply(seq_len(nf), function(f) -crossprod(Xt_, U[[f]]))
  PR <- lapply(first, function(d) t(bd_mul(d$R, t(P))))                  # P R (R symmetric)
  ZPRPZ <- lapply(first, function(d) crossprod(PZ, bd_mul(d$R, PZ)))
  Inf_ <- matrix(0, nf, nf)
  for (a in seq_len(nf)) for (b in a:nf) {
    da <- first[[a]]; db <- first[[b]]
    t1 <- if (ncol(Z)) sum(diag(G %*% da$D %*% G %*% db$D)) + sum(da$D * t(ZPRPZ[[b]])) + sum(db$D * t(ZPRPZ[[a]])) else 0
    t2 <- sum(PR[[a]] * t(PR[[b]]))
    Inf_[a, b] <- Inf_[b, a] <- 0.5 * (t1 + t2)
  }
  if (info == "observed") {
    # observed REML information (mmrm's choice): -d2 l = tr(P V_a P V_b)/2 - y'P V_a P V_b P y + [V_ab terms]
    yv <- kr_response(fit)
    Py <- P %*% yv
    Vy <- lapply(first, function(d) applyV(d, Py))
    for (a in seq_len(nf)) for (b in a:nf) {
      o2 <- drop(crossprod(Vy[[a]], P %*% Vy[[b]]))
      Inf_[a, b] <- Inf_[b, a] <- -Inf_[a, b] + o2
    }
    if (any(nonlin)) for (a in seq_len(nf)) for (b in a:nf) if (nlf_any <- any(nonlin[A[, a] != 0]) || any(nonlin[A[, b] != 0])) {
      ha <- hstep(sum(abs(A[, a] * th0))); hb <- hstep(sum(abs(A[, b] * th0)))
      vab <- function(sa, sb) { th <- th0 + sa * ha * A[, a] + sb * hb * A[, b]; Cx <- C_of(th)
        list(D = if (length(terms)) dense_bdiag(lapply(seq_along(terms), function(j) kronecker(diag(L[j]), Cx[[j]]))) else matrix(0, 0, 0), R = Rsp(th)) }
      pp <- vab(1, 1); pmn <- vab(1, -1); mp <- vab(-1, 1); mm <- vab(-1, -1)
      cc4 <- 1 / (4 * ha * hb); d2 <- list(D = (pp$D - pmn$D - mp$D + mm$D) * cc4, R = bd_lin(pp$R, cc4, pmn$R, -cc4, mp$R, -cc4, mm$R, cc4))
      PV2 <- P %*% applyV(d2, diag(n))
      Inf_[a, b] <- Inf_[b, a] <- Inf_[a, b] + 0.5 * sum(diag(PV2)) - 0.5 * drop(crossprod(Py, applyV(d2, Py)))
    }
  }
  ei <- eigen(Inf_, symmetric = TRUE); W <- ei$vectors %*% (ifelse(ei$values > 1e-10 * max(ei$values), 1 / ei$values, 0) * t(ei$vectors))
  # ---- second derivatives for pairs with a nonlinear parameter
  nlf <- vapply(seq_len(nf), function(f) any(nonlin[A[, f] != 0]), NA)
  Lam <- matrix(0, ncol(X), ncol(X))
  for (a in seq_len(nf)) for (b in seq_len(nf)) {
    Qab <- crossprod(U[[a]], Vi %*% U[[b]])
    term <- Qab - Pl[[a]] %*% Phi %*% Pl[[b]]
    if (nlf[a] || nlf[b]) {
      ha <- hstep(sum(abs(A[, a] * th0))); hb <- hstep(sum(abs(A[, b] * th0)))
      vab <- function(sa, sb) { th <- th0 + sa * ha * A[, a] + sb * hb * A[, b]; Cx <- C_of(th)
        list(D = if (length(terms)) dense_bdiag(lapply(seq_along(terms), function(j) kronecker(diag(L[j]), Cx[[j]]))) else matrix(0, 0, 0), R = Rsp(th)) }
      pp <- vab(1, 1); pmn <- vab(1, -1); mp <- vab(-1, 1); mm <- vab(-1, -1)
      cc4 <- 1 / (4 * ha * hb); d2 <- list(D = (pp$D - pmn$D - mp$D + mm$D) * cc4, R = bd_lin(pp$R, cc4, pmn$R, -cc4, mp$R, -cc4, mm$R, cc4))
      Rab <- crossprod(Xt_, applyV(d2, Xt_))
      term <- term - Rab / 4
    }
    Lam <- Lam + W[a, b] * term
  }
  PhiA <- Phi + 2 * Phi %*% Lam %*% Phi
  cn <- if (is.null(fit$Ab)) colnames(fit$X) else paste0("b", seq_len(ncol(X)))
  dimnames(PhiA) <- dimnames(Phi) <- list(cn, cn)
  out <- list(Phi = Phi, PhiA = PhiA, P = Pl, W = W, Ab = fit$Ab)
  if (!is.null(fit$Ab)) { out$PhiA_full <- fit$Ab %*% PhiA %*% t(fit$Ab); dimnames(out$PhiA_full) <- dimnames(fit$vcov) } else out$PhiA_full <- PhiA
  out
}

# the response the engine fits, minus its offsets (fixed coefficients of map included), on the scale of V: the engine
# holds sqrt(w) (y - offset) for prior weights w
kr_response <- function(fit) {
  yv <- if (!is.null(fit$eng$y)) as.numeric(fit$eng$y) else as.numeric(fit$y)
  if (!is.null(fit$weights)) yv <- yv / sqrt(as.numeric(fit$weights))
  yv
}

# connected blocks of V: observations linked by a residual cluster or by a level of a random-effect term
kr_components <- function(fit, terms, rows, n) {
  kr_components_cpp(as.integer(n), lapply(terms, function(i) as.integer(fit$re_codes[[i]])), rows)
}

# residual clusters and the inputs of their correlation that do not depend on the parameters
rs_layout <- function(rs, n) {
  out <- list(kind = 0L, rows = list(), vis = integer(n), pos = numeric(n), coords = matrix(0, n, 0))
  if (is.null(rs) || rs$ncor == 0) return(out)
  if (!is.null(rs$vis)) out$vis <- as.integer(rs$vis)
  if (rs_is_block(rs)) {
    o1 <- rs$ord + 1L; cst <- rs$cstart
    out$rows <- lapply(seq_len(length(cst) - 1), function(cc) as.integer(o1[(cst[cc] + 1):cst[cc + 1]]))
    out$kind <- switch(rs$type, symm = 1L, toep = 2L, arma = 2L, spatial = 3L)
    if (out$kind == 3L) out$coords <- as.matrix(rs$coords)
    return(out)
  }
  pos <- rep(NA_real_, n); first <- which(is.na(rs$prev)); pos[first] <- 0
  nxt <- match(seq_len(n), rs$prev); cur <- first
  while (length(cur)) { nx <- nxt[cur]; ok <- !is.na(nx); cur <- nx[ok]; if (length(cur)) pos[cur] <- pos[rs$prev[cur]] + rs$dt[cur] }
  out$pos <- pos; out$rows <- lapply(unname(split(seq_len(n), rs$cl)), as.integer)
  out$kind <- if (rs$type == "cs") 5L else 4L
  out
}

# the residual correlation at parameters r in compact form (rs_cov_dense's blocks, entry by entry): SD multipliers s
# and the correlation inputs of the layout's kind
rs_compact <- function(rs, r) {
  s <- if (is.null(rs)) NULL else rs_sd(rs, r); s <- if (is.null(s)) numeric(0) else as.numeric(s)
  if (is.null(rs) || rs$ncor == 0) return(list(s = s))
  if (rs_is_block(rs)) {
    a <- rs_block_args(rs, r)
    return(switch(as.character(a$kind), `1` = list(s = s, T = a$Rfull), `2` = list(s = s, T = matrix(a$acf)),
                  `3` = list(s = s, sptype = as.integer(a$sptype), range = a$range, nugget = a$nugget)))
  }
  list(s = s, rho = r[1])
}

# Kenward-Roger block by block (src/krblock.cpp): the same parameters, derivatives and second-derivative terms as
# kr_dense, with V's blocks factored one at a time and the linking terms (link) by Woodbury. Second derivatives are formed only for pairs that share a piece of
# V (the same random-effect term, or both in the residual covariance); V_ab is zero for every other pair.
kr_blocks <- function(fit, info, comp, link, e) {
  terms <- e$terms; X <- as.matrix(e$X); th0 <- e$th0; A <- e$A; nonlin <- e$nonlin; C_of <- e$C_of; Rpt <- e$Rpt
  nt <- length(terms); nf <- ncol(A); hstep <- function(v) 1e-4 * max(1, abs(v))
  rpos <- c(e$prs, e$ps2[!is.na(e$ps2)])                           # parameters that enter the residual covariance
  tpos <- lapply(seq_len(nt), function(j) c(e$blocks[[j]]$pos, if (e$blocks[[j]]$kind == "psi") e$ps2))
  touch <- function(ps, f) length(ps) > 0 && any(A[ps, f] != 0)
  rpts <- function(ths, w) list(pts = lapply(ths, Rpt), w = w)
  base <- list(C = C_of(th0), R = rpts(list(th0), 1))
  first <- lapply(seq_len(nf), function(f) {
    h <- hstep(sum(abs(A[, f] * th0)) / max(1, sum(A[, f]))); tp <- th0 + h * A[, f]; tm <- th0 - h * A[, f]
    Cp <- C_of(tp); Cm <- C_of(tm)
    list(C = lapply(seq_len(nt), function(j) if (touch(tpos[[j]], f)) (Cp[[j]] - Cm[[j]]) / (2 * h)),
         R = if (touch(rpos, f)) rpts(list(tp, tm), c(1, -1) / (2 * h)))
  })
  nlf <- vapply(seq_len(nf), function(f) any(nonlin[A[, f] != 0]), NA)
  second <- list(); pa <- pb <- integer(0)
  for (a in seq_len(nf)) for (b in a:nf) if (nlf[a] || nlf[b]) {
    ta <- vapply(tpos, function(ps) touch(ps, a) && touch(ps, b), NA); ra <- touch(rpos, a) && touch(rpos, b)
    if (!any(ta) && !ra) next
    ha <- hstep(sum(abs(A[, a] * th0))); hb <- hstep(sum(abs(A[, b] * th0)))
    th4 <- list(th0 + ha * A[, a] + hb * A[, b], th0 + ha * A[, a] - hb * A[, b], th0 - ha * A[, a] + hb * A[, b], th0 - ha * A[, a] - hb * A[, b])
    cc <- c(1, -1, -1, 1) / (4 * ha * hb)
    C <- vector("list", nt)
    if (any(ta)) { Cs <- lapply(th4, C_of); for (j in which(ta)) C[[j]] <- cc[1] * Cs[[1]][[j]] + cc[2] * Cs[[2]][[j]] + cc[3] * Cs[[3]][[j]] + cc[4] * Cs[[4]][[j]] }
    R <- if (ra) rpts(th4, cc)
    second[[length(second) + 1]] <- list(C = C, R = R); pa <- c(pa, a); pb <- c(pb, b)
  }
  yv <- if (info == "observed") kr_response(fit) else numeric(nrow(X))
  tl <- lapply(terms, function(i) list(codes = as.integer(fit$re_codes[[i]]), Xt = as.matrix(fit$re_Xt[[i]])))
  kr <- kr_block_cpp(comp - 1L, max(comp), X, as.numeric(yv), tl, as.logical(link), e$rlay, base, first, second, as.integer(pa), as.integer(pb),
                     info == "observed", omni_threads())
  Phi <- kr$Phi; PhiA <- kr$PhiA
  cn <- if (is.null(fit$Ab)) colnames(fit$X) else paste0("b", seq_len(ncol(X)))
  dimnames(PhiA) <- dimnames(Phi) <- list(cn, cn)
  out <- list(Phi = Phi, PhiA = PhiA, P = kr$P, W = kr$W, Ab = fit$Ab, Info = kr$Info)
  if (!is.null(fit$Ab)) { out$PhiA_full <- fit$Ab %*% PhiA %*% t(fit$Ab); dimnames(out$PhiA_full) <- dimnames(fit$vcov) } else out$PhiA_full <- PhiA
  out
}

# residual covariance S R S, block-diagonal by the correlation clusters (bd_* matrices)
rs_cov_dense <- function(rs, r, n) {
  if (is.null(rs)) return(bd_diag(rep(1, n)))
  s <- rs_sd(rs, r); if (is.null(s)) s <- rep(1, n)
  if (rs$ncor == 0) return(bd_diag(s^2))
  if (rs_is_block(rs)) {
    a <- rs_block_args(rs, r); o1 <- rs$ord + 1L; cst <- rs$cstart
    rows <- lapply(seq_len(length(cst) - 1), function(cc) o1[(cst[cc] + 1):cst[cc + 1]])
    B <- lapply(rows, function(rr) { m <- length(rr); v <- rs$vis[rr]
      R <- switch(as.character(a$kind), `1` = a$Rfull[v + 1L, v + 1L, drop = FALSE],
                  `2` = { lag <- abs(outer(v, v, "-")); M <- matrix(0, m, m); ok <- lag < length(a$acf); M[ok] <- a$acf[lag[ok] + 1]; M },
                  `3` = { D <- as.matrix(stats::dist(a$coords[rr, , drop = FALSE])); rs_spcor(a$sptype, D, a$range, a$nugget) })
      R * outer(s[rr], s[rr]) })
    return(bd_new(rows, B, n))
  }
  rho <- r[1]; cl <- rs$cl
  pos <- rep(NA_real_, n); first <- which(is.na(rs$prev)); pos[first] <- 0
  nxt <- match(seq_len(n), rs$prev)
  cur <- first
  while (length(cur)) { nx <- nxt[cur]; ok <- !is.na(nx); cur <- nx[ok]; if (length(cur)) pos[cur] <- pos[rs$prev[cur]] + rs$dt[cur] }
  rows <- unname(split(seq_len(n), cl))
  B <- lapply(rows, function(c) { m <- length(c)
    R <- if (rs$type == "cs") { M <- matrix(rho, m, m); diag(M) <- 1; M } else rho^abs(outer(pos[c], pos[c], "-"))
    R * outer(s[c], s[c]) })
  bd_new(rows, B, n)
}

# Kenward-Roger F test and denominator df for L beta = beta0 (Kenward and Roger 1997): the Wald statistic with the
# adjusted covariance PhiA, scaled by lambda and referred to F(ell, m) (kr_scale_cpp)
kr_test <- function(fit, L, beta0 = 0, info = "expected") {
  kp <- kr_pieces(fit, info = info)
  L <- rbind(L); if (all(beta0 == 0) && lrank(L) < nrow(L)) L <- row_basis(L)   # dependent rows: the same hypothesis
  Lfull <- L; if (!is.null(kp$Ab)) L <- L %*% kp$Ab        # map$beta: the test in the free coefficients
  if (all(abs(L) < 1e-14)) return(list(F = NA_real_, Funscaled = NA_real_, numdf = nrow(L), dendf = NA_real_, scale = NA_real_))
  ell <- lrank(L)
  ks <- kr_scale_cpp(as.matrix(kp$Phi), as.matrix(L), lapply(kp$P, as.matrix), as.matrix(kp$W), as.integer(ell))
  d <- Lfull %*% fit$beta - beta0
  Wald <- drop(t(d) %*% solve(L %*% kp$PhiA %*% t(L), d))
  list(F = ks$scale * Wald / ell, Funscaled = Wald / ell, numdf = ell, dendf = ks$df, scale = ks$scale)
}

# Kenward-Roger df of single-row hypotheses, all rows at once. With one row l the matrix Theta = l l' / (l' Phi l) has
# rank one, so tr(U_i) = q' P_i q / (l' Phi l) with q = Phi l, tr(U_i U_j) = tr(U_i) tr(U_j) and A1 = A2: the df need
# one product Phi l per row and no p x p products per variance parameter (the same formulas as kr_test with ell = 1)
kr_df1 <- function(fit, L, info = "expected") {
  L <- rbind(L); kp <- kr_pieces(fit, info = info)
  Lf <- if (!is.null(kp$Ab)) L %*% kp$Ab else L
  zero <- apply(abs(Lf) < 1e-14, 1, all)
  Phi <- as.matrix(kp$Phi); Q <- Phi %*% t(Lf); s <- colSums(t(Lf) * Q)
  a <- matrix(vapply(kp$P, function(Pi) colSums(Q * (as.matrix(Pi) %*% Q)), numeric(nrow(L))), nrow(L))
  tr <- a / s; A <- rowSums((tr %*% as.matrix(kp$W)) * tr)
  B <- 3.5 * A; Es <- 1 / (1 - A); Vs <- 2 * (1 - B / 7) / ((1 - 2 * B / 7)^2 * (1 - 4 * B / 7))
  m <- 4 + 3 / (Vs / (2 * Es^2) - 1)
  out <- ifelse(A > 0 & is.finite(A) & is.finite(m) & m > 2, m, Inf); out[zero] <- NA_real_
  out
}

# ---- between-within (containment) df, nlme style --------------------------------------------
bw_df <- function(fit) {
  if (!is.null(fit$cache$bw)) return(fit$cache$bw)
  X <- fit$X; n <- nrow(X); p <- ncol(X)
  terms <- which(vapply(fit$re, function(r) r$kind == "term", NA))
  if (!length(terms)) { out <- rep(n - p, p); names(out) <- colnames(X); return(out) }
  codes <- lapply(fit$re_codes[terms], function(cd) cd + 1L)
  ng <- vapply(codes, function(cd) length(unique(cd)), 0L)
  codes <- codes[!duplicated(ng) | TRUE]
  o <- order(ng); codes <- codes[o]; ng <- ng[o]
  keep <- !duplicated(ng); codes <- codes[keep]; ng <- ng[keep]
  # nested check: each inner group lies within one outer group
  for (i in seq_along(codes)[-1]) {
    if (any(tapply(codes[[i - 1]], codes[[i]], function(z) length(unique(z))) > 1)) {
      out <- rep(NA_real_, p); names(out) <- colnames(X); fit$cache$bw <- out; return(out) }
  }
  Q <- length(codes)
  lev <- integer(p)                                # 0 = population, i = level i, Q + 1 = residual
  for (j in seq_len(p)) {
    xj <- X[, j]
    if (all(xj == xj[1])) { lev[j] <- 0; next }
    lev[j] <- Q + 1
    for (i in seq_len(Q)) {
      varies <- any(tapply(xj, codes[[i]], function(z) max(z) - min(z) > 1e-12 * (1 + max(abs(z)))))
      if (!varies) { lev[j] <- i; break }
    }
  }
  nlev <- c(1, ng, n)
  dfl <- vapply(seq_len(Q + 1), function(i) nlev[i + 1] - nlev[i] - sum(lev == i), 0)
  out <- vapply(seq_len(p), function(j) if (lev[j] == 0) dfl[Q + 1] else dfl[lev[j]], 0)
  names(out) <- colnames(X)
  fit$cache$bw <- out
  out
}

# ---- cluster-robust covariance -----------------------------------------------------------------
default_cluster <- function(fit) {
  terms <- which(vapply(fit$re, function(r) r$kind == "term", NA))
  if (!length(terms)) return(seq_len(fit$nobs))
  ng <- vapply(fit$re_codes[terms], function(cd) length(unique(cd)), 0L)
  j <- terms[which.min(replace(ng, ng < 2, Inf))]
  fit$re_codes[[j]] + 1L
}

resolve_cluster <- function(fit, cluster) {
  if (is.null(cluster)) return(default_cluster(fit))
  if (is.character(cluster) && length(cluster) == 1 && !is.null(fit$cache$clusters[[cluster]])) return(fit$cache$clusters[[cluster]])
  out <- resolve_cluster_(fit, cluster)
  if (is.character(cluster) && length(cluster) == 1) { if (is.null(fit$cache$clusters)) fit$cache$clusters <- list(); fit$cache$clusters[[cluster]] <- out }
  out
}
resolve_cluster_ <- function(fit, cluster) {
  if (inherits(cluster, "formula")) cluster <- eval(cluster[[2]], fit$frame$data_orig, fit$frame$env)
  else if (is.character(cluster) && length(cluster) == 1) { cluster <- fit$frame$data_orig[[cluster]]; if (is.null(cluster)) stop("cluster variable not found in the data") }
  if (length(cluster) != fit$nobs) cluster <- cluster[fit$frame$rows]
  as.integer(factor(cluster))
}

# per-cluster estimating-function contributions for beta (rows = clusters) and the bread
# map$beta: coefficients and covariance in the free (tied) coefficients, and back to the full vector
beta_free <- function(fit) if (is.null(fit$Ab)) fit$beta else fit$beta[apply(fit$Ab, 2, function(a) which(a == 1)[1])]
vcov_free <- function(fit) { if (is.null(fit$Ab)) return(fit$vcov); Ap <- solve(crossprod(fit$Ab), t(fit$Ab)); Ap %*% fit$vcov %*% t(Ap) }
robust_pieces <- function(fit, cluster = NULL) {
  ptr <- engine_ptr(fit); cl <- resolve_cluster(fit, cluster)
  if (fit$family$code == 0) {
    Xe <- fit$eng$X
    if (!is.null(fit$rs)) Xe <- rs_whiten(fit$rs, fit$rs_par, Xe)
    ye <- if (!is.null(fit$rs)) drop(rs_whiten(fit$rs, fit$rs_par, fit$eng$y)) else fit$eng$y
    e <- ye - drop(Xe %*% beta_free(fit))
    ViX <- engine_woodbury(ptr, Xe) / fit$sigma^2
    if (!is.null(fit$rs) && fit$rs$ncor) warning("cluster-robust covariance with residual correlation uses whitened residuals")
    S <- rowsum(ViX * e, cl)
    bread <- vcov_free(fit)
  } else {
    parts <- engine_glmm_parts(ptr, fit$epar)
    Xe <- fit$eng$X
    sc <- Xe * (parts$score - parts$e / 2)
    clx <- if (!is.null(fit$cratio)) cl[fit$cratio$id] else cl
    S <- rowsum(sc, clx)
    if (!is.null(fit$cratio)) {
      bi <- (length(fit$opt_par) - ncol(Xe) - length(fit$extra)) + seq_len(ncol(Xe))
    } else bi <- (if (fit$nore) 0 else fit$map$npsi) + seq_len(ncol(Xe))
    Hbb <- fit$H[bi, bi, drop = FALSE] / 2
    bread <- solve(Hbb)
    if (!is.null(fit$cratio)) {    # report the beta block only (thresholds first in the expanded design)
      K1 <- length(fit$thresholds); keep <- K1 + seq_len(length(fit$beta))
      return(list(S = S[, , drop = FALSE], bread = bread, G = nrow(S), keep = keep))
    }
  }
  list(S = S, bread = bread, G = nrow(S), keep = seq_len(ncol(S)))
}

vcov_robust <- function(fit, type = c("CR1", "CR0", "CR2", "CR3"), cluster = NULL) {
  type <- match.arg(type)
  if (type == "CR2") { cp <- cr2_pieces(fit, cluster); V <- cp$V; attr(V, "clusters") <- cp$G; attr(V, "type") <- "CR2"; return(V) }
  if (type == "CR3") return(vcov_cr3(fit, cluster))
  rp <- robust_pieces(fit, cluster)
  meat <- crossprod(rp$S)
  V <- rp$bread %*% meat %*% rp$bread
  if (type == "CR1") V <- V * rp$G / (rp$G - 1)
  V <- V[rp$keep, rp$keep, drop = FALSE]
  if (!is.null(fit$Ab)) V <- fit$Ab %*% V %*% t(fit$Ab)
  dimnames(V) <- dimnames(fit$vcov)
  attr(V, "clusters") <- rp$G
  V
}

# CR3 (Bell and McCaffrey 2002; the cluster jackknife up to (G - 1) / G) for models without random effects:
# sum_j (I - C_j)^{-1} s_j s_j' (I - C_j)^{-1}, with I the information of the coefficients, C_j cluster j's share
# of it and s_j its score. This is (X'WX)^{-1} sum_j X_j'W_j (I - H_jj)^{-1} e_j e_j' (I - H_jj)^{-1} W_j X_j (X'WX)^{-1}
# written with the p x p matrices I - C_j (the information without cluster j) in place of the n_j x n_j ones.
vcov_cr3 <- function(fit, cluster = NULL) {
  if (!fit$nore) stop("CR3 is available for models without random effects; use CR2 (or CR0 / CR1)")
  if (fit$family$ordinal || !is.null(fit$cratio) || !is.null(fit$zprob) || isTRUE(fit$multi)) stop("CR3: not available for this model; use CR0 or CR1")
  ptr <- engine_ptr(fit); cl <- resolve_cluster(fit, cluster)
  Xe <- fit$eng$X
  if (fit$family$code == 0) {
    if (!is.null(fit$rs)) Xe <- rs_whiten(fit$rs, fit$rs_par, Xe)
    ye <- if (!is.null(fit$rs)) drop(rs_whiten(fit$rs, fit$rs_par, fit$eng$y)) else fit$eng$y
    e <- ye - drop(Xe %*% beta_free(fit)); ViX <- engine_woodbury(ptr, Xe) / fit$sigma^2
    sc <- ViX * e; WX <- ViX
  } else {
    parts <- engine_glmm_parts(ptr, fit$epar); sc <- Xe * (parts$score - parts$e / 2)
    eta <- drop(Xe %*% beta_free(fit)) + (if (is.null(fit$eng$offset)) 0 else fit$eng$offset)
    engine_dev(ptr, fit$epar); WX <- Xe * (-engine_family_derivs(ptr, eta)[, 3])
  }
  I <- crossprod(Xe, WX); ids <- split(seq_len(nrow(Xe)), cl)
  V <- matrix(0, ncol(Xe), ncol(Xe)); bad <- 0L
  for (j in ids) {
    sj <- colSums(sc[j, , drop = FALSE]); Ij <- I - crossprod(Xe[j, , drop = FALSE], WX[j, , drop = FALSE])
    a <- tryCatch(solve(Ij, sj), error = function(e) NULL)
    if (is.null(a)) { bad <- bad + 1L; next }
    V <- V + tcrossprod(a)
  }
  if (bad) { warning("CR3: leaving out ", bad, " cluster(s) makes the coefficients inestimable (a cluster holds all of some ",
                     "level or the whole support of a covariate); the covariance is not available"); V[] <- NA_real_ }
  if (!is.null(fit$Ab)) V <- fit$Ab %*% V %*% t(fit$Ab)
  dimnames(V) <- dimnames(fit$vcov); attr(V, "clusters") <- length(ids); attr(V, "type") <- "CR3"
  V
}

# ---- one function for df of single-df contrasts --------------------------------------------------
contrast_df <- function(fit, L, ddf, vtype = "model", G = NULL) {
  L <- rbind(L)
  if (fit$type %in% c("cox", "categorical", "clm", "rq", "lqmm", "rlmm")) return(rep(Inf, nrow(L)))
  if (identical(fit$type, "gee")) return(rep(if (ddf == "cluster") fit$gee$clusters - length(fit$beta) else Inf, nrow(L)))
  if (identical(vtype, "design")) return(rep(fit$svy$df, nrow(L)))
  if (vtype == "CR2") return(cr2_df(fit$cache$cr2_last, L))
  if (vtype != "model") return(rep(if (is.null(G)) Inf else G - 1, nrow(L)))
  switch(ddf,
    asymptotic = rep(Inf, nrow(L)),
    residual = rep(fit$nobs - length(fit$beta), nrow(L)),
    satterthwaite = satt_df(fit, L),
    `kenward-roger` = kr_df1(fit, L),
    `kenward-roger-observed` = kr_df1(fit, L, info = "observed"),
    `between-within` = {
      bw <- bw_df(fit)
      apply(L, 1, function(l) { nz <- which(abs(l) > 1e-12); if (!length(nz)) Inf else min(bw[nz]) })
    },
    stop("unknown ddf method: ", ddf))
}

norm_ddf <- function(fit, ddf) {
  if (fit$type %in% c("bayes", "cox", "categorical", "clm", "rq", "lqmm", "rlmm")) return("asymptotic")
  if (identical(fit$type, "gee")) {
    if (is.null(ddf)) return("asymptotic")
    d <- tolower(ddf); if (d %in% c("cluster", "clusters", "between")) return("cluster")
    if (d %in% c("asymptotic", "wald", "z", "inf")) return("asymptotic")
    stop("GEE: ddf is 'asymptotic' (z tests, default) or 'cluster' (t tests with clusters - p df)")
  }
  if (is.null(ddf)) ddf <- if (fit$type %in% c("lmm") || (fit$type == "gls" && isTRUE(fit$rs$mmrm))) "satterthwaite" else if (fit$type %in% c("lm", "gls", "rlm")) "residual" else "asymptotic"
  ddf <- tolower(ddf)
  ddf <- switch(ddf, satterthwaite = , satt = , s = "satterthwaite", `kenward-roger` = , kr = , kenward = , k = "kenward-roger",
                `kenward-roger-observed` = , `kr-observed` = , `kr-obs` = , `kenward-roger-linear` = "kenward-roger-observed",
                asymptotic = , wald = , z = , inf = "asymptotic", residual = , lm = "residual",
                `between-within` = , containment = , bw = , nlme = "between-within", stop("unknown ddf: ", ddf))
  if (fit$family$code != 0 && ddf %in% c("satterthwaite", "kenward-roger", "kenward-roger-observed")) ddf <- "asymptotic"
  if (fit$type %in% c("lm") && ddf %in% c("satterthwaite", "kenward-roger", "kenward-roger-observed", "between-within")) ddf <- "residual"
  if (fit$type == "gls" && ddf == "between-within") ddf <- "satterthwaite"
  ddf
}

# covariance of beta under the requested ddf / vcov type
beta_vcov <- function(fit, ddf, vcov_type = "model", cluster = NULL) {
  if (identical(fit$type, "gee")) { vt <- gee_vtype(vcov_type, fit$gee$vdefault); V <- fit$gee$V[[vt]]
    if (is.null(V)) stop(sprintf("the '%s' covariance is not available for this GEE fit (available: %s)", vt, paste(names(fit$gee$V), collapse = ", ")))
    attr(V, "clusters") <- fit$gee$clusters; return(V) }
  if (identical(fit$type, "rq")) { V <- rq_V(fit, vcov_type, cluster); attr(V, "clusters") <- NULL; return(V) }
  if (identical(fit$type, "lqmm")) { V <- lqmm_V(fit, vcov_type); attr(V, "clusters") <- NULL; return(V) }
  if (fit$type %in% c("categorical", "clm")) { if (vcov_type != "model") stop("categorical models: model-based covariance only"); return(fit$vcov) }
  if (identical(fit$type, "rlmm")) { if (vcov_type != "model") stop("robust mixed models: the sandwich of the estimating equations only (vcov = 'model')"); return(fit$vcov) }
  if (identical(fit$type, "cox")) {
    if (!vcov_type %in% c("model", "robust")) stop("Cox models: vcov is 'model' or 'robust' (cluster() in the formula gives the clusters)")
    V <- fit$cox$V[[vcov_type]]
    if (is.null(V)) stop("robust covariance is available for Cox models without random effects")
    attr(V, "clusters") <- NULL; return(V)
  }
  if (identical(vcov_type, "design")) { V <- fit$svy$V; attr(V, "clusters") <- NULL; return(V) }
  if (vcov_type != "model") return(vcov_robust(fit, vcov_type, cluster))
  if (ddf %in% c("kenward-roger", "kenward-roger-observed")) { kp <- kr_pieces(fit, info = if (ddf == "kenward-roger") "expected" else "observed")
    return(if (is.null(kp$PhiA_full)) kp$PhiA else kp$PhiA_full) }
  fit$vcov
}

# ---- CR2 (Bell-McCaffrey) for gaussian models, working model = fitted model ---------------------
# A_j = D_j' B_j^{-1/2} D_j with V_j = D_j' D_j and B_j = D_j (V_j - X_j M X_j') D_j', M = (X'V^{-1}X)^{-1};
# V_CR2 = M [sum_j X_j' W_j A_j e_j e_j' A_j W_j X_j] M with W_j = V_j^{-1} (Pustejovsky and Tipton 2018).
# Stored per cluster for the small-sample df: Q_j = (A_j W_j X_j)' V_j (A_j W_j X_j), K_j = X_j' A_j W_j X_j.
cr2_pieces <- function(fit, cluster = NULL) {
  cl <- resolve_cluster(fit, cluster)
  key <- paste(length(cl), sum(as.numeric(cl) * seq_along(cl)), sep = ":")
  if (!is.null(fit$cache$cr2[[key]])) { fit$cache$cr2_last <- fit$cache$cr2[[key]]; return(fit$cache$cr2[[key]]) }
  if (fit$family$code != 0) {
    out <- cr2_glm_pieces(fit, cl); out$key <- key
    if (is.null(fit$cache$cr2)) fit$cache$cr2 <- list()
    fit$cache$cr2[[key]] <- out; fit$cache$cr2_last <- out
    return(out)
  }
  Xe <- fit$eng$X; ye <- fit$eng$y; Xt <- fit$eng$Xt
  if (!is.null(fit$rs)) { Xe <- rs_whiten(fit$rs, fit$rs_par, Xe); ye <- drop(rs_whiten(fit$rs, fit$rs_par, ye)); Xt <- lapply(Xt, function(x) rs_whiten(fit$rs, fit$rs_par, x)) }
  e <- ye - drop(Xe %*% beta_free(fit))
  M <- vcov_free(fit)
  terms <- if (fit$nore) integer(0) else seq_along(fit$re)
  Ts <- lapply(terms, function(i) { k <- ncol(Xt[[i]]); Tm <- matrix(0, k, k); Tm[lower.tri(Tm, diag = TRUE)] <- fit$theta[fit$map$toff[i] + seq_len(k * (k + 1) / 2)]; Tm })
  G <- max(cl)
  cc <- cr2_core(Xe, e, cl, G, lapply(fit$re_codes[terms], as.integer), lapply(Xt[terms], as.matrix), Ts, fit$sigma^2, unname(M))
  if (!is.null(cc$crossed)) stop("CR2 needs the random effects nested within clusters ('", fit$re[[terms[cc$crossed]]]$group, "' crosses them)")
  V <- M %*% crossprod(cc$S) %*% M; if (!is.null(fit$Ab)) V <- fit$Ab %*% V %*% t(fit$Ab); dimnames(V) <- dimnames(fit$vcov)
  out <- list(V = V, Q = cc$Q, K = cc$K, M = unname(M), G = G, key = key, Ab = fit$Ab)
  if (is.null(fit$cache$cr2)) fit$cache$cr2 <- list()
  fit$cache$cr2[[key]] <- out; fit$cache$cr2_last <- out
  out
}

# ---- CR2 for non-gaussian models: the working model on the response scale --------------------------------------
# The working model of Pustejovsky and Tipton (2018) for a GLM, on the response scale, extended to random effects
# nested within clusters: design D X (D = d mu / d eta), working covariance Theta_j = diag(Var(y | b)) +
# D_j Z_j Sigma Z_j' D_j (proportions with trials as prior weights for binomial), W_j = Theta_j^{-1}, residuals
# y - mu + D Z b (the linearized marginal residual; y - mu for a GLM). The per-cluster algebra is cr2_work_core;
# Q_j and K_j as in the gaussian case, for the Bell-McCaffrey df and the HTZ test.
cr2_glm_pieces <- function(fit, cl) {
  fam <- fit$family
  if (fam$ordinal || !is.null(fit$cratio)) stop("CR2 is not available for ordinal models; use CR0 or CR1")
  if (!is.null(fit$zprob) || isTRUE(fam$truncated)) stop("CR2 is not available with zero-inflation, hurdles or truncation; use CR0 or CR1")
  if (isTRUE(fit$multi)) stop("CR2 is not available with random effects in the zero or dispersion model; use CR0 or CR1")
  kinds <- vapply(fit$re, `[[`, "", "kind")
  if (any(kinds == "smooth")) stop("CR2 needs every random effect nested within clusters (smooth terms cross them); use CR0 or CR1")
  terms <- if (fit$nore) integer(0) else which(kinds == "term")
  m <- if (is.null(fit$trials)) 1 else fit$trials; pw <- if (is.null(fit$weights)) 1 else fit$weights
  eta <- fit$eta; ys <- fit$y / m; mus <- fit$fitted / m
  v <- cond_var(fit) / m^2 / pw
  D <- fam$mu.eta(eta)
  Xd <- D * (if (is.null(fit$Ab)) fit$X else fit$X %*% fit$Ab)
  Zb <- if (length(terms)) re_eta_add(rep(0, fit$nobs), lapply(fit$re_codes[terms], as.integer), lapply(fit$re_Xt[terms], as.matrix),
                                      lapply(terms, function(i) { B <- fit$ranef[[fit$re[[i]]$group]]; B[, colnames(fit$re_Xt[[i]]), drop = FALSE] })) else 0
  r <- ys - mus + D * Zb
  Tl <- lapply(terms, function(i) term_T(fit, i) * (if (fit$family$code == 0) fit$sigma else 1))
  for (t in seq_along(terms)) {                  # nesting: each level of each term inside one cluster
    cd <- fit$re_codes[[terms[t]]]; nc <- tapply(cl, cd, function(z) length(unique(z)))
    if (any(nc > 1)) stop("CR2 needs the random effects nested within clusters ('", fit$re[[terms[t]]]$group, "' crosses them)")
  }
  clf <- as.integer(factor(cl)); G <- max(clf)
  RL <- lapply(seq_along(terms), function(t) D * (as.matrix(fit$re_Xt[[terms[t]]]) %*% Tl[[t]]))
  cc <- cr2_work_core(Xd, r, rep_len(as.numeric(v), fit$nobs), clf, G, lapply(fit$re_codes[terms], as.integer), RL)
  M <- cc$M
  V <- M %*% crossprod(cc$S) %*% M; if (!is.null(fit$Ab)) V <- fit$Ab %*% V %*% t(fit$Ab); dimnames(V) <- dimnames(fit$vcov)
  list(V = V, Q = cc$Q, K = cc$K, M = unname(M), G = G, Ab = fit$Ab)
}

# Bell-McCaffrey Satterthwaite df for single contrasts (rows of L)
cr2_df <- function(cp, L) { L <- rbind(L); if (!is.null(cp$Ab)) L <- L %*% cp$Ab; cr2_df_core(cp$Q, cp$K, cp$M, cp$M %*% t(L)) }

# Hotelling T^2 approximation (HTZ) for multi-df tests
cr2_htz <- function(cp, L, beta) {
  L <- rbind(L); q <- nrow(L)
  na_out <- c(F = NA_real_, numdf = q, dendf = NA_real_)
  if (q >= cp$G) return(na_out)        # a q-df robust test needs more than q clusters
  A <- cp$M %*% t(if (is.null(cp$Ab)) L else L %*% cp$Ab)
  Om <- cr2_traces(cp$Q, cp$K, cp$M, A)$Omega
  eo <- eigen((Om + t(Om)) / 2, symmetric = TRUE)
  if (min(eo$values) <= 1e-12 * max(eo$values)) return(c(F = NA_real_, numdf = q, dendf = NA_real_))
  Rm <- eo$vectors %*% (t(eo$vectors) / sqrt(eo$values))
  den <- cr2_traces(cp$Q, cp$K, cp$M, A %*% Rm)$den
  eta <- q * (q + 1) / den
  if (!is.finite(eta) || eta - q + 1 <= 0) return(na_out)
  d <- L %*% beta
  Qs <- tryCatch(drop(t(d) %*% solve(L %*% cp$V %*% t(L), d)), error = function(e) NA_real_)
  if (is.na(Qs)) return(c(F = NA_real_, numdf = q, dendf = NA_real_))   # robust covariance singular for this L (too few clusters)
  c(F = (eta - q + 1) / (eta * q) * Qs, numdf = q, dendf = eta - q + 1)
}

rs_spcor <- function(type, D, range, nugget) {
  r <- D / range
  v <- switch(as.character(type), `1` = exp(-r), `2` = exp(-r^2), `3` = ifelse(r < 1, 1 - r, 0), `4` = 1 / (1 + r^2),
              `5` = ifelse(r < 1, 1 - 1.5 * r + 0.5 * r^3, 0))
  out <- (1 - nugget) * v; out[D <= 0] <- 1; out
}

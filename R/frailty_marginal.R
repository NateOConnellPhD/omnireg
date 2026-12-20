# ---------------------------------------------------------------------------------------------
# Population-averaged (marginal) survival and restricted mean survival from Cox models with random intercepts
# (log-normal frailties, coxme's model) or a shared gamma frailty: the conditional cumulative hazard of a covariate
# profile, H(t) = H0(t) exp(x'beta), integrated over the frailty distribution of a new cluster,
#   gamma:      S(t) = (1 + theta H(t))^(-1/theta);
#   log-normal: S(t) = E exp(-H(t) exp(Z sqrt(v))), Z ~ N(0, 1), v the sum of the intercept variances (Gauss-Hermite).
# Standard errors by the delta method: the Breslow baseline's martingale variance, the joint covariance of the
# coefficients and predicted frailties (the inverse penalized information; the baseline depends on both), and the
# frailty variance's sampling variance (gamma: the profile likelihood's curvature; log-normal: the Laplace deviance's
# Hessian) with its total effect on the curve, including the shift of the coefficients and frailties with it
# (implicit function theorem: d(beta, b)/d psi = I_pen^-1 d(penalty gradient)/d psi). By profile-likelihood theory the
# variance parameter's estimate is asymptotically uncorrelated with the conditional estimates at its true value.
# ---------------------------------------------------------------------------------------------

frailty_marginal <- function(fit, nd, times = NULL, level = 0.95, tau = NULL) {
  gam <- !is.null(fit$cox$frailty)
  if (!gam) for (r in fit$re) if (ncol(as.matrix(r$Xt)) != 1 || any(as.matrix(r$Xt) != 1))
    stop("marginal survival: Cox models with random intercepts (or a shared gamma frailty); random slopes are not supported")
  det <- fit$cox$details; sv <- fit$cox$surv; n <- fit$nobs; p <- length(fit$beta)
  b <- as.numeric(fit$cox$b); q <- length(b)
  offs <- fit$cox$offs; nt <- length(fit$re)
  if (!gam) {
    # log-normal frailties: the baseline that maximizes the (Laplace) integrated likelihood weights each subject by the
    # posterior mean of exp(b), exp(b_hat + v / 2), not by exp(b_hat) (whose shrinkage would inflate the baseline)
    cv <- unlist(lapply(fit$condvar, function(v) if (is.list(v)) v[[1]] else v))
    if (length(cv) == q) det <- tryCatch(cox_details(fit$cox$ptr, fit$beta, b + cv / 2),
                                         error = function(e) stop("marginal survival: the fit's data pointer is gone (a saved fit); refit the model in this session"))
  }
  codes <- lapply(seq_len(nt), function(t) as.integer(fit$re_codes[[t]]) + offs[t] + 1L)       # positions in b
  sig2 <- if (gam) NA_real_ else vapply(fit$varcor, function(S) as.numeric(as.matrix(S)[1, 1]), 0)
  theta <- if (gam) fit$cox$frailty$theta else NA_real_
  if (gam && theta <= 0) { gam <- FALSE; sig2 <- 0 }
  # the penalized information on the (beta, b) scale and its inverse
  info <- fit$cox$info
  if (!isTRUE(fit$cox$frailty$distribution == "gamma")) {              # log-normal fits keep it on the spherical u = b / sigma scale
    sd_b <- numeric(q); for (t in seq_len(nt)) sd_b[offs[t] + seq_len(fit$ngrps[t])] <- sqrt(sig2[t])
    Vu <- tryCatch(chol2inv(chol(info)), error = function(e) solve(info))
    J <- c(rep(1, p), sd_b); Vb <- Vu * outer(J, J)
  } else Vb <- tryCatch(chol2inv(chol(info)), error = function(e) solve(info))
  w <- if (is.null(fit$weights)) rep(1, n) else as.numeric(fit$weights)
  r_i <- w * exp(det$eta - det$shift)
  start <- if (is.null(sv$start)) rep(-Inf, n) else sv$start; stop_ <- sv$stop
  strat <- as.integer(fit$cox$strat); if (!length(strat)) strat <- rep(0L, n)
  X0 <- pop_L(fit, nd)$L; eta0 <- drop(X0 %*% fit$beta); sc <- cox_strata_new(fit, nd)
  # variance parameters: their covariance and the shift of (beta, b) with them
  if (gam) { Vpsi <- matrix(fit$cox$frailty$var_theta); if (!is.finite(Vpsi)) Vpsi[] <- 0
    dpen <- matrix(c(rep(0, p), (exp(b) - 1) / theta^2), ncol = 1) }
  else { Vpsi <- tryCatch(2 * solve(fit$H), error = function(e) matrix(0, nt, nt)); if (any(!is.finite(Vpsi))) Vpsi[] <- 0
    dpen <- matrix(0, p + q, nt); for (t in seq_len(nt)) { ii <- offs[t] + seq_len(fit$ngrps[t]); dpen[p + ii, t] <- 2 * b[ii] / sig2[t]^1.5 } }
  dth <- Vb %*% dpen                                                     # d(beta, b) / d psi
  gh <- gh_normal(40L); z <- stats::qnorm(1 - (1 - level) / 2)
  # marginal survival and its partial derivatives in H and in the variance parameters
  surv_m <- function(H) {
    if (gam) { S <- (1 + theta * H)^(-1 / theta)
      list(S = S, dH = -(1 + theta * H)^(-1 / theta - 1), dpsi = matrix(S * (log1p(theta * H) / theta^2 - H / (theta * (1 + theta * H))), ncol = 1)) }
    else { v <- sum(sig2); sv_ <- sqrt(v); E <- outer(H, exp(sv_ * gh$z)); K <- exp(-E)
      S <- drop(K %*% gh$w); dH <- -drop((K * exp(rep(sv_ * gh$z, each = length(H)))) %*% gh$w)
      dv <- if (v > 0) -drop((K * E * rep(gh$z / (2 * sv_), each = length(H))) %*% gh$w) else rep(0, length(H))
      list(S = S, dH = dH, dpsi = outer(dv, 2 * sqrt(sig2))) }                       # d/d sigma_t = dS/dv 2 sigma_t
  }
  out <- vector("list", nrow(nd)); rm_out <- NULL
  for (i in seq_len(nrow(nd))) {
    j <- which(det$stratum == sc[i]); j <- j[order(det$time[j])]; tj <- det$time[j]; nj <- length(j)
    r0 <- exp(eta0[i] - det$shift)
    H <- cumsum(det$hazard[j] * r0); mvar <- cumsum(det$hazard2[j] * r0^2)
    Gb <- r0 * (outer(det$hazard[j], X0[i, ]) - det$xbar_h[j, , drop = FALSE]); Gb <- apply(Gb, 2, cumsum); if (!is.matrix(Gb)) Gb <- matrix(Gb, nrow = nj)
    # d H / d b: risk-set sums of the frailties' design at each event time (difference arrays over the at-risk range)
    ins <- which(strat == sc[i]); lo_i <- findInterval(start[ins], tj) + 1L; hi_i <- findInterval(stop_[ins], tj)
    keep <- hi_i >= lo_i; rr <- r_i[ins][keep]; A <- numeric(q * (nj + 1))
    for (t in seq_len(nt)) { cg <- codes[[t]][ins][keep]
      for (sgn in c(1, -1)) { col <- if (sgn > 0) lo_i[keep] else hi_i[keep] + 1L; li <- cg + q * (col - 1L)
        sm1 <- rowsum(rr, li); ix <- as.integer(rownames(sm1)); A[ix] <- A[ix] + sgn * sm1[, 1] } }
    S0Z <- matrix(A, q); S0Z <- t(apply(S0Z, 1, cumsum)); if (q == 1) S0Z <- matrix(S0Z, nrow = 1)
    S0Z <- S0Z[, seq_len(nj), drop = FALSE]
    Gz <- -r0 * t(apply(S0Z * rep(det$hazard2[j], each = q), 1, cumsum)); if (!is.matrix(Gz)) Gz <- matrix(Gz, nrow = q)
    G <- rbind(t(Gb), Gz)                                              # (p + q) x times: d H(t) / d (beta, b)
    VG <- Vb %*% G
    vH <- mvar + colSums(G * VG)
    sm <- surv_m(H)
    dHdpsi <- crossprod(G, dth)                                        # times x npsi
    tot <- sm$dpsi + sm$dH * dHdpsi
    varS <- sm$dH^2 * vH + rowSums((tot %*% Vpsi) * tot)
    seS <- sqrt(pmax(varS, 0)); se_ch <- seS / sm$S
    res <- data.frame(curve = i, stratum = if (is.null(fit$cox$strata)) NA else levels(factor(fit$cox$strata))[sc[i] + 1],
                      time = tj, surv = sm$S, cumhaz = -log(sm$S), std.err = se_ch,
                      lower = sm$S * exp(-z * se_ch), upper = pmin(1, sm$S * exp(z * se_ch)))
    if (!is.null(tau)) {                                               # RMST: S is constant between event times
      kk <- which(tj < tau); wd <- diff(c(tj[kk], tau)); first <- if (length(kk)) tj[kk[1]] else tau
      est <- first + sum(sm$S[kk] * wd)
      gpar <- drop(G[, kk, drop = FALSE] %*% (sm$dH[kk] * wd))          # gradient in (beta, b) through H
      cw <- rev(cumsum(rev(sm$dH[kk] * wd)))                            # martingale: increment j moves every S(t_k), k >= j
      v_m <- sum(det$hazard2[j][kk] * r0^2 * cw^2)
      dpsi <- colSums(tot[kk, , drop = FALSE] * wd)
      vr <- v_m + drop(crossprod(gpar, Vb %*% gpar)) + drop(crossprod(dpsi, Vpsi %*% dpsi))
      rm_out <- rbind(rm_out, data.frame(profile = i, tau = tau, rmst = est, std.error = sqrt(vr), conf.low = est - z * sqrt(vr), conf.high = est + z * sqrt(vr)))
    }
    if (!is.null(times)) {
      k <- findInterval(times, res$time)
      res <- data.frame(curve = i, stratum = res$stratum[1], time = times, surv = c(1, res$surv)[k + 1], cumhaz = c(0, res$cumhaz)[k + 1],
                        std.err = c(0, res$std.err)[k + 1], lower = c(1, res$lower)[k + 1], upper = c(1, res$upper)[k + 1])
    }
    out[[i]] <- res
  }
  list(curves = do.call(rbind, out), rmst = rm_out)
}

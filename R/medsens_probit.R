# ---------------------------------------------------------------------------------------------
# Sensitivity analysis for causal mediation with a probit mediator and/or a probit outcome.
# Structural models: mediator M = mu2(T, X) + e2 (linear, e2 ~ N(0, s2^2)) or M = 1{mu2 + e2 > 0} (probit, e2 ~ N(0, 1));
# outcome Y = eta3(T, M, X) + e3 (linear, e3 ~ N(0, s3^2)) or Y = 1{eta3 + e3 > 0} (probit, e3 ~ N(0, 1)); the errors
# bivariate normal with correlation rho (an unmeasured mediator-outcome confounder; rho = 0 is sequential ignorability).
# The mediator model is the fitted one whatever rho (its marginal model does not involve rho). For each rho the outcome's
# structural parameters follow from the data:
#  * linear mediator, probit outcome: given M, e3 = rho e2 / s2 + sqrt(1 - rho^2) u, so the fitted probit of Y on (T, M, X)
#    estimates the reduced index eta~ = {eta3 + rho (M - mu2) / s2} / sqrt(1 - rho^2), inverted exactly;
#  * probit mediator, linear outcome: maximum likelihood of Y given M (the conditional density of e3 given the sign of
#    mu2 + e2: phi(e / s3) / s3 x Phi(q (mu2 + rho e / s3) / sqrt(1 - rho^2)) / Phi(q mu2), q = 2M - 1);
#  * probit mediator and outcome: maximum likelihood of Y given M, P(Y = 1 | M) = Phi2(q mu2, eta3; q rho) / Phi(q mu2).
# Effects average the potential outcomes over the rows' covariates: with a linear mediator and probit outcome
# P{Y(t, M(t')) = 1} = Phi(eta3(t, mu2(t')) / sqrt(1 + g^2 s2^2 + 2 rho g s2)), g the slope in M; with a probit mediator
# E{Y(t, M(t'))} = eta3(t, 0) + {eta3(t, 1) - eta3(t, 0)} Phi(mu2(t')) (linear outcome) and
# Phi2(mu2(t'), eta3(t, 1); rho) + Phi2(-mu2(t'), eta3(t, 0); -rho) (probit outcome). Standard errors by the delta
# method with the two-step covariance (Murphy and Topel 1985: the second step's scores are uncorrelated with the first's).
# ---------------------------------------------------------------------------------------------

medsens_probit <- function(fm, fy, treatment, med, d, rho, level) {
  kind <- function(f) {
    fam <- f$family$family; lk <- f$family$link
    if (fam == "gaussian" && lk == "identity") "linear" else if (fam == "binomial" && lk == "probit") "probit"
    else stop("reg_medsens(): mediator and outcome models must be linear (gaussian, identity) or probit (binomial, probit)")
  }
  km <- kind(fm); ky <- kind(fy)
  n <- nrow(d); tv <- d[[treatment]]; lv <- if (is.factor(tv)) levels(tv)[1:2] else c(0, 1)
  mv <- d[[med]]
  if (km == "probit") {
    mlv <- if (is.factor(mv)) levels(mv)[1:2] else if (is.logical(mv)) c(FALSE, TRUE) else c(0, 1)
    mobs <- if (is.factor(mv)) as.numeric(mv == mlv[2]) else as.numeric(mv)
  } else mobs <- as.numeric(mv)
  set2 <- function(t, m = NULL) { d1 <- d; d1[[treatment]] <- set_col(tv, lv[t + 1], n)
    if (!is.null(m)) d1[[med]] <- if (km == "probit") set_col(mv, mlv[m + 1], n) else rep(m, n); d1 }
  Xm <- lapply(0:1, function(t) { fd <- fixed_design(fm, set2(t)); list(X = fd$X, off = fd$offset) })
  Xmo <- fixed_design(fm, d); bM <- fm$beta
  Xy <- lapply(0:1, function(t) lapply(0:1, function(m) { fd <- fixed_design(fy, set2(t, m)); list(X = fd$X, off = fd$offset) }))
  Xyo <- fixed_design(fy, d)
  if (ky == "probit" && km == "linear") {          # the outcome index must be linear in the mediator
    for (t in 0:1) { d2 <- fixed_design(fy, set2(t, 2))
      if (max(abs(d2$X - 2 * Xy[[t + 1]][[2]]$X + Xy[[t + 1]][[1]]$X)) > 1e-8) stop("reg_medsens(): the outcome must be linear in the mediator") }
  }
  pM <- length(bM); pY <- length(fy$beta)
  # first-step parameters: the mediator's coefficients (and log residual SD for a linear mediator)
  th1 <- c(bM, if (km == "linear") log(fm$sigma))
  V1 <- fm$vcov[names(bM), names(bM), drop = FALSE]
  if (km == "linear") { V1 <- rbind(cbind(V1, 0), 0); V1[pM + 1, pM + 1] <- 1 / (2 * (fm$nobs - pM)) }
  mu_of <- function(th1, X) drop(X$X %*% th1[seq_len(pM)]) + X$off
  z <- stats::qnorm(1 - (1 - level) / 2)

  # ---- effects at (th1, th2, rho): control and treated ACME and ADE
  effects <- function(th1, th2, r) {
    s <- sqrt(1 - r^2); mu <- lapply(Xm, function(X) mu_of(th1, X))
    if (km == "linear") {                            # probit outcome, th2 = the reduced probit coefficients
      s2 <- exp(th1[pM + 1])
      et <- lapply(0:1, function(t) lapply(0:1, function(m) drop(Xy[[t + 1]][[m + 1]]$X %*% th2) + Xy[[t + 1]][[m + 1]]$off))
      P <- function(t, tp) { e0 <- et[[t + 1]][[1]]; gt <- et[[t + 1]][[2]] - e0
        g <- s * gt - r / s2
        idx <- s * (e0 + gt * mu[[tp + 1]]) - r * (mu[[tp + 1]] - mu[[t + 1]]) / s2
        mean(stats::pnorm(idx / sqrt(1 + g^2 * s2^2 + 2 * r * g * s2))) }
    } else {
      e3 <- lapply(0:1, function(t) lapply(0:1, function(m) drop(Xy[[t + 1]][[m + 1]]$X %*% th2[seq_len(pY)]) + Xy[[t + 1]][[m + 1]]$off))
      P <- if (ky == "linear") function(t, tp) mean(e3[[t + 1]][[1]] + (e3[[t + 1]][[2]] - e3[[t + 1]][[1]]) * stats::pnorm(mu[[tp + 1]]))
           else function(t, tp) mean(pbvn_cpp(mu[[tp + 1]], e3[[t + 1]][[2]], r) + pbvn_cpp(-mu[[tp + 1]], e3[[t + 1]][[1]], -r))
    }
    c(acme_control = P(0, 1) - P(0, 0), acme_treated = P(1, 1) - P(1, 0), ade_control = P(1, 0) - P(0, 0), ade_treated = P(1, 1) - P(0, 1))
  }

  # ---- second step for a probit mediator: the outcome given M by maximum likelihood at rho (Newton's method with the
  # exact gradient and Hessian), and the cross-derivative of its score in the mediator's coefficients
  y <- as.numeric(fy$y); q <- 2 * mobs - 1; Xo <- Xyo$X; Xmm <- Xmo$X
  cond <- function(th2, r, what = "ll") {
    s <- sqrt(1 - r^2); mu <- mu_of(th1, Xmo); eta <- drop(Xo %*% th2[seq_len(pY)]) + Xyo$offset
    if (ky == "linear") {
      ls3 <- th2[pY + 1]; s3 <- exp(ls3); zz <- (y - eta) / s3; a <- q * (mu + r * zz) / s
      ll <- sum(-ls3 - 0.5 * zz^2 - 0.5 * log(2 * pi) + stats::pnorm(a, log.p = TRUE) - stats::pnorm(q * mu, log.p = TRUE))
      if (what == "ll") return(ll)
      lam <- exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, log.p = TRUE)); lp <- -lam * (a + lam)
      Se <- (zz - lam * q * r / s) / s3; Sl <- -1 + zz^2 - lam * q * r * zz / s
      hee <- -1 / s3^2 + lp * r^2 / (s^2 * s3^2); hel <- (-2 * zz + lp * r^2 * zz / s^2 + lam * q * r / s) / s3
      hll <- -2 * zz^2 + lp * r^2 * zz^2 / s^2 + lam * q * r * zz / s
      hem <- -r * lp / (s^2 * s3); hlm <- -r * zz * lp / s^2
      g <- c(crossprod(Xo, Se), sum(Sl))
      H <- rbind(cbind(crossprod(Xo, Xo * hee), crossprod(Xo, hel)), c(crossprod(hel, Xo), sum(hll)))
      B <- rbind(crossprod(Xo, Xmm * hem), crossprod(hlm, Xmm))
    } else {
      w <- 2 * y - 1; A <- q * mu; Bq <- w * eta; R <- q * w * r
      P <- pmax(pbvn_cpp(A, Bq, R), 1e-300)
      ll <- sum(log(P) - stats::pnorm(A, log.p = TRUE))
      if (what == "ll") return(ll)
      ua <- (A - R * Bq) / s; PB <- stats::dnorm(Bq) * stats::pnorm(ua); PA <- stats::dnorm(A) * stats::pnorm((Bq - R * A) / s)
      PBB <- -Bq * PB - (R / s) * stats::dnorm(Bq) * stats::dnorm(ua); PAB <- stats::dnorm(Bq) * stats::dnorm(ua) / s
      g <- drop(crossprod(Xo, w * PB / P))
      H <- crossprod(Xo, Xo * (PBB / P - (PB / P)^2))
      B <- crossprod(Xo, Xmm * (w * q * (PAB / P - PA * PB / P^2)))
    }
    if (km == "probit" && ncol(B) < length(th1)) B <- cbind(B, matrix(0, nrow(B), length(th1) - ncol(B)))
    list(ll = ll, g = g, H = H, B = B)
  }
  fit2 <- function(r, start) {
    th <- start; f <- cond(th, r, "full")
    for (it in 1:100) {
      stp <- tryCatch(solve(-f$H, f$g), error = function(e) f$g * 1e-3)
      a <- 1
      repeat { tn <- th + a * stp; ln <- cond(tn, r); if ((is.finite(ln) && ln >= f$ll - 1e-10 * abs(f$ll)) || a < 1e-8) break; a <- a / 2 }
      dec <- ln - f$ll; th <- tn; f <- cond(th, r, "full")
      if (max(abs(a * stp)) < 1e-10 && abs(dec) < 1e-12 * (1 + abs(f$ll))) break
    }
    V2 <- tryCatch(solve(-f$H), error = function(e) pinv(-f$H))
    list(th = th, V2 = V2 + V2 %*% f$B %*% V1 %*% t(f$B) %*% V2, C21 = V2 %*% f$B %*% V1)
  }

  # ---- the effects' gradient in (th1, th2): exact for a probit mediator, central differences otherwise (pnorm only)
  eff_grad <- function(th1, th2, r) {
    k1 <- length(th1); k2 <- length(th2)
    if (km == "linear") {                            # P(t, tp) = mean Phi(u), u = idx / v
      s <- sqrt(1 - r^2); s2 <- exp(th1[pM + 1]); mu <- lapply(Xm, function(X) mu_of(th1, X))
      dPa <- function(t, tp) {
        X0 <- Xy[[t + 1]][[1]]$X; D <- Xy[[t + 1]][[2]]$X - X0
        e0 <- drop(X0 %*% th2) + Xy[[t + 1]][[1]]$off; gt <- drop(D %*% th2) + Xy[[t + 1]][[2]]$off - Xy[[t + 1]][[1]]$off
        mp <- mu[[tp + 1]]; mt <- mu[[t + 1]]; g <- s * gt - r / s2
        idx <- s * (e0 + gt * mp) - r * (mp - mt) / s2; v <- sqrt(1 + g^2 * s2^2 + 2 * r * g * s2); u <- idx / v
        dvdg <- (g * s2^2 + r * s2) / v; f <- stats::dnorm(u)
        # coefficients of the reduced probit: d idx = s (X0 + mp D), d g = s D
        dth2 <- colMeans((X0 + mp * D) * (f * s / v) - D * (f * idx / v^2 * dvdg * s))
        # mediator coefficients: d idx = s gt Xm_tp - r (Xm_tp - Xm_t) / s2
        Xp <- Xm[[tp + 1]]$X; Xt <- Xm[[t + 1]]$X
        dbm <- colMeans((Xp * (s * gt - r / s2) + Xt * (r / s2)) * (f / v))
        # log residual SD of the mediator
        dl_idx <- r * (mp - mt) / s2; dl_g <- r / s2; dl_v <- s2 * (g^2 * s2 + r * g) / v + dvdg * dl_g
        dls <- mean(f * (dl_idx / v - idx / v^2 * dl_v))
        c(dbm, dls, dth2)
      }
      return(rbind(dPa(0, 1) - dPa(0, 0), dPa(1, 1) - dPa(1, 0), dPa(1, 0) - dPa(0, 0), dPa(1, 1) - dPa(0, 1)))
    }
    mu <- lapply(Xm, function(X) mu_of(th1, X))
    XY <- lapply(0:1, function(t) lapply(0:1, function(m) Xy[[t + 1]][[m + 1]]$X))
    e3 <- lapply(0:1, function(t) lapply(0:1, function(m) drop(XY[[t + 1]][[m + 1]] %*% th2[seq_len(pY)]) + Xy[[t + 1]][[m + 1]]$off))
    dP <- function(t, tp) {                           # gradient of the mean potential outcome P(t, tp)
      mtp <- mu[[tp + 1]]; Xmt <- Xm[[tp + 1]]$X
      if (ky == "linear") {
        dg <- colMeans(XY[[t + 1]][[1]] + (XY[[t + 1]][[2]] - XY[[t + 1]][[1]]) * stats::pnorm(mtp))
        dm <- colMeans(Xmt * ((e3[[t + 1]][[2]] - e3[[t + 1]][[1]]) * stats::dnorm(mtp)))
        c(dm, rep(0, k1 - pM), dg, rep(0, k2 - pY))
      } else {
        s <- sqrt(1 - r^2); b1 <- e3[[t + 1]][[2]]; b0 <- e3[[t + 1]][[1]]
        db1 <- stats::dnorm(b1) * stats::pnorm((mtp - r * b1) / s); db0 <- stats::dnorm(b0) * stats::pnorm((-mtp + r * b0) / s)
        da1 <- stats::dnorm(mtp) * stats::pnorm((b1 - r * mtp) / s); da0 <- stats::dnorm(mtp) * stats::pnorm((b0 - r * mtp) / s)
        c(colMeans(Xmt * (da1 - da0)), colMeans(XY[[t + 1]][[2]] * db1 + XY[[t + 1]][[1]] * db0))
      }
    }
    rbind(dP(0, 1) - dP(0, 0), dP(1, 1) - dP(1, 0), dP(1, 0) - dP(0, 0), dP(1, 1) - dP(0, 1))
  }

  start2 <- if (km == "probit") c(fy$beta, if (ky == "linear") log(fy$sigma)) else fy$beta
  # walk the grid outwards from rho = 0 (warm starts)
  ord <- order(abs(rho)); fits <- vector("list", length(rho)); rows <- vector("list", length(rho))
  for (i in ord) {
    r <- rho[i]
    if (km == "linear") { th2 <- fy$beta; V2 <- fy$vcov[names(fy$beta), names(fy$beta), drop = FALSE]; C21 <- matrix(0, length(th2), length(th1)) }
    else {
      done <- which(!vapply(fits, is.null, NA)); st <- if (length(done)) fits[[done[which.min(abs(rho[done] - r))]]] else start2
      f2 <- fit2(r, st); th2 <- f2$th; V2 <- f2$V2; C21 <- f2$C21; fits[[i]] <- th2
    }
    est <- effects(th1, th2, r); J <- eff_grad(th1, th2, r)
    V <- rbind(cbind(V1, t(C21)), cbind(C21, V2))
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0))
    rows[[i]] <- data.frame(rho = r, effect = names(est), estimate = unname(est), std.error = se, conf.low = unname(est) - z * se, conf.high = unname(est) + z * se)
  }
  tab <- do.call(rbind, rows)
  ac <- tab[tab$effect %in% c("acme_control", "acme_treated"), ]
  curve <- data.frame(arm = ifelse(ac$effect == "acme_control", "control", "treated"), rho = ac$rho, acme = ac$estimate,
                      conf.low = ac$conf.low, conf.high = ac$conf.high)
  ad <- tab[tab$effect %in% c("ade_control", "ade_treated"), ]
  direct <- data.frame(arm = ifelse(ad$effect == "ade_control", "control", "treated"), rho = ad$rho, ade = ad$estimate,
                       conf.low = ad$conf.low, conf.high = ad$conf.high)
  # the rho at which each ACME is zero (root of the curve between grid points), and the R^2 products
  r2 <- function(f, k) { if (k == "linear") { yy <- f$y; 1 - f$sigma^2 * (f$nobs - length(f$beta)) / sum((yy - mean(yy))^2) }
                         else { v <- stats::var(drop(f$X %*% f$beta)); v / (v + 1) } }     # McKelvey-Zavoina for probit
  r2m <- r2(fm, km); r2y <- r2(fy, ky)
  zero <- do.call(rbind, lapply(c("control", "treated"), function(a) {
    cv <- curve[curve$arm == a, ]; sg <- sign(cv$acme); k <- which(diff(sg) != 0)
    r0 <- if (!length(k)) NA_real_ else {
      st <- if (km == "probit") fits[[which(rho == cv$rho[k[1]])[1]]] else NULL
      fz <- function(r) { if (km == "linear") effects(th1, fy$beta, r)[[paste0("acme_", a)]] else
        effects(th1, fit2(r, st)$th, r)[[paste0("acme_", a)]] }
      stats::uniroot(fz, cv$rho[c(k[1], k[1] + 1)], tol = 1e-10)$root }
    data.frame(arm = a, rho = r0, r2_partial = r0^2, r2_total = r0^2 * (1 - r2m) * (1 - r2y)) }))
  structure(list(curve = curve, direct = direct, zero = zero, treatment = treatment, mediator = med, interaction = TRUE,
                 level = level, models = c(mediator = km, outcome = ky)), class = "reg_medsens")
}

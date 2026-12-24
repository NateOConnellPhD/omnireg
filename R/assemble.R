# ---------------------------------------------------------------------------------------------
# Build the fitted-model object
# ---------------------------------------------------------------------------------------------

# Z b on the original scale, from the terms' own model matrices and the random-effects matrices
re_contrib <- function(re, ranef_mats, codes_list = NULL, Xt_list = NULL, kinds = c("term", "smooth")) {
  n <- length(re[[1]]$codes); out <- numeric(n)
  for (i in seq_along(re)) {
    if (!(re[[i]]$kind %in% kinds)) next
    cd <- if (is.null(codes_list)) re[[i]]$codes + 1L else codes_list[[i]]
    xt <- if (is.null(Xt_list)) re[[i]]$Xt else Xt_list[[i]]
    out <- re_contrib_add(out, as.integer(cd), as.matrix(xt), as.matrix(ranef_mats[[i]]))
  }
  out
}

assemble_fit <- function(obj, fr, mf, fam, X, y, trials, pw, ylev, cr, structs, re, REML, cl, env) {
  ptr <- fr$ptr; map <- obj$map; p <- ncol(X); nore <- obj$nore
  cn_b <- if (is.null(obj$Ab)) colnames(X) else paste0("b", seq_len(ncol(obj$Ab)))
  is_lmm <- fam$code == 0
  invisible(engine_dev(ptr, fr$epar))
  res <- engine_results(ptr)
  ntheta <- map$ntheta
  theta <- if (nore) 0 else fr$epar[seq_len(ntheta)]
  scale2 <- if (is_lmm) res$sigma^2 else 1
  # ---- covariance matrices and random effects per term
  th_off <- c(0, cumsum(vapply(structs, function(s) s$k * (s$k + 1) / 2, 0)))
  b <- res$b; re_off <- c(0, cumsum(vapply(re, function(r) ncol(r$Xt) * length(r$levels), 0)))
  varcor <- ranef <- vector("list", length(re)); nm <- vapply(re, `[[`, "", "group")
  psi_list <- vector("list", length(re))
  for (i in seq_along(re)) {
    k <- ncol(re[[i]]$Xt); cn <- colnames(re[[i]]$Xt)
    Tm <- matrix(0, k, k); Tm[lower.tri(Tm, diag = TRUE)] <- theta[th_off[i] + seq_len(k * (k + 1) / 2)]
    S <- scale2 * tcrossprod(Tm); dimnames(S) <- list(cn, cn); varcor[[i]] <- S
    ranef[[i]] <- matrix(b[re_off[i] + seq_len(k * length(re[[i]]$levels))], ncol = k, byrow = TRUE, dimnames = list(re[[i]]$levels, cn))
    psi_list[[i]] <- if (nore) numeric(0) else stats::setNames(fr$psi[map$poff[i] + seq_len(structs[[i]]$npar)], structs[[i]]$names)
  }
  names(varcor) <- names(ranef) <- names(psi_list) <- nm
  if (nore) { varcor <- list(); ranef <- list(); psi_list <- list() }
  is_smooth <- vapply(re, function(r) identical(r$kind, "smooth") || identical(r$kind, "fixed") || !is.null(r$aux_smooth), NA)
  is_fixedterm <- vapply(re, function(r) identical(r$kind, "fixed"), NA)
  # ---- fixed effects, family extras and their covariance
  extra <- numeric(0); vc_extra <- NULL; thresholds <- NULL; disp <- NULL
  zi_coef <- vc_zi <- disp_coef <- vc_disp <- fam_par <- NULL
  if (is_lmm) {
    beta <- stats::setNames(res$beta, cn_b); vc <- res$vcov; sigma <- res$sigma
    deviance <- fr$deviance
  } else {
    sigma <- 1
    np <- fr$np; nx <- obj$nx; pe <- ncol(obj$eng$X)
    if (!is.null(fr$V)) V <- fr$V          # mapped parameters: fixed ones have zero variance, tied ones share theirs
    else {
      Hf <- fr$H[fr$free, fr$free, drop = FALSE]
      vfull <- tryCatch(2 * solve(Hf), error = function(e) matrix(NA_real_, length(fr$free), length(fr$free)))
      V <- matrix(NA_real_, length(fr$par), length(fr$par)); V[fr$free, fr$free] <- vfull
    }
    bi <- np + seq_len(pe); xi <- np + pe + seq_len(nx)
    if (fam$family == "cratio") {
      K <- length(ylev); ai <- np + seq_len(K - 1); bi2 <- np + (K - 1) + seq_len(p)
      thresholds <- stats::setNames(fr$par[ai], paste0(ylev[-K], "|", ylev[-1]))
      vc_thr <- V[ai, ai, drop = FALSE]
      beta <- stats::setNames(fr$par[bi2], colnames(X)); vc <- V[bi2, bi2, drop = FALSE]
      vc_beta_thr <- V[c(ai, bi2), c(ai, bi2), drop = FALSE]
    } else {
      if (!isTRUE(obj$reml_lap)) { beta <- stats::setNames(fr$beta, cn_b); vc <- V[bi, bi, drop = FALSE] }
      else {      # fixed effects are the modes of the unpenalized term; their covariance its block of H^{-1}
        pf <- if (is.null(obj$Ab)) p else ncol(obj$Ab)
        beta <- stats::setNames(drop(res$b[seq_len(pf)]), cn_b)
        vc <- matrix(engine_minv_blocks(ptr, fr$epar)[[1]][, , 1], pf, pf)
        # plus the uncertainty of the variance and family parameters carried through the mode (as TMB's sdreport):
        # Var(beta) = H^{-1}_bb + J V J', J = d beta-hat / d parameters by central differences of the inner mode
        if (length(fr$free) && all(is.finite(V[fr$free, fr$free]))) {
          to_eng <- function(par) c(map$theta(par[seq_len(np)]), par[np + seq_len(nx)])
          Jb <- matrix(0, pf, length(fr$par))
          mdv <- if (is.null(fr$Jb) && !nx && !isTRUE(obj$multi)) tryCatch(engine_mode_deriv(ptr, fr$epar, map$jac(fr$par[seq_len(np)])), error = function(e) NULL)
          if (!is.null(fr$Jb)) Jb <- fr$Jb           # PQL: from the working model
          else if (!is.null(mdv)) Jb[, seq_len(np)] <- mdv[seq_len(pf), , drop = FALSE]   # implicit differentiation of the mode
          else for (j in fr$free) { h <- 1e-4 * max(1, abs(fr$par[j])); a <- b <- fr$par; a[j] <- a[j] + h; b[j] <- b[j] - h
            engine_dev(ptr, to_eng(a)); ba <- engine_results(ptr)$b[seq_len(pf)]
            engine_dev(ptr, to_eng(b)); bb <- engine_results(ptr)$b[seq_len(pf)]
            Jb[, j] <- (ba - bb) / (2 * h) }
          vc <- vc + Jb[, fr$free, drop = FALSE] %*% V[fr$free, fr$free, drop = FALSE] %*% t(Jb[, fr$free, drop = FALSE])
        }
        invisible(engine_dev(ptr, fr$epar)); res <- engine_results(ptr)
      }
      extra <- fr$extra; vc_extra <- V[xi, xi, drop = FALSE]
      if (fam$family == "cumulative") {
        K <- length(ylev); th <- cumsum(c(extra[1], exp(extra[-1])))
        J <- matrix(0, K - 1, K - 1); J[, 1] <- 1
        for (j in seq_len(K - 1)[-1]) J[j:(K - 1), j] <- exp(extra[j])
        thresholds <- stats::setNames(th, paste0(ylev[-K], "|", ylev[-1])); vc_thr <- J %*% vc_extra %*% t(J)
        vc_beta_thr <- rbind(cbind(vc_thr, J %*% V[xi, bi, drop = FALSE]), cbind(V[bi, xi, drop = FALSE] %*% t(J), vc))
      } else if (nx > 0) {
        nzi <- if (is.null(obj$eng$Xz)) 0 else ncol(obj$eng$Xz); nd <- if (is.null(obj$eng$Xd)) 0 else ncol(obj$eng$Xd)
        if (nzi) { zi_coef <- stats::setNames(extra[seq_len(nzi)], colnames(obj$eng$Xz)); vc_zi <- vc_extra[seq_len(nzi), seq_len(nzi), drop = FALSE]
          dimnames(vc_zi) <- list(names(zi_coef), names(zi_coef)) }
        if (nd) { disp_coef <- stats::setNames(extra[nzi + seq_len(nd)], colnames(obj$eng$Xd)); vc_disp <- vc_extra[nzi + seq_len(nd), nzi + seq_len(nd), drop = FALSE]
          dimnames(vc_disp) <- list(names(disp_coef), names(disp_coef))
          if (is.null(obj$aux$Xd_user)) disp <- c(estimate = exp(disp_coef[[1]]), log_se = sqrt(vc_disp[1, 1])) }
        if (fam$nsp) { si <- nzi + nd + seq_len(fam$nsp); pr <- fam$params
          sp_raw <- stats::setNames(extra[si], pr$names); vc_sp <- vc_extra[si, si, drop = FALSE]; dimnames(vc_sp) <- list(pr$names, pr$names)
          Jd <- diag(pr$dtr(sp_raw), length(si))
          fam_par <- list(raw = sp_raw, vcov_raw = vc_sp, estimate = stats::setNames(pr$tr(sp_raw), pr$names),
                          se = stats::setNames(sqrt(pmax(diag(Jd %*% vc_sp %*% Jd), 0)), pr$names)) }
      }
    }
    deviance <- fr$deviance
    if (identical(obj$penalty, "firth") && nore) {      # Firth: inverse Fisher information at the penalized estimate (as logistf / brglm2)
      fd <- engine_family_derivs(ptr, drop(obj$eng$X %*% fr$beta) + (if (is.null(obj$eng$offset)) 0 else obj$eng$offset))
      vc <- solve(crossprod(obj$eng$X * sqrt(pmax(-fd[, 3], 0))))
    }
  }
  if (!is.null(obj$Ab)) {                   # map$beta: back to the full coefficient vector
    bf <- drop(obj$Ab %*% beta); if (!is.null(obj$bfix)) bf[obj$bfix$idx] <- obj$bfix$val
    beta <- stats::setNames(bf, colnames(X)); vc <- obj$Ab %*% vc %*% t(obj$Ab)
  }
  dimnames(vc) <- list(colnames(X), colnames(X))
  # ---- linear predictor and fitted values on the original rows
  Zb <- if (nore) 0 else re_contrib(re, ranef)
  eta_fix <- drop(X %*% beta) + mf$offset
  eta <- eta_fix + Zb
  multi <- any(vapply(re, function(r) r$kind %in% c("zi", "disp"), NA))
  zeta_obs <- if (is.null(zi_coef)) NULL else if (multi) as.numeric(res$zeta) else drop(obj$eng$Xz %*% zi_coef)
  ld_obs <- if (is.null(disp_coef)) NULL else if (multi) as.numeric(res$ldisp) else drop(obj$eng$Xd %*% disp_coef)
  zprob <- if (!is.null(zi_coef)) stats::plogis(zeta_obs) else NULL
  fitted <- if (is_lmm || fam$ordinal) eta
    else if (fam$jet || fam$zero == "hurdle" && !is.null(zprob))
      resp_moments(fam, eta, ld_obs, fam_par$raw, trials, zprob)$mean
    else (if (is.null(zprob)) 1 else 1 - zprob) * fam$linkinv(eta) * (if (!is.null(trials)) trials else 1)
  npar <- p + (if (nore) 0 else map$npsi) + (if (is_lmm) 1 else 0) + length(extra) + (if (fam$family == "cratio") length(thresholds) else 0) +
    (if (!is.null(obj$rs)) length(fr$rs_par) else 0) + (if (!is.null(thresholds) && fam$family == "cumulative") 0 else 0)
  if (fam$family == "cumulative") npar <- p + (if (nore) 0 else map$npsi) + length(thresholds)
  if (!is.null(obj$Ab)) npar <- npar - (p - ncol(obj$Ab))                                  # fixed or tied fixed effects
  if (!is.null(obj$pmap)) npar <- npar - (length(obj$pmap) - length(unique(stats::na.omit(obj$pmap))))
  ng <- integer(0)
  if (!nore && any(!is_smooth)) { ng <- vapply(re[!is_smooth], function(r) length(r$levels), 0L)
    names(ng) <- nm[!is_smooth]; ng <- ng[!duplicated(names(ng))] }
  # a linear model without random effects or residual structure follows lm(): sigma from the residual df, the
  # log-likelihood (and AIC, LRTs) at the ML variance; REML = TRUE given explicitly keeps the REML criterion (gls)
  lm_ml <- is_lmm && nore && is.null(obj$rs) && isTRUE(obj$reml_null) && isTRUE(REML)
  if (lm_ml) { wv <- if (is.null(pw)) rep(1, mf$n) else pw; rss <- sum(wv * (y - fitted)^2); nn <- mf$n
    deviance <- -2 * (0.5 * sum(log(wv)) - nn / 2 * (log(2 * pi) + log(rss / nn) + 1)) }
  out <- list(call = cl, formula = mf$formula, family = fam, type = if (is_lmm) (if (nore) (if (is.null(obj$rs)) "lm" else "gls") else "lmm") else (if (nore) "glm" else "glmm"),
              beta = beta, vcov = vc, sigma = sigma, theta = theta, psi = psi_list, structs = structs,
              varcor = if (nore) list() else varcor[!is_smooth], ranef = if (nore) list() else ranef[!is_smooth],
              smooth_coef = if (nore) list() else ranef[is_smooth & !is_fixedterm],
              smooth_var = if (nore) list() else varcor[is_smooth & !is_fixedterm],
              thresholds = thresholds, vcov_thresholds = if (!is.null(thresholds)) vc_thr else NULL,
              vcov_beta_thresholds = if (!is.null(thresholds)) vc_beta_thr else NULL, ylevels = ylev,
              extra = extra, vcov_extra = vc_extra, dispersion = disp,
              zi = zi_coef, vcov_zi = vc_zi, disp_coef = disp_coef, vcov_disp = vc_disp, zprob = zprob, family_params = fam_par,
              ld_obs = ld_obs, multi = multi, Vpar = fr$V, laplace_reml = isTRUE(obj$reml_lap),
              mapped = !is.null(obj$Ab) || !is.null(obj$pmap), Ab = obj$Ab, pmap = obj$pmap,
              aux = list(zi = obj$aux$zi_terms, disp = obj$aux$disp_terms, user_disp = !is.null(obj$aux$Xd_user)),
              REML = isTRUE(REML) && !lm_ml && (is_lmm || isTRUE(obj$reml_lap)), deviance = deviance, logLik = -deviance / 2, npar = npar,
              nobs = mf$n, ngrps = ng, y = y, trials = trials, weights = pw, offset = mf$offset, X = X,
              eta = eta, eta_fixed = eta_fix, fitted = fitted,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, xnames_all = mf$xnames_all, env = mf$env, yr = mf$yr, weights_raw = mf$weights),
              re = lapply(re, function(r) { r$codes <- NULL; r$Xt <- NULL; r }), re_codes = lapply(re, `[[`, "codes"),
              re_Xt = lapply(re, `[[`, "Xt"), smooths = mf$smooths, nore = nore, map = map, eng = obj$eng, epar = fr$epar,
              opt_par = if (!is_lmm) fr$par else c(fr$psi, fr$rs_par), H = if (!is_lmm) fr$H else NULL, free = if (!is_lmm) fr$free else NULL, opt_grad = if (!is_lmm) fr$grad else NULL,
              rs = obj$rs, rs_par = if (!is.null(fr$rs_par)) stats::setNames(fr$rs_par, obj$rs$names) else NULL, wconst = obj$wconst, nAGQ = obj$nAGQ, penalty = obj$penalty, cratio = cr,
              mode = c("auto", "sparse", "block")[engine_mode(ptr) + 1], n_dev = fr$n_dev, n_grad = fr$n_grad,
              convergence = fr$convergence, message = fr$message, cache = new.env(parent = emptyenv()))
  out$cache$ptr <- ptr
  class(out) <- "regfit"
  out
}

# live engine pointer at the optimum (rebuilt after save/reload)
engine_ptr <- function(fit) {
  ptr <- fit$cache$ptr
  if (is.null(ptr) || !engine_ptr_ok(ptr)) {
    ptr <- engine_new(fit$eng)
    if (!is.null(fit$rs)) rs_apply(fit$rs, ptr, fit$rs_par)
    fit$cache$ptr <- ptr
  }
  invisible(engine_dev(ptr, fit$epar))
  ptr
}

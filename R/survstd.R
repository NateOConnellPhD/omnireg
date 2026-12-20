# Standardized survival and restricted mean survival time from parametric survival models (AFT, Royston-Parmar,
# piecewise exponential, generalized gamma / F, Gompertz): the model's survival function, the parameters' joint
# covariance and the time nodes, for the kernels in survstd.cpp and psurv.cpp.

# description of a parametric survival fit: parameters psi with covariance V; ib, ia: positions in psi of the
# coefficients of eta and of the ancillary parameters (in the kernel's order); design(nd) -> list(L, eta)
surv_param_spec <- function(fit) {
  fam <- fit$family$family
  if (!(identical(fit$type, "rp") || !is.null(fit$pwexp) || identical(fit$type, "psurv") || isTRUE(grepl("^aft_", fam)))) return(NULL)
  if (!isTRUE(fit$nore) && !is.null(fit$nore)) stop("standardized survival: models without random effects")
  if (!is.null(fit$weights) && any(fit$weights != 1)) stop("standardized survival: unweighted models")
  design <- function(nd) { pl <- pop_L(fit, nd); if (length(pl$bsc$smooth)) stop("standardized survival: models without smooth terms")
    L <- pl$L; off <- if (is.null(pl$offset)) 0 else pl$offset; list(L = L, eta = drop(L %*% fit$beta) + off) }
  if (identical(fit$type, "rp")) {
    r <- fit$rp; ng <- length(r$gamma); p <- length(fit$beta)
    form <- c(hazard = 0L, normal = 1L, odds = 2L)[[r$scale]]
    nodes <- function(t) { B <- rp_basis(log(t), r$knots); list(a = drop(B %*% r$gamma), C = B, e = rep(0, ng)) }
    sp <- list(kind = "form", form = form, b = 1, nodes = nodes, psi = c(r$gamma, fit$beta), V = r$vcov_all,
               ib = ng + seq_len(p), ia = seq_len(ng), design = design, breaks = exp(r$knots), positive = TRUE, label = "Royston-Parmar model")
  } else if (!is.null(fit$pwexp)) {
    pw <- fit$pwexp; if (!is.null(fit$frame$data_orig$.pw_o)) stop("standardized survival: piecewise exponential models without offsets")
    brk <- c(0, pw$cuts, Inf); K <- length(brk) - 1
    ia <- grep("^\\.interval", names(fit$beta)); ib <- setdiff(seq_along(fit$beta), ia)
    lam <- exp(fit$beta[ia])
    nodes <- function(t) {
      E <- vapply(seq_len(K), function(k) pmax(0, pmin(t, brk[k + 1]) - brk[k]), numeric(length(t))); if (!is.matrix(E)) E <- matrix(E, nrow = length(t))
      h <- drop(E %*% lam); list(a = log(h), C = sweep(E, 2, lam, "*") / h, e = rep(0, K))
    }
    design <- function(nd) {
      nd$.interval <- factor(pw$intervals[1], levels = pw$intervals); nd$.exposure <- 1
      L <- pop_L(fit, nd)$L[, ib, drop = FALSE]; list(L = L, eta = drop(L %*% fit$beta[ib]))
    }
    sp <- list(kind = "form", form = 0L, b = 1, nodes = nodes, psi = fit$beta, V = fit$vcov, ib = ib, ia = ia, design = design,
               breaks = pw$cuts, positive = TRUE, label = "piecewise exponential model",
               rows = function(d) d[!duplicated(d$.row), , drop = FALSE])
  } else if (identical(fit$type, "psurv")) {
    ps <- fit$psurv; p <- length(fit$beta); q <- length(ps$anc)
    sp <- list(kind = "psurv", dcode = ps$dcode, anc = unname(ps$anc), psi = c(fit$beta, ps$anc), V = ps$vcov_all, ib = seq_len(p),
               ia = p + seq_len(q), design = design, breaks = numeric(0), positive = TRUE,
               label = c(gengamma = "generalized gamma model", genf = "generalized F model", gompertz = "Gompertz model")[[ps$dist]])
  } else if (grepl("^aft_", fam)) {
    dist <- sub("^aft_", "", fam); p <- length(fit$beta)
    form <- c(weibull = 0L, exponential = 0L, lognormal = 1L, loglogistic = 2L, gaussian = 1L, logistic = 2L)[[dist]]
    logt <- dist %in% c("weibull", "exponential", "lognormal", "loglogistic")
    if (dist == "exponential") { sig <- 1; psi <- fit$beta; V <- fit$vcov; ia <- integer(0) }
    else {
      sig <- exp(fit$disp_coef[[1]]); psi <- c(fit$beta, log_sigma = fit$disp_coef[[1]]); ia <- p + 1L
      if (is.null(fit$H) || nrow(fit$H) != p + 1) stop("standardized survival: AFT models with a single scale parameter")
      V <- 2 * solve(fit$H)
    }
    nodes <- function(t) list(a = (if (logt) log(t) else t) / sig, C = matrix(0, length(t), length(ia)), e = rep(-1, length(ia)))
    sp <- list(kind = "form", form = form, b = -1 / sig, nodes = nodes, psi = psi, V = V, ib = seq_len(p), ia = ia, design = design,
               breaks = numeric(0), positive = logt, label = paste0("AFT model (", dist, ")"))
  } else return(NULL)
  if (is.null(sp$rows)) sp$rows <- function(d) d
  sp
}

# survival at times t (vector) for each eta (rows): for choosing quadrature panels
surv_spec_S <- function(sp, eta, t) {
  if (sp$kind == "form") { nd <- sp$nodes(t); return(surv_form_S_cpp(sp$form, eta, nd$a, sp$b)) }
  S <- t(vapply(eta, function(e) psurv_S_cpp(sp$dcode, e, sp$anc, t), numeric(length(t)))); if (length(t) == 1) S <- matrix(S, ncol = 1)
  S
}

# rows: G (n x Q) per-row quantities, J (npsi x Q) gradient of their means
surv_spec_eval <- function(sp, L, eta, t, W) {
  if (sp$kind == "form") { nd <- sp$nodes(t)
    r <- surv_std_cpp(sp$form, eta, L, nd$a, sp$b, nd$C, nd$e, W, omni_threads()) }
  else r <- psurv_std_cpp(sp$dcode, eta, L, sp$anc, t, W, omni_threads())
  J <- matrix(0, length(sp$psi), nrow(W)); J[sp$ib, ] <- r$JB; if (length(sp$ia)) J[sp$ia, ] <- r$JA
  list(G = r$G, J = J)
}

# adaptive Gauss-Kronrod (7-15) quadrature nodes for int_0^tau S(t) dt, in v = log t, shared by all rows: the
# panels are refined until the 7- and 15-point rules agree within 1e-12 tau for every representative eta; below
# t_lo, where 1 - S < 1e-15 for all of them, the integral is t_lo. Returns times, weights and t_lo.
rmst_quad <- function(sp, etas, tau, tol = 1e-12) {
  xk <- c(0.991455371120812639, 0.949107912342758525, 0.864864423359769073, 0.741531185599394440, 0.586087235467691130,
          0.405845151377397167, 0.207784955007898468, 0)
  wk <- c(0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919, 0.169004726639267903,
          0.190350578064785410, 0.204432940075298892, 0.209482141084727828)
  wg <- c(0.129484966168869693, 0.279705391489276668, 0.381830050505118945, 0.417959183673469388)
  x15 <- c(-xk[1:7], 0, rev(xk[1:7])); w15 <- c(wk[1:7], wk[8], rev(wk[1:7]))
  g7 <- c(2, 4, 6, 8, 10, 12, 14); w7 <- c(wg[1:3], wg[4], rev(wg[1:3]))   # positions of the Gauss points in x15
  vhi <- log(tau); vlo <- vhi
  repeat { vlo <- vlo - 1; if (max(1 - surv_spec_S(sp, etas, exp(vlo))) < 1e-15 || vlo < vhi - 100) break }
  br <- sp$breaks; br <- log(br[br > exp(vlo) & br < tau])
  ends <- sort(unique(c(vlo, br, vhi))); lo <- ends[-length(ends)]; hi <- ends[-1]
  tv <- tw <- numeric(0); Wv <- vhi - vlo
  for (it in 1:60) {
    if (!length(lo)) break
    mid <- (lo + hi) / 2; hw <- (hi - lo) / 2
    v <- as.vector(outer(x15, hw) + rep(mid, each = 15)); tt <- exp(v)
    S <- surv_spec_S(sp, etas, tt) * rep(tt, each = length(etas))
    np <- length(lo); keep <- logical(np)
    for (k in seq_len(np)) {
      cols <- (k - 1) * 15 + seq_len(15); Sk <- S[, cols, drop = FALSE]
      K <- drop(Sk %*% w15) * hw[k]; G <- drop(Sk[, g7, drop = FALSE] %*% w7) * hw[k]
      keep[k] <- max(abs(K - G)) <= tol * tau * (hi[k] - lo[k]) / Wv || hw[k] < 1e-10 || it == 60
    }
    if (any(keep)) { kk <- which(keep); tv <- c(tv, tt[as.vector(outer(seq_len(15), (kk - 1) * 15, "+"))])
      tw <- c(tw, as.vector(outer(w15, hw[kk])) * tt[as.vector(outer(seq_len(15), (kk - 1) * 15, "+"))]) }
    sl <- lo[!keep]; sh <- hi[!keep]; sm <- (sl + sh) / 2
    lo <- c(sl, sm); hi <- c(sm, sh)
  }
  o <- order(tv); list(t = tv[o], w = tw[o], t_lo = exp(vlo))
}

# survival at `times` and RMST to tau for several design/eta sets: quantities per row and their mean gradients
surv_spec_quantities <- function(sp, sets, times, tau) {
  times <- sort(times); nt <- length(times)
  if (!is.null(tau)) {
    if (!sp$positive) stop("restricted mean survival time: survival times must be positive (log-time AFT models, or the other parametric models)")
    et <- unlist(lapply(sets, `[[`, "eta")); etas <- unique(stats::quantile(et, seq(0, 1, length.out = 33), names = FALSE))
    qd <- rmst_quad(sp, etas, tau)
  } else qd <- list(t = numeric(0), w = numeric(0), t_lo = 0)
  tn <- c(times, qd$t); m <- length(tn)
  W <- matrix(0, nt + !is.null(tau), m); if (nt) W[cbind(seq_len(nt), seq_len(nt))] <- 1
  if (!is.null(tau)) W[nt + 1, nt + seq_along(qd$t)] <- qd$w
  lapply(sets, function(s) { r <- surv_spec_eval(sp, s$L, s$eta, tn, W)
    if (!is.null(tau)) r$G[, nt + 1] <- r$G[, nt + 1] + qd$t_lo
    r$theta <- colMeans(r$G); r })
}

surv_ate_param <- function(fit, sp, treatment, times, tau, level) {
  d <- sp$rows(fit$frame$data_orig[fit$frame$rows, , drop = FALSE]); x <- d[[treatment]]
  if (is.null(x)) stop("treatment '", treatment, "' is not in the data")
  lv <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(x)); n <- nrow(d)
  sets <- lapply(lv, function(a) { nd <- d; nd[[treatment]] <- if (is.factor(x)) factor(rep(a, n), levels = levels(x)) else rep(a, n); sp$design(nd) })
  arms <- surv_spec_quantities(sp, sets, if (is.null(times)) numeric(0) else times, tau)
  # covariance of the arms' quantities: parameters (delta method) and the sample of covariates
  cv <- function(a, b, i, j) drop(crossprod(arms[[a]]$J[, i], sp$V %*% arms[[b]]$J[, j])) +
    sum((arms[[a]]$G[, i] - arms[[a]]$theta[i]) * (arms[[b]]$G[, j] - arms[[b]]$theta[j])) / n^2
  z <- stats::qnorm(1 - (1 - level) / 2); tabs <- list(); nt <- length(times); tt <- sort(times)
  if (nt) {
    tabs$risk <- do.call(rbind, lapply(seq_along(lv), function(k) { S <- arms[[k]]$theta[seq_len(nt)]
      se <- sqrt(vapply(seq_len(nt), function(i) cv(k, k, i, i), 0))
      data.frame(treatment = as.character(lv[k]), time = tt, survival = S, risk = 1 - S, std.error = se,
                 conf.low = pmax(0, 1 - S - z * se), conf.high = pmin(1, 1 - S + z * se)) }))
    if (length(lv) > 1) tabs$risk_contrasts <- do.call(rbind, lapply(seq_along(lv)[-1], function(k) {
      S1 <- arms[[k]]$theta[seq_len(nt)]; S0 <- arms[[1]]$theta[seq_len(nt)]
      v11 <- vapply(seq_len(nt), function(i) cv(k, k, i, i), 0); v00 <- vapply(seq_len(nt), function(i) cv(1, 1, i, i), 0)
      v10 <- vapply(seq_len(nt), function(i) cv(k, 1, i, i), 0)
      rd <- S0 - S1; se_rd <- sqrt(v11 + v00 - 2 * v10)
      lrr <- log((1 - S1) / (1 - S0)); se_lrr <- sqrt(v11 / (1 - S1)^2 + v00 / (1 - S0)^2 - 2 * v10 / ((1 - S1) * (1 - S0)))
      rbind(data.frame(contrast = paste(lv[k], "vs", lv[1]), time = tt, measure = "risk difference", estimate = rd, std.error = se_rd,
                       conf.low = rd - z * se_rd, conf.high = rd + z * se_rd, p.value = 2 * stats::pnorm(-abs(rd / se_rd))),
            data.frame(contrast = paste(lv[k], "vs", lv[1]), time = tt, measure = "risk ratio", estimate = exp(lrr), std.error = exp(lrr) * se_lrr,
                       conf.low = exp(lrr - z * se_lrr), conf.high = exp(lrr + z * se_lrr), p.value = 2 * stats::pnorm(-abs(lrr / se_lrr)))) }))
  }
  if (!is.null(tau)) {
    j <- nt + 1
    tabs$rmst <- do.call(rbind, lapply(seq_along(lv), function(k) { v <- arms[[k]]$theta[j]; se <- sqrt(cv(k, k, j, j))
      data.frame(treatment = as.character(lv[k]), rmst = v, std.error = se, conf.low = v - z * se, conf.high = v + z * se) }))
    if (length(lv) > 1) tabs$rmst_contrasts <- do.call(rbind, lapply(seq_along(lv)[-1], function(k) {
      a <- arms[[k]]$theta[j]; b <- arms[[1]]$theta[j]; vaa <- cv(k, k, j, j); vbb <- cv(1, 1, j, j); vab <- cv(k, 1, j, j)
      dif <- a - b; se <- sqrt(vaa + vbb - 2 * vab); lr <- log(a / b); sl <- sqrt(vaa / a^2 + vbb / b^2 - 2 * vab / (a * b))
      data.frame(contrast = paste(lv[k], "vs", lv[1]), measure = c("RMST difference", "RMST ratio"), estimate = c(dif, exp(lr)),
                 std.error = c(se, exp(lr) * sl), conf.low = c(dif - z * se, exp(lr - z * sl)), conf.high = c(dif + z * se, exp(lr + z * sl)),
                 p.value = 2 * stats::pnorm(-abs(c(dif / se, lr / sl)))) }))
  }
  structure(c(tabs, list(treatment = treatment, levels = lv, tau = tau, level = level, model = sp$label,
                         se = "delta-method SEs (parameters and covariate sample)")), class = "reg_surv_ate")
}

# model-based RMST (and survival at times) for covariate profiles: parametric models through the kernels, Cox
# models through the g-computation kernel with every row set to the profile
rmst_profiles <- function(fit, newdata, tau, times = NULL, level = 0.95) {
  if (is.null(tau)) stop("give tau")
  nd <- as.data.frame(newdata); z <- stats::qnorm(1 - (1 - level) / 2)
  sp <- surv_param_spec(fit)
  if (!is.null(sp)) {
    des <- sp$design(nd)
    sets <- lapply(seq_len(nrow(nd)), function(i) list(L = des$L[i, , drop = FALSE], eta = des$eta[i]))
    r <- surv_spec_quantities(sp, sets, numeric(0), tau)
    est <- vapply(r, function(a) a$theta[1], 0); se <- vapply(r, function(a) sqrt(drop(crossprod(a$J[, 1], sp$V %*% a$J[, 1]))), 0)
  } else {
    if (identical(fit$type, "cox") && !isTRUE(fit$nore)) return(frailty_marginal(fit, nd, NULL, level, tau)$rmst)
    if (!identical(fit$type, "cox")) stop("model-based RMST: Cox models or parametric survival models")
    sv <- fit$cox$surv; strat <- as.integer(fit$cox$strat); n <- fit$nobs
    if (!is.null(fit$cox$strata)) stop("model-based RMST for profiles: Cox models without strata")
    start <- if (is.null(sv$start)) rep(-Inf, n) else sv$start; start[!is.finite(start)] <- -1e300
    base <- cox_if_base(start, sv$stop, sv$status, strat, as.numeric(fit$eta), fit$X, identical(fit$cox$ties, "efron"))
    dfb <- as.matrix(cox_residuals(fit, "dfbeta"))
    ug <- sort(unique(unlist(lapply(base, `[[`, "time")))); ug <- ug[ug < tau]; wts <- diff(c(ug, tau)); first <- if (length(ug)) ug[1] else tau
    L <- pop_L(fit, nd)$L; eta <- drop(L %*% fit$beta)
    agg <- if (!is.null(fit$cox$cluster)) function(v) rowsum(as.matrix(v), fit$cox$cluster) else function(v) as.matrix(v)
    res <- lapply(seq_len(nrow(nd)), function(i) {
      if (!length(ug)) return(c(tau, 0))
      g <- cox_gcomp_cpp(rep(eta[i], n), L[rep(i, n), , drop = FALSE], strat, base, as.numeric(fit$eta), start, sv$stop, as.numeric(sv$status), dfb, ug, wts, omni_threads())
      c(first + g$value, sqrt(sum(agg(g$IF)^2))) })
    est <- vapply(res, `[`, 0, 1); se <- vapply(res, `[`, 0, 2)
  }
  data.frame(profile = seq_len(nrow(nd)), tau = tau, rmst = est, std.error = se, conf.low = est - z * se, conf.high = est + z * se)
}

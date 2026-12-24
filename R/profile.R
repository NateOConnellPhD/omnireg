# ---------------------------------------------------------------------------------------------
# Profile-likelihood confidence intervals (as lme4: the ML deviance is profiled, so REML fits are
# refitted by ML first). Each bound solves zeta(v) = +/- qnorm(1 - alpha/2), where
# zeta(v) = sign(v - vhat) sqrt(D(v) - D(vhat)) and D(v) is the deviance minimized over every other
# parameter with v held fixed. Variance parameters are profiled on the scale they are reported on:
# standard deviations, correlations, structure parameters (rho, partial autocorrelations), sigma.
# ---------------------------------------------------------------------------------------------

# variance parameters on the reporting scale ("omega") and the map to the engine's theta
om_spec <- function(fit) {
  ents <- list(); toff <- fit$map$toff
  if (fit$nore) return(list(ents = ents, n = 0))
  for (i in seq_along(fit$structs)) {
    st <- fit$structs[[i]]; r <- fit$re[[i]]; k <- st$k; cn <- colnames(fit$re_Xt[[i]])
    lab <- if (r$kind == "smooth") paste0(r$group, " (smooth)") else r$group
    prof <- r$kind == "term"
    if (st$type == "us") {
      nm <- c(paste0("sd_", cn, "|", lab))
      if (k > 1) { cm <- outer(cn, cn, function(a, b) paste0("cor_", a, ".", b, "|", lab)); nm <- c(nm, cm[lower.tri(cm)]) }
      ents[[i]] <- list(term = i, type = "us", k = k, names = nm, kind = c(rep("sd", k), rep("cor", k * (k - 1) / 2)), prof = prof)
    } else if (st$type == "custom") {
      ents[[i]] <- list(term = i, type = "custom", k = k, names = paste0(st$names, "|", lab), kind = rep("par", st$npar), prof = FALSE)
    } else {
      isd <- st$lower == 0 & is.finite(st$lower)
      ents[[i]] <- list(term = i, type = st$type, k = k, names = paste0(ifelse(isd, "", paste0(st$type, "_")), st$names, "|", lab),
                        kind = ifelse(isd, "sd", "par"), prof = prof, struct = st)
    }
  }
  list(ents = ents, n = sum(vapply(ents, function(e) length(e$names), 0L)))
}

# omega (absolute SDs, correlations, structure parameters) -> theta, given the residual SD s (1 for GLMMs)
om_to_theta <- function(fit, spec, om, s = 1) {
  out <- numeric(0); j <- 0
  for (e in spec$ents) {
    m <- length(e$names); v <- om[j + seq_len(m)]; j <- j + m
    st <- fit$structs[[e$term]]
    if (e$type == "us") {
      k <- e$k; sd <- v[seq_len(k)] / s; R <- diag(k)
      if (k > 1) { R[lower.tri(R)] <- v[-seq_len(k)]; R[upper.tri(R)] <- t(R)[upper.tri(R)] }
      L <- tryCatch(t(chol(R)), error = function(err) NULL)
      if (is.null(L)) return(NULL)
      Tm <- sd * L; out <- c(out, Tm[lower.tri(Tm, diag = TRUE)])
    } else if (e$type == "custom") out <- c(out, st$theta(v))
    else { p <- ifelse(e$kind == "sd", v / s, v); out <- c(out, st$theta(p)) }
  }
  out
}

theta_to_om <- function(fit, spec, psi_list, s = 1) {
  out <- numeric(0)
  for (e in spec$ents) {
    st <- fit$structs[[e$term]]; p <- psi_list[[e$term]]
    if (e$type == "us") {
      S <- tcrossprod(st$Tfun(p)) * s^2; sd <- sqrt(pmax(diag(S), 0))
      out <- c(out, sd)
      if (e$k > 1) { R <- S / outer(pmax(sd, 1e-300), pmax(sd, 1e-300)); out <- c(out, R[lower.tri(R)]) }
    } else if (e$type == "custom") out <- c(out, p)
    else out <- c(out, ifelse(e$kind == "sd", p * s, p))
  }
  out
}

om_bounds <- function(fit, spec) {
  lo <- hi <- numeric(0)
  for (e in spec$ents) {
    st <- fit$structs[[e$term]]
    if (e$type == "us") { lo <- c(lo, rep(0, e$k), rep(-1 + 1e-8, e$k * (e$k - 1) / 2)); hi <- c(hi, rep(Inf, e$k), rep(1 - 1e-8, e$k * (e$k - 1) / 2)) }
    else { lo <- c(lo, st$lower); hi <- c(hi, st$upper) }
  }
  list(lo = lo, hi = hi)
}

# a parameter map on the profiling scale: one id per entry of P (NA fixed, equal ids tied), from the fit's map on
# the optimization scale. Variance parameters correspond one to one except unstructured terms (Cholesky entries).
profile_map <- function(fit, spec, nP, lmm) {
  pm <- fit$pmap; if (is.null(pm)) return(NULL)
  np <- if (fit$nore) 0 else fit$map$npsi
  out <- rep(NA_integer_, nP); j <- 0; nid <- max(c(0, pm), na.rm = TRUE)
  for (e in spec$ents) {
    m <- length(e$names); pidx <- fit$map$poff[e$term] + seq_len(fit$structs[[e$term]]$npar)
    if (e$type == "us" && e$k > 1) {
      ids <- pm[pidx]
      if (anyNA(ids) || any(ids %in% pm[-pidx]) || anyDuplicated(ids)) stop("profile intervals with map on an unstructured covariance term are not available; use confint() (Wald)")
      out[j + seq_len(m)] <- nid + seq_len(m); nid <- nid + m
    } else out[j + seq_len(m)] <- pm[pidx]
    j <- j + m
  }
  rest <- nP - j
  if (lmm) out[j + seq_len(rest)] <- nid + seq_len(rest)              # sigma
  else out[j + seq_len(rest)] <- pm[np + seq_len(rest)]                 # fixed effects, family extras
  as.integer(factor(out, levels = unique(stats::na.omit(out))))
}
map_problem <- function(pp, pmP) {
  if (is.null(pmP)) return(pp)
  nf <- max(pmP, na.rm = TRUE); first <- vapply(seq_len(nf), function(k) which(pmP == k)[1], 0L)
  A <- matrix(0, length(pmP), nf); A[cbind(which(!is.na(pmP)), pmP[!is.na(pmP)])] <- 1
  P0 <- pp$P0; expand <- function(Pf) { P <- P0; P[!is.na(pmP)] <- Pf[pmP[!is.na(pmP)]]; P }
  Df <- pp$D; Gf <- pp$G
  pp$D <- function(Pf) Df(expand(Pf)); pp$G <- function(Pf) drop(crossprod(A, Gf(expand(Pf))))
  pp$P0 <- P0[first]; pp$lo <- vapply(seq_len(nf), function(k) max(pp$lo[pmP %in% k]), 0); pp$hi <- vapply(seq_len(nf), function(k) min(pp$hi[pmP %in% k]), 0)
  pp$kinds <- pp$kinds[first]; pp$prof <- pp$prof[first]
  pp
}

# the profiling problem: parameter vector P, deviance and gradient, names, estimate, bounds
profile_problem <- function(fit, ctrl = list(factr = 1e5, pgtol = 0, maxit = 1000L, m = 5L)) {
  if (!is.null(fit$rs)) stop("profile intervals are not available with residual correlation/variance structures; use method = \"boot\" or \"Wald\"")
  if (identical(fit$penalty, "firth")) stop("profile intervals for Firth fits: use method = \"Wald\"")
  spec <- om_spec(fit); bnd <- om_bounds(fit, spec)
  eng <- fit$eng; lmm <- fit$family$code == 0
  if (lmm) {
    eng$reml <- FALSE
    ptr <- engine_new(eng)
    obj <- list(fam = fit$family, map = fit$map, p = ncol(eng$X), nx = 0, nore = fit$nore, wconst = fit$wconst, rs = NULL,
                eng = eng, ptr = ptr, penalty = "none", nAGQ = 1L, pmap = fit$pmap)
    fr <- fit_lmm(obj, ctrl, list(psi = if (fit$nore) NULL else unlist(fit$psi, use.names = FALSE)))   # ML refit
    res <- engine_results(ptr <- fr$ptr)
    n <- nrow(eng$X)
    psi_l <- split(fr$psi, rep(seq_along(fit$structs), vapply(fit$structs, `[[`, 0, "npar")))
    om0 <- if (spec$n) theta_to_om(fit, spec, psi_l, res$sigma) else numeric(0)
    P0 <- c(om0, sigma = res$sigma)
    names(P0) <- c(unlist(lapply(spec$ents, `[[`, "names")), "sigma")
    nom <- spec$n
    thf <- function(P) if (fit$nore) 0 else om_to_theta(fit, spec, P[seq_len(nom)], P[nom + 1])
    last_th <- NULL; last_gp <- NULL
    parts <- function(th) {        # optim calls fn then gr at the same point: one engine call serves both
      if (!is.null(last_th) && length(th) == length(last_th) && all(th == last_th)) return(last_gp)
      last_gp <<- engine_grad_parts(ptr, th); last_th <<- th; last_gp }
    D <- function(P) { th <- thf(P); if (is.null(th)) return(Inf); s <- P[nom + 1]; if (s <= 0) return(Inf)
      gp <- parts(th); gp$ldL2 + n * log(2 * pi * s^2) + gp$pwrss / s^2 + fit$wconst }
    G <- function(P) {
      th <- thf(P); s <- P[nom + 1]; gp <- parts(th)
      gth <- gp$trace + gp$dr2 / s^2
      J <- matrix(0, length(th), length(P))
      for (j in seq_along(P)) { h <- 1e-6 * max(1, abs(P[j])); a <- b <- P; a[j] <- a[j] + h; b[j] <- b[j] - h
        ta <- thf(a); tb <- thf(b); if (!is.null(ta) && !is.null(tb)) J[, j] <- (ta - tb) / (2 * h) }
      g <- drop(crossprod(J, gth)); g[nom + 1] <- g[nom + 1] + 2 * n / s - 2 * gp$pwrss / s^3
      g
    }
    lo <- c(bnd$lo, 1e-10); hi <- c(bnd$hi, Inf)
    kinds <- c(unlist(lapply(spec$ents, `[[`, "kind")), "sd"); profv <- c(unlist(lapply(spec$ents, function(e) rep(e$prof, length(e$names)))), TRUE)
    D0 <- D(P0)
    map_problem(list(lmm = TRUE, fit = fit, spec = spec, ptr = ptr, P0 = P0, D = D, G = G, D0 = D0, lo = lo, hi = hi, kinds = kinds, prof = profv,
         beta = res$beta, obj = obj, psi_ml = fr$psi, ctrl = ctrl, n = n), profile_map(fit, spec, length(P0), TRUE))
  } else {
    ptr <- engine_ptr(fit)
    np <- if (fit$nore) 0 else fit$map$npsi
    pe <- ncol(eng$X); nx <- length(fit$opt_par) - np - pe
    psi_l <- if (np) split(fit$opt_par[seq_len(np)], rep(seq_along(fit$structs), vapply(fit$structs, `[[`, 0, "npar"))) else list()
    om0 <- if (spec$n) theta_to_om(fit, spec, psi_l, 1) else numeric(0)
    bnames <- colnames(eng$X)
    P0 <- c(om0, fit$opt_par[np + seq_len(pe + nx)])
    names(P0) <- c(unlist(lapply(spec$ents, `[[`, "names")), bnames, if (nx) paste0("extra", seq_len(nx)))
    nom <- spec$n; agq <- fit$nAGQ > 1
    toeng <- function(P) { th <- if (fit$nore) 0 else om_to_theta(fit, spec, P[seq_len(nom)], 1); if (is.null(th)) return(NULL); c(th, P[nom + seq_len(pe + nx)]) }
    D <- function(P) { ep <- toeng(P); if (is.null(ep)) return(Inf); if (agq) agq_dev(ptr, ep, fit$nAGQ, if (is.null(fit$agq)) 1L else fit$agq$d, isTRUE(fit$agq$gen), fit$agq$nested) else engine_dev(ptr, ep) }
    G <- function(P) {
      if (agq) return(num_grad(D, P))
      ep <- toeng(P); g <- engine_grad(ptr, ep); nt <- length(ep) - pe - nx
      J <- matrix(0, nt, nom)
      for (j in seq_len(nom)) { h <- 1e-6 * max(1, abs(P[j])); a <- b <- P; a[j] <- a[j] + h; b[j] <- b[j] - h
        ta <- toeng(a); tb <- toeng(b); if (!is.null(ta) && !is.null(tb)) J[, j] <- (ta[seq_len(nt)] - tb[seq_len(nt)]) / (2 * h) }
      c(if (nom) drop(crossprod(J, g[seq_len(nt)])), g[nt + seq_len(pe + nx)])
    }
    lo <- c(bnd$lo, rep(-Inf, pe + nx)); hi <- c(bnd$hi, rep(Inf, pe + nx))
    kinds <- c(unlist(lapply(spec$ents, `[[`, "kind")), rep("beta", pe), rep("extra", nx))
    profv <- c(unlist(lapply(spec$ents, function(e) rep(e$prof, length(e$names)))), rep(TRUE, pe), rep(FALSE, nx))
    D0 <- D(P0)
    map_problem(list(lmm = FALSE, fit = fit, spec = spec, ptr = ptr, P0 = P0, D = D, G = G, D0 = D0, lo = lo, hi = hi, kinds = kinds, prof = profv, ctrl = ctrl),
                profile_map(fit, spec, length(P0), FALSE))
  }
}

# minimized deviance with coordinate j fixed at v (warm start from 'start')
prof_min <- function(pp, j, v, start) {
  P <- start; P[j] <- v
  free <- setdiff(seq_along(P), j)
  if (!length(free)) return(list(d = pp$D(P), P = P))
  fn <- function(q) { P[free] <- q; pp$D(P) }
  gr <- function(q) { P[free] <- q; pp$G(P)[free] }
  q0 <- pmin(pmax(P[free], pp$lo[free]), pp$hi[free])
  o <- tryCatch(stats::optim(q0, fn, gr, method = "L-BFGS-B", lower = pp$lo[free], upper = pp$hi[free],
                             control = list(factr = 1e6, maxit = 500)), error = function(e) NULL)
  if (is.null(o) || !is.finite(o$value)) {
    o <- tryCatch(stats::optim(q0, fn, method = "L-BFGS-B", lower = pp$lo[free], upper = pp$hi[free], control = list(factr = 1e6)),
                  error = function(e) list(par = q0, value = fn(q0)))
  }
  P[free] <- o$par
  list(d = o$value, P = P)
}

# fixed effect j of a linear mixed model: refit with x_j * b moved to the offset
prof_beta_lmm <- function(pp, j) {
  fit <- pp$fit; eng <- pp$obj$eng
  eng$X <- eng$X[, -j, drop = FALSE]; xj <- pp$obj$eng$X[, j]; y0 <- pp$obj$eng$y
  ptr <- engine_new(eng)
  obj <- pp$obj; obj$eng <- eng; obj$ptr <- ptr; obj$p <- ncol(eng$X)
  psi <- pp$psi_ml
  function(b) {
    engine_set_y(ptr, y0 - xj * b)
    fr <- fit_lmm(obj, pp$ctrl, list(psi = if (fit$nore) NULL else psi))
    psi <<- fr$psi
    fr$deviance
  }
}

# Each bound solves zeta(v) = +/- z by a safeguarded secant (Illinois once bracketed), starting at the
# estimate (zeta = 0) and a first step of about one standard error. zeta is close to linear in v near the
# estimate, so most bounds take 3 to 5 profiled fits instead of the 10 to 15 of bracketing plus bisection.
prof_interval <- function(fdev, est, D0, z, step, lo, hi) {
  zeta <- function(v) { d <- fdev(v); if (!is.finite(d)) return(NA_real_); sign(v - est) * sqrt(max(d - D0, 0)) }
  tolv <- 1e-6 * max(1, abs(est))
  one <- function(dir) {
    target <- dir * z
    va <- est; fa <- -target                     # inside: f = zeta - target has the sign of -dir
    vb <- est + dir * step * z
    if (dir < 0 && vb <= lo) vb <- lo + 0.5 * (est - lo)
    if (dir > 0 && vb >= hi) vb <- hi - 0.5 * (hi - est)
    fb <- zeta(vb) - target
    if (is.na(fb)) return(NA_real_)
    bracket <- sign(fb) != sign(fa)
    side <- 0
    for (it in 1:60) {
      if (abs(fb) < 1e-6 || abs(vb - va) < tolv) return(vb)
      if (!bracket) {
        # extrapolate along the secant, at most 4x the last step, stopping at the bound
        sl <- (fb - fa) / (vb - va)
        vn <- if (is.finite(sl) && sl * dir > 0) vb - fb / sl else vb + dir * 2 * abs(vb - va)
        maxstep <- 4 * abs(vb - va)
        if (abs(vn - vb) > maxstep) vn <- vb + dir * maxstep
        if (dir < 0 && vn <= lo) { fl <- zeta(lo); if (is.na(fl) || abs(fl) < z) return(lo); vn <- lo }
        if (dir > 0 && vn >= hi) { fh <- zeta(hi); if (is.na(fh) || abs(fh) < z) return(hi); vn <- hi }
        fn <- zeta(vn) - target
        if (is.na(fn)) return(NA_real_)
        va <- vb; fa <- fb; vb <- vn; fb <- fn
        bracket <- sign(fb) != sign(fa)
      } else {
        # Illinois regula falsi on [va, vb]
        vn <- vb - fb * (vb - va) / (fb - fa)
        fn <- zeta(vn) - target
        if (is.na(fn)) return(NA_real_)
        if (sign(fn) == sign(fb)) { fa <- fa / 2 } else { va <- vb; fa <- fb }
        vb <- vn; fb <- fn
      }
    }
    NA_real_
  }
  c(one(-1), one(1))
}

#' Profile-likelihood confidence intervals
#'
#' The ML deviance is profiled (REML fits are refitted by ML first, as lme4 does). Intervals for
#' fixed effects, random-effect SDs and correlations, structure parameters and the residual SD.
#' @param fit a model fitted by reg()
#' @param level confidence level
#' @param which "all", "fixed" or "random"
#' @export
reg_profile <- function(fit, level = 0.95, which = c("all", "fixed", "random")) {
  which <- match.arg(which)
  reml_np <- isTRUE(fit$laplace_reml)
  if (reml_np) fit <- refit_ml(fit)            # as for linear mixed models: the ML deviance is profiled
  pp <- profile_problem(fit)
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- list()
  # variance parameters (and, for GLMMs, the fixed effects, which are explicit parameters there)
  for (j in seq_along(pp$P0)) {
    if (!pp$prof[j]) next
    kind <- pp$kinds[j]
    if (kind == "beta" && which == "random") next
    if (kind != "beta" && which == "fixed") next
    est <- pp$P0[j]; seen_v <- est; seen_P <- list(pp$P0)
    fdev <- function(v) { k <- which.min(abs(seen_v - v)); r <- prof_min(pp, j, v, seen_P[[k]])
      if (is.finite(r$d)) { seen_v <<- c(seen_v, v); seen_P[[length(seen_P) + 1]] <<- r$P }; r$d }
    step <- switch(kind, sd = max(0.3 * abs(est), 1e-3 * (1 + abs(est))), cor = 0.2, par = 0.1,
                   beta = { se <- sqrt(diag(fit$vcov)); nm <- names(pp$P0)[j]; s <- if (nm %in% names(fit$beta)) se[nm] else NA; if (is.na(s)) 0.1 * (1 + abs(est)) else s })
    ci <- prof_interval(fdev, est, pp$D0, z, step, pp$lo[j], pp$hi[j])
    out[[length(out) + 1]] <- data.frame(term = names(pp$P0)[j], type = kind, estimate = unname(est), conf.low = ci[1], conf.high = ci[2])
  }
  if (pp$lmm && which != "random") {
    vf <- vcov_free(fit); bn <- colnames(pp$obj$eng$X); if (is.null(fit$Ab)) bn <- names(fit$beta)
    for (j in seq_len(ncol(pp$obj$eng$X))) {
      fdev <- prof_beta_lmm(pp, j)
      se <- sqrt(vf[j, j]); est <- pp$beta[j]
      ci <- prof_interval(fdev, est, pp$D0, z, se, -Inf, Inf)
      out[[length(out) + 1]] <- data.frame(term = bn[j], type = "beta", estimate = est, conf.low = ci[1], conf.high = ci[2])
    }
  }
  res <- do.call(rbind, out); rownames(res) <- NULL
  if (pp$lmm || reml_np) attr(res, "note") <- "ML profile (REML fits refitted by ML); estimates are the ML estimates"
  res
}

# the same model refitted by ML (REML = FALSE), from the stored call and data
refit_ml <- function(fit) {
  cl <- fit$call; cl$REML <- FALSE; cl$data <- quote(.omni_data)
  env <- list2env(list(.omni_data = fit$frame$data_orig), parent = fit$frame$env)
  eval(cl, env)
}

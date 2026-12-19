# Penalized quasi-likelihood by performance iteration (Breslow & Clayton 1993; Wood 2006, as mgcv::bam):
# each step fits the weighted gaussian working model z = eta + (y - mu) / mu'(eta), weights mu'(eta)^2 / V(mu),
# by REML or ML with the residual variance held at 1 (known-scale families), on the same design and terms as the
# Laplace fit. The final variance parameters, fixed effects and modes are then handed to the Laplace engine,
# so every later method works on the same fitted object.

pql_family_ok <- function(fam) fam$family %in% c("binomial", "poisson") && fam$code %in% c(1L, 2L, 27L, 28L)

fit_pql <- function(obj, ctrl, st, start, pd, start_only = FALSE) {
  fam <- obj$fam
  if (!pql_family_ok(fam)) stop("pql = TRUE: binomial and poisson families (without zero-inflation or dispersion models)")
  if (!is.null(obj$pmap)) stop("pql = TRUE does not combine with map")
  if (obj$nore) stop("pql = TRUE needs random effects or smooths (without them the model is a GLM)")
  if (obj$nAGQ > 1 || obj$penalty != "none") stop("pql = TRUE uses neither nAGQ > 1 nor penalty")
  map <- obj$map; reml <- obj$reml_lap; ptr <- obj$ptr
  ere <- if (reml) pd$ere[-1] else pd$ere
  smap <- if (reml) make_map(pd$structs[-1]) else map
  X0 <- pd$X; n <- nrow(X0); y <- pd$y; off <- if (is.null(pd$off)) rep(0, n) else pd$off
  a <- (if (is.null(pd$pw)) 1 else pd$pw) * (if (is.null(pd$trials)) 1 else pd$trials)
  if (length(a) == 1) a <- rep(a, n)
  if (!is.null(pd$trials)) y <- ifelse(pd$trials > 0, y / pd$trials, 0)
  varf <- if (fam$family == "binomial") function(mu) mu * (1 - mu) else function(mu) mu
  kt <- if (reml) -1L else seq_along(obj$eng$Xt)
  leng <- list(X = X0, y = rep(0, n), codes = obj$eng$codes[kt], Xt = obj$eng$Xt[kt], init = FALSE,
               nlev = vapply(ere, function(r) length(r$levels), 0L), family = 0L, reml = reml, mode = obj$eng$mode,
               link = 0L, nx = 0L, pred = rep(0L, length(ere)), penalized = rep(TRUE, length(ere)),
               ridx = lapply(ere, `[[`, "ridx"), Xu = lapply(ere, `[[`, "Xu"))
  lptr <- engine_new(leng)
  engine_set_fixscale(lptr, 1)
  np <- map$npsi
  fn <- function(psi) engine_dev(lptr, smap$theta(psi))
  gmemo <- new.env(parent = emptyenv())
  gr <- function(psi) { th <- smap$theta(psi); g <- engine_grad(lptr, th); gmemo$th <- th; gmemo$g <- g
                        if (smap$identity) g else drop(crossprod(smap$jac(psi), g)) }
  aif <- function(psi) ai_mapped(lptr, smap, psi, smap$theta(psi), gmemo)
  psi <- if (!is.null(start$psi)) start$psi else map$start
  beta <- st$beta
  eta <- if (!is.null(beta) && length(beta) == ncol(X0)) drop(X0 %*% beta) + off
         else fam$linkfun(if (fam$family == "binomial") (a * y + 0.5) / (a + 1) else y + 0.1)   # as glm's mustart
  sdp <- map$sdpar; lsd <- map$logsd; psc <- sd_probe_scale(obj, map, np)
  maxit <- if (is.null(ctrl$pql_maxit)) (if (start_only) 30L else 100L) else as.integer(ctrl$pql_maxit)
  tol <- if (is.null(ctrl$pql_tol)) 1e-7 else ctrl$pql_tol
  nd <- 0; ng <- 0; it <- 0L; conv <- FALSE; polished <- FALSE; dev_old <- Inf
  canon <- (fam$family == "poisson" && fam$link == "log") || (fam$family == "binomial" && fam$link == "logit")
  work <- function(eta) {
    if (canon) {                       # canonical links: d mu / d eta = V(mu)
      if (fam$family == "poisson") { mu <- exp(eta); v <- mu } else { mu <- 1 / (1 + exp(-eta)); v <- mu * (1 - mu) }
      v[v < 1e-10] <- 1e-10
      return(list(w = a * v, z = eta - off + (y - mu) / v))
    }
    mu <- fam$linkinv(eta); mu[mu < 1e-10] <- 1e-10; if (fam$family == "binomial") mu[mu > 1 - 1e-10] <- 1 - 1e-10
    d <- fam$mu.eta(eta); d[abs(d) < 1e-12] <- 1e-12
    list(w = a * d^2 / varf(mu), z = eta - off + (y - mu) / d)
  }
  repeat {
    it <- it + 1L
    wk <- work(eta)
    engine_set_lmm_weights(lptr, wk$w, wk$z); gmemo$th <- NULL
    # the working model's variance parameters: Newton iterations with the average information from the previous
    # PQL step's values (warm start; a few iterations each once the weights settle)
    o <- if (identical(ctrl$optimizer, "lbfgsb")) {
      if (!polished) { r <- stats::optim(psi, fn, gr, method = "L-BFGS-B", lower = map$lower, upper = map$upper,
                        control = list(factr = ctrl$factr, pgtol = ctrl$pgtol, maxit = ctrl$maxit, lmm = ctrl$m))
        list(par = r$par, value = r$value, n_dev = r$counts[1], n_grad = r$counts[2]) }
      else opt_lbfgsb(fn, gr, psi, map$lower, map$upper, ctrl, sdp, lsd, psc)
    } else opt_ai(fn, gr, aif, psi, map$lower, map$upper, ctrl, sdp, lsd, psc, np)
    nd <- nd + o$n_dev; ng <- ng + o$n_grad
    dpsi <- max(c(0, abs(o$par - psi)))
    psi <- o$par
    engine_dev(lptr, smap$theta(psi)); res <- engine_results(lptr)
    eta_new <- drop(X0 %*% res$beta) + drop(engine_Z(lptr, matrix(res$b, ncol = 1))) + off
    deta <- max(abs(eta_new - eta)) / (1 + max(abs(eta)))
    eta <- eta_new; beta <- res$beta
    small <- deta < sqrt(tol) && dpsi < 1e-4 * (1 + max(c(0, abs(psi))))
    if (small && (polished || start_only)) { conv <- TRUE; break }
    if (small) polished <- TRUE        # converged on the plain optimizer: one more pass with boundary probes and restarts
    if (it >= maxit) break
  }
  u <- res$u
  if (isTRUE(start_only)) return(list(psi = psi, beta = beta, u = u, converged = conv, iterations = it))
  # hand the PQL estimates to the Laplace engine (its modes start at the PQL fixed effects and modes)
  epar <- if (reml) map$theta(psi) else c(map$theta(psi), beta)
  if (reml) engine_set_u0(ptr, c(beta, u)) else engine_set_u0(ptr, u)
  par <- if (reml) psi else c(psi, beta)
  dev <- engine_dev(ptr, epar)
  # Hessian over the variance parameters: of the working model's criterion (as bam); for ML the fixed-effect
  # block comes from the Laplace objective at the PQL estimates
  lowr <- c(map$lower, if (!reml) rep(-Inf, length(beta))); uppr <- c(map$upper, if (!reml) rep(Inf, length(beta)))
  free <- which(!(c(sdp, rep(FALSE, length(par) - np)) & par < 1e-6) & !(c(lsd, rep(FALSE, length(par) - np)) & par < lowr + 0.5))
  H <- matrix(0, length(par), length(par))
  fp <- free[free <= np]
  for (j in fp) { h <- 1e-4 * max(abs(psi[j]), 0.1); pa <- pb <- psi
    pa[j] <- min(psi[j] + h, map$upper[j]); pb[j] <- max(psi[j] - h, map$lower[j])
    H[seq_len(np), j] <- (gr(pa) - gr(pb)) / (pa[j] - pb[j]) }
  if (!reml) {
    to_eng <- function(pr) c(map$theta(pr[seq_len(np)]), pr[np + seq_along(beta)])
    grl <- function(pr) engine_grad(ptr, to_eng(pr))[map$ntheta + seq_along(beta)]
    for (j in np + seq_along(beta)) { h <- 1e-4 * max(abs(par[j]), 0.1); pa <- pb <- par; pa[j] <- par[j] + h; pb[j] <- par[j] - h
      H[np + seq_along(beta), j] <- (grl(pa) - grl(pb)) / (2 * h) }
    H[seq_len(np), np + seq_along(beta)] <- 0; H[np + seq_along(beta), seq_len(np)] <- 0
    engine_dev(ptr, epar)
  }
  H <- (H + t(H)) / 2
  # d beta-hat / d psi of the working model (its weights fixed), for the fixed effects' covariance under REML
  Jb <- NULL
  if (reml) {
    Jb <- matrix(0, length(beta), np)
    for (j in fp) { h <- 1e-4 * max(1, abs(psi[j])); pa <- pb <- psi; pa[j] <- psi[j] + h; pb[j] <- psi[j] - h
      engine_dev(lptr, smap$theta(pa)); ba <- engine_results(lptr)$beta
      engine_dev(lptr, smap$theta(pb)); bb <- engine_results(lptr)$beta
      Jb[, j] <- (ba - bb) / (2 * h) }
    engine_dev(lptr, smap$theta(psi))
  }
  list(ptr = ptr, par = par, psi = psi, beta = if (reml) numeric(0) else beta, extra = numeric(0), epar = epar, deviance = dev,
       H = H, free = free, np = np, convergence = if (conv) 0L else 1L,
       message = sprintf("PQL %s after %d iterations", if (conv) "converged" else "stopped", it),
       n_dev = nd, n_grad = ng, V = NULL, Jb = Jb, pql = list(iterations = it, converged = conv, lptr = lptr))
}

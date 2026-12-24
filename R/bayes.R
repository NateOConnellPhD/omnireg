# ---------------------------------------------------------------------------------------------
# Bayesian fits of the same likelihood (reg(..., method = "bayes")). The C++ sampler is NUTS with
# Stan's adaptation (src/lmm.cpp, bayes_chain). Gaussian models integrate the random effects out
# analytically and sample (beta, sigma, covariance parameters); other families sample (beta,
# standardized random effects, covariance parameters, dispersion / zero-inflation / thresholds)
# jointly. Default priors are flat on fixed effects and uniform on SDs and sigma, LKJ(1) on
# correlations; reg_prior() replaces any of them.
# ---------------------------------------------------------------------------------------------

#' Priors for Bayesian fits
#'
#' Each argument is a prior written as a string. Fixed effects ("b", and "intercept" for the
#' intercept if given separately) take "flat", "normal(mean, sd)", "student_t(df, location, scale)"
#' or "cauchy(location, scale)"; b can also be a named list giving priors per coefficient, with
#' ".default" for the rest. Random-effect SDs ("sd") and the residual SD ("sigma") take "uniform"
#' (flat on (0, Inf)), "half_normal(scale)", "half_t(df, scale)", "half_cauchy(scale)" or
#' "exponential(rate)"; the half-distributions also accept a leading 0 location (half_cauchy(0, 2.5)),
#' and normal(0, s), student_t(df, 0, s) or cauchy(0, s) given for an SD mean their half versions. Correlation matrices ("cor") take "lkj(eta)". Extra family parameters
#' ("extra": log dispersion, zero-inflation coefficients, ordinal threshold parameters) take "flat"
#' or "normal(mean, sd)" on the scale the model estimates them.
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param b,intercept,sd,sigma,cor,extra prior strings (see above)
#' @return a reg_prior object
#' @export
reg_prior <- function(b = "flat", intercept = NULL, sd = "uniform", sigma = "uniform", cor = "lkj(1)", extra = "flat") {
  out <- list(b = b, intercept = intercept, sd = sd, sigma = sigma, cor = cor, extra = extra)
  # validate now so mistakes show at once
  bl <- if (is.list(b)) b else list(.default = b)
  for (s in bl) parse_prior(s, "b")
  if (!is.null(intercept)) parse_prior(intercept, "b")
  parse_prior(sd, "sd"); parse_prior(sigma, "sd"); parse_prior(cor, "cor"); parse_prior(extra, "b")
  class(out) <- "reg_prior"
  out
}

#' @export
print.reg_prior <- function(x, ...) {
  b <- if (is.list(x$b)) paste(sprintf("%s: %s", names(x$b), unlist(x$b)), collapse = "; ") else x$b
  cat("Priors\n")
  cat("  fixed effects:      ", b, "\n", sep = "")
  if (!is.null(x$intercept)) cat("  intercept:          ", x$intercept, "\n", sep = "")
  cat("  random-effect SDs:  ", x$sd, "\n", sep = "")
  cat("  residual SD:        ", x$sigma, "\n", sep = "")
  cat("  correlations:       ", x$cor, "\n", sep = "")
  cat("  extra parameters:   ", x$extra, "\n", sep = "")
  invisible(x)
}

# string -> list(type, a, b, c, txt); class "b" (real line), "sd" (positive), "cor"
parse_prior <- function(s, class) {
  if (inherits(s, "list") && !is.null(s$type)) return(s)
  if (!is.character(s) || length(s) != 1) stop("priors are given as strings, e.g. \"normal(0, 2.5)\"")
  env <- new.env(parent = baseenv())
  env$flat <- function() list(type = 0, a = 0, b = 1, c = 1)
  env$uniform <- function() list(type = 0, a = 0, b = 1, c = 1)
  env$normal <- function(mean = 0, sd = 1) { stopifnot(sd > 0); list(type = 1, a = mean, b = sd, c = 1) }
  env$student_t <- function(df, location = 0, scale = 1) { stopifnot(df > 0, scale > 0); list(type = 2, a = location, b = scale, c = df) }
  env$cauchy <- function(location = 0, scale = 1) { stopifnot(scale > 0); list(type = 3, a = location, b = scale, c = 1) }
  sc_of <- function(a) { if (length(a) == 2) { if (a[1] != 0) stop("half-distributions have location 0"); a[2] } else a[1] }   # (scale) or (0, scale)
  env$half_normal <- function(...) { sc <- sc_of(c(...)); stopifnot(sc > 0); list(type = 4, a = 0, b = sc, c = 1) }
  env$half_t <- function(df, ...) { sc <- sc_of(c(...)); stopifnot(df > 0, sc > 0); list(type = 5, a = 0, b = sc, c = df) }
  env$half_cauchy <- function(...) { sc <- sc_of(c(...)); stopifnot(sc > 0); list(type = 6, a = 0, b = sc, c = 1) }
  env$exponential <- function(rate = 1) { stopifnot(rate > 0); list(type = 7, a = rate, b = 1, c = 1) }
  env$lkj <- function(eta = 1) { stopifnot(eta > 0); list(type = -1, a = eta, b = 1, c = 1) }
  ss <- if (s %in% c("flat", "uniform")) paste0(s, "()") else s
  p <- tryCatch(eval(parse(text = ss), env), error = function(e) stop("cannot read the prior \"", s, "\": ", conditionMessage(e)))
  p$txt <- s
  if (class == "cor") { if (p$type != -1) stop("correlation priors: \"lkj(eta)\""); return(p) }
  if (p$type == -1) stop("lkj() is for correlation matrices")
  if (class == "sd") {     # SDs: location-zero real-line priors become their half versions
    if (p$type %in% c(1, 2, 3)) { if (p$a != 0) stop("SD priors must be centred at 0 (they are half-distributions)"); p$type <- p$type + 3 }
  } else if (p$type %in% c(4, 5, 6, 7)) stop("half-distributions and exponential() are for SDs; use normal(), student_t() or cauchy()")
  p
}

prior_row <- function(p) c(p$type, p$a, p$b, p$c)

# ---- sampler layout from a likelihood fit ----------------------------------------------------
bayes_layout <- function(fit, prior) {
  fam <- fit$family; gauss <- fam$code == 0
  if (!is.null(fit$rs)) stop("Bayesian fits with residual correlation / variance structures are not available yet")
  if (identical(fit$penalty, "firth")) stop("penalty = 'firth' and method = 'bayes' do not combine (use a prior on the coefficients)")
  eng <- fit$eng; p <- ncol(eng$X)
  terms <- if (fit$nore) integer(0) else seq_along(fit$re)
  # parameter map: fixed covariance parameters are held at their values; tied ones are not available
  pmc <- if (!is.null(fit$pmap) && !fit$nore) fit$pmap[seq_len(fit$map$npsi)] else NULL
  if (!is.null(pmc)) { ids <- stats::na.omit(pmc); if (anyDuplicated(ids)) stop("Bayesian fits with tied covariance parameters (map) are not available; fixed ones (NA) are") }
  if (!is.null(fit$pmap) && length(fit$pmap) > fit$map$npsi + p) {
    rest <- fit$pmap[-seq_len(fit$map$npsi + p)]; if (anyNA(rest) || anyDuplicated(rest)) stop("Bayesian fits with map on family parameters are not available")
  }
  pidx <- function(i) fit$map$poff[i] + seq_len(fit$structs[[i]]$npar)
  mapped_t <- vapply(terms, function(i) !is.null(pmc) && anyNA(pmc[pidx(i)]), NA)
  kinds <- vapply(seq_along(terms), function(j) { i <- terms[j]; ty <- fit$structs[[i]]$type
    if (mapped_t[j] || isTRUE(getOption("omnireg.bayes_generic"))) return(3L)
    switch(ty, us = 0L, diag = 1L, homdiag = 2L, penalty = 4L, 3L) }, 0L)
  ks <- vapply(terms, function(i) ncol(fit$re_Xt[[i]]), 0L)
  # any other structure (te()/ti() smooths, cs, ar1, toep, spatial, rr, propto, custom): its own parameters, transformed
  # to the real line per their bounds, with T(psi) and its Jacobian from the structure (R callback)
  gen <- list(tcode = integer(0), xpos = integer(0), gstart = integer(0), gnp = integer(0), glo = numeric(0), ghi = numeric(0))
  psi_abs <- bayes_psi_abs(fit)
  for (j in seq_along(terms)) { i <- terms[j]; st <- fit$structs[[i]]
    gen$gstart <- c(gen$gstart, length(gen$tcode)); gen$gnp <- c(gen$gnp, if (kinds[j] == 3L) st$npar else 0L)
    if (kinds[j] != 3L) next
    pi_ <- pidx(i); lsd <- fit$map$logsd[pi_]; lo <- st$lower; hi <- st$upper; xp <- 0L
    for (a in seq_len(st$npar)) {
      fixed <- !is.null(pmc) && is.na(pmc[pi_[a]])
      code <- if (fixed) 5L else if (lsd[a]) 4L else if (lo[a] == 0 && !is.finite(hi[a])) 1L else if (is.finite(lo[a]) && is.finite(hi[a])) 3L else if (is.finite(lo[a])) 2L else 0L
      gen$tcode <- c(gen$tcode, code); gen$xpos <- c(gen$xpos, if (fixed) -1L else xp); if (!fixed) xp <- xp + 1L
      gen$glo <- c(gen$glo, if (fixed) psi_abs[pi_[a]] else if (is.finite(lo[a])) lo[a] else 0)
      gen$ghi <- c(gen$ghi, if (is.finite(hi[a])) hi[a] else 0)
    }
  }
  npar_t <- vapply(seq_along(terms), function(j) if (kinds[j] == 0L) ks[j] + ks[j] * (ks[j] - 1) / 2 else if (kinds[j] == 1L) ks[j] else
    if (kinds[j] == 2L) 1 else if (kinds[j] == 4L) fit$structs[[terms[j]]]$npar else sum(gen$xpos[gen$gstart[j] + seq_len(gen$gnp[j])] >= 0), 0)
  pen <- lapply(seq_along(terms), function(j) if (kinds[j] == 4L) { P <- fit$re[[terms[j]]]$args$P; kq <- nrow(P[[1]]); rv <- kq:1
    lapply(P, function(Pl) Pl[rv, rv, drop = FALSE]) } else list(matrix(0, 1, 1)))
  # gaussian models with flat or normal priors on beta integrate beta out too (conjugate); t / Cauchy priors keep it sampled
  bnames <- colnames(eng$X)
  bl <- if (is.list(prior$b)) prior$b else list(.default = prior$b)
  pb <- t(vapply(bnames, function(nm) {
    s <- if (!is.null(bl[[nm]])) bl[[nm]] else if (nm == "(Intercept)" && !is.null(prior$intercept)) prior$intercept else if (!is.null(bl$.default)) bl$.default else "flat"
    prior_row(parse_prior(s, "b")) }, numeric(4)))
  if (p == 1) pb <- matrix(pb, 1)
  collapsed <- gauss && all(pb[, 1] %in% c(0, 1))
  nb <- if (collapsed) 0 else p
  off0 <- nb + (if (gauss) 1 else 0)
  offs <- off0 + c(0, cumsum(npar_t))[seq_along(terms)]
  after_terms <- off0 + sum(npar_t)
  q <- if (length(terms)) sum(ks * vapply(terms, function(i) length(fit$re[[i]]$levels), 0L)) else 0L
  nx <- if (gauss) 0L else as.integer(eng$nx)
  offV <- if (!gauss && length(terms)) after_terms else -1L
  offX <- if (!gauss && nx > 0) after_terms + (if (offV >= 0) q else 0) else -1L
  dim <- after_terms + (if (offV >= 0) q else 0) + (if (offX >= 0) nx else 0)
  psd <- matrix(rep(prior_row(parse_prior(prior$sd, "sd")), length(terms)), ncol = 4, byrow = TRUE)
  lkj <- rep(parse_prior(prior$cor, "cor")$a, length(terms))
  px <- matrix(rep(prior_row(parse_prior(prior$extra, "b")), nx), ncol = 4, byrow = TRUE)
  psig <- if (gauss) matrix(prior_row(parse_prior(prior$sigma, "sd")), 1) else matrix(0, 0, 4)
  cb <- function(t, psi) { i <- terms[t]; st <- fit$structs[[i]]
    J <- if (!is.null(st$jacfun)) st$jacfun(psi) else vapply(seq_along(psi), function(a) { h <- 1e-6 * max(1, abs(psi[a])); u <- l <- psi
      u[a] <- min(psi[a] + h, st$upper[a]); l[a] <- max(psi[a] - h, st$lower[a]); (st$theta(u) - st$theta(l)) / (u[a] - l[a]) }, numeric(length(st$theta(psi))))
    list(theta = st$theta(psi), jac = matrix(J, ncol = length(psi))) }
  list(p = p, nT = length(terms), q = as.integer(q), nx = nx, gauss = gauss, kind = as.integer(kinds), k = as.integer(ks),
       off = as.integer(offs), offSigma = if (gauss) as.integer(nb) else -1L, offV = as.integer(offV), offX = as.integer(offX),
       dim = as.integer(dim), pb = unname(pb), psd = psd, px = px, psig = psig, lkj = as.numeric(lkj),
       collapsed = collapsed, P0 = ifelse(pb[, 1] == 1, 1 / pb[, 3]^2, 0), m0 = ifelse(pb[, 1] == 1, pb[, 2], 0),
       terms = terms, npar_t = npar_t, tcode = as.integer(gen$tcode), xpos = as.integer(gen$xpos), gstart = as.integer(gen$gstart),
       gnp = as.integer(gen$gnp), glo = as.numeric(gen$glo), ghi = as.numeric(gen$ghi), cb = cb, pen = pen)
}

# covariance parameters on the absolute scale (gaussian fits store them relative to sigma): SDs times sigma, log-SDs
# plus log sigma, other parameters (correlations, ranges, ...) unchanged
bayes_psi_abs <- function(fit) {
  if (fit$nore) return(numeric(0))
  psi <- fit$opt_par[seq_len(fit$map$npsi)]
  if (fit$family$code != 0) return(psi)
  s <- fit$sigma
  for (i in seq_along(fit$structs)) { st <- fit$structs[[i]]; pi_ <- fit$map$poff[i] + seq_len(st$npar)
    sdlike <- st$lower == 0 & !is.finite(st$upper) | grepl("^sd|^scale$|^lambda", st$names)
    if (identical(st$type, "penalty")) psi[pi_] <- psi[pi_] + log(s)
    else if (st$type %in% c("us", "rr")) psi[pi_] <- psi[pi_] * s
    else psi[pi_][sdlike] <- psi[pi_][sdlike] * s }
  psi
}

# correlation matrix -> unconstrained canonical partial correlations (inverse of the sampler's map)
cor_to_cpc <- function(R) {
  k <- nrow(R); if (k < 2) return(numeric(0))
  L <- tryCatch(t(chol(R)), error = function(e) diag(k))
  out <- numeric(0)
  for (i in 2:k) { ss <- 0
    for (j in 1:(i - 1)) { z <- L[i, j] / sqrt(max(1 - ss, 1e-12)); z <- max(min(z, 0.99), -0.99); out <- c(out, atanh(z)); ss <- ss + L[i, j]^2 } }
  out
}
cpc_to_cor <- function(y, k) {
  z <- tanh(y); L <- matrix(0, k, k); L[1, 1] <- 1; c <- 0
  for (i in seq_len(k)[-1]) { ss <- 0
    for (j in seq_len(i - 1)) { c <- c + 1; L[i, j] <- if (j == 1) z[c] else z[c] * sqrt(1 - ss); ss <- ss + L[i, j]^2 }
    L[i, i] <- sqrt(1 - ss) }
  tcrossprod(L)
}

# initial values on the unconstrained scale from the likelihood fit, jittered per chain
bayes_init <- function(fit, lay, jitter = TRUE) {
  x <- numeric(lay$dim); p <- lay$p
  se <- sqrt(pmax(diag(fit$vcov), 1e-8))
  b0 <- if (!is.null(fit$opt_par) && lay$gauss == FALSE) fit$opt_par[(if (fit$nore) 0 else fit$map$npsi) + seq_len(p)] else fit$beta
  if (!lay$collapsed) x[seq_len(p)] <- b0 + if (jitter) stats::rnorm(p) * se else 0
  if (lay$gauss) x[lay$offSigma + 1] <- log(fit$sigma) + if (jitter) stats::runif(1, -0.3, 0.3) else 0
  scale0 <- if (lay$gauss) fit$sigma else 1
  for (j in seq_along(lay$terms)) {
    i <- lay$terms[j]; r <- fit$re[[i]]
    S <- if (r$kind == "smooth") fit$smooth_var[[r$group]] else fit$varcor[[r$group]]
    if (is.null(S)) S <- diag(lay$k[j]) * (0.1 * scale0)^2
    sd <- pmax(sqrt(pmax(diag(as.matrix(S)), 0)), 0.05 * scale0)
    o <- lay$off[j]
    if (lay$kind[j] == 4) { pa <- bayes_psi_abs(fit)[fit$map$poff[i] + seq_len(lay$npar_t[j])]; x[o + seq_along(pa)] <- pa + if (jitter) stats::runif(length(pa), -0.3, 0.3) else 0; next }
    if (lay$kind[j] == 3) {
      g0 <- lay$gstart[j]; pa <- bayes_psi_abs(fit)[fit$map$poff[i] + seq_len(lay$gnp[j])]
      for (a in seq_len(lay$gnp[j])) { xp <- lay$xpos[g0 + a]; if (xp < 0) next; code <- lay$tcode[g0 + a]; lo <- lay$glo[g0 + a]; hi <- lay$ghi[g0 + a]; v <- pa[a]
        x[o + xp + 1] <- switch(as.character(code), `1` = log(max(v, 0.05 * scale0)), `4` = v, `2` = log(max(v - lo, 1e-3)),
                               `3` = stats::qlogis(min(max((v - lo) / (hi - lo), 0.02), 0.98)), v) }
      if (jitter) { nn <- lay$npar_t[j]; x[o + seq_len(nn)] <- x[o + seq_len(nn)] + stats::runif(nn, -0.3, 0.3) }
      next
    }
    if (lay$kind[j] == 2) { x[o + 1] <- log(sd[1]) }
    else { x[o + seq_along(sd)] <- log(sd)
      if (lay$kind[j] == 0 && lay$k[j] > 1) { R <- stats::cov2cor(as.matrix(S) + diag(1e-10, lay$k[j])); x[o + lay$k[j] + seq_len(lay$k[j] * (lay$k[j] - 1) / 2)] <- cor_to_cpc(R) } }
    if (jitter) { nn <- lay$npar_t[j]; x[o + seq_len(nn)] <- x[o + seq_len(nn)] + stats::runif(nn, -0.5, 0.5) }
  }
  if (lay$offX >= 0) x[lay$offX + seq_len(lay$nx)] <- utils::tail(fit$opt_par, lay$nx) + if (jitter) stats::runif(lay$nx, -0.3, 0.3) else 0
  x
}

# unconstrained draws (without the random-effect block) -> reported parameters
bayes_transform <- function(fit, lay, D, Bdraws = NULL) {
  p <- lay$p; out <- list()
  B <- if (lay$collapsed) Bdraws else D[, seq_len(p), drop = FALSE]; colnames(B) <- colnames(fit$eng$X)
  if (!is.null(fit$cratio)) {          # continuation ratio: the expanded design starts with the K - 1 threshold columns
    K1 <- length(fit$thresholds); out$thresholds <- B[, seq_len(K1), drop = FALSE]; colnames(out$thresholds) <- names(fit$thresholds)
    B <- B[, -seq_len(K1), drop = FALSE]; colnames(B) <- names(fit$beta)
  } else if (!is.null(fit$Ab)) {       # map$beta: free (tied) coefficients back to the full vector, fixed ones constant
    fx <- rowSums(fit$Ab) == 0; Bf <- B %*% t(fit$Ab); Bf[, fx] <- rep(fit$beta[fx], each = nrow(Bf)); colnames(Bf) <- names(fit$beta); B <- Bf
  }
  out$beta <- B
  sig <- if (lay$gauss) exp(D[, lay$offSigma + 1]) else NULL
  cols <- list(); nm <- character(0)
  for (j in seq_along(lay$terms)) {
    i <- lay$terms[j]; r <- fit$re[[i]]; k <- lay$k[j]; o <- lay$off[j]
    lab <- if (r$kind == "smooth") paste0(r$group, " (smooth)") else r$group
    cn <- colnames(fit$re_Xt[[i]])
    if (lay$kind[j] == 4) { for (a in seq_len(lay$npar_t[j])) { cols[[length(cols) + 1]] <- exp(D[, o + a]); nm <- c(nm, sprintf("sd(%s: penalty %d)", lab, a)) }; next }
    if (lay$kind[j] == 3) {
      st <- fit$structs[[i]]; g0 <- lay$gstart[j]
      for (a in seq_len(lay$gnp[j])) { xp <- lay$xpos[g0 + a]; if (xp < 0) next; code <- lay$tcode[g0 + a]; lo <- lay$glo[g0 + a]; hi <- lay$ghi[g0 + a]
        v <- D[, o + xp + 1]
        val <- switch(as.character(code), `1` = exp(v), `4` = exp(v), `2` = lo + exp(v), `3` = lo + (hi - lo) * stats::plogis(v), v)
        pn_ <- if (code == 4) sprintf("sd(%s: penalty %d)", lab, a) else if (code == 1) sprintf("%s(%s)", st$names[a], lab) else sprintf("%s(%s)", st$names[a], lab)
        cols[[length(cols) + 1]] <- val; nm <- c(nm, pn_) }
      next
    }
    if (lay$kind[j] == 2) { cols[[length(cols) + 1]] <- exp(D[, o + 1]); nm <- c(nm, sprintf("sd(%s)", lab)); next }
    sds <- exp(D[, o + seq_len(k), drop = FALSE])
    for (a in seq_len(k)) { cols[[length(cols) + 1]] <- sds[, a]; nm <- c(nm, sprintf("sd(%s: %s)", lab, cn[a])) }
    if (lay$kind[j] == 0 && k > 1) {
      Y <- D[, o + k + seq_len(k * (k - 1) / 2), drop = FALSE]
      Rs <- t(apply(Y, 1, function(y) { R <- cpc_to_cor(y, k); R[lower.tri(R)] }))
      if (k == 2) Rs <- matrix(Rs, ncol = 1)
      pr <- which(lower.tri(diag(k)), arr.ind = TRUE)
      for (a in seq_len(nrow(pr))) { cols[[length(cols) + 1]] <- Rs[, a]; nm <- c(nm, sprintf("cor(%s: %s,%s)", lab, cn[pr[a, 2]], cn[pr[a, 1]])) }
    }
  }
  out$varpar <- if (length(cols)) { M <- do.call(cbind, cols); colnames(M) <- nm; M } else NULL
  if (lay$gauss) out$sigma <- matrix(sig, ncol = 1, dimnames = list(NULL, "sigma"))
  if (lay$offX >= 0) {
    off <- lay$offX - (if (lay$offV >= 0) lay$q else 0)
    X <- D[, off + seq_len(lay$nx), drop = FALSE]
    fam <- fit$family
    if (fam$family == "cumulative") {
      th <- t(apply(X, 1, function(v) cumsum(c(v[1], exp(v[-1])))))
      if (lay$nx == 1) th <- matrix(th, ncol = 1)
      colnames(th) <- names(fit$thresholds); out$thresholds <- th
    } else {
      nsp <- fam$nsp; nzi <- if (is.null(fit$eng$Xz)) 0 else ncol(fit$eng$Xz); nd <- lay$nx - nzi - nsp
      if (nzi) { Z <- X[, seq_len(nzi), drop = FALSE]; colnames(Z) <- paste0("zi_", colnames(fit$eng$Xz)); out$zi <- Z }
      if (nd) { Dd <- X[, nzi + seq_len(nd), drop = FALSE]
        if (nd == 1 && !isTRUE(fit$aux$user_disp)) { Dd <- exp(Dd); colnames(Dd) <- sub(" \\(.*", "", fit$family$disp_name) }
        else colnames(Dd) <- paste0("disp_", colnames(fit$eng$Xd))
        out$disp <- Dd }
      if (nsp) { Fp <- X[, nzi + nd + seq_len(nsp), drop = FALSE]
        Fp <- matrix(fam$params$tr(Fp), nrow(Fp)); colnames(Fp) <- fam$params$names; out$family <- Fp }
    }
  }
  out
}

# ---- convergence diagnostics (Vehtari, Gelman, Simpson, Carpenter and Buerkner 2021) ---------
.split_chains <- function(x) {       # x: iterations x chains
  n <- nrow(x); h <- floor(n / 2)
  if (h < 2) return(x)
  cbind(x[seq_len(h), , drop = FALSE], x[n - h + seq_len(h), , drop = FALSE])
}
.rhat_basic <- function(x) {
  n <- nrow(x); cm <- colMeans(x); W <- mean(apply(x, 2, stats::var)); B <- n * stats::var(cm)
  if (!is.finite(W) || W <= 0) return(NA_real_)
  sqrt(((n - 1) / n * W + B / n) / W)
}
.zscale <- function(x) { r <- rank(x, ties.method = "average"); matrix(stats::qnorm((r - 3 / 8) / (length(x) + 1 / 4)), nrow = nrow(x)) }
.ess_basic <- function(x) {          # multi-chain ESS, Geyer's initial monotone sequence (as the posterior package)
  n <- nrow(x); m <- ncol(x)
  if (n < 4) return(NA_real_)
  M2 <- 2 * stats::nextn(n)
  acov <- apply(x, 2, function(v) { yc <- c(v - mean(v), rep(0, M2 - n)); f <- stats::fft(yc)
    Re(stats::fft(Conj(f) * f, inverse = TRUE))[seq_len(n)] / M2 / n })
  acov <- matrix(acov, nrow = n)
  chain_var <- acov[1, ] * n / (n - 1); mean_var <- mean(chain_var)
  var_plus <- mean_var * (n - 1) / n + (if (m > 1) stats::var(colMeans(x)) else 0)
  if (!is.finite(var_plus) || var_plus <= 0) return(NA_real_)
  rho <- numeric(n); t <- 0
  rho_even <- 1; rho[1] <- 1
  rho_odd <- 1 - (mean_var - mean(acov[2, ])) / var_plus; rho[2] <- rho_odd
  while (t < n - 5 && !is.nan(rho_even + rho_odd) && rho_even + rho_odd > 0) {
    t <- t + 2
    rho_even <- 1 - (mean_var - mean(acov[t + 1, ])) / var_plus
    rho_odd <- 1 - (mean_var - mean(acov[t + 2, ])) / var_plus
    if (rho_even + rho_odd >= 0) { rho[t + 1] <- rho_even; rho[t + 2] <- rho_odd }
  }
  max_t <- t
  if (rho_even > 0) rho[max_t + 1] <- rho_even
  t <- 0
  while (t <= max_t - 4) {
    t <- t + 2
    if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) { rho[t + 1] <- (rho[t - 1] + rho[t]) / 2; rho[t + 2] <- rho[t + 1] }
  }
  ess <- m * n
  tau <- -1 + 2 * sum(rho[seq_len(max_t)]) + rho[max_t + 1]
  tau <- max(tau, 1 / log10(ess))
  ess / tau
}
mcmc_diag <- function(x) {          # x: iterations x chains for one parameter
  if (all(!is.finite(x)) || stats::sd(as.vector(x)) == 0) return(c(rhat = NA, ess_bulk = NA, ess_tail = NA))
  s <- .split_chains(x)
  rb <- .rhat_basic(.zscale(s)); md <- stats::median(s); rf <- .rhat_basic(.zscale(abs(s - md)))
  eb <- .ess_basic(.zscale(s))
  q <- stats::quantile(s, c(.05, .95)); e1 <- .ess_basic((s <= q[1]) + 0); e2 <- .ess_basic((s <= q[2]) + 0)
  c(rhat = max(rb, rf), ess_bulk = eb, ess_tail = min(e1, e2))
}

# ---- the fit --------------------------------------------------------------------------------
fit_bayes <- function(fit0, prior, chains = 4, iter = 2000, warmup = floor(iter / 2), adapt_delta = 0.8, max_treedepth = 10,
                      seed = NULL, ranef = TRUE, cl = NULL, dense_max = 40) {
  if (is.null(prior)) prior <- reg_prior()
  if (!inherits(prior, "reg_prior")) stop("prior must come from reg_prior()")
  if (iter <= warmup) stop("iter must exceed warmup (iter counts warmup plus saved draws per chain)")
  lay <- bayes_layout(fit0, prior)
  if (!is.null(seed)) set.seed(seed)
  nsave <- iter - warmup
  inits <- lapply(seq_len(chains), function(ch) bayes_init(fit0, lay, jitter = TRUE))
  # starting metric: inverse Hessian of the log posterior at the likelihood estimates (central differences of the
  # analytic gradient), for low-dimensional targets; the adaptation refines it
  Minv0 <- NULL
  if (lay$dim <= dense_max) {
    ptr0 <- engine_new(fit0$eng); x0 <- bayes_init(fit0, lay, jitter = FALSE)
    if (is.finite(bayes_logp(ptr0, lay, x0)$lp)) {
      Hs <- vapply(seq_len(lay$dim), function(j) { h <- 1e-4 * max(1, abs(x0[j])); a <- b <- x0; a[j] <- a[j] + h; b[j] <- b[j] - h
        (bayes_logp(ptr0, lay, a)$grad - bayes_logp(ptr0, lay, b)$grad) / (2 * h) }, numeric(lay$dim))
      Hs <- -(Hs + t(Hs)) / 2
      ev <- eigen(Hs, symmetric = TRUE)
      if (all(is.finite(ev$values)) && min(ev$values) > 1e-8) Minv0 <- ev$vectors %*% (t(ev$vectors) / ev$values)
    }
  }
  seeds <- sample.int(.Machine$integer.max, chains)
  qtot <- sum(vapply(seq_along(fit0$re), function(i) ncol(fit0$re_Xt[[i]]) * length(fit0$re[[i]]$levels), 0))
  save_b <- isTRUE(ranef) && lay$nT > 0 && !isFALSE(getOption("omnireg.save_ranef_draws")) && qtot * nsave * chains <= 2e7
  t0 <- as.numeric(Sys.time())
  # the chains in threads, each with its own engine and its own random stream (seeded from R's generator)
  ptrs <- lapply(seq_len(chains), function(ch) engine_new(fit0$eng))
  x0s <- lapply(seq_len(chains), function(ch) {
    x0 <- inits[[ch]]
    if (!is.finite(bayes_logp(ptrs[[ch]], lay, x0)$lp)) x0 <- bayes_init(fit0, lay, jitter = FALSE)
    x0 })
  res <- bayes_chains(ptrs, lay, x0s, as.integer(warmup), as.integer(nsave), adapt_delta, as.integer(max_treedepth),
                      isTRUE(ranef) && lay$nT > 0, 100L, as.integer(dense_max), Minv0, save_b, as.numeric(seeds), omni_threads())
  t1 <- as.numeric(Sys.time())
  # reported parameters, iterations x chains x parameters
  tr <- lapply(res, function(r) bayes_transform(fit0, lay, r$draws, r$beta_draws))
  blocks <- c("beta", "sigma", "varpar", "thresholds", "zi", "disp", "family")
  mats <- lapply(tr, function(t) do.call(cbind, t[intersect(blocks, names(t))]))
  pn <- colnames(mats[[1]])
  arr <- array(NA_real_, c(nsave, chains, length(pn)), dimnames = list(NULL, paste0("chain", seq_len(chains)), pn))
  for (ch in seq_len(chains)) arr[, ch, ] <- mats[[ch]]
  lp <- sapply(res, function(r) utils::tail(r$lp, nsave))
  diag_tab <- t(vapply(pn, function(nm) mcmc_diag(matrix(arr[, , nm], nsave)), numeric(3)))
  allm <- matrix(arr, nsave * chains, length(pn), dimnames = list(NULL, pn))
  beta_d <- allm[, names(fit0$beta), drop = FALSE]
  # sampler diagnostics (post-warmup)
  post <- function(v) utils::tail(v, nsave)
  ndiv <- sum(sapply(res, function(r) sum(post(r$divergent))))
  ntd <- sum(sapply(res, function(r) sum(post(r$treedepth) >= max_treedepth)))
  ebfmi <- sapply(res, function(r) { e <- post(r$energy); sum(diff(e)^2) / sum((e - mean(e))^2) })
  # random effects: posterior mean and SD per level
  rf <- list(); rfsd <- list()
  if (isTRUE(ranef) && lay$nT > 0) {
    bm <- Reduce(`+`, lapply(res, `[[`, "b_mean")) / chains
    bv <- Reduce(`+`, lapply(res, function(r) r$b_var + r$b_mean^2)) / chains - bm^2
    off <- 0
    for (i in seq_along(fit0$re)) {
      r <- fit0$re[[i]]; k <- ncol(fit0$re_Xt[[i]]); L <- length(r$levels); idx <- off + seq_len(k * L); off <- off + k * L
      M <- matrix(bm[idx], L, k, byrow = TRUE, dimnames = list(r$levels, colnames(fit0$re_Xt[[i]])))
      S <- matrix(sqrt(pmax(bv[idx], 0)), L, k, byrow = TRUE, dimnames = dimnames(M))
      if (r$kind == "term") { rf[[r$group]] <- M; rfsd[[r$group]] <- S }
    }
  }
  fit <- fit0
  fit$type <- "bayes"; base_type <- fit0$type
  fit$beta <- stats::setNames(colMeans(beta_d), colnames(beta_d))
  if (fit0$family$ordinal) fit$beta <- fit$beta[names(fit0$beta)]
  fit$vcov <- stats::cov(beta_d); dimnames(fit$vcov) <- list(names(fit$beta), names(fit$beta))
  if (lay$gauss) fit$sigma <- mean(allm[, "sigma"])
  if (length(rf)) fit$ranef <- rf
  if (!is.null(tr[[1]]$thresholds)) fit$thresholds <- colMeans(allm[, colnames(tr[[1]]$thresholds), drop = FALSE])
  if (!is.null(tr[[1]]$zi)) fit$zi <- stats::setNames(colMeans(allm[, colnames(tr[[1]]$zi), drop = FALSE]), names(fit0$zi))
  if (!is.null(tr[[1]]$disp) && !is.null(fit0$disp_coef) && isTRUE(fit0$aux$user_disp))
    fit$disp_coef <- stats::setNames(colMeans(allm[, colnames(tr[[1]]$disp), drop = FALSE]), names(fit0$disp_coef))
  # varcor at posterior means of SDs and correlations
  if (lay$nT) {
    vc <- list()
    for (j in seq_along(lay$terms)) { i <- lay$terms[j]; r <- fit0$re[[i]]; if (r$kind != "term") next
      cn <- colnames(fit0$re_Xt[[i]]); k <- length(cn)
      if (lay$kind[j] == 3) { st <- fit0$structs[[i]]; g0 <- lay$gstart[j]; pa <- bayes_psi_abs(fit0)[fit0$map$poff[i] + seq_len(lay$gnp[j])]
        lab <- r$group
        for (a in seq_len(lay$gnp[j])) if (lay$xpos[g0 + a] >= 0) { code <- lay$tcode[g0 + a]
          nmx <- if (code == 4) sprintf("sd(%s: penalty %d)", lab, a) else sprintf("%s(%s)", st$names[a], lab)
          pa[a] <- mean(allm[, nmx]); if (code == 4) pa[a] <- log(pa[a]) }
        S <- st$cov(pa); dimnames(S) <- list(cn, cn); vc[[r$group]] <- S; next }
      sdn <- if (lay$kind[j] == 2) rep(sprintf("sd(%s)", r$group), k) else sprintf("sd(%s: %s)", r$group, cn)
      sd <- colMeans(allm[, sdn, drop = FALSE]); R <- diag(k)
      if (lay$kind[j] == 0 && k > 1) { pr <- which(lower.tri(R), arr.ind = TRUE)
        for (a in seq_len(nrow(pr))) R[pr[a, 1], pr[a, 2]] <- R[pr[a, 2], pr[a, 1]] <- mean(allm[, sprintf("cor(%s: %s,%s)", r$group, cn[pr[a, 2]], cn[pr[a, 1]])]) }
      S <- outer(sd, sd) * R; dimnames(S) <- list(cn, cn); vc[[r$group]] <- S }
    fit$varcor <- vc
  }
  # fitted values at the posterior mean of beta (population part) plus posterior-mean random effects
  eta_fix <- drop(fit0$X %*% fit$beta) + fit0$offset
  Zb <- if (length(rf)) Reduce(`+`, lapply(seq_along(fit0$re), function(i) { r <- fit0$re[[i]]; if (r$kind != "term" || is.null(rf[[r$group]])) return(0)
    rowSums(fit0$re_Xt[[i]] * rf[[r$group]][fit0$re_codes[[i]] + 1L, colnames(fit0$re_Xt[[i]]), drop = FALSE]) })) else 0
  fit$eta_fixed <- eta_fix; fit$eta <- eta_fix + Zb
  fit$fitted <- if (lay$gauss || fit0$family$ordinal) fit$eta else fit0$family$linkinv(fit$eta) * (if (!is.null(fit0$trials)) fit0$trials else 1)
  fit$bayes <- list(draws = arr, lp = lp, diagnostics = diag_tab, prior = prior, chains = chains, iter = iter, warmup = warmup,
                    adapt_delta = adapt_delta, max_treedepth = max_treedepth, divergences = ndiv, treedepth_hits = ntd, ebfmi = ebfmi,
                    stepsize = sapply(res, `[[`, "stepsize_final"), ranef_sd = rfsd, layout = lay, mle = fit0[c("beta", "sigma", "varcor")],
                    time = t1 - t0, collapsed = lay$gauss, base_type = base_type,
                    b_draws = if (save_b) do.call(rbind, lapply(res, `[[`, "b_draws")) else NULL)
  fit$deviance <- NA_real_; fit$logLik <- NA_real_
  fit$cache <- new.env(parent = emptyenv())
  fit$call <- cl
  ext <- grep("^(zi_|disp_)", pn, value = TRUE)
  runaway <- ext[vapply(ext, function(nm) abs(stats::median(allm[, nm])) > 15, NA)]
  dn <- intersect(pn, c("k", "shape", "phi", "sigma", "df", "psi"))
  runaway <- c(runaway, dn[vapply(dn, function(nm) abs(log(stats::median(allm[, nm]))) > 15, NA)])
  if (length(runaway)) warning(sprintf("the posterior of %s drifts without bound: under a flat prior it is not proper here (the likelihood flattens as that part of the model switches off); give it a proper prior, e.g. reg_prior(extra = \"normal(0, 2.5)\")",
                                      paste(runaway, collapse = ", ")))
  if (ndiv > 0) warning(sprintf("%d divergent transitions after warmup; raise adapt_delta (now %.2f) or reparameterize", ndiv, adapt_delta))
  bad <- which(diag_tab[, "rhat"] > 1.01)
  if (length(bad)) warning(sprintf("R-hat above 1.01 for %s; run longer chains", paste(rownames(diag_tab)[bad], collapse = ", ")))
  lowess <- which(diag_tab[, "ess_bulk"] < 100 * chains / 4 | diag_tab[, "ess_tail"] < 100 * chains / 4)
  if (length(lowess)) warning(sprintf("low effective sample size (bulk or tail ESS under %d) for %s", 100 * chains / 4, paste(rownames(diag_tab)[lowess], collapse = ", ")))
  fit
}

# coefficient draws in the order eff_setup() uses (beta, smooth coefficients at their posterior means, thresholds)
bayes_coef_draws <- function(fit) {
  arr <- fit$bayes$draws; S <- dim(arr)[1] * dim(arr)[2]
  allm <- matrix(arr, S, dim(arr)[3], dimnames = list(NULL, dimnames(arr)[[3]]))
  B <- allm[, names(fit$beta), drop = FALSE]
  bsc <- beta_smooth_cov(fit)
  if (length(bsc$est) > length(fit$beta)) B <- cbind(B, matrix(rep(bsc$est[-seq_along(fit$beta)], each = S), S))
  if (!is.null(fit$thresholds)) B <- cbind(B, allm[, names(fit$thresholds), drop = FALSE])
  B
}

# posterior summaries of linear functions L %*% coef (+ off), optionally transformed per draw
bayes_lin <- function(fit, L, off = 0, level = 0.95, transform = NULL) {
  Dr <- bayes_coef_draws(fit)
  lin <- Dr %*% t(L)
  lin <- sweep(lin, 2, rep_len(off, ncol(lin)), "+")
  pd <- pmax(colMeans(lin > 0), colMeans(lin < 0))
  if (!is.null(transform)) lin <- transform(lin)
  a <- (1 - level) / 2
  data.frame(estimate = colMeans(lin), std.error = apply(lin, 2, stats::sd),
             conf.low = apply(lin, 2, stats::quantile, a, names = FALSE), conf.high = apply(lin, 2, stats::quantile, 1 - a, names = FALSE),
             pd = pd)
}

#' Posterior draws
#'
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a Bayesian fit from reg(..., method = "bayes")
#' @param pars optional parameter names (default all)
#' @param format "matrix" (draws by parameters, chains stacked) or "array" (iterations x chains x parameters)
#' @export
reg_draws <- function(fit, pars = NULL, format = c("matrix", "array")) {
  if (!identical(fit$type, "bayes")) stop("reg_draws() is for Bayesian fits")
  format <- match.arg(format); arr <- fit$bayes$draws
  if (!is.null(pars)) arr <- arr[, , pars, drop = FALSE]
  if (format == "array") return(arr)
  matrix(arr, dim(arr)[1] * dim(arr)[2], dim(arr)[3], dimnames = list(NULL, dimnames(arr)[[3]]))
}

bayes_table <- function(fit, level = 0.95) {
  arr <- fit$bayes$draws; a <- (1 - level) / 2
  allm <- matrix(arr, dim(arr)[1] * dim(arr)[2], dim(arr)[3], dimnames = list(NULL, dimnames(arr)[[3]]))
  dg <- fit$bayes$diagnostics
  data.frame(term = colnames(allm), estimate = colMeans(allm), std.error = apply(allm, 2, stats::sd),
             median = apply(allm, 2, stats::median), conf.low = apply(allm, 2, stats::quantile, a, names = FALSE),
             conf.high = apply(allm, 2, stats::quantile, 1 - a, names = FALSE),
             pd = apply(allm, 2, function(v) max(mean(v > 0), mean(v < 0))),
             rhat = dg[colnames(allm), "rhat"], ess_bulk = dg[colnames(allm), "ess_bulk"], ess_tail = dg[colnames(allm), "ess_tail"],
             row.names = NULL, check.names = FALSE)
}

print_bayes <- function(x, summary = FALSE, level = 0.95, digits = 4) {
  b <- x$bayes
  if (isTRUE(b$generic)) return(print_bayes_generic(x, summary, level, digits))
  cat(sprintf("%s [omnireg]\n", model_title(x)))
  cat("Formula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  cat(sprintf("NUTS: %d chains x %d iterations (%d warmup), %d draws | %.1f s | %s\n", b$chains, b$iter, b$warmup, b$chains * (b$iter - b$warmup), b$time,
              if (b$collapsed && b$layout$collapsed) "fixed and random effects integrated out analytically, then drawn exactly"
              else if (b$collapsed) "random effects integrated out analytically" else "random effects sampled"))
  pr <- b$prior; bdesc <- if (is.list(pr$b)) "per coefficient" else pr$b
  cat(sprintf("Priors: b %s%s | SDs %s%s | cor %s%s\n", bdesc, if (!is.null(pr$intercept)) paste0(" (intercept ", pr$intercept, ")") else "",
              pr$sd, if (x$family$code == 0) paste0(" | sigma ", pr$sigma) else "", pr$cor,
              if (b$layout$nx) paste0(" | extra ", pr$extra) else ""))
  tab <- bayes_table(x, level)
  out <- data.frame(Mean = signif(tab$estimate, digits), SD = signif(tab$std.error, digits), Median = signif(tab$median, digits),
                    Lower = signif(tab$conf.low, digits), Upper = signif(tab$conf.high, digits), Rhat = sprintf("%.3f", tab$rhat),
                    ESS_bulk = round(tab$ess_bulk), ESS_tail = round(tab$ess_tail), row.names = tab$term, check.names = FALSE)
  if (summary) out$pd <- sprintf("%.3f", tab$pd)
  cat(sprintf("\nPosterior summary (%g%% equal-tailed intervals)\n", 100 * level)); print(out)
  cat(sprintf("\nDivergences %d | max treedepth hits %d | E-BFMI %s\n", b$divergences, b$treedepth_hits, paste(sprintf("%.2f", b$ebfmi), collapse = ", ")))
  if (summary) cat("pd = posterior probability of the sign of the mean (probability of direction)\n")
  invisible(x)
}

#' Sampler plots for Bayesian fits
#'
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a Bayesian fit
#' @param type "trace", "rank" (rank histograms by chain) or "density"
#' @param pars parameter names (default: all fixed effects and variance parameters, up to 12)
#' @export
reg_mcmc_plot <- function(fit, type = c("trace", "rank", "density"), pars = NULL) {
  type <- match.arg(type)
  arr <- fit$bayes$draws; pn <- dimnames(arr)[[3]]
  if (is.null(pars)) pars <- utils::head(pn, 12)
  n <- dim(arr)[1]; ch <- dim(arr)[2]
  d <- do.call(rbind, lapply(pars, function(p) data.frame(par = p, iter = rep(seq_len(n), ch), chain = factor(rep(seq_len(ch), each = n)),
                                                          value = as.vector(arr[, , p]))))
  d$par <- factor(d$par, levels = pars)
  g <- switch(type,
    trace = ggplot2::ggplot(d, ggplot2::aes(x = .data$iter, y = .data$value, colour = .data$chain)) + ggplot2::geom_line(linewidth = 0.3, alpha = 0.8) +
      ggplot2::facet_wrap(~ par, scales = "free_y") + ggplot2::labs(x = "Iteration (after warmup)", y = NULL, colour = "Chain", title = "Trace plots"),
    rank = { d$rank <- stats::ave(d$value, d$par, FUN = function(v) rank(v));
      ggplot2::ggplot(d, ggplot2::aes(x = .data$rank, fill = .data$chain)) + ggplot2::geom_histogram(bins = 20, position = "identity", alpha = 0.45) +
        ggplot2::facet_wrap(~ par, scales = "free_y") + ggplot2::labs(x = "Rank of draw (all chains)", y = "Count", fill = "Chain", title = "Rank histograms (uniform when chains agree)") },
    density = ggplot2::ggplot(d, ggplot2::aes(x = .data$value, colour = .data$chain)) + ggplot2::geom_density() +
      ggplot2::facet_wrap(~ par, scales = "free") + ggplot2::labs(x = NULL, y = "Posterior density", colour = "Chain", title = "Posterior densities by chain"))
  g + reg_theme()
}

print_bayes_generic <- function(x, summary = FALSE, level = 0.95, digits = 4) {
  b <- x$bayes; y <- x; y$type <- b$base_type
  base <- sub(" fit by (REML|ML)$", "", tryCatch(model_title(y), error = function(e) b$base_type))
  if (b$base_type %in% c("rq", "lqmm")) base <- sprintf("%s, tau = %g (asymmetric Laplace working likelihood)", if (b$base_type == "rq") "Quantile regression" else "Linear quantile mixed model",
                                                      if (b$base_type == "rq") x$rq$tau else x$lqmm$tau)
  cat(sprintf("%s: Bayesian fit by NUTS [omnireg]\n", base))
  cat("Formula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  cat(sprintf("NUTS: %d chains x %d iterations (%d warmup), %d draws | %.1f s | random effects sampled (non-centred)\n", b$chains, b$iter, b$warmup,
              b$chains * (b$iter - b$warmup), b$time))
  pr <- b$prior; bdesc <- if (is.list(pr$b)) "per coefficient" else pr$b
  cat(sprintf("Priors: b %s%s | SDs %s | cor %s%s\n", bdesc, if (!is.null(pr$intercept)) paste0(" (intercept ", pr$intercept, ")") else "", pr$sd, pr$cor,
              if (b$layout$nx) paste0(" | sigma ", pr$sigma) else ""))
  tab <- bayes_table(x, level)
  out <- data.frame(Mean = signif(tab$estimate, digits), SD = signif(tab$std.error, digits), Median = signif(tab$median, digits),
                    Lower = signif(tab$conf.low, digits), Upper = signif(tab$conf.high, digits), Rhat = sprintf("%.3f", tab$rhat),
                    ESS_bulk = round(tab$ess_bulk), ESS_tail = round(tab$ess_tail), row.names = tab$term, check.names = FALSE)
  if (summary) out$pd <- sprintf("%.3f", tab$pd)
  cat(sprintf("\nPosterior summary (%g%% equal-tailed intervals)\n", 100 * level)); print(out)
  cat(sprintf("\nDivergences %d | max treedepth hits %d | E-BFMI %s\n", b$divergences, b$treedepth_hits, paste(sprintf("%.2f", b$ebfmi), collapse = ", ")))
  invisible(x)
}

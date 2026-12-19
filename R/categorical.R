# ---------------------------------------------------------------------------------------------
# Nominal and adjacent-category models for categorical responses (softmax probabilities), with random
# effects through the Laplace approximation. C++ core: src/mnl.cpp.
#   multinomial(): baseline-category logits log(p_k / p_1) = x' beta_k, random effects correlated across
#                  categories (as mclogit); acat(): adjacent-category logits log(p_{k+1} / p_k) = theta_k + x' beta
#                  (parallel, as VGAM's acat) or with category-specific slopes.
# ---------------------------------------------------------------------------------------------

#' Multinomial (baseline-category logit) family
#'
#' `reg(y ~ x + (1 | g), data, family = multinomial())` for a factor response with K levels: K - 1 logits
#' against the first level, each with its own coefficients. A random-effects term gets K - 1 effects per
#' level (one per logit) with an unstructured covariance by default, so the category effects of a
#' cluster are correlated. Fits without random effects are multinomial logistic regression (nnet's
#' multinom). A two-column or K-column count matrix (cbind) is accepted as the response.
#' @param ref the reference (baseline) category; default the first level
#' @export
multinomial <- function(ref = NULL) structure(list(family = "multinomial", link = "logit", ref = ref), class = "family")

#' Adjacent-category logit family
#'
#' `reg(y ~ x, data, family = acat())` for an ordered response: log(P(Y = k + 1) / P(Y = k)) = theta_k + x'beta,
#' with one slope per predictor (parallel = TRUE, as VGAM's acat(parallel = TRUE)) or one per logit.
#' Random effects enter every adjacent logit equally (scaled by the category number on the baseline scale).
#' @param parallel one slope per predictor (TRUE) or one per adjacent logit (FALSE)
#' @export
acat <- function(parallel = TRUE) structure(list(family = "acat", link = "logit", parallel = isTRUE(parallel)), class = "family")

cat_response <- function(yr, ref = NULL) {
  if (is.matrix(yr)) { Y <- yr; lev <- colnames(Y); if (is.null(lev)) lev <- paste0("y", seq_len(ncol(Y))) }
  else {
    f <- if (is.factor(yr)) droplevels(yr) else factor(yr)
    lev <- levels(f); Y <- matrix(0, length(f), length(lev)); Y[cbind(seq_along(f), as.integer(f))] <- 1
  }
  if (!is.null(ref)) { j <- if (is.numeric(ref)) ref else match(ref, lev); if (is.na(j)) stop("ref is not a level of the response")
    o <- c(j, setdiff(seq_along(lev), j)); Y <- Y[, o, drop = FALSE]; lev <- lev[o] }
  storage.mode(Y) <- "double"; colnames(Y) <- lev
  if (ncol(Y) < 2) stop("the response needs at least two categories")
  list(Y = Y, levels = lev)
}

fit_categorical <- function(formula, data, family, weights, offset, cov, control, contrasts, cl, env, start = NULL) {
  t0 <- as.numeric(Sys.time())
  ctrl <- utils::modifyList(list(inner_tol = 1e-10, maxit = 60L, rel_tol = 1e-10), control)
  if (!is.null(offset)) stop("offsets are not available for categorical models")
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = NULL, contrasts = contrasts,
                    env = environment(formula))
  if (!all(mf$offset == 0)) stop("offsets are not available for categorical models")
  n <- mf$n
  cr <- cat_response(mf$yr, if (family$family == "multinomial") family$ref else NULL)
  Y <- cr$Y; lev <- cr$levels; K <- ncol(Y); K1 <- K - 1L
  X <- mf$X; p <- ncol(X); xn <- colnames(X)
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights)
  kind <- family$family; parallel <- isTRUE(family$parallel)
  # fixed-effects design per (observation, category) row
  rows_ik <- function(i, k) (i - 1L) * K1 + k
  if (kind == "multinomial") {
    # compressed rows: row (i, k) holds observation i's nonzero predictors in category k's block of columns, so the
    # engine's products cost the nonzeros (a factor's dummy columns are mostly zero)
    P <- p * K1
    tX <- t(X); idx <- which(tX != 0); jj <- (idx - 1L) %% p; ii <- (idx - 1L) %/% p + 1L; vv <- tX[idx]
    cnt <- tabulate(ii, n)
    rr <- rep((ii - 1L) * K1, times = K1) + rep(seq_len(K1), each = length(ii))
    cc <- rep(jj, times = K1) + rep((seq_len(K1) - 1L) * p, each = length(ii))
    o <- order(rr, cc)
    A <- list(p = as.integer(c(0L, cumsum(rep(cnt, each = K1)))), i = as.integer(cc[o]), x = rep(vv, times = K1)[o],
              nrow = as.integer(n * K1), ncol = as.integer(P))
    cnames <- paste0(rep(lev[-1], each = p), ":", rep(xn, K1))
  } else {
    xi <- which(xn == "(Intercept)"); Xs <- if (length(xi)) X[, -xi, drop = FALSE] else X; ps <- ncol(Xs)
    if (parallel) {
      P <- K1 + ps; A <- matrix(0, n * K1, P)
      for (k in seq_len(K1)) { A[rows_ik(seq_len(n), k), seq_len(k)] <- 1; if (ps) A[rows_ik(seq_len(n), k), K1 + seq_len(ps)] <- k * Xs }
      cnames <- c(paste0(lev[-K], "|", lev[-1]), colnames(Xs))
    } else {
      P <- K1 * (1 + ps); A <- matrix(0, n * K1, P); Xi <- cbind(1, Xs)
      for (k in seq_len(K1)) for (j in seq_len(k)) A[rows_ik(seq_len(n), k), (j - 1) * (1 + ps) + seq_len(1 + ps)] <- Xi
      cnames <- paste0(rep(paste0(lev[-K], "|", lev[-1]), each = 1 + ps), ":", rep(c("(Intercept)", colnames(Xs)), K1))
    }
  }
  if (is.matrix(A)) colnames(A) <- cnames
  # random effects: multinomial terms get K - 1 effects per column (category-major), acat terms one (scaled by k)
  re <- mf$re
  if (length(re) && any(vapply(re, function(r) !identical(r$kind, "term"), NA))) stop("smooth terms are not available for categorical models")
  nore <- !length(re)
  dims <- vapply(re, function(r) if (kind == "multinomial") K1 * ncol(r$Xt) else ncol(r$Xt), 0L)
  structs <- lapply(seq_along(re), function(t) { r <- re[[t]]; cn <- colnames(r$Xt)
    cn2 <- if (kind == "multinomial") paste0(rep(lev[-1], each = length(cn)), ":", rep(cn, K1)) else cn
    cu <- if (!is.null(cov) && !is.null(cov[[r$group]])) cov[[r$group]] else NULL
    cov_struct(r$structure, dims[t], cn2, r$args, custom = cu, env = mf$env, lhs_info = r$lhs_info) })
  map <- if (nore) NULL else make_map(structs)
  nlev <- vapply(re, function(r) length(r$levels), 0L); offs <- c(0L, cumsum(nlev * dims)); q <- if (nore) 0L else as.integer(sum(nlev * dims))
  # Z in CSR over the n (K-1) rows
  zi <- vector("list", n * K1); zx <- vector("list", n * K1)
  if (!nore) {
    ii <- integer(0); jj <- integer(0); xx <- numeric(0)
    for (t in seq_along(re)) { r <- re[[t]]; Xt <- as.matrix(r$Xt); kt <- ncol(Xt); cd <- r$codes
      for (k in seq_len(K1)) for (c in seq_len(kt)) {
        col <- if (kind == "multinomial") offs[t] + cd * dims[t] + (k - 1) * kt + c - 1 else offs[t] + cd * dims[t] + c - 1
        val <- if (kind == "multinomial") Xt[, c] else k * Xt[, c]
        ii <- c(ii, rows_ik(seq_len(n), k)); jj <- c(jj, col); xx <- c(xx, val) } }
    keep <- xx != 0; ii <- ii[keep]; jj <- jj[keep]; xx <- xx[keep]
    o <- order(ii, jj); ii <- ii[o]; jj <- jj[o]; xx <- xx[o]
    zp <- c(0L, cumsum(tabulate(ii, n * K1)))
    zrows <- list(p = as.integer(zp), i = as.integer(jj), x = xx)
  } else zrows <- list(p = integer(n * K1 + 1), i = integer(0), x = numeric(0))
  ptr <- mnl_new(A, zrows, q, Y, rep(0, n * K1), w)
  t1 <- as.numeric(Sys.time())
  # start: category log-odds of the marginal frequencies for the intercepts
  c0 <- rep(0, P)
  st <- new.env(parent = emptyenv()); st$coef <- if (!is.null(start$beta)) rep_len(start$beta, P) else c0; st$u <- rep(0, q)
  Ts_of <- function(psi) lapply(seq_along(structs), function(t) structs[[t]]$Tfun(psi[map$poff[t] + seq_len(structs[[t]]$npar)]))
  empty <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(0L, 0L))
  mode_at <- function(psi) {
    L <- if (nore) empty else lambda_sparse(Ts_of(psi), nlev, offs)
    m <- mnl_mode(ptr, st$coef, st$u, L, ctrl$maxit, ctrl$inner_tol)
    if (all(is.finite(m$coef)) && all(is.finite(m$u))) { st$coef <- m$coef; st$u <- m$u }
    m$L <- L; m
  }
  objective <- function(psi) { m <- mode_at(psi); v <- -2 * (m$ppl - 0.5 * m$logdet); if (!is.finite(v)) 1e100 else v }
  psi <- numeric(0); Hpsi <- matrix(0, 0, 0); conv <- 0L; msg <- "converged"
  m <- mode_at(psi)
  if (!nore) {
    # the Laplace approximation over (coefficients, covariance parameters) (glmer's nAGQ = 1) with its exact gradient
    # (mnl_lap_grad): the mode in u is re-found for each point, warm-started
    lo <- map$lower; up <- pmin(map$upper, ifelse(map$sdpar, 20, map$upper)); p0 <- pmin(pmax(map$start, lo), up)
    m0 <- mode_at(p0)
    dLam <- function(ps) lapply(seq_along(ps), function(j) { h <- 1e-6 * max(1, abs(ps[j])); a <- b <- ps; a[j] <- a[j] + h; b[j] <- b[j] - h
      (lambda_sparse(Ts_of(a), nlev, offs) - lambda_sparse(Ts_of(b), nlev, offs)) / (2 * h) })
    # one grouping factor for every term: H is block-diagonal by group
    blk <- NULL
    if (length(unique(vapply(re, `[[`, "", "group"))) == 1 && all(vapply(re, function(r) identical(r$codes, re[[1]]$codes), NA)))
      blk <- list(cols = lapply(seq_len(nlev[1]) - 1L, function(l) as.integer(unlist(lapply(seq_along(re), function(t) offs[t] + l * dims[t] + seq_len(dims[t]) - 1L)))),
                  obs = as.integer(re[[1]]$codes))
    lgrad <- function(cf, u, L, ps) if (is.null(blk)) mnl_lap_grad(ptr, cf, u, L, dLam(ps)) else mnl_lap_grad_blocks(ptr, cf, u, L, dLam(ps), blk$cols, blk$obs)
    lg <- new.env(parent = emptyenv())
    lapg <- function(par) {
      if (identical(par, lg$par)) return(lg$val)
      cf <- par[seq_len(P)]; ps <- par[P + seq_len(length(p0))]
      L <- lambda_sparse(Ts_of(ps), nlev, offs)
      mm <- mnl_mode(ptr, cf, st$u, L, ctrl$maxit, ctrl$inner_tol, TRUE)
      val <- if (all(is.finite(mm$u))) { st$u <- mm$u; lgrad(cf, mm$u, L, ps) } else list(deviance = Inf)
      lg$par <- par; lg$val <- val; val
    }
    fnl <- function(par) { v <- lapg(par)$deviance; if (is.finite(v)) v else 1e100 }
    grl <- function(par) { v <- lapg(par); if (!is.finite(v$deviance)) return(rep(0, length(par))); g <- c(v$grad_coef, v$grad_psi); g[!is.finite(g)] <- 0; g }
    lo2 <- c(rep(-Inf, P), lo); up2 <- c(rep(Inf, P), up)
    o2 <- stats::nlminb(c(m0$coef, p0), fnl, grl, lower = lo2, upper = up2, control = list(rel.tol = ctrl$rel_tol, eval.max = 2000, iter.max = 1000))
    psi <- o2$par[P + seq_along(p0)]; cf <- o2$par[seq_len(P)]; conv <- o2$convergence; msg <- o2$message
    L <- lambda_sparse(Ts_of(psi), nlev, offs)
    m <- mnl_mode(ptr, cf, st$u, L, ctrl$maxit, ctrl$inner_tol, TRUE); m$L <- L
    # covariance of the coefficients: the joint information at the final mode (conditional on the variance parameters);
    # Hessian of the Laplace deviance over the variance parameters (differences of its exact gradient) for their intervals
    mf_ <- mnl_mode(ptr, m$coef, m$u, m$L, 0L, ctrl$inner_tol, FALSE)
    Vf <- tryCatch(solve(mf_$info), error = function(e) pinv(mf_$info)); V <- Vf[seq_len(P), seq_len(P), drop = FALSE]
    npsi <- length(psi); Hpsi <- matrix(NA_real_, npsi, npsi); hh <- 1e-4 * pmax(abs(psi), 0.05)
    inb <- psi - hh > lo & psi + hh < up
    gp <- function(ps) grl(c(m$coef, ps))[P + seq_len(npsi)]
    for (j in which(inb)) { a <- b <- psi; a[j] <- a[j] + hh[j]; b[j] <- b[j] - hh[j]; Hpsi[, j] <- (gp(a) - gp(b)) / (2 * hh[j]) }
    Hpsi[!inb, ] <- NA; Hpsi <- (Hpsi + t(Hpsi)) / 2
    m$ppl_lap <- TRUE
  } else {
    if (!isTRUE(m$converged)) warning("the Newton iterations for the coefficients did not converge")
    Vfull <- tryCatch(solve(m$info), error = function(e) pinv(m$info))
    V <- Vfull[seq_len(P), seq_len(P), drop = FALSE]
  }
  t2 <- as.numeric(Sys.time())
  coef <- stats::setNames(m$coef, cnames)
  dimnames(V) <- list(cnames, cnames)
  mconst <- sum(w * (lgamma(rowSums(Y) + 1) - rowSums(lgamma(Y + 1))))
  ll <- (if (nore) m$loglik else m$ppl - 0.5 * m$logdet) + mconst
  varcor <- ranef <- psi_list <- list()
  if (!nore) {
    Ts <- Ts_of(psi)
    for (t in seq_along(re)) { S <- tcrossprod(Ts[[t]]); cn2 <- structs[[t]]$names_cols; if (is.null(cn2)) cn2 <- if (kind == "multinomial") paste0(rep(lev[-1], each = ncol(re[[t]]$Xt)), ":", rep(colnames(re[[t]]$Xt), K1)) else colnames(re[[t]]$Xt)
      dimnames(S) <- list(cn2, cn2); varcor[[t]] <- S
      ranef[[t]] <- matrix(m$b[offs[t] + seq_len(dims[t] * nlev[t])], ncol = dims[t], byrow = TRUE, dimnames = list(re[[t]]$levels, cn2))
      psi_list[[t]] <- stats::setNames(psi[map$poff[t] + seq_len(structs[[t]]$npar)], structs[[t]]$names) }
    nm <- vapply(re, `[[`, "", "group"); names(varcor) <- names(ranef) <- names(psi_list) <- nm
  }
  probs <- mnl_probs(ptr, m$coef, m$b); colnames(probs) <- lev
  fam <- list(family = kind, link = "logit", code = -3L, parallel = parallel, linkfun = stats::qlogis, linkinv = stats::plogis, mu.eta = stats::dlogis,
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L, ref = lev[1])
  out <- list(call = cl, formula = formula, family = fam, type = "categorical",
              beta = coef, vcov = V, sigma = 1,
              categorical = list(kind = kind, levels = lev, K = K, A = A, p = p, X_names = xn, Y = Y, ptr = ptr, probs = probs, b = m$b, u = m$u, w = w,
                                 info = m$info, Lambda = if (nore) NULL else m$L, dims = dims, offs = offs, zrows = zrows),
              varcor = varcor, ranef = ranef, psi = psi_list, smooth_coef = list(), smooth_var = list(), thresholds = NULL, extra = numeric(0),
              REML = FALSE, deviance = -2 * ll, logLik = ll, npar = P + length(psi), nobs = n,
              ngrps = if (nore) integer(0) else stats::setNames(nlev, vapply(re, `[[`, "", "group")),
              y = Y, trials = NULL, weights = mf$weights, offset = NULL, X = X, eta = NULL, eta_fixed = NULL, fitted = probs,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = re, re_codes = lapply(re, `[[`, "codes"), re_Xt = lapply(seq_along(re), function(t) matrix(0, 1, dims[t], dimnames = list(NULL, colnames(varcor[[t]])))),
              structs = structs, map = map, opt_par = psi, H = Hpsi,
              free = seq_along(psi), smooths = list(), nore = nore, penalty = "none", nAGQ = 1L, convergence = conv, message = msg,
              time = c(frontend = t1 - t0, setup = 0, optimize = t2 - t1, finish = as.numeric(Sys.time()) - t2, total = as.numeric(Sys.time()) - t0),
              cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

cat_title <- function(x) {
  base <- if (x$family$family == "multinomial") sprintf("Multinomial (baseline-category logit, reference '%s')", x$categorical$levels[1])
          else sprintf("Adjacent-category logit (%s)", if (x$family$parallel) "parallel" else "category-specific slopes")
  paste0(base, if (x$nore) " model" else " mixed model, Laplace approximation")
}

print_categorical <- function(x, summary = NULL, digits = 4, level = 0.95) {
  cat(cat_title(x), " [omnireg]\n", sep = "")
  cat("Formula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  cat(sprintf("n = %d, categories: %s | logLik %.2f | AIC %.2f", x$nobs, paste(x$categorical$levels, collapse = ", "), x$logLik, -2 * x$logLik + 2 * x$npar))
  if (length(x$ngrps)) cat(" | groups: ", paste(sprintf("%s %d", names(x$ngrps), x$ngrps), collapse = ", "), sep = "")
  cat("\n")
  if (length(x$varcor)) {
    if (!is.null(summary$random) && nrow(summary$random)) {
      cat(sprintf("\nRandom effects (Wald %g%% CIs on the log-SD / atanh-correlation scale)\n", 100 * level))
      rt <- summary$random
      print(data.frame(Group = rt$group, Term = rt$term, ` ` = rt$type, Estimate = signif(rt$estimate, digits), Lower = signif(rt$conf.low, digits),
                       Upper = signif(rt$conf.high, digits), check.names = FALSE), row.names = FALSE)
    } else { cat("\nRandom effects (SD on the diagonal, correlations below):\n")
      for (g in names(x$varcor)) { cat(" ", g, "\n"); print(round(sdcor_mat(x$varcor[[g]]), digits), na.print = "") } }
  }
  if (is.null(summary)) { cat("\nCoefficients (log odds ratios):\n"); print(round(x$beta, digits)); return(invisible(x)) }
  fx <- summary$fixed
  cat(sprintf("\nCoefficients (z tests; %g%% CI for the odds ratio)\n", 100 * level))
  print(data.frame(`log OR` = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), OR = signif(exp(fx$estimate), digits),
                   z = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value), Lower = signif(exp(fx$conf.low), digits),
                   Upper = signif(exp(fx$conf.high), digits), row.names = fx$term, check.names = FALSE))
  invisible(x)
}

# category probabilities for new data (fixed effects; random effects of known levels when re.form is NULL)
predict_categorical <- function(fit, newdata = NULL, type = c("prob", "class", "link"), re.form = NULL) {
  type <- match.arg(type)
  ca <- fit$categorical; K1 <- ca$K - 1L
  if (is.null(newdata)) { P <- if (is.null(re.form)) ca$probs else NULL; if (is.null(P)) { b0 <- rep(0, length(ca$b)); P <- mnl_probs(ca$ptr, fit$beta, b0); colnames(P) <- ca$levels } }
  else {
    nd <- as.data.frame(newdata)
    tt <- stats::delete.response(fit$frame$terms)
    mf0 <- stats::model.frame(tt, nd, xlev = fit$frame$xlevels, na.action = stats::na.pass)
    X0 <- stats::model.matrix(tt, mf0, contrasts.arg = fit$frame$contrasts)[, ca$X_names, drop = FALSE]
    n0 <- nrow(X0)
    xn <- ca$X_names; xi <- which(xn == "(Intercept)"); Xs <- if (length(xi)) X0[, -xi, drop = FALSE] else X0
    E <- matrix(0, n0, K1)
    for (k in seq_len(K1)) {
      E[, k] <- if (fit$family$family == "multinomial") drop(X0 %*% fit$beta[(k - 1) * ca$p + seq_len(ca$p)])
                else if (fit$family$parallel) sum(fit$beta[seq_len(k)]) + k * drop(Xs %*% fit$beta[K1 + seq_len(ncol(Xs))])
                else { Xi <- cbind(1, Xs); Reduce(`+`, lapply(seq_len(k), function(j) drop(Xi %*% fit$beta[(j - 1) * (1 + ncol(Xs)) + seq_len(1 + ncol(Xs))]))) }
    }
    if (is.null(re.form) && !fit$nore) {
      rd <- re_design(fit, nd, seq_along(fit$re))
      for (key in names(rd)) { t <- as.integer(key); cd <- rd[[key]]$codes; Xt <- as.matrix(rd[[key]]$Xt); B <- fit$ranef[[t]]; kt <- ncol(Xt)
        ok <- !is.na(cd)
        for (k in seq_len(K1)) for (c in seq_len(kt)) {
          col <- if (fit$family$family == "multinomial") (k - 1) * kt + c else c
          mult <- if (fit$family$family == "multinomial") 1 else k
          E[ok, k] <- E[ok, k] + mult * Xt[ok, c] * B[cd[ok], col] } }
    }
    if (type == "link") { colnames(E) <- ca$levels[-1]; return(E) }
    mx <- pmax(apply(E, 1, max), 0); num <- exp(cbind(0, E) - mx); P <- num / rowSums(num); colnames(P) <- ca$levels
  }
  if (type == "class") return(factor(ca$levels[max.col(P, ties.method = "first")], levels = ca$levels))
  P
}

# ---- cumulative-link models with nominal (threshold) and scale effects, as ordinal::clm -------------------
fit_clm_ext <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  t0 <- as.numeric(Sys.time())
  link <- family$link
  Fl <- switch(link, logit = stats::plogis, probit = stats::pnorm, cloglog = function(x) -expm1(-exp(x)), stop("link: logit, probit or cloglog"))
  fl <- switch(link, logit = stats::dlogis, probit = stats::dnorm, cloglog = function(x) exp(x - exp(x)))
  nomf <- family$nominal; scf <- family$scale
  xv <- c(if (!is.null(nomf)) all.vars(nomf), if (!is.null(scf)) all.vars(scf))
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula), extra_vars = xv)
  if (length(mf$re)) stop("nominal and scale effects are for cumulative-link models without random effects")
  o <- ordinal_response(mf$yr); y <- as.integer(o$y); lev <- o$levels; K <- length(lev); K1 <- K - 1L
  X <- mf$X; xi <- which(colnames(X) == "(Intercept)"); if (length(xi)) X <- X[, -xi, drop = FALSE]
  d <- mf$data
  N <- if (!is.null(nomf)) { tn <- stats::terms(nomf); m <- stats::model.frame(tn, d); M <- stats::model.matrix(tn, m); M[, colnames(M) != "(Intercept)", drop = FALSE] } else matrix(0, mf$n, 0)
  Z <- if (!is.null(scf)) { ts <- stats::terms(scf); m <- stats::model.frame(ts, d); M <- stats::model.matrix(ts, m); M[, colnames(M) != "(Intercept)", drop = FALSE] } else matrix(0, mf$n, 0)
  w <- if (is.null(mf$weights)) rep(1, mf$n) else mf$weights
  off <- mf$offset
  # location columns in the span of the nominal effects are not identified: dropped, as ordinal::clm
  aliased <- character(0)
  if (ncol(N) && ncol(X)) { base <- cbind(1, N); keep <- logical(ncol(X))
    for (j in seq_len(ncol(X))) { cand <- cbind(base, X[, j]); if (qr(cand)$rank > ncol(base)) { keep[j] <- TRUE; base <- cand } }
    aliased <- colnames(X)[!keep]; X <- X[, keep, drop = FALSE]
    if (length(aliased)) message("location coefficients aliased with the nominal effects and dropped (as ordinal::clm): ", paste(aliased, collapse = ", ")) }
  p <- ncol(X); pn <- ncol(N); pz <- ncol(Z)
  # parameters: thresholds alpha (K-1), nominal gamma (pn x (K-1), threshold-major), beta (p), zeta (pz)
  nth <- K1 * (1 + pn)
  unpack <- function(par) {
    Th <- matrix(par[seq_len(nth)], nrow = 1 + pn)            # column j: (alpha_j, gamma_j)
    list(Th = Th, beta = par[nth + seq_len(p)], zeta = par[nth + p + seq_len(pz)])
  }
  nll <- function(par) {
    u <- unpack(par)
    A <- cbind(1, N) %*% u$Th                                  # n x (K-1) thresholds
    eta <- drop(X %*% u$beta) + off
    s <- if (pz) exp(drop(Z %*% u$zeta)) else 1
    up <- ifelse(y == K, Inf, A[cbind(seq_along(y), pmin(y, K1))])
    lo <- ifelse(y == 1, -Inf, A[cbind(seq_along(y), pmax(y - 1L, 1L))])
    pr <- Fl((up - eta) / s) - Fl((lo - eta) / s)
    if (any(!is.finite(pr)) || any(pr <= 0)) return(1e100)
    -sum(w * log(pr))
  }
  # start: marginal thresholds
  cp <- cumsum(tabulate(y, K)) / length(y); cp <- pmin(pmax(cp[-K], 1e-4), 1 - 1e-4)
  qf <- switch(link, logit = stats::qlogis, probit = stats::qnorm, cloglog = function(p) log(-log1p(-p)))
  Th0 <- matrix(0, 1 + pn, K1); Th0[1, ] <- qf(cp)
  par0 <- c(as.vector(Th0), rep(0, p), rep(0, pz))
  op <- stats::optim(par0, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
  par <- op$par
  hess <- function(par) { k <- length(par); H <- matrix(0, k, k); h <- 1e-4 * pmax(abs(par), 0.1)
    for (j in seq_len(k)) for (l in seq_len(j)) { sh <- function(v, a, b) { v[j] <- v[j] + a * h[j]; v[l] <- v[l] + b * h[l]; v }
      H[j, l] <- H[l, j] <- (nll(sh(par, 1, 1)) - nll(sh(par, 1, -1)) - nll(sh(par, -1, 1)) + nll(sh(par, -1, -1))) / (4 * h[j] * h[l]) }
    H }
  grad <- function(par) vapply(seq_along(par), function(j) { h <- 1e-6 * max(1, abs(par[j])); a <- b <- par; a[j] <- a[j] + h; b[j] <- b[j] - h
    (nll(a) - nll(b)) / (2 * h) }, 0)
  for (it in 1:6) {                                   # Newton polish
    H <- hess(par); g <- grad(par); st <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(st) || sum(g * st) < 1e-11) break
    pn_ <- par - st; if (nll(pn_) < nll(par)) par <- pn_ else break
  }
  H <- hess(par); V <- tryCatch(solve(H), error = function(e) pinv(H))
  thn <- outer(c("", if (pn) paste0(".", colnames(N))), paste0(lev[-K], "|", lev[-1]), function(a, b) paste0(b, a))
  nm <- c(as.vector(thn), colnames(X), if (pz) paste0("scale:", colnames(Z)))
  dimnames(V) <- list(nm, nm)
  ib <- nth + seq_len(p)
  out <- list(call = cl, formula = formula, family = list(family = "cumulative", link = link, code = -4L, ordinal = TRUE, jet = FALSE, truncated = FALSE,
                                                          count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L),
              type = "clm", aliased = aliased, beta = stats::setNames(par[ib], colnames(X)), vcov = V[ib, ib, drop = FALSE], sigma = 1,
              clm = list(par = stats::setNames(par, nm), V = V, nominal = nomf, scale = scf, levels = lev, nth = nth, pn = pn, pz = pz,
                         N_names = colnames(N), Z_names = colnames(Z), link = link),
              thresholds = stats::setNames(par[seq_len(nth)], nm[seq_len(nth)]), vcov_thresholds = V[seq_len(nth), seq_len(nth), drop = FALSE],
              varcor = list(), ranef = list(), smooth_coef = list(), smooth_var = list(), extra = numeric(0),
              REML = FALSE, deviance = 2 * nll(par), logLik = -nll(par), npar = length(par), nobs = mf$n, ngrps = integer(0),
              y = y, X = X, frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig,
                                         rows = mf$rows, assign = mf$assign[colnames(mf$X) != "(Intercept)"], fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), nore = TRUE, penalty = "none", nAGQ = 1L, convergence = op$convergence, message = "BFGS + Newton",
              time = c(total = as.numeric(Sys.time()) - t0), cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

print_clm <- function(x, summary = FALSE, digits = 4, level = 0.95) {
  cat(sprintf("Ordinal cumulative-link model (%s link)%s%s [omnireg]\n", x$clm$link, if (!is.null(x$clm$nominal)) ", nominal effects" else "",
              if (!is.null(x$clm$scale)) ", scale effects" else ""))
  cat("Formula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  cat(sprintf("n = %d | logLik %.2f | AIC %.2f\n", x$nobs, x$logLik, -2 * x$logLik + 2 * x$npar))
  par <- x$clm$par; se <- sqrt(pmax(diag(x$clm$V), 0)); z <- par / se; zc <- stats::qnorm(1 - (1 - level) / 2)
  tab <- data.frame(Estimate = signif(par, digits), SE = signif(se, digits), z = sprintf("%.3f", z), p = fmt_p(2 * stats::pnorm(-abs(z))),
                    Lower = signif(par - zc * se, digits), Upper = signif(par + zc * se, digits), row.names = names(par), check.names = FALSE)
  nth <- x$clm$nth; ib <- nth + seq_along(x$beta)
  if (length(ib)) { cat("\nLocation coefficients:\n"); print(tab[ib, , drop = FALSE]) }
  if (x$clm$pz) { cat("\nScale coefficients (log scale):\n"); print(tab[nth + length(ib) + seq_len(x$clm$pz), , drop = FALSE]) }
  cat("\nThreshold coefficients", if (x$clm$pn) " (with nominal effects)", ":\n", sep = ""); print(tab[seq_len(nth), , drop = FALSE])
  invisible(x)
}

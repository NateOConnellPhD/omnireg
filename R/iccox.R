# ---------------------------------------------------------------------------------------------
# Semiparametric proportional hazards model for interval-censored data (as icenReg's ic_sp): the
# baseline is the nonparametric MLE on the Turnbull intervals, estimated jointly with the coefficients.
# ---------------------------------------------------------------------------------------------

#' Proportional hazards model for interval-censored data
#'
#' `reg(Surv(left, right, type = "interval2") ~ x, data, family = ic_cox())` fits the semiparametric
#' proportional hazards model for any mix of exact, left-, right- and interval-censored times. The baseline is
#' the nonparametric maximum likelihood estimate: a step cumulative hazard with jumps on the Turnbull intervals of
#' each stratum, estimated jointly with the coefficients. `cox()` dispatches here for
#' `Surv(..., type = "interval" / "interval2" / "left")` responses.
#'
#' - Observation intervals are (left, right]; left = 0, -Inf or NA means left-censored, right = Inf or NA
#'   right-censored, left = right an exact time. `Surv(time, status)` and `Surv(start, stop, status)` data are
#'   accepted too (the start time is the entry time).
#' - Likelihood: an interval-censored time contributes S(left) - S(right), a right-censored time S(left), an
#'   exact time the hazard jump at the time times S(time) (the Breslow form, so with exact and right-censored data
#'   only the estimate is the Cox partial-likelihood estimate with Breslow ties), each conditional on survival to
#'   the entry time under left truncation (`entry = ~ e`, or counting-process data).
#' - `strata()` terms give each stratum its own baseline; case weights and offsets; a random intercept `(1 | g)`
#'   (normal on the log-hazard scale: log-normal frailty), integrated by adaptive Gauss-Hermite quadrature with
#'   `nAGQ` nodes at each cluster's posterior mode.
#' - Computation: a constrained Newton method on the masses and the coefficients (and log frailty SD) jointly;
#'   each step solves the Newton subproblem under the constraint that masses are nonnegative exactly, by an
#'   active-set method on sparse (graph-Laplacian) systems, starting from the smallest set of masses that meets
#'   every observation interval. Masses whose likelihood only rises are infinite (the survival function drops to
#'   zero there) and are handled in closed form.
#' - Standard errors from the profile likelihood (Zeng, Mao and Lin 2016): its second differences at the
#'   estimate, each profile maximized over the baseline (and the frailty SD); or `vcov = "boot"` (bootstrap over
#'   subjects, or over clusters with random effects; in parallel under future.apply).
#' @param vcov "profile" (default) or "boot"
#' @param B bootstrap samples
#' @param entry one-sided formula giving each subject's entry (left truncation) time
#' @param nAGQ quadrature nodes for the random intercept
#' @export
ic_cox <- function(vcov = c("profile", "boot"), B = 200, entry = NULL, nAGQ = 9L) {
  vcov <- match.arg(vcov)
  structure(list(family = "ic_cox", link = "log", vcov = vcov, B = B, entry = entry, nAGQ = as.integer(nAGQ)), class = "family")
}

# observation intervals (L, R] and entry times from a Surv response
iccox_intervals <- function(sv) {
  ty <- attr(sv, "type"); n <- nrow(sv); E <- rep(-Inf, n)
  if (ty == "right") { t <- sv[, "time"]; st <- sv[, "status"]; L <- t; R <- ifelse(st == 1, t, Inf) }
  else if (ty == "counting") { E <- sv[, "start"]; t <- sv[, "stop"]; st <- sv[, "status"]; L <- t; R <- ifelse(st == 1, t, Inf) }
  else if (ty == "left") { t <- sv[, "time"]; st <- sv[, "status"]; L <- ifelse(st == 1, t, -Inf); R <- t }
  else if (ty == "interval") {
    t1 <- sv[, 1]; t2 <- sv[, 2]; st <- sv[, 3]
    L <- ifelse(st == 2, -Inf, t1); R <- ifelse(st == 0, Inf, ifelse(st == 1 | st == 2, t1, t2))
  } else stop("ic_cox(): unsupported Surv type '", ty, "'")
  L[is.na(L)] <- -Inf; R[is.na(R)] <- Inf
  if (any(R < L)) stop("ic_cox(): an observation interval has right < left")
  list(L = as.numeric(L), R = as.numeric(R), E = as.numeric(E))
}

# Turnbull intervals of one stratum and each subject's index ranges on them (0-based, half-open):
# exposure [xlo, xhi), event [elo, ehi). Open left ends (L < R) and entry times are moved up by a relative
# 1e-10 so every set is closed; entry times are extra left ends so no interval straddles one.
iccox_index <- function(L, R, E) {
  rng <- function(v) { v <- v[is.finite(v)]; if (length(v)) max(abs(range(v))) else 0 }
  eps <- 1e-10 * max(1, rng(L), rng(R), rng(E))
  Ls <- L + eps * (L < R)
  ix <- iccox_index_cpp(as.numeric(Ls), as.numeric(R), as.numeric(E + eps))
  TB <- cbind(lower = ix$lower, upper = ix$upper); K <- nrow(TB)
  elo <- ix$elo; ehi <- ix$ehi; xlo <- ix$xlo
  fin <- is.finite(R)
  if (any(fin & ehi <= elo)) stop("ic_cox(): an observation interval contains no Turnbull interval")
  if (any(xlo > elo)) stop("ic_cox(): an entry time is after the left end of its observation interval")
  xhi <- elo; xhi[fin] <- ehi[fin]
  ty <- integer(length(L)); ty[fin] <- 1L; ty[fin & L == R] <- 2L     # 0 right-censored, 1 interval, 2 exact
  list(TB = TB, K = K, xlo = xlo, xhi = xhi, elo = elo, ehi = ehi, ty = ty)
}

# Solver layout. Masses that only raise the likelihood (on some finite event range, on no survival range) are
# infinite at the maximum: the subjects whose event range holds one are known to have had the event there, so
# their contribution is survival to the left end. The positions of the cumulative hazard are then split into
# blocks at every boundary no subject's range (entry to end of follow-up) crosses, strata included; each block
# keeps its own P starting at 0, so the monotone projection never couples blocks. Interval k of the original
# layout becomes mass imap[k] of the block layout (blocks are separated by one empty slot).
iccox_blocks <- function(xlo, xhi, elo, ehi, ty, K) {
  cover <- function(lo, hi) { ok <- hi > lo; cumsum(tabulate(lo[ok] + 1L, K + 1L) - tabulate(hi[ok] + 1L, K + 1L))[seq_len(K)] }
  fin <- ty > 0L; ex <- ty == 2L
  neg <- cover(c(xlo, elo[ex]), c(elo, ehi[ex])); pos <- cover(elo[fin], ehi[fin])
  free <- pos > 0 & neg == 0; none <- pos == 0 & neg == 0
  cf <- c(0L, cumsum(free))
  conv <- ty == 1L & (cf[ehi + 1L] - cf[elo + 1L]) > 0
  ty[conv] <- 0L; xhi[conv] <- elo[conv]
  ok <- xhi - xlo >= 2L
  cr <- cumsum(tabulate(xlo[ok] + 2L, K + 1L) - tabulate(xhi[ok] + 1L, K + 1L))   # cr[j + 1]: ranges with lo < j < hi
  start <- cr[seq_len(K)] == 0L                                                     # boundary j (0..K-1) starts a block
  blk <- cumsum(start) - 1L; nb <- blk[K] + 1L
  b <- ifelse(xlo < K, blk[pmin(xlo, K - 1L) + 1L], nb - 1L)
  ehi <- ifelse(ty > 0L, ehi, xhi)
  bs <- logical(K + nb); bs[which(start) - 1L + seq_len(nb)] <- TRUE
  list(xlo = as.integer(xlo + b), xhi = as.integer(xhi + b), elo = as.integer(elo + b), ehi = as.integer(ehi + b), ty = as.integer(ty),
       K = K + nb - 1L, bs = bs, imap = seq_len(K) - 1L + blk, free = free, none = none, nb = nb)
}

fit_iccox <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  ctrl <- utils::modifyList(list(maxit = 20000L, tol = 1e-11), if (is.null(control)) list() else control)
  ss <- split_specials(formula, "strata")
  ev <- if (!is.null(family$entry)) all.vars(family$entry) else character(0)
  sp_vars <- unique(c(unlist(lapply(ss$specials$strata, all.vars)), ev))
  mf <- build_frame(ss$formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula), extra_vars = sp_vars)
  sv <- mf$yr
  if (!inherits(sv, "Surv")) stop("ic_cox(): the response must be a Surv() object")
  iv <- iccox_intervals(sv); n <- length(iv$L)
  dsub <- data[mf$rows, , drop = FALSE]
  if (!is.null(family$entry)) {
    e <- eval(family$entry[[length(family$entry)]], dsub, environment(formula))
    if (any(is.finite(iv$E))) stop("ic_cox(): give the entry time either by counting-process data or by entry =, not both")
    iv$E <- ifelse(is.na(e), -Inf, as.numeric(e))
  }
  strata_f <- if (length(ss$specials$strata)) fast_groups(eval_specials(ss$specials$strata, dsub, env)) else structure(rep(1L, n), levels = "1", class = "factor")
  X <- mf$X; asg <- mf$assign; ic <- which(colnames(X) == "(Intercept)")
  if (length(ic)) { X <- X[, -ic, drop = FALSE]; if (!is.null(asg)) asg <- asg[-ic] }
  p <- ncol(X)
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights)
  off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  # random intercept
  re <- mf$re; clv <- rep(-1L, n); nc <- 0L; clev <- character(0)
  if (length(re)) {
    if (length(re) > 1 || ncol(re[[1]]$Xt) != 1 || colnames(re[[1]]$Xt)[1] != "(Intercept)" || !identical(re[[1]]$kind, "term"))
      stop("ic_cox(): one random intercept (1 | g) is available")
    clv <- as.integer(re[[1]]$codes); nc <- length(re[[1]]$levels); clev <- re[[1]]$levels      # codes are 0-based
  }
  # Turnbull intervals per stratum, indices onto the concatenated masses
  levs <- levels(strata_f); xlo <- xhi <- elo <- ehi <- ty <- integer(n); base <- list(); Koff <- 0L
  for (s in seq_along(levs)) {
    ii <- which(as.integer(strata_f) == s)
    ix <- iccox_index(iv$L[ii], iv$R[ii], iv$E[ii])
    xlo[ii] <- ix$xlo + Koff; xhi[ii] <- ix$xhi + Koff; elo[ii] <- ix$elo + Koff; ehi[ii] <- ix$ehi + Koff; ty[ii] <- ix$ty
    base[[s]] <- list(TB = ix$TB, off = Koff, K = ix$K); Koff <- Koff + ix$K
  }
  bl0 <- iccox_blocks(xlo, xhi, elo, ehi, ty, Koff)
  xlo <- bl0$xlo; xhi <- bl0$xhi; elo <- bl0$elo; ehi <- bl0$ehi; ty <- bl0$ty; K <- bl0$K; bsv <- bl0$bs
  gh <- gh_normal(max(1L, family$nAGQ)); gx <- gh$z / sqrt(2); gw <- gh$w * sqrt(pi)
  # projected Newton on the masses and (beta, log sigma) jointly, with convex-minorant steps to bring masses
  # into the support (src/iccox.cpp)
  run <- function(beta, lam, sigma, fix = FALSE, cold = FALSE)
    ic_fit_cpp(X, off, w, xlo, xhi, elo, ehi, ty, K, bsv, beta, lam, clv, nc, sigma, gx, gw, fix_beta = fix, cold = cold)
  lam0 <- numeric(K)                                             # the cold start builds its own baseline
  st0 <- run(rep(0, p), lam0, 0.5, fix = TRUE, cold = TRUE)      # baseline (and frailty SD) at beta = 0
  ll0 <- st0$loglik
  fit <- if (p) run(rep(0, p), st0$lam, st0$sigma) else st0
  beta <- stats::setNames(as.numeric(fit$beta), colnames(X))
  # profile-likelihood information (Zeng, Mao and Lin 2016): second differences of pl(beta)
  V <- matrix(numeric(0), p, p)
  if (p && identical(family$vcov, "profile")) {
    pl <- function(b) run(b, fit$lam, fit$sigma, fix = TRUE)$loglik
    sdx <- apply(X, 2, stats::sd); sdx[!(sdx > 0)] <- 1
    h <- 5 / sqrt(sum(w)) / sdx
    f0 <- fit$loglik; H <- matrix(0, p, p)
    fp <- fm <- numeric(p)
    for (j in seq_len(p)) { e <- replace(numeric(p), j, h[j]); fp[j] <- pl(beta + e); fm[j] <- pl(beta - e); H[j, j] <- (fp[j] - 2 * f0 + fm[j]) / h[j]^2 }
    if (p > 1) for (j in 1:(p - 1)) for (k in (j + 1):p) {
      ej <- replace(numeric(p), j, h[j]); ek <- replace(numeric(p), k, h[k])
      H[j, k] <- H[k, j] <- (pl(beta + ej + ek) - pl(beta + ej - ek) - pl(beta - ej + ek) + pl(beta - ej - ek)) / (4 * h[j] * h[k])
    }
    V <- tryCatch(solve(-H), error = function(e) pinv(-H))
  }
  if (identical(family$vcov, "boot")) {
    units <- if (nc) seq_len(nc) else seq_len(n)
    one <- function(i) {
      pick <- sample(units, length(units), replace = TRUE)
      rows <- if (nc) unlist(lapply(pick, function(c) which(clv == c - 1L))) else pick
      dd <- data[mf$rows[rows], , drop = FALSE]
      if (nc) dd[[gname]] <- factor(rep(seq_along(pick), vapply(pick, function(c) sum(clv == c - 1L), 0L)))   # resampled clusters are distinct
      tryCatch(fit_iccox(formula, dd, utils::modifyList(family, list(vcov = "none")), if (is.null(weights)) NULL else weights[mf$rows[rows]],
                         if (is.null(offset)) NULL else offset[mf$rows[rows]], contrasts, control, cl, env)$beta,
               error = function(e) rep(NA, p)) }
    if (nc) { ge <- re[[1]]$group_expr; if (!is.name(ge)) stop("ic_cox(vcov = 'boot'): the grouping factor must be a variable name"); gname <- as.character(ge) }
    bs <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(family$B), one, future.seed = TRUE) else lapply(seq_len(family$B), one)
    Bm <- do.call(rbind, bs); V <- stats::cov(Bm, use = "complete.obs")
  }
  if (p) dimnames(V) <- list(colnames(X), colnames(X))
  # baseline survival per stratum on its Turnbull intervals
  mass <- fit$lam[bl0$imap + 1L]; mass[bl0$free] <- Inf; mass[bl0$none] <- 0
  bl <- do.call(rbind, lapply(seq_along(levs), function(s) { b <- base[[s]]; lam <- mass[b$off + seq_len(b$K)]
    data.frame(strata = levs[s], lower = b$TB[, "lower"], upper = b$TB[, "upper"], mass = lam, surv = exp(-cumsum(lam))) }))
  eta <- if (p) drop(X %*% beta) + off else off
  fam <- list(family = "ic_cox", link = "log", code = -6L, linkfun = log, linkinv = exp, mu.eta = exp, ordinal = FALSE, jet = FALSE,
              truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  varcor <- list(); ranef <- list(); psi <- list()
  if (nc) {
    varcor[[re[[1]]$group]] <- matrix(fit$sigma^2, 1, 1, dimnames = list("(Intercept)", "(Intercept)"))
    ranef[[re[[1]]$group]] <- data.frame(`(Intercept)` = fit$modes, row.names = clev, check.names = FALSE)
    psi[[re[[1]]$group]] <- c(sd = fit$sigma)
  }
  out <- list(call = cl, formula = formula, family = fam, type = "ic_cox", beta = beta, vcov = V, sigma = 1,
              iccox = list(baseline = bl, nint = K, vcov_type = family$vcov, B = if (identical(family$vcov, "boot")) family$B else NULL,
                           convergence = if (isTRUE(fit$converged)) 0L else 1L, iterations = fit$iterations, loglik0 = ll0,
                           strata = if (length(levs) > 1) levs else NULL, strata_formula = ss$specials$strata, entry = family$entry,
                           frailty_sd = if (nc) fit$sigma else NULL, nAGQ = family$nAGQ,
                           index = list(xlo = xlo, xhi = xhi, elo = elo, ehi = ehi, ty = ty, cl = clv, nc = nc, K = K, bs = bsv, mass = fit$lam)),
              varcor = varcor, ranef = ranef, psi = psi, REML = FALSE, logLik = fit$loglik, deviance = -2 * fit$loglik, npar = p + (nc > 0),
              nobs = n, ngrps = if (nc) stats::setNames(nc, re[[1]]$group) else integer(0), y = sv, weights = if (is.null(mf$weights)) NULL else w,
              offset = if (is.null(mf$offset)) NULL else off, X = X, eta = eta, eta_fixed = eta, fitted = exp(eta),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = asg, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = !nc, thresholds = NULL, extra = numeric(0),
              convergence = if (isTRUE(fit$converged)) 0L else 1L, message = if (isTRUE(fit$converged)) "" else "the constrained Newton iteration did not converge",
              cache = new.env(parent = emptyenv()))
  if (!is.null(asg)) attr(out$X, "assign") <- asg
  class(out) <- "regfit"
  out
}

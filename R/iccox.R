# ---------------------------------------------------------------------------------------------
# Semiparametric proportional hazards model for interval-censored data (as icenReg's ic_sp): the
# baseline is the nonparametric MLE on the Turnbull intervals, estimated jointly with the coefficients.
# ---------------------------------------------------------------------------------------------

# Turnbull (innermost) intervals of closed observation intervals [L, R]
turnbull_intervals <- function(L, R) {
  e <- c(L, R); lab <- c(rep(0L, length(L)), rep(1L, length(R)))          # 0 = left end, 1 = right end
  o <- order(e, lab); e <- e[o]; lab <- lab[o]
  k <- which(lab[-length(lab)] == 0L & lab[-1] == 1L)
  cbind(lower = e[k], upper = e[k + 1L])
}

# log-likelihood and gradient in (beta, d): Lambda_k = cumsum(d) (d >= 0, the baseline cumulative-hazard
# jumps) for the first K - 1 intervals, all remaining mass on the last interval (S0 = 0 after it)
iccox_ll <- function(par, X, a, b, K, deriv = TRUE) {
  p <- ncol(X); beta <- par[seq_len(p)]; dj <- par[p + seq_len(K - 1)]
  Lam <- c(0, cumsum(dj))                                     # Lam[k + 1] = Lambda_k, k = 0..K-1
  r <- exp(drop(X %*% beta))
  La <- Lam[a + 1]; fin <- b < K; Lb <- rep(Inf, length(b)); Lb[fin] <- Lam[b[fin] + 1]
  Sa <- exp(-r * La); Sb <- numeric(length(b)); Sb[fin] <- exp(-r[fin] * Lb[fin])
  pr <- Sa - Sb
  ll <- sum(log(pr))
  if (!deriv) return(ll)
  dA <- -r * Sa / pr; dB <- numeric(length(b)); dB[fin] <- r[fin] * Sb[fin] / pr[fin]
  LbS <- numeric(length(b)); LbS[fin] <- Lb[fin] * Sb[fin]
  deta <- r * (LbS - La * Sa) / pr
  gb <- drop(crossprod(X, deta))
  # derivative in Lambda_k (k = 0..K-1), then d_j enters Lambda_k for k >= j: suffix sums
  d_k <- numeric(K) + tabulate(a + 1, K) * 0
  sA <- rowsum(dA, a); d_k[as.integer(rownames(sA)) + 1] <- sA[, 1]
  if (any(fin)) { sB <- rowsum(dB[fin], b[fin]); i <- as.integer(rownames(sB)) + 1; d_k[i] <- d_k[i] + sB[, 1] }
  suf <- rev(cumsum(rev(d_k)))
  structure(ll, gradient = c(gb, suf[2:K]))
}

#' Proportional hazards model for interval-censored data
#'
#' `reg(Surv(left, right, type = "interval2") ~ x, data, family = ic_cox())` fits the semiparametric
#' proportional hazards model for interval-censored times (as icenReg's `ic_sp(model = "ph")`): the baseline
#' survival is the nonparametric maximum likelihood estimate on the Turnbull intervals, estimated jointly with
#' the coefficients. Observation intervals are (left, right]; left = 0 means left-censored, right = Inf
#' right-censored, left = right an exact time. Standard errors from the observed information of the coefficients
#' and the baseline jumps (Zeng, Mao and Lin 2016), or `vcov = "boot"` (bootstrap, in parallel under future.apply).
#' @param vcov "information" or "boot"
#' @param B bootstrap samples
#' @export
ic_cox <- function(vcov = c("information", "boot"), B = 200) structure(list(family = "ic_cox", link = "log", vcov = match.arg(vcov), B = B), class = "family")

iccox_core <- function(L, R, X, ctrl = list()) {
  n <- length(L); p <- ncol(X)
  # observation intervals (L, R] when L < R, the point [t, t] when exact: open left ends move up by 1e-10 (icenReg's
  # convention), then every interval is closed
  L <- ifelse(L < R, L + 1e-10, L)
  TB <- turnbull_intervals(L, R); K <- nrow(TB)
  # intervals contained in [L_i, R_i]: from the first with lower >= L_i to the last with upper <= R_i
  j0 <- findInterval(L, TB[, "lower"], left.open = TRUE) + 1L      # first interval with lower >= L
  j1 <- findInterval(R, TB[, "upper"])                             # last interval with upper <= R
  a <- j0 - 1L; b <- j1
  if (any(b < j0)) stop("an observation interval contains no Turnbull interval")
  # starting values: Turnbull NPMLE masses by self-consistency (EM), beta = 0
  w <- rep(1 / K, K)
  cover <- Matrix::sparseMatrix(i = rep(seq_len(n), b - a), j = unlist(Map(function(x, y) seq(x + 1L, y), a, b)), x = 1, dims = c(n, K))
  for (it in 1:500) { den <- drop(cover %*% w); wn <- w * drop(Matrix::crossprod(cover, 1 / den)) / n
    if (max(abs(wn - w)) < 1e-8) { w <- wn; break }; w <- wn }
  w <- w / sum(w)
  S <- 1 - cumsum(w); Lam <- -log(pmax(S[-K], 1e-300)); d0 <- pmax(diff(c(0, Lam)), 0)
  par0 <- c(rep(0, p), d0)
  fn <- function(q) -iccox_ll(q, X, a, b, K, deriv = FALSE)
  gr <- function(q) -attr(iccox_ll(q, X, a, b, K), "gradient")
  # jumps on their natural scale with a zero bound (no vanishing gradient at zero mass, unlike a log scale)
  lo <- c(rep(-Inf, p), rep(0, K - 1))
  o <- stats::optim(par0, fn, gr, method = "L-BFGS-B", lower = lo, control = list(maxit = 10000, factr = 1, pgtol = 0, lmm = 20))
  # Newton polish on the coefficients and the jumps off the bound
  for (it in 1:20) {
    fr <- c(rep(TRUE, p), o$par[p + seq_len(K - 1)] > 0)
    gq <- -gr(o$par)[fr]; q0 <- o$par[fr]; h <- 1e-6 * pmax(1, abs(q0))
    gf <- function(q) { z <- o$par; z[fr] <- q; -gr(z)[fr] }
    Hm <- vapply(seq_along(q0), function(j) { e <- q0; e[j] <- e[j] + h[j]; f <- q0; f[j] <- f[j] - h[j]; (gf(e) - gf(f)) / (2 * h[j]) }, numeric(length(q0)))
    st <- tryCatch(solve(-(Hm + t(Hm)) / 2, gq), error = function(e) NULL); if (is.null(st)) break
    lam <- 1; ok <- FALSE
    while (lam > 1e-6) { z <- o$par; z[fr] <- pmax(q0 + lam * st, ifelse(seq_along(q0) <= p, -Inf, 0)); v <- fn(z)
      if (v <= o$value + 1e-12) { ok <- v < o$value - 1e-13; o$par <- z; o$value <- v; break }; lam <- lam / 2 }
    if (!ok) break
  }
  # convergence: the projected gradient (jumps at zero may have a negative derivative) is zero
  g <- -gr(o$par); dpos <- c(rep(TRUE, p), o$par[p + seq_len(K - 1)] > 0)
  pg <- max(abs(c(g[dpos], pmax(g[!dpos], 0))))
  list(par = o$par, ll = -o$value, TB = TB, a = a, b = b, K = K, conv = if (pg < 1e-5 * (1 + abs(o$value))) 0L else 1L)
}

fit_iccox <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  if (!is.null(weights) || !is.null(offset)) stop("ic_cox(): weights and offsets are not supported")
  mf <- build_frame(formula, data, family_info(stats::gaussian()), contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("ic_cox(): random effects are not available")
  sv <- mf$yr
  if (!inherits(sv, "Surv") || attr(sv, "type") != "interval") stop("ic_cox(): use Surv(left, right, type = 'interval2')")
  # Surv interval coding: status 0 right-censored, 1 exact, 2 left-censored, 3 interval
  t1 <- sv[, 1]; t2 <- sv[, 2]; st <- sv[, 3]
  L <- ifelse(st == 2, 0, t1); R <- ifelse(st == 0, Inf, ifelse(st == 1 | st == 2, t1, t2))
  X <- mf$X; X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; p <- ncol(X)
  core <- iccox_core(L, R, X, control)
  beta <- stats::setNames(core$par[seq_len(p)], colnames(X))
  K <- core$K
  # observed information over the coefficients and the jumps that are not at the boundary
  free <- c(rep(TRUE, p), core$par[p + seq_len(K - 1)] > 0)
  g <- function(q) { full <- core$par; full[free] <- q; attr(iccox_ll(full, X, core$a, core$b, K), "gradient")[free] }
  q0 <- core$par[free]; h <- 1e-5 * pmax(1, abs(q0))
  Hm <- vapply(seq_along(q0), function(j) { e <- q0; e[j] <- e[j] + h[j]; f <- q0; f[j] <- f[j] - h[j]; (g(e) - g(f)) / (2 * h[j]) }, numeric(length(q0)))
  Hm <- (Hm + t(Hm)) / 2
  V <- tryCatch(solve(-Hm)[seq_len(p), seq_len(p), drop = FALSE], error = function(e) pinv(-Hm)[seq_len(p), seq_len(p), drop = FALSE])
  dimnames(V) <- list(colnames(X), colnames(X))
  if (identical(family$vcov, "boot")) {
    one <- function(i) { idx <- sample.int(length(L), replace = TRUE); tryCatch(iccox_core(L[idx], R[idx], X[idx, , drop = FALSE])$par[seq_len(p)], error = function(e) rep(NA, p)) }
    bs <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(family$B), one, future.seed = TRUE) else lapply(seq_len(family$B), one)
    Bm <- do.call(rbind, bs); V <- stats::cov(Bm, use = "complete.obs"); dimnames(V) <- list(colnames(X), colnames(X))
  }
  Lam <- cumsum(core$par[p + seq_len(K - 1)])
  base <- data.frame(lower = core$TB[, "lower"], upper = core$TB[, "upper"], surv = c(exp(-Lam), 0))
  eta <- drop(X %*% beta)
  fam <- list(family = "ic_cox", link = "log", code = -6L, linkfun = log, linkinv = exp, mu.eta = exp, ordinal = FALSE, jet = FALSE,
              truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  out <- list(call = cl, formula = formula, family = fam, type = "ic_cox", beta = beta, vcov = V, sigma = 1,
              iccox = list(baseline = base, nint = K, vcov_type = family$vcov, B = if (identical(family$vcov, "boot")) family$B else NULL, convergence = core$conv),
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = core$ll, deviance = -2 * core$ll, npar = p,
              nobs = length(L), ngrps = integer(0), y = sv, weights = NULL, offset = NULL, X = X, eta = eta, eta_fixed = eta, fitted = exp(eta),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = attr(X, "assign"), fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = core$conv, message = "", cache = new.env(parent = emptyenv()))
  asg <- mf$assign; if (!is.null(asg)) { asg <- asg[colnames(mf$X) != "(Intercept)"]; out$frame$assign <- asg; attr(out$X, "assign") <- asg }
  class(out) <- "regfit"
  out
}

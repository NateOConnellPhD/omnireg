# ---------------------------------------------------------------------------------------------
# Flexible parametric (Royston-Parmar) survival models and piecewise exponential models.
# ---------------------------------------------------------------------------------------------

# restricted cubic spline basis in x = log t (Royston-Parmar / flexsurv): columns 1, x, v_1..v_k; and its derivative
rp_basis <- function(x, knots, deriv = FALSE) {
  kmin <- knots[1]; kmax <- knots[length(knots)]; ki <- knots[-c(1, length(knots))]
  pos3 <- function(z) pmax(z, 0)^3; pos2 <- function(z) pmax(z, 0)^2
  if (!deriv) {
    B <- cbind(1, x)
    for (k in ki) { lam <- (kmax - k) / (kmax - kmin); B <- cbind(B, pos3(x - k) - lam * pos3(x - kmin) - (1 - lam) * pos3(x - kmax)) }
  } else {
    B <- cbind(0, rep(1, length(x)))
    for (k in ki) { lam <- (kmax - k) / (kmax - kmin); B <- cbind(B, 3 * (pos2(x - k) - lam * pos2(x - kmin) - (1 - lam) * pos2(x - kmax))) }
  }
  B
}

# link of the scale: S from u = s(log t) + eta, log density pieces
rp_scale <- list(
  hazard = list(S = function(u) exp(-exp(u)), logdens = function(u) u - exp(u),                     # log[-dS/du]
                logS = function(u) -exp(u), dlogS = function(u) -exp(u), dlogdens = function(u) 1 - exp(u)),
  odds = list(S = function(u) stats::plogis(-u), logdens = function(u) u - 2 * log1p(exp(u)),
              logS = function(u) -log1p(exp(u)), dlogS = function(u) -stats::plogis(u), dlogdens = function(u) 1 - 2 * stats::plogis(u)),
  normal = list(S = function(u) stats::pnorm(-u), logdens = function(u) stats::dnorm(u, log = TRUE),
                logS = function(u) stats::pnorm(-u, log.p = TRUE), dlogS = function(u) -exp(stats::dnorm(u, log = TRUE) - stats::pnorm(-u, log.p = TRUE)),
                dlogdens = function(u) -u))

#' Flexible parametric survival models
#'
#' Royston and Parmar's models: the log cumulative hazard (`scale = "hazard"`, proportional hazards), log
#' cumulative odds (`"odds"`, proportional odds) or probit of the survival function (`"normal"`) is a restricted
#' cubic spline in log time plus the linear predictor, as flexsurv's `flexsurvspline()`. `k` internal knots sit at
#' quantiles of the log event times, the boundary knots at their extremes (or give `knots`). Right censoring and
#' delayed entry (`Surv(start, stop, event)`).
#' @param k number of internal knots
#' @param scale "hazard", "odds" or "normal"
#' @param knots optional knots on the log-time scale (boundary knots included)
#' @param bhazard relative survival: the expected (population) hazard at each row's exit time, as a one-sided
#'   formula or column name (from a life table matched on age, sex and calendar year); the spline then models the
#'   excess hazard, h(t) = h*(t) + lambda(t | x), and each event contributes log(h* + lambda) + log S of the excess
#'   model (Nelson, Lambert et al. 2007; as flexsurv's and rstpm2's `bhazard`)
#' @export
flexsurv_rp <- function(k = 1, scale = c("hazard", "odds", "normal"), knots = NULL, bhazard = NULL)
  structure(list(family = "rp", link = "log", k = k, scale = match.arg(scale), knots = knots, bhazard = bhazard), class = "family")

# expected (background) hazard at each row's exit time for relative survival: a one-sided formula or column name
eval_bhazard <- function(bh, mf, env) {
  if (is.null(bh)) return(NULL)
  d <- mf$data_orig[mf$rows, , drop = FALSE]
  v <- if (inherits(bh, "formula")) eval(bh[[length(bh)]], d, environment(bh)) else if (is.character(bh)) d[[bh]] else stop("bhazard: a one-sided formula or a column name")
  v <- as.numeric(v); if (length(v) != mf$n || anyNA(v) || any(v < 0)) stop("bhazard: one non-negative expected hazard per row")
  v
}

fit_rp <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula),
                    extra_vars = if (inherits(family$bhazard, "formula")) all.vars(family$bhazard) else if (is.character(family$bhazard)) family$bhazard else character(0))
  if (length(mf$re)) stop("flexsurv_rp(): random effects are not available")
  sv <- surv_parts(mf$yr); n <- mf$n
  t <- sv$stop; d <- sv$status; t0 <- if (is.null(sv$start) || all(!is.finite(sv$start)) ) NULL else sv$start
  if (!is.null(t0)) { t0[!is.finite(t0)] <- 0; if (all(t0 == 0)) t0 <- NULL }
  w <- if (is.null(mf$weights)) rep(1, n) else mf$weights; off <- if (is.null(mf$offset)) rep(0, n) else mf$offset
  X <- mf$X; X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; p <- ncol(X)
  lt <- log(t); lev <- lt[d == 1]
  kn <- if (!is.null(family$knots)) sort(family$knots) else {
    q <- if (family$k > 0) stats::quantile(lev, seq_len(family$k) / (family$k + 1), names = FALSE) else numeric(0)
    c(min(lev), q, max(lev)) }
  B <- rp_basis(lt, kn); dB <- rp_basis(lt, kn, deriv = TRUE); ng <- ncol(B)
  B0 <- if (!is.null(t0)) { z <- t0 > 0; bb <- matrix(0, n, ng); bb[z, ] <- rp_basis(log(t0[z]), kn); list(B = bb, z = z) } else NULL
  sc <- rp_scale[[family$scale]]
  ev <- d == 1
  bh <- eval_bhazard(family$bhazard, mf, env)
  ll <- function(par, grad = FALSE) {
    g <- par[seq_len(ng)]; b <- par[ng + seq_len(p)]
    eta <- drop(X %*% b) + off; u <- drop(B %*% g) + eta; sp <- drop(dB %*% g)
    if (any(sp[ev] <= 0)) return(if (grad) rep(NA, length(par)) else -Inf)
    lS <- sc$logS(u)
    if (is.null(bh)) { val <- sum(w[!ev] * lS[!ev]) + sum(w[ev] * (sc$logdens(u[ev]) + log(sp[ev]) - lt[ev])); pe <- 1 }
    else {
      # relative survival: events contribute log(h* + lambda) + log S of the excess model
      llam <- sc$logdens(u[ev]) + log(sp[ev]) - lt[ev] - lS[ev]; lam <- exp(llam)
      val <- sum(w * lS) + sum(w[ev] * log(bh[ev] + lam)); pe <- lam / (bh[ev] + lam)
    }
    u0 <- NULL
    if (!is.null(B0)) { u0 <- drop(B0$B %*% g) + eta; val <- val - sum((w * sc$logS(u0))[B0$z]) }
    if (!grad) return(val)
    du <- numeric(n); du[!ev] <- sc$dlogS(u[!ev])
    du[ev] <- if (is.null(bh)) sc$dlogdens(u[ev]) else pe * (sc$dlogdens(u[ev]) - sc$dlogS(u[ev])) + sc$dlogS(u[ev])
    gg <- drop(crossprod(B, w * du)) + drop(crossprod(dB[ev, , drop = FALSE], w[ev] * pe / sp[ev]))
    gb <- drop(crossprod(X, w * du))
    if (!is.null(B0)) { du0 <- numeric(n); du0[B0$z] <- sc$dlogS(u0[B0$z]); gg <- gg - drop(crossprod(B0$B, w * du0)); gb <- gb - drop(crossprod(X, w * du0)) }
    c(gg, gb)
  }
  # start: Weibull-like line through the Nelson-Aalen log cumulative hazard (any scale: the spline slope 1 is safe)
  st <- c(-mean(lt[ev]) * 1, 1, rep(0, ng - 2), rep(0, p))
  st[1] <- log(sum(ev) / sum(t)) + 0                         # log rate
  st[1] <- st[1] + 0
  o <- stats::optim(st, function(q) -ll(q), function(q) -ll(q, TRUE), method = "BFGS", control = list(maxit = 10000, reltol = 1e-14))
  # Newton polish with the numerical Hessian of the analytic gradient
  hess <- function(q) { h <- 1e-6 * pmax(1, abs(q)); H <- vapply(seq_along(q), function(j) { a <- q; a[j] <- a[j] + h[j]; b <- q; b[j] <- b[j] - h[j]; (ll(a, TRUE) - ll(b, TRUE)) / (2 * h[j]) }, numeric(length(q))); (H + t(H)) / 2 }
  par <- o$par; val <- ll(par)
  for (it in 1:20) { H <- hess(par); step <- tryCatch(solve(-H, ll(par, TRUE)), error = function(e) NULL); if (is.null(step)) break
    lam <- 1; ok <- FALSE; while (lam > 1e-8) { pn <- par + lam * step; vn <- ll(pn); if (is.finite(vn) && vn >= val - 1e-12) { ok <- vn > val + 1e-13; par <- pn; val <- vn; break }; lam <- lam / 2 }
    if (!ok) break }
  H <- hess(par); V <- solve(-H)
  nm_g <- paste0("gamma", seq_len(ng) - 1L)
  names(par) <- c(nm_g, colnames(X)); dimnames(V) <- list(names(par), names(par))
  beta <- par[ng + seq_len(p)]
  eta <- drop(X %*% beta) + off
  fam <- list(family = "rp", link = "log", code = -7L, scale = family$scale, linkfun = log, linkinv = exp, mu.eta = exp, ordinal = FALSE, jet = FALSE,
              truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  out <- list(call = cl, formula = formula, family = fam, type = "rp", beta = beta, vcov = V[ng + seq_len(p), ng + seq_len(p), drop = FALSE], sigma = 1,
              rp = list(gamma = par[seq_len(ng)], knots = kn, scale = family$scale, vcov_all = V, nevent = sum(ev), relative = !is.null(bh)),
              aux_blocks = list(list(est = par[seq_len(ng)], V = V[seq_len(ng), seq_len(ng), drop = FALSE],
                                     title = sprintf("Baseline spline in log time (%s scale; knots at log t = %s)", family$scale,
                                                     paste(signif(kn, 4), collapse = ", ")))),
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = val, deviance = -2 * val, npar = length(par),
              nobs = n, ngrps = integer(0), y = mf$yr, weights = mf$weights, offset = mf$offset, X = X, eta = eta, eta_fixed = eta, fitted = exp(eta),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign[colnames(mf$X) != "(Intercept)"], fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = 0L, message = "", cache = new.env(parent = emptyenv()))
  attr(out$X, "assign") <- out$frame$assign
  class(out) <- "regfit"
  out
}

# survival at times for linear predictors eta (one curve per eta), with delta-method SEs from the full covariance
rp_survival <- function(fit, eta, X0, times, what = c("survival", "hazard", "cumhaz")) {
  what <- match.arg(what); r <- fit$rp; sc <- rp_scale[[r$scale]]
  B <- rp_basis(log(times), r$knots); dB <- rp_basis(log(times), r$knots, deriv = TRUE)
  ng <- length(r$gamma); p <- length(fit$beta)
  f <- function(par) {
    g <- par[seq_len(ng)]; b <- par[ng + seq_len(p)]; e <- if (p) drop(X0 %*% b) + (eta - drop(X0 %*% fit$beta)) else eta
    u <- outer(drop(B %*% g), e, "+"); s <- sc$S(u)
    if (what == "survival") s else if (what == "cumhaz") -log(s) else exp(sc$logdens(u)) * drop(dB %*% g) / times / s
  }
  par <- c(r$gamma, fit$beta); val <- f(par)
  J <- vapply(seq_along(par), function(j) { h <- 1e-6 * max(1, abs(par[j])); a <- par; a[j] <- a[j] + h; b <- par; b[j] <- b[j] - h; as.vector(f(a) - f(b)) / (2 * h) }, numeric(length(val)))
  se <- sqrt(pmax(rowSums((J %*% r$vcov_all) * J), 0))
  list(est = val, se = matrix(se, nrow(val)))
}

#' Piecewise exponential survival models
#'
#' `reg(Surv(time, status) ~ x + (1 | g), data, family = pw_exp(cuts))` splits follow-up at `cuts` and fits the
#' Poisson model for the events with log exposure time as offset and one log baseline hazard per interval
#' (proportional hazards with a step-function baseline). Random effects (shared frailties on the log-normal scale),
#' smooths and every option of the engine apply. Coefficients `interval[a,b)` are the log baseline hazards.
#' @param cuts interior cut points of the time axis
#' @export
pw_exp <- function(cuts) structure(list(family = "pwexp", link = "log", cuts = sort(cuts)), class = "family")

fit_pwexp <- function(formula, data, family, cl, env, w_subj = NULL, o_subj = NULL, ...) {
  lhs <- formula[[2]]
  sv <- eval(lhs, data, env); if (!inherits(sv, "Surv")) stop("pw_exp(): the response must be Surv(time, status) or Surv(start, stop, status)")
  d <- data; nr <- nrow(d)
  if (!is.null(w_subj)) { if (length(w_subj) != nr) stop("weights must have one value per row of data"); d$.pw_w <- as.numeric(w_subj) }
  if (!is.null(o_subj)) { if (length(o_subj) != nr) stop("offset must have one value per row of data"); d$.pw_o <- as.numeric(o_subj) }
  if (ncol(sv) == 2) { d$.t0 <- 0; d$.t1 <- sv[, 1] } else { d$.t0 <- sv[, 1]; d$.t1 <- sv[, 2] }
  d$.ev <- sv[, ncol(sv)]; d$.row <- seq_len(nr)
  cuts <- family$cuts; brk <- c(0, cuts, Inf)
  # expand each row over the intervals it spans: vectorized
  k0 <- findInterval(d$.t0, brk, rightmost.closed = FALSE); k1 <- findInterval(d$.t1, brk, left.open = TRUE)
  nrep <- pmax(k1 - k0 + 1L, 0L)
  idx <- rep(seq_len(nr), nrep); kk <- sequence(nrep) - 1L + k0[idx]
  ex <- d[idx, , drop = FALSE]
  lo <- pmax(ex$.t0, brk[kk]); hi <- pmin(ex$.t1, brk[kk + 1L])
  ex$.exposure <- hi - lo; ex$.event <- as.numeric(ex$.ev == 1 & hi == ex$.t1)
  labs <- sprintf("[%s,%s)", format(brk[-length(brk)], trim = TRUE), format(brk[-1], trim = TRUE))
  ex$.interval <- factor(labs[kk], levels = labs)
  ex <- ex[ex$.exposure > 0, , drop = FALSE]
  f2 <- formula; f2[[2]] <- as.name(".event")
  f2 <- if (is.null(o_subj)) stats::update(f2, . ~ 0 + .interval + . + offset(log(.exposure)))
        else stats::update(f2, . ~ 0 + .interval + . + offset(log(.exposure)) + offset(.pw_o))
  fit <- reg(f2, ex, family = stats::poisson(), weights = if (is.null(w_subj)) NULL else .pw_w, ...)
  fit$pwexp <- list(cuts = cuts, intervals = labs, formula = formula, nsubjects = nr)
  fit$call <- cl
  fit
}

#' Generalized gamma, generalized F and Gompertz survival models
#'
#' `reg(Surv(time, status) ~ x, data, family = psurv("gengamma"))` fits a parametric survival model with the
#' covariates on the location of log time (generalized gamma, generalized F: accelerated failure time) or on the
#' log rate (Gompertz: proportional hazards), by maximum likelihood.
#'
#' - "gengamma": Prentice's (1974) generalized gamma, log T = mu + sigma W with W = log(G / g) / Q, G ~ Gamma(g =
#'   Q^-2); Q = 1 is the Weibull, Q = sigma the gamma, Q = 0 the lognormal. Ancillary parameters sigma and Q.
#' - "genf": Prentice's (1975) generalized F, W = log(F) / d with F ~ F(2 m1, 2 m2), d = (Q^2 + 2P)^(1/2),
#'   m1 = 2 / (d (d + Q)), m2 = 2 / (d (d - Q)); P = 0 is the generalized gamma, so it nests the gamma, Weibull,
#'   lognormal and log-logistic. Ancillary parameters sigma, Q and P.
#' - "gompertz": hazard b exp(a t) with log b the linear predictor; ancillary parameter a (any sign; a < 0 gives a
#'   cured fraction exp(b / a)).
#'
#' Right-, left- and interval-censored data through `Surv()`, left truncation through `Surv(start, stop, event)`
#' or `entry = ~ e`, case weights and offsets. The coefficients' score and information are exact; those of the
#' ancillary parameters come from differences of the likelihood. `reg_survfit()` gives survival curves with
#' delta-method intervals. Parametrizations follow flexsurv's, so its estimates are directly comparable.
#' @param dist "gengamma", "genf" or "gompertz"
#' @param entry one-sided formula giving each subject's entry (left truncation) time
#' @param bhazard relative survival: the expected (population) hazard at each row's exit time, as a one-sided
#'   formula or column name; the model is then for the excess hazard, h(t) = h*(t) + lambda(t | x), and each event
#'   contributes log(h* + lambda) + log S of the excess model (as flexsurv's `bhazard`)
#' @export
psurv <- function(dist = c("gengamma", "genf", "gompertz"), entry = NULL, bhazard = NULL)
  structure(list(family = "psurv", link = "identity", dist = match.arg(dist), entry = entry, bhazard = bhazard), class = "family")

fit_psurv <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula), extra_vars = c(if (!is.null(family$entry)) all.vars(family$entry) else character(0),
                                                               if (inherits(family$bhazard, "formula")) all.vars(family$bhazard) else if (is.character(family$bhazard)) family$bhazard else character(0)))
  if (length(mf$re)) stop("psurv(): random effects are not available")
  ar <- aft_response(mf$yr, list()); n <- mf$n
  y <- ar$y; up <- ar$up; cens <- as.integer(ar$cens); entry <- ar$entry
  if (!is.null(family$entry)) {
    if (!is.null(entry)) stop("psurv(): give the entry time either by Surv(start, stop, event) or by entry =, not both")
    entry <- as.numeric(eval(family$entry[[length(family$entry)]], data[mf$rows, , drop = FALSE], environment(formula)))
  }
  if (is.null(entry)) entry <- rep(-Inf, n)
  entry[is.na(entry)] <- -Inf
  if (any(y <= 0)) stop("psurv(): times must be positive")
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights); off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  X <- mf$X; p <- ncol(X)
  dist <- family$dist; dcode <- match(dist, c("gengamma", "genf", "gompertz")) - 1L
  anc_names <- switch(dist, gengamma = c("log(sigma)", "Q"), genf = c("log(sigma)", "Q", "log(P)"), gompertz = "shape")
  # log-likelihood; exact score and information in the coefficients, differences in the ancillary parameters
  bh <- eval_bhazard(family$bhazard, mf, env); evr <- which(cens == 0L)
  ev <- if (is.null(bh)) function(b, anc) psurv_obs_cpp(dcode, drop(X %*% b) + off, anc, y, up, cens, entry)
  else function(b, anc) {
    # relative survival: an event contributes log(h* + h) + log S, h = f / S of the excess model
    e <- drop(X %*% b) + off; r <- psurv_obs_cpp(dcode, e, anc, y, up, cens, entry)
    if (!length(evr)) return(r)
    rs <- psurv_obs_cpp(dcode, e[evr], anc, y[evr], up[evr], rep(1L, length(evr)), entry[evr])
    lh <- r$ll[evr] - rs$ll; g1 <- r$d1[evr] - rs$d1; g2 <- r$d2[evr] - rs$d2
    hh <- exp(lh); pe <- hh / (bh[evr] + hh)
    r$ll[evr] <- log(bh[evr] + hh) + rs$ll; r$d1[evr] <- pe * g1 + rs$d1; r$d2[evr] <- pe * g2 + pe * (1 - pe) * g1^2 + rs$d2
    r
  }
  llf <- function(b, anc) { r <- ev(b, anc)$ll; v <- sum(w * r); if (is.finite(v)) v else -Inf }
  gradb <- function(b, anc) drop(crossprod(X, w * ev(b, anc)$d1))
  free <- seq_along(anc_names)
  newton <- function(b, anc, fix = integer(0), maxit = 200) {
    fr <- setdiff(free, fix); k <- length(fr)
    val <- llf(b, anc)
    for (it in seq_len(maxit)) {
      r <- ev(b, anc)
      gb <- drop(crossprod(X, w * r$d1)); Hbb <- crossprod(X, X * (w * r$d2))
      ga <- numeric(k); Hba <- matrix(0, p, k); Haa <- matrix(0, k, k)
      h <- 1e-4 * pmax(1, abs(anc[fr]))
      for (j in seq_len(k)) {
        ap <- anc; ap[fr[j]] <- ap[fr[j]] + h[j]; am <- anc; am[fr[j]] <- am[fr[j]] - h[j]
        fp <- llf(b, ap); fm <- llf(b, am)
        ga[j] <- (fp - fm) / (2 * h[j]); Haa[j, j] <- (fp - 2 * val + fm) / h[j]^2
        Hba[, j] <- (gradb(b, ap) - gradb(b, am)) / (2 * h[j])
        if (j > 1) for (l in seq_len(j - 1)) {
          a1 <- anc; a1[fr[c(j, l)]] <- a1[fr[c(j, l)]] + h[c(j, l)]; a2 <- anc; a2[fr[j]] <- a2[fr[j]] + h[j]; a2[fr[l]] <- a2[fr[l]] - h[l]
          a3 <- anc; a3[fr[j]] <- a3[fr[j]] - h[j]; a3[fr[l]] <- a3[fr[l]] + h[l]; a4 <- anc; a4[fr[c(j, l)]] <- a4[fr[c(j, l)]] - h[c(j, l)]
          Haa[j, l] <- Haa[l, j] <- (llf(b, a1) - llf(b, a2) - llf(b, a3) + llf(b, a4)) / (4 * h[j] * h[l])
        }
      }
      G <- c(gb, ga); H <- rbind(cbind(Hbb, Hba), cbind(t(Hba), Haa))
      e <- eigen(-H, symmetric = TRUE)
      ev2 <- pmax(e$values, 1e-8 * max(1, abs(e$values)))
      step <- drop(e$vectors %*% (crossprod(e$vectors, G) / ev2))
      dec <- sum(G * step)
      if (dec < 1e-11 * (1 + abs(val))) return(list(b = b, anc = anc, ll = val, H = H, conv = TRUE, it = it))
      t <- 1; ok <- FALSE
      if (k) { ms <- max(abs(step[p + seq_len(k)])); if (ms > 2) t <- 2 / ms }
      while (t > 1e-10) {
        bn <- b + t * step[seq_len(p)]; an <- anc; an[fr] <- an[fr] + t * step[p + seq_len(k)]
        vn <- llf(bn, an)
        if (is.finite(vn) && vn >= val + 1e-4 * t * dec) { ok <- TRUE; break }
        t <- t / 2
      }
      if (!ok) return(list(b = b, anc = anc, ll = val, H = H, conv = dec < 1e-6 * (1 + abs(val)), it = it))
      b <- bn; anc <- an; val <- vn
    }
    list(b = b, anc = anc, ll = val, H = H, conv = FALSE, it = maxit)
  }
  # starting values: the lognormal (Q = 0) for the generalized gamma and F, the exponential for the Gompertz
  ev_t <- cens == 0L
  b0 <- numeric(p); ic <- which(colnames(X) == "(Intercept)")
  if (dist == "gompertz") {
    if (length(ic)) b0[ic] <- log(max(sum(w * ev_t), 1) / sum(w * y))
    fit <- newton(b0, 0, fix = 1L); fit <- newton(fit$b, 0)
    for (a0 in c(-0.1, 0.1) / max(y)) { f2 <- newton(fit$b, a0); if (f2$ll > fit$ll + 1e-10) fit <- f2 }
  } else {
    if (length(ic)) b0[ic] <- mean(log(y))
    ln <- newton(b0, c(log(stats::sd(log(y)) + 1e-8), 0, if (dist == "genf") log(0.5) else NULL), fix = if (dist == "genf") 2:3 else 2L)
    fit <- NULL
    for (q0 in c(-0.5, 0.5, 1)) {
      a0 <- c(ln$anc[1], q0, if (dist == "genf") log(0.5) else NULL)
      f2 <- tryCatch(newton(ln$b, a0), error = function(e) NULL)
      if (!is.null(f2) && (is.null(fit) || f2$ll > fit$ll)) fit <- f2
    }
  }
  par <- c(fit$b, fit$anc); nm <- c(colnames(X), anc_names); names(par) <- nm
  V <- tryCatch(solve(-fit$H), error = function(e) pinv(-fit$H)); dimnames(V) <- list(nm, nm)
  beta <- stats::setNames(fit$b, colnames(X)); anc <- stats::setNames(fit$anc, anc_names)
  eta <- drop(X %*% beta) + off
  fam <- list(family = "psurv", link = "identity", code = -8L, dist = dist, linkfun = identity, linkinv = identity, mu.eta = function(e) rep(1, length(e)),
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  out <- list(call = cl, formula = formula, family = fam, type = "psurv", beta = beta, vcov = V[seq_len(p), seq_len(p), drop = FALSE], sigma = 1,
              psurv = list(dist = dist, dcode = dcode, anc = anc, vcov_all = V, nevent = sum(w[ev_t]), iterations = fit$it, entry = family$entry),
              aux_blocks = list(list(est = anc, V = V[p + seq_along(anc), p + seq_along(anc), drop = FALSE], title = "Ancillary parameters")),
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = fit$ll, deviance = -2 * fit$ll, npar = length(par),
              nobs = n, ngrps = integer(0), y = mf$yr, weights = mf$weights, offset = mf$offset, X = X, eta = eta, eta_fixed = eta, fitted = eta,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = if (isTRUE(fit$conv)) 0L else 1L, message = if (isTRUE(fit$conv)) "" else "Newton iterations did not converge",
              cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

# survival curves of generalized gamma / F / Gompertz fits, delta-method intervals on log cumulative hazard
psurv_survfit <- function(fit, nd, times, level) {
  z <- stats::qnorm(1 - (1 - level) / 2); ps <- fit$psurv
  if (is.null(times)) { tt <- as.numeric(if (inherits(fit$y, "Surv")) fit$y[, if (attr(fit$y, "type") == "counting") "stop" else 1] else fit$y)
    times <- seq(max(tt) / 100, max(tt), length.out = 100) }
  X0 <- pop_L(fit, nd)$L; p <- length(fit$beta); par <- c(fit$beta, ps$anc); V <- ps$vcov_all
  out <- lapply(seq_len(nrow(X0)), function(i) {
    lh <- function(q) { S <- psurv_S_cpp(ps$dcode, sum(X0[i, ] * q[seq_len(p)]), q[-seq_len(p)], times); log(-log(S)) }
    v <- lh(par); S <- exp(-exp(v))
    J <- vapply(seq_along(par), function(j) { h <- 1e-6 * max(1, abs(par[j])); a <- par; a[j] <- a[j] + h; b <- par; b[j] <- b[j] - h; (lh(a) - lh(b)) / (2 * h) }, numeric(length(times)))
    if (!is.matrix(J)) J <- matrix(J, nrow = length(times))
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0)); H <- exp(v)
    data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)))
  })
  do.call(rbind, out)
}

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
#' @export
flexsurv_rp <- function(k = 1, scale = c("hazard", "odds", "normal"), knots = NULL)
  structure(list(family = "rp", link = "log", k = k, scale = match.arg(scale), knots = knots), class = "family")

fit_rp <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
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
  ll <- function(par, grad = FALSE) {
    g <- par[seq_len(ng)]; b <- par[ng + seq_len(p)]
    eta <- drop(X %*% b) + off; u <- drop(B %*% g) + eta; sp <- drop(dB %*% g)
    if (any(sp[ev] <= 0)) return(if (grad) rep(NA, length(par)) else -Inf)
    lS <- sc$logS(u); val <- sum(w[!ev] * lS[!ev]) + sum(w[ev] * (sc$logdens(u[ev]) + log(sp[ev]) - lt[ev]))
    u0 <- NULL
    if (!is.null(B0)) { u0 <- drop(B0$B %*% g) + eta; val <- val - sum((w * sc$logS(u0))[B0$z]) }
    if (!grad) return(val)
    du <- numeric(n); du[!ev] <- sc$dlogS(u[!ev]); du[ev] <- sc$dlogdens(u[ev])
    gg <- drop(crossprod(B, w * du)) + drop(crossprod(dB[ev, , drop = FALSE], w[ev] / sp[ev]))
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
              rp = list(gamma = par[seq_len(ng)], knots = kn, scale = family$scale, vcov_all = V, nevent = sum(ev)),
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

#' Cure models
#'
#' `reg(Surv(time, status) ~ x, data, family = cure_reg("weibull", cure = ~ z))` fits a parametric cure model by
#' maximum likelihood:
#'
#' - `type = "mixture"` (Boag 1949; Farewell 1982): S(t) = pi + (1 - pi) S_u(t), a fraction pi of subjects never has
#'   the event, with logit(pi) linear in the `cure` covariates;
#' - `type = "nonmixture"` (promotion time; Yakovlev and Tsodikov 1996; Chen, Ibrahim and Sinha 1999):
#'   S(t) = exp(-theta F_u(t)), cure probability exp(-theta), log(theta) linear in the `cure` covariates.
#'
#' The latency distribution S_u is an accelerated failure time model in the formula's covariates: log T = x'beta +
#' sigma W with W Weibull (extreme value), lognormal, log-logistic or exponential (sigma = 1). Right-, left- and
#' interval-censored times (`Surv(..., type = "interval2")`), left truncation (`Surv(start, stop, event)`), case
#' weights and offsets. The score and information are exact (each observation's log-likelihood and its first and
#' second derivatives in the cure and latency linear predictors and log sigma, in one C++ pass), so the Newton
#' iterations converge quadratically and the standard errors are the inverse information.
#'
#' `summary()` shows the latency coefficients, the cure model's coefficients and log sigma; `predict(fit, newdata,
#' type = "cure")` gives the cure probability, `type = "uncured"` its complement, and `reg_survfit(fit, newdata,
#' times)` the population survival curve with delta-method intervals.
#' @section Lifecycle:
#' Experimental: validated against direct maximization of the likelihood and by simulation; the interface and some defaults may change.
#' @param dist latency distribution: "weibull", "lognormal", "loglogistic" or "exponential"
#' @param type "mixture" or "nonmixture"
#' @param cure one-sided formula for the cure model (default: the formula's right-hand side)
#' @export
cure_reg <- function(dist = c("weibull", "lognormal", "loglogistic", "exponential"), type = c("mixture", "nonmixture"), cure = NULL) {
  structure(list(family = "cure", link = "identity", dist = match.arg(dist), type = match.arg(type), cure = cure), class = "family")
}

fit_cure <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  cf <- family$cure
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula), extra_vars = if (!is.null(cf)) all.vars(cf) else character(0))
  if (length(mf$re)) stop("cure_reg(): random effects are not available")
  if (length(mf$smooths)) stop("cure_reg(): smooth terms are not available")
  ar <- aft_response(mf$yr, list()); n <- mf$n
  if (any(ar$y <= 0)) stop("cure_reg(): times must be positive")
  y1 <- log(ar$y); y2 <- ifelse(is.finite(ar$up), log(ar$up), Inf); cens <- as.integer(ar$cens)
  ye <- if (is.null(ar$entry)) rep(-Inf, n) else ifelse(is.finite(ar$entry) & ar$entry > 0, log(pmax(ar$entry, 1e-300)), -Inf)
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights); off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  X <- mf$X; px <- ncol(X)
  dsub <- mf$data_orig[mf$rows, , drop = FALSE]
  if (is.null(cf)) { Z <- X } else {
    tz <- stats::terms(cf); Z <- stats::model.matrix(tz, stats::model.frame(tz, dsub, na.action = stats::na.pass), contrasts.arg = contrasts)
    if (anyNA(Z)) stop("cure_reg(): missing values in the cure-model covariates")
  }
  pz <- ncol(Z)
  form <- c(weibull = 0L, exponential = 0L, lognormal = 1L, loglogistic = 2L)[[family$dist]]; fix_s <- family$dist == "exponential"
  tp <- if (family$type == "mixture") 0L else 1L
  nth <- omni_threads()
  unpack <- function(par) list(g = par[seq_len(pz)], b = par[pz + seq_len(px)], s = if (fix_s) 0 else par[pz + px + 1])
  ev <- function(par, derivs) { u <- unpack(par)
    cure_ll_cpp(tp, form, fix_s, drop(Z %*% u$g), drop(X %*% u$b) + off, u$s, y1, y2, cens, ye, w, Z, X, derivs, nth) }
  newton <- function(par, maxit = 200) {
    r <- ev(par, TRUE); val <- r$ll; if (!is.finite(val)) return(NULL)
    for (it in seq_len(maxit)) {
      G <- r$grad; H <- r$hess
      e <- eigen(-H, symmetric = TRUE); evl <- pmax(e$values, 1e-8 * max(1, abs(e$values)))
      step <- drop(e$vectors %*% (crossprod(e$vectors, G) / evl)); dec <- sum(G * step)
      if (dec < 1e-12 * (1 + abs(val))) return(list(par = par, ll = val, H = H, conv = TRUE, it = it))
      ms <- max(abs(step)); t <- if (ms > 5) 5 / ms else 1; ok <- FALSE
      while (t > 1e-12) {
        pn <- par + t * step; vn <- ev(pn, FALSE)$ll
        if (is.finite(vn) && vn >= val + 1e-4 * t * dec) { ok <- TRUE; break }
        t <- t / 2
      }
      if (!ok) return(list(par = par, ll = val, H = H, conv = dec < 1e-6 * (1 + abs(val)), it = it))
      par <- pn; r <- ev(par, TRUE); val <- r$ll
    }
    list(par = par, ll = val, H = r$hess, conv = FALSE, it = maxit)
  }
  # starting values: the latency AFT model on all data, the cure fraction from the Kaplan-Meier tail
  st <- cens == 0L; ord <- order(ar$y); nr <- rev(cumsum(rev(w[ord])))
  km <- cumprod(1 - ifelse(st[ord], w[ord], 0) / nr); tail <- min(0.95, max(0.05, km[max(which(st[ord]), 1)]))
  aft_fit <- tryCatch(survreg_like(X, ar$y, st, w, off, family$dist), error = function(e) NULL)
  b0 <- if (is.null(aft_fit)) c(mean(y1), rep(0, px - 1))[seq_len(px)] else aft_fit$beta
  s0 <- if (is.null(aft_fit) || fix_s) 0 else aft_fit$s
  ic <- which(colnames(Z) == "(Intercept)")
  best <- NULL
  for (pi0 in unique(c(tail, 0.2, 0.5))) {
    g0 <- numeric(pz); if (length(ic)) g0[ic] <- if (tp == 0) stats::qlogis(pi0) else log(-log(pi0))
    f <- tryCatch(newton(c(g0, b0, if (fix_s) NULL else s0)), error = function(e) NULL)
    if (!is.null(f) && (is.null(best) || f$ll > best$ll + 1e-10)) best <- f
  }
  if (is.null(best)) stop("cure_reg(): the likelihood could not be evaluated at the starting values")
  par <- best$par; u <- unpack(par)
  zn <- paste0("cure:", colnames(Z)); nm <- c(zn, colnames(X), if (fix_s) NULL else "log(sigma)"); names(par) <- nm
  V <- tryCatch(solve(-best$H), error = function(e) pinv(-best$H)); dimnames(V) <- list(nm, nm)
  ib <- pz + seq_len(px)
  beta <- stats::setNames(u$b, colnames(X)); gam <- stats::setNames(u$g, zn)
  eta <- drop(X %*% beta) + off
  blocks <- list(list(est = gam, V = V[seq_len(pz), seq_len(pz), drop = FALSE],
                      title = if (tp == 0) "Cure model (logit of the cure probability)" else "Cure model (log theta; cure probability exp(-theta))"))
  if (!fix_s) blocks[[2]] <- list(est = c(`log(sigma)` = u$s), V = V[pz + px + 1, pz + px + 1, drop = FALSE], title = "Latency scale")
  fam <- list(family = "cure", link = "identity", code = -9L, dist = family$dist, ctype = family$type, linkfun = identity, linkinv = identity,
              mu.eta = function(e) rep(1, length(e)), ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  out <- list(call = cl, formula = formula, family = fam, type = "cure", beta = beta, vcov = V[ib, ib, drop = FALSE], sigma = exp(u$s),
              cure = list(type = family$type, dist = family$dist, form = form, tp = tp, gamma = gam, Z = Z, cure_formula = cf, s = u$s, fix_s = fix_s,
                          vcov_all = V, par = par, pz = pz, px = px, nevent = sum(w[st]), iterations = best$it),
              aux_blocks = blocks, varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = best$ll, deviance = -2 * best$ll,
              npar = length(par), nobs = n, ngrps = integer(0), y = mf$yr, weights = mf$weights, offset = mf$offset, X = X, eta = eta,
              eta_fixed = eta, fitted = eta,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = if (isTRUE(best$conv)) 0L else 1L, message = if (isTRUE(best$conv)) "" else "Newton iterations did not converge",
              cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

# latency starting values: the AFT model without a cure fraction, by a few Newton steps on the same kernel
# (cure probability fixed near 0)
survreg_like <- function(X, y, st, w, off, dist) {
  form <- c(weibull = 0L, exponential = 0L, lognormal = 1L, loglogistic = 2L)[[dist]]; fix_s <- dist == "exponential"
  n <- length(y); Z <- matrix(1, n, 1); a <- rep(-30, n); y1 <- log(y); cens <- ifelse(st, 0L, 1L); px <- ncol(X)
  par <- c(stats::lm.wfit(X, y1, w)$coefficients, if (fix_s) NULL else log(stats::sd(y1) + 1e-6)); par[is.na(par)] <- 0
  for (it in 1:100) {
    r <- cure_ll_cpp(0L, form, fix_s, a, drop(X %*% par[seq_len(px)]) + off, if (fix_s) 0 else par[px + 1], y1, rep(Inf, n), cens, rep(-Inf, n), w,
                     matrix(0, n, 0), X, TRUE, omni_threads())
    e <- eigen(-r$hess, symmetric = TRUE); evl <- pmax(e$values, 1e-8 * max(1, abs(e$values)))
    step <- drop(e$vectors %*% (crossprod(e$vectors, r$grad) / evl)); if (sum(r$grad * step) < 1e-10) break
    t <- 1; repeat { pn <- par + t * step
      vn <- cure_ll_cpp(0L, form, fix_s, a, drop(X %*% pn[seq_len(px)]) + off, if (fix_s) 0 else pn[px + 1], y1, rep(Inf, n), cens, rep(-Inf, n), w,
                        matrix(0, n, 0), X, FALSE, 1L)$ll
      if (is.finite(vn) && vn >= r$ll || t < 1e-8) break; t <- t / 2 }
    par <- pn
  }
  list(beta = par[seq_len(px)], s = if (fix_s) 0 else par[px + 1])
}

# design of the cure model and latency for new data
cure_design <- function(fit, nd) {
  cu <- fit$cure; X0 <- pop_L(fit, nd)$L
  Z0 <- if (is.null(cu$cure_formula)) X0 else { tz <- stats::delete.response(stats::terms(cu$cure_formula))
    stats::model.matrix(tz, stats::model.frame(tz, nd, na.action = stats::na.pass), contrasts.arg = fit$frame$contrasts) }
  list(Z = Z0, X = X0, a = drop(Z0 %*% cu$gamma), b = drop(X0 %*% fit$beta))
}

predict_cure <- function(fit, newdata, type) {
  nd <- if (is.null(newdata)) fit$frame$data_orig[fit$frame$rows, , drop = FALSE] else as.data.frame(newdata)
  d <- cure_design(fit, nd); cu <- fit$cure
  pc <- if (cu$tp == 0) stats::plogis(d$a) else exp(-exp(d$a))
  switch(type, cure = pc, uncured = 1 - pc, link = d$b, lp = d$b, cure_link = d$a,
         stop("predict() for cure models: type 'cure', 'uncured', 'link' or 'cure_link'; survival curves come from reg_survfit()"))
}

# population survival curves of cure models with delta-method intervals on log(-log S) in all parameters
cure_survfit <- function(fit, nd, times, level) {
  cu <- fit$cure; z <- stats::qnorm(1 - (1 - level) / 2)
  if (is.null(times)) { tt <- as.numeric(fit$y[, if (attr(fit$y, "type") == "counting") "stop" else 1]); times <- seq(max(tt) / 100, max(tt), length.out = 100) }
  times <- sort(times); d <- cure_design(fit, nd); V <- cu$vcov_all; pz <- cu$pz; px <- cu$px
  lls <- function(par, i) { g <- par[seq_len(pz)]; b <- par[pz + seq_len(px)]; s <- if (cu$fix_s) 0 else par[pz + px + 1]
    r <- cure_surv_cpp(cu$tp, cu$form, sum(d$Z[i, ] * g), sum(d$X[i, ] * b), s, times); log(-log(drop(r$S))) }
  out <- lapply(seq_len(nrow(nd)), function(i) {
    v <- lls(cu$par, i)
    J <- vapply(seq_along(cu$par), function(j) { h <- 1e-6 * max(1, abs(cu$par[j])); a <- cu$par; a[j] <- a[j] + h; b <- cu$par; b[j] <- b[j] - h
      (lls(a, i) - lls(b, i)) / (2 * h) }, numeric(length(times))); if (!is.matrix(J)) J <- matrix(J, nrow = length(times))
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0)); H <- exp(v); S <- exp(-H)
    data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)),
               cure = unname(if (cu$tp == 0) stats::plogis(d$a[i]) else exp(-exp(d$a[i]))), row.names = NULL)
  })
  do.call(rbind, out)
}

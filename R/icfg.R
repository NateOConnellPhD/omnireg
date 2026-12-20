# ---------------------------------------------------------------------------------------------
# Fine-Gray (proportional subdistribution hazards) regression for interval-censored competing risks:
# reg(Surv(left, right, type = "interval2") ~ x, data, family = fine_gray(cause, event = ~ type)).
# The nonparametric maximum likelihood estimator of Mao, Lin and Zeng (2017), with profile-likelihood standard
# errors (Zeng, Mao and Lin 2016). Engine: src/icfg.cpp.
# ---------------------------------------------------------------------------------------------

fit_icfg <- function(formula, data, family, weights, contrasts, control, cl, env) {
  if (is.null(family$event)) stop("fine_gray() with interval-censored data: give event = ~ variable, the cause of each observed event")
  ss <- split_specials(formula)
  if (length(ss$specials$strata) || length(find_bars(formula))) stop("fine_gray() with interval-censored data: no strata or random effects")
  d <- as.data.frame(data)
  yv <- eval(formula[[2]], d, env)
  if (!inherits(yv, "Surv")) stop("fine_gray(): the response must be Surv(left, right, type = \"interval2\")")
  ty <- attr(yv, "type")
  if (ty == "interval") {
    L <- as.numeric(yv[, 1]); R <- as.numeric(yv[, 2]); st <- as.integer(yv[, 3])
    # survival's codes: 0 right-censored at L, 1 exact at L, 2 left-censored at L, 3 interval (L, R]
    R <- ifelse(st == 0, Inf, ifelse(st == 1, L, ifelse(st == 2, L, R))); L <- ifelse(st == 2, 0, L)
  } else if (ty %in% c("right", "mright")) {
    L <- as.numeric(yv[, 1]); R <- ifelse(as.integer(yv[, 2]) > 0, L, Inf)
  } else stop("fine_gray() with interval censoring: Surv(left, right, type = \"interval2\") or Surv(time, status)")
  ev <- eval(family$event[[length(family$event)]], d, env)
  ev <- if (is.factor(ev)) as.character(ev) else as.character(ev)
  w0 <- if (is.null(weights)) rep(1, nrow(d)) else as.numeric(weights)
  tt <- stats::delete.response(stats::terms(ss$formula %||% formula))
  mfx <- stats::model.frame(tt, d, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mfx, contrasts.arg = contrasts); X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  evd <- is.finite(R)
  ok <- !is.na(L) & !is.na(w0) & stats::complete.cases(X) & (!evd | !is.na(ev))
  rows <- which(ok); L <- pmax(L[rows], 0); R <- R[rows]; ev <- ev[rows]; X <- X[rows, , drop = FALSE]; w <- w0[rows]; evd <- evd[rows]
  if (any(evd & R < L)) stop("fine_gray(): right end before left end")
  if (any(evd & R <= 0)) stop("fine_gray(): an event at or before time 0")
  causes <- sort(unique(ev[evd])); K <- length(causes)
  cause <- as.character(family$cause)
  if (!cause %in% causes) stop("fine_gray(): cause '", cause, "' has no observed event")
  if (K < 1) stop("fine_gray(): no events")
  n <- length(rows); p <- ncol(X)
  type <- ifelse(evd, match(ev, causes), 0L)
  exact <- evd & L == R
  # cause k's masses at the right ends of its events; Lambda_k(L) sums the masses at or before L (before t for an
  # exact time t)
  supp <- lapply(seq_len(K), function(k) sort(unique(R[type == k])))
  mk <- vapply(supp, length, 0L); off <- c(0L, cumsum(mk)); nm <- off[K + 1L]
  LI <- vapply(seq_len(K), function(k) ifelse(exact, findInterval(L, supp[[k]], left.open = TRUE), findInterval(L, supp[[k]])) - 1L, integer(n))
  if (!is.matrix(LI)) LI <- matrix(LI, n, K)
  RI <- ifelse(evd, mapply(function(r, k) if (k > 0) match(r, supp[[k]]) - 1L else -1L, R, type), -1L)
  ib <- nm + seq_len(K * p)
  ctrl <- utils::modifyList(list(maxit = 500L, tol = 1e-10, cap = 1e8), control)
  storage.mode(LI) <- "integer"
  evalf <- function(par, hess = TRUE) icfg_eval(par, X, as.integer(type), LI, as.integer(RI), as.integer(mk), w, hess)
  # projected Levenberg-Marquardt Newton: masses >= 0 (zero off their support), coefficients free or held. The
  # log-likelihood is not concave (the event-free term log(sum_k exp(-h_k) - (K - 1)) has a saddle for K > 1), so the
  # curvature is the absolute-eigenvalue form of -H, damped by mu diag(.) with mu adapted between iterations.
  maximize <- function(par, free_beta = TRUE, mu = 1e-4) {
    e0 <- evalf(par); sh <- 0
    while (!is.finite(e0$loglik) && sh < 60) { par[seq_len(nm)] <- par[seq_len(nm)] * 0.7; e0 <- evalf(par); sh <- sh + 1 }
    if (!is.finite(e0$loglik)) stop("fine_gray(): infeasible start")
    conv <- FALSE; massj <- seq_len(nm); small <- 0L
    for (it in seq_len(ctrl$maxit)) {
      g <- e0$grad; H <- e0$H
      pgr <- par - c(pmin(pmax(par[massj] + g[massj], 0), ctrl$cap), par[ib] + g[ib]); if (!free_beta) pgr[ib] <- 0
      eps <- min(1e-6, sqrt(sum(pgr^2)))
      bound <- massj[(par[massj] <= eps & g[massj] <= 0) | (par[massj] >= ctrl$cap & g[massj] >= 0)]
      par[bound][par[bound] <= eps] <- 0
      free <- c(setdiff(massj, bound), if (free_beta) ib)
      A <- -H[free, free, drop = FALSE]; A <- (A + t(A)) / 2; gf <- g[free]
      if (is.null(tryCatch(chol(A), error = function(e) NULL))) {
        ee <- eigen(A, symmetric = TRUE); ev2 <- pmax(abs(ee$values), 1e-12 * max(1, abs(ee$values)))
        A <- ee$vectors %*% (ev2 * t(ee$vectors)) }
      dA <- pmax(diag(A), 1e-12 * max(diag(A)))
      acc <- FALSE
      for (k in 1:40) {
        ch <- tryCatch(chol(A + diag(mu * dA, length(free))), error = function(e) NULL)
        if (!is.null(ch)) {
          dlt <- drop(backsolve(ch, forwardsolve(t(ch), gf)))
          np_ <- par; np_[free] <- par[free] + dlt; np_[massj] <- pmin(pmax(np_[massj], 0), ctrl$cap)
          e1 <- evalf(np_, FALSE)
          if (is.finite(e1$loglik) && e1$loglik > e0$loglik - 1e-12 * abs(e0$loglik)) { acc <- TRUE; break }
        }
        mu <- mu * 4
      }
      if (isTRUE(getOption("omnireg.icfg.trace"))) cat(sprintf("it %d ll %.10f mu %.3g free %d beta %s\n", it, e0$loglik, mu, length(free), paste(signif(par[ib], 4), collapse = " ")))
      if (!acc) { conv <- max(abs(pgr)) < 1e-6 * max(1, abs(e0$loglik)); break }
      chg <- max(abs(np_ - par) / (1 + abs(par))); gain <- e1$loglik - e0$loglik
      par <- np_; e0 <- evalf(par); mu <- max(mu / 5, 1e-12)
      small <- if (gain < 1e-11 * (1 + abs(e0$loglik))) small + 1L else 0L
      if (chg < ctrl$tol || small >= 3L) { conv <- TRUE; break }
    }
    list(par = par, loglik = e0$loglik, converged = conv, iterations = it, grad = e0$grad)
  }
  # start: coefficients 0, masses spread so each cause's incidence reaches 90% of its observed share
  par0 <- numeric(nm + K * p)
  for (k in seq_len(K)) { pk <- 0.9 * sum(w[type == k]) / sum(w); par0[off[k] + seq_len(mk[k])] <- -log(1 - pk) / mk[k] }
  fit <- maximize(maximize(par0, free_beta = FALSE)$par)
  if (!fit$converged) warning("fine_gray(): the maximization did not reach its tolerance")
  par <- fit$par
  bmat <- matrix(par[ib], p, K, dimnames = list(colnames(X), causes))
  # profile-likelihood information (Zeng, Mao and Lin 2016)
  V <- matrix(NA_real_, K * p, K * p)
  if (p && !identical(family$vcov, "none")) {
    # the profile score is the score in beta at the profiled masses (envelope theorem); its central differences give
    # the profile information with 2 K p profile maximizations
    ps <- function(b) { pp <- par; pp[ib] <- b; mx <- maximize(pp, free_beta = FALSE); evalf(mx$par, FALSE)$grad[ib] }
    sdx <- apply(X, 2, stats::sd); sdx[!(sdx > 0)] <- 1
    h <- rep(5 / sqrt(sum(w)) / sdx, K); b0 <- par[ib]; q <- K * p; Hp <- matrix(0, q, q)
    for (j in seq_len(q)) { e <- replace(numeric(q), j, h[j]); Hp[, j] <- (ps(b0 + e) - ps(b0 - e)) / (2 * h[j]) }
    Hp <- (Hp + t(Hp)) / 2
    if (isTRUE(family$vcov_check)) {
      pl <- function(b) { pp <- par; pp[ib] <- b; maximize(pp, free_beta = FALSE)$loglik }; f0 <- fit$loglik; H2 <- matrix(0, q, q)
      for (j in seq_len(q)) { e <- replace(numeric(q), j, h[j]); H2[j, j] <- (pl(b0 + e) - 2 * f0 + pl(b0 - e)) / h[j]^2 }
      if (q > 1) for (j in 1:(q - 1)) for (k in (j + 1):q) { ej <- replace(numeric(q), j, h[j]); ek <- replace(numeric(q), k, h[k])
        H2[j, k] <- H2[k, j] <- (pl(b0 + ej + ek) - pl(b0 + ej - ek) - pl(b0 - ej + ek) + pl(b0 - ej - ek)) / (4 * h[j] * h[k]) }
      attr(Hp, "second_differences") <- H2
    }
    V <- tryCatch(solve(-Hp), error = function(e) pinv(-Hp))
  }
  nmV <- paste0(rep(causes, each = p), ":", rep(colnames(X), K)); dimnames(V) <- list(nmV, nmV)
  grid <- sort(unique(unlist(supp)))
  Lam <- vapply(seq_len(K), function(k) c(0, cumsum(par[off[k] + seq_len(mk[k])]))[findInterval(grid, supp[[k]]) + 1L], numeric(length(grid)))
  if (!is.matrix(Lam)) Lam <- matrix(Lam, length(grid), K)
  colnames(Lam) <- causes
  kc <- match(cause, causes); ic <- (kc - 1) * p + seq_len(p)
  Vc <- V[ic, ic, drop = FALSE]; dimnames(Vc) <- list(colnames(X), colnames(X))
  out <- list(call = cl, formula = formula, cause = cause, causes = causes, beta = stats::setNames(bmat[, kc], colnames(X)), coef_all = bmat,
              vcov = Vc, vcov_all = V, loglik = fit$loglik, n = n, events = table(factor(ev[evd], levels = causes)),
              time = grid, cumhaz = Lam, converged = fit$converged, iterations = fit$iterations,
              terms = tt, xlevels = stats::.getXlevels(tt, mfx), contrasts = attr(X, "contrasts"), X = X, weights = w,
              profile_info = if (exists("Hp")) Hp else NULL)
  class(out) <- "reg_icfg"
  out
}

#' @export
print.reg_icfg <- function(x, digits = 4, level = 0.95, ...) {
  cat("Proportional subdistribution hazards for interval-censored competing risks (NPMLE) [omnireg]\n")
  cat(sprintf("n = %d | events: %s | log-likelihood %.3f\n", x$n, paste(sprintf("%s %d", names(x$events), as.integer(x$events)), collapse = ", "), x$loglik))
  z <- stats::qnorm(1 - (1 - level) / 2); p <- nrow(x$coef_all)
  for (k in seq_along(x$causes)) {
    b <- x$coef_all[, k]; se <- sqrt(diag(x$vcov_all))[(k - 1) * p + seq_len(p)]
    cat(sprintf("\nCause %s%s (subdistribution hazard ratios; profile-likelihood SE; %g%% CI)\n", x$causes[k], if (x$causes[k] == x$cause) " (of interest)" else "", 100 * level))
    print(data.frame(coef = signif(b, digits), SE = signif(se, digits), HR = signif(exp(b), digits), Lower = signif(exp(b - z * se), digits),
                     Upper = signif(exp(b + z * se), digits), p = fmt_p(2 * stats::pnorm(-abs(b / se))), row.names = rownames(x$coef_all), check.names = FALSE))
  }
  invisible(x)
}
#' @export
summary.reg_icfg <- function(object, ...) object
#' @export
coef.reg_icfg <- function(object, cause = NULL, ...) {
  if (identical(cause, "all")) return(object$coef_all)
  if (!is.null(cause)) return(object$coef_all[, as.character(cause)])
  object$beta
}
#' @export
vcov.reg_icfg <- function(object, cause = NULL, ...) {
  if (identical(cause, "all")) return(object$vcov_all)
  if (is.null(cause)) return(object$vcov)
  k <- match(as.character(cause), object$causes); p <- nrow(object$coef_all); i <- (k - 1) * p + seq_len(p); object$vcov_all[i, i, drop = FALSE]
}
#' @export
logLik.reg_icfg <- function(object, ...) structure(object$loglik, df = length(object$coef_all), nobs = object$n, class = "logLik")
#' @export
nobs.reg_icfg <- function(object, ...) object$n

#' Cumulative incidence from an interval-censored Fine-Gray fit
#'
#' @param object a fit from `reg(Surv(l, r, type = "interval2") ~ x, data, family = fine_gray(cause, event = ~ e))`.
#' @param newdata data frame of covariate values (one curve per row).
#' @param times time points; default the grid of the estimate.
#' @param cause the cause whose cumulative incidence is returned (default the cause of interest).
#' @param ... unused.
#' @return A matrix of cumulative incidences, one row per row of `newdata`, one column per time.
#' @export
predict.reg_icfg <- function(object, newdata, times = object$time, cause = object$cause, ...) {
  mf <- stats::model.frame(object$terms, newdata, xlev = object$xlevels, na.action = stats::na.pass)
  X <- stats::model.matrix(object$terms, mf, contrasts.arg = object$contrasts); X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  k <- match(as.character(cause), object$causes)
  Lt <- c(0, object$cumhaz[, k])[findInterval(times, object$time) + 1L]
  eta <- drop(X %*% object$coef_all[, k])
  out <- 1 - exp(-outer(exp(eta), Lt)); colnames(out) <- format(times); out
}

# ---------------------------------------------------------------------------------------------
# Restricted mean survival time regression (Tian, Zhao and Wei 2014) and pseudo-observation regression
# (Andersen, Hansen and Klein 2004; Andersen and Perme 2010).
# ---------------------------------------------------------------------------------------------

#' Restricted mean survival time regression
#'
#' `reg(Surv(time, status) ~ x, data, family = rmst_reg(tau))` models the restricted mean survival time
#' E\[min(T, tau) | x\] directly (Tian, Zhao and Wei 2014): g(E\[min(T, tau) | x\]) = x'beta with g the identity
#' (differences in mean time) or log (ratios). The estimating equation weights each subject whose restricted time
#' is observed (an event before tau, or follow-up reaching tau) by the inverse of the Kaplan-Meier estimate of the
#' censoring distribution at that time. Standard errors are the sandwich of the estimating equation's influence
#' functions including the term for the estimated censoring distribution (so they are not conservative).
#' Right-censored data; case weights.
#' @param tau restriction time
#' @param link "identity" or "log"
#' @export
rmst_reg <- function(tau, link = c("identity", "log")) {
  if (missing(tau) || !is.numeric(tau) || length(tau) != 1 || !(tau > 0)) stop("rmst_reg(): give tau > 0")
  structure(list(family = "rmst_reg", link = match.arg(link), tau = tau), class = "family")
}

# censoring Kaplan-Meier at each subject's left limit and the pieces of its influence (deaths before
# censorings at tied times)
cens_km <- function(y, d, w) {
  o <- order(y); ys <- y[o]; ds <- d[o]; ws <- w[o]
  ut <- unique(ys); g <- match(ys, ut)
  R <- rev(cumsum(rev(rowsum(ws, g, reorder = FALSE)[, 1])))       # weight at risk (y >= u)
  dN <- rowsum(ws * ds, g, reorder = FALSE)[, 1]; dC <- rowsum(ws * (1 - ds), g, reorder = FALSE)[, 1]
  RC <- R - dN                                                    # at risk of censoring: deaths at u leave first
  h <- ifelse(RC > 0, dC / RC, 0)
  G <- cumprod(1 - h)                                             # G(u)
  list(ut = ut, G = G, Gm = c(1, G[-length(G)]), RC = RC, dC = dC, h = h)
}

fit_rmstreg <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("rmst_reg(): random effects are not available")
  sv <- surv_parts(mf$yr)
  if (any(is.finite(sv$start))) stop("rmst_reg(): right-censored Surv(time, status) data")
  n <- mf$n; tau <- family$tau; y <- sv$stop; d <- sv$status
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights)
  off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  X <- mf$X; p <- ncol(X)
  yt <- pmin(y, tau); obs <- d == 1 | y >= tau
  ck <- cens_km(y, d, w)
  Gm_i <- ck$Gm[findInterval(yt, ck$ut, left.open = TRUE) + 1L]  # G at the left limit of min(y, tau)
  Gm_i[findInterval(yt, ck$ut, left.open = TRUE) == 0] <- 1
  ipcw <- ifelse(obs, 1 / Gm_i, 0)
  if (any(obs & !is.finite(ipcw))) stop("rmst_reg(): the censoring distribution reaches zero before tau; choose a smaller tau")
  a <- w * ipcw
  lk <- stats::make.link(family$link)
  # estimating equation sum a_i x_i (yt_i - g^-1(eta_i)) = 0
  beta <- if (family$link == "identity") stats::.lm.fit(X * sqrt(a), (yt - off) * sqrt(a))$coefficients else {
    b <- stats::.lm.fit(X * sqrt(a), (log(pmax(yt, 1e-8 * tau)) - off) * sqrt(a))$coefficients
    for (it in 1:100) {
      eta <- drop(X %*% b) + off; mu <- exp(eta)
      U <- crossprod(X, a * (yt - mu)); A <- crossprod(X, X * (a * mu))
      st <- solve(A, U); b <- b + drop(st)
      if (max(abs(st)) < 1e-12 * (1 + max(abs(b)))) break
    }
    b }
  beta <- drop(beta); beta[is.na(beta)] <- 0
  eta <- drop(X %*% beta) + off; mu <- lk$linkinv(eta); dmu <- lk$mu.eta(eta)
  A <- crossprod(X, X * (a * dmu))
  # influence functions: e_i plus the censoring-martingale term int q(u) dM_C,i(u), q(u) = sum_k w_k e_k I(yt_k > u) / R_C(u)
  e <- X * (ipcw * (yt - mu))
  ok <- which(w * ipcw != 0)
  ord <- order(yt[ok]); yo <- yt[ok][ord]
  cs <- apply(e[ok, , drop = FALSE][ord, , drop = FALSE] * w[ok][ord], 2, function(v) rev(cumsum(rev(v))))
  if (!is.matrix(cs)) cs <- matrix(cs, nrow = length(ok))
  idx <- findInterval(ck$ut, yo) + 1L                                # first yt_k > u
  Qsum <- matrix(0, length(ck$ut), p); has <- idx <= length(yo); Qsum[has, ] <- cs[idx[has], , drop = FALSE]
  q <- Qsum / pmax(ck$RC, 1e-300)
  # compensator: sum over censoring times u < y_j of q(u) h(u), and at y_j when censored there (at risk of censoring)
  qh <- apply(q * ck$h, 2, cumsum); if (!is.matrix(qh)) qh <- matrix(qh, ncol = p)
  ji <- match(y, ck$ut)
  comp <- qh[ji, , drop = FALSE]                                     # through y_j inclusive
  # subjects dead at y_j are not at risk of censoring at y_j: remove that term for them
  comp[d == 1, ] <- comp[d == 1, , drop = FALSE] - (q * ck$h)[ji[d == 1], , drop = FALSE]
  jump <- q[ji, , drop = FALSE] * (1 - d)
  psi <- e + jump - comp
  B <- crossprod(psi, psi * w)
  Ai <- solve(A); V <- Ai %*% B %*% Ai
  cn <- colnames(X); names(beta) <- cn; dimnames(V) <- list(cn, cn)
  fam <- list(family = "rmst_reg", link = family$link, code = -9L, linkfun = lk$linkfun, linkinv = lk$linkinv, mu.eta = lk$mu.eta,
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  out <- list(call = cl, formula = formula, family = fam, type = "rmst_reg", beta = beta, vcov = V, sigma = 1,
              rmst_reg = list(tau = tau, nobs_used = sum(obs), ipcw = ipcw, influence = psi %*% Ai),
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = NA_real_, deviance = NA_real_, npar = p,
              nobs = n, ngrps = integer(0), y = mf$yr, weights = mf$weights, offset = mf$offset, X = X, eta = eta, eta_fixed = eta, fitted = mu,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = 0L, message = "", cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

#' Pseudo-observation regression for survival, restricted mean survival, cumulative incidence and time lost
#'
#' `reg(Surv(time, status) ~ x, data, family = pseudo_reg("survival", times = c(1, 2, 3)))` replaces each subject's
#' outcome by its jackknife pseudo-observation of the Kaplan-Meier estimate (Andersen, Hansen and Klein 2004):
#' n S(t) - (n - 1) S_(-i)(t), at each time, or of the restricted mean (the integral of S from 0 to tau) with
#' `pseudo_reg("rmst", tau =)`. With competing risks, `Surv(time, cause)` (a factor whose first level is censoring)
#' and `pseudo_reg("cif", times, cause =)` use the Aalen-Johansen cumulative incidence of the cause (Andersen, Klein and
#' Rosthoj 2003; Klein and Andersen 2005), and `pseudo_reg("rmtl", tau =, cause =)` the restricted mean time lost to
#' the cause (the integral of its cumulative incidence to tau; Andersen 2013). The leave-one-out estimators are exact
#' closed forms in O(n log n).
#' The pseudo-observations are fitted by a GEE with independence working correlation over subjects (robust
#' standard errors), with a separate intercept per time when several times are given. Links: "cloglog" (default
#' for survival: proportional hazards at the times), "logit", "log", "identity"; for the restricted mean
#' "identity" (default) or "log". The leave-one-out estimates for all subjects take O(n log n) in all.
#' @param type "survival", "rmst", "cif" or "rmtl"
#' @param times time points (survival, cif)
#' @param tau restriction time (rmst, rmtl)
#' @param cause the cause of interest (cif, rmtl): a level of the status factor
#' @param link link function of the mean model
#' @export
pseudo_reg <- function(type = c("survival", "rmst", "cif", "rmtl"), times = NULL, tau = NULL, link = NULL, cause = NULL) {
  type <- match.arg(type)
  if (type %in% c("survival", "cif") && (is.null(times) || !all(times > 0))) stop("pseudo_reg('", type, "'): give times > 0")
  if (type %in% c("rmst", "rmtl") && (is.null(tau) || length(tau) != 1 || !(tau > 0))) stop("pseudo_reg('", type, "'): give tau > 0")
  if (type %in% c("cif", "rmtl") && (is.null(cause) || length(cause) != 1)) stop("pseudo_reg('", type, "'): give the cause of interest")
  if (is.null(link)) link <- switch(type, survival = "cloglog", cif = "cloglog", "identity")
  structure(list(family = "pseudo", type = type, times = sort(times), tau = tau, link = link, cause = cause), class = "family")
}

# pseudo-observations of the Aalen-Johansen cumulative incidence of a cause at times, or of the restricted mean
# time lost to that cause up to tau
aj_pseudo <- function(time, state, cause, times = numeric(0), tau = NULL) {
  n <- length(time)
  r <- aj_jackknife_cpp(as.numeric(time), as.integer(state), as.integer(cause), as.numeric(times), if (is.null(tau)) max(time) else tau)
  list(surv = if (length(times)) n * matrix(r$cif_full, n, length(times), byrow = TRUE) - (n - 1) * r$cif else NULL,
       rmst = if (!is.null(tau)) n * r$rmtl_full - (n - 1) * r$rmtl else NULL)
}

# pseudo-observations of the Kaplan-Meier survival at times, or of the restricted mean to tau
km_pseudo <- function(time, status, times = numeric(0), tau = NULL) {
  n <- length(time)
  r <- km_jackknife_cpp(as.numeric(time), as.integer(status), as.numeric(times), if (is.null(tau)) max(time) else tau)
  list(surv = if (length(times)) n * matrix(r$surv_full, n, length(times), byrow = TRUE) - (n - 1) * r$surv else NULL,
       rmst = if (!is.null(tau)) n * r$rmst_full - (n - 1) * r$rmst else NULL)
}

fit_pseudo <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  if (!is.null(weights)) stop("pseudo_reg(): case weights are not available (the jackknife is over subjects)")
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = NULL, offset = offset, contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("pseudo_reg(): random effects are not available")
  n <- mf$n; yr <- mf$yr; cr <- family$type %in% c("cif", "rmtl")
  if (cr) {
    if (!inherits(yr, "Surv") || attr(yr, "type") != "mright") stop("pseudo_reg('", family$type, "'): the response is Surv(time, cause) with a factor cause whose first level is censoring")
    ci <- match(as.character(family$cause), attr(yr, "states"))
    if (is.na(ci)) stop("pseudo_reg(): cause '", family$cause, "' is not a level of the status (", paste(attr(yr, "states"), collapse = ", "), ")")
    yr <- unclass(yr)
    pv <- aj_pseudo(yr[, "time"], yr[, "status"], ci, if (family$type == "cif") family$times else numeric(0), family$tau)
  } else {
    sv <- surv_parts(yr)
    if (any(is.finite(sv$start))) stop("pseudo_reg(): right-censored Surv(time, status) data")
    pv <- km_pseudo(sv$stop, sv$status, if (family$type == "survival") family$times else numeric(0), family$tau)
  }
  timed <- family$type %in% c("survival", "cif")
  d0 <- data[mf$rows, , drop = FALSE]
  rhs <- formula[[3]]
  if (!timed || length(family$times) == 1) {
    d0$.pseudo <- if (!timed) pv$rmst else pv$surv[, 1]; d0$.pid <- seq_len(n)
    f2 <- stats::as.formula(call("~", as.name(".pseudo"), rhs), env = environment(formula))
  } else {
    m <- length(family$times)
    d0 <- d0[rep(seq_len(n), each = m), , drop = FALSE]
    d0$.pseudo <- as.vector(t(pv$surv)); d0$.pid <- rep(seq_len(n), each = m)
    d0$.time <- factor(rep(family$times, n), levels = family$times)
    f2 <- stats::as.formula(call("~", as.name(".pseudo"), call("+", as.name(".time"), rhs)), env = environment(formula))
    f2 <- stats::update(f2, . ~ . - 1)
  }
  fam <- stats::gaussian(); lk <- stats::make.link(family$link)
  fam$link <- family$link; fam$linkfun <- lk$linkfun; fam$linkinv <- lk$linkinv; fam$mu.eta <- lk$mu.eta; fam$valideta <- function(eta) TRUE
  fam$initialize <- if (family$link %in% c("cloglog", "logit")) quote({ n <- rep.int(1, nobs); mustart <- pmin(pmax(y, 0.02), 0.98) })
                    else if (family$link == "log") quote({ n <- rep.int(1, nobs); mustart <- pmax(y, 0.02 * mean(abs(y))) })
                    else quote({ n <- rep.int(1, nobs); mustart <- y })
  off <- if (is.null(offset)) NULL else rep(offset[mf$rows], each = if (timed) length(family$times) else 1)
  fit <- fit_gee(f2, d0, fam, NULL, off, d0$.pid, NULL, "independence", 1L, NULL, FALSE, 1, control, contrasts, cl, env)
  if (timed && length(family$times) > 1) fit <- rename_coefs(fit, c(".time" = "time="))
  fit$pseudo <- list(type = family$type, times = family$times, tau = family$tau, link = family$link, cause = family$cause, values = pv)
  fit$formula <- formula
  fit
}

#' Additive hazards regression (Lin and Ying 1994)
#'
#' `reg(Surv(time, status) ~ x, data, family = addhaz())` fits the semiparametric additive hazards model
#' lambda(t | x) = lambda0(t) + x'beta: covariates add to the hazard (risk differences per unit time) instead of
#' multiplying it. The estimator is in closed form (Lin and Ying 1994), with an unspecified baseline; standard
#' errors are robust (sandwich of the estimating-function residuals) by default, or model-based. Right-censored
#' and counting-process (delayed entry, time-varying covariates) data. The cumulative baseline hazard is returned.
#' timereg's `aalen()` with `const()` terms fits the same model.
#' @param vcov "robust" (default) or "model"
#' @export
addhaz <- function(vcov = c("robust", "model")) structure(list(family = "addhaz", link = "identity", vcov = match.arg(vcov)), class = "family")

fit_addhaz <- function(formula, data, family, weights, offset, contrasts, control, cl, env) {
  if (!is.null(weights)) stop("addhaz(): case weights are not available")
  if (!is.null(offset)) stop("addhaz(): offsets are not available")
  mf <- build_frame(formula, data, family_info(stats::gaussian()), contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("addhaz(): random effects are not available")
  sv <- surv_parts(mf$yr); n <- mf$n
  en <- sv$start; en[!is.finite(en)] <- 0
  if (any(sv$stop <= 0)) stop("addhaz(): times must be positive")
  X <- mf$X; asg <- mf$assign; ic <- which(colnames(X) == "(Intercept)")
  if (length(ic)) { X <- X[, -ic, drop = FALSE]; asg <- asg[-ic] }
  p <- ncol(X); if (!p) stop("addhaz(): give at least one covariate")
  r <- lin_ying_cpp(as.numeric(en), as.numeric(sv$stop), as.integer(sv$status), X)
  Ai <- solve(r$A)
  Vm <- Ai %*% r$B %*% Ai; Vr <- Ai %*% crossprod(r$W) %*% Ai
  cn <- colnames(X); beta <- stats::setNames(drop(r$beta), cn)
  dimnames(Vm) <- dimnames(Vr) <- list(cn, cn)
  eta <- drop(X %*% beta)
  fam <- list(family = "addhaz", link = "identity", code = -10L, linkfun = identity, linkinv = identity, mu.eta = function(e) rep(1, length(e)),
              ordinal = FALSE, jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  out <- list(call = cl, formula = formula, family = fam, type = "addhaz", beta = beta, vcov = if (family$vcov == "robust") Vr else Vm, sigma = 1,
              addhaz = list(V = list(robust = Vr, model = Vm), basehaz = data.frame(time = r$time, cumhaz = r$cumhaz), nevent = sum(sv$status)),
              varcor = list(), ranef = list(), psi = list(), REML = FALSE, logLik = NA_real_, deviance = NA_real_, npar = p,
              nobs = n, ngrps = integer(0), y = mf$yr, weights = NULL, offset = NULL, X = X, eta = eta, eta_fixed = eta, fitted = eta,
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = asg, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, thresholds = NULL, extra = numeric(0),
              convergence = 0L, message = "", cache = new.env(parent = emptyenv()))
  attr(out$X, "assign") <- asg
  class(out) <- "regfit"
  out
}

#' Aalen's nonparametric additive hazards model
#'
#' `reg(Surv(time, status) ~ x, data, family = aalen_reg())` fits lambda(t | x) = b0(t) + x'b(t) with every coefficient
#' an unspecified function of time (Aalen 1989): the estimates are the cumulative coefficients
#' \eqn{B(t) = \int_0^t b(s) ds}, a step function with steps \eqn{(X'Y X)^{-1} X' dN} at the event times, where the rows
#' of X are the subjects at risk. Variances: model-based (Aalen's, \eqn{\sum X^- \mathrm{diag}(dN) X^{-\prime}}) and
#' robust (from each subject's martingale-residual process), with pointwise intervals. Right-censored or
#' counting-process (delayed entry) data with time-fixed covariates; the estimates stop at the last event time where
#' the at-risk design has full rank. One sweep over the sorted entry and exit times maintains \eqn{X'Y X}; each event
#' time costs a factorization of a p x p matrix and the subjects at risk. Equal to timereg's `aalen()`.
#' `coef(fit, times)` gives B at times; `plot(fit)` the cumulative coefficients with bands. For constant effects use
#' [addhaz()].
#' @param vcov "robust" (default) or "model": which variance gives the reported intervals
#' @export
aalen_reg <- function(vcov = c("robust", "model")) structure(list(family = "aalen", link = "identity", vcov = match.arg(vcov)), class = "family")

fit_aalen <- function(formula, data, family, contrasts, cl) {
  mf <- build_frame(formula, data, family_info(stats::gaussian()), contrasts = contrasts, env = environment(formula))
  if (length(mf$re)) stop("aalen_reg(): random effects are not available")
  sv <- surv_parts(mf$yr); en <- sv$start; en[!is.finite(en)] <- -Inf
  r <- aalen_np_cpp(as.numeric(en), as.numeric(sv$stop), as.integer(sv$status), mf$X, seq_len(mf$n) - 1L, mf$n)
  cn <- colnames(mf$X); B <- r$B; dimnames(B) <- list(NULL, cn); V <- r$var; R <- r$robvar; dimnames(V) <- dimnames(R) <- dimnames(B)
  if (r$kmax < length(unique(sv$stop[sv$status == 1]))) warning("aalen_reg(): the at-risk design loses rank after time ", format(max(r$time)), "; estimates stop there", call. = FALSE)
  structure(list(call = cl, formula = formula, type = "aalen", time = r$time, cum = B, var = V, robvar = R, vcov_type = family$vcov,
                 nobs = mf$n, nevent = sum(sv$status)), class = "reg_aalen")
}

#' @export
coef.reg_aalen <- function(object, times = NULL, ...) {
  if (is.null(times)) return(cbind(time = object$time, object$cum))
  k <- findInterval(times, object$time); out <- matrix(0, length(times), ncol(object$cum), dimnames = list(NULL, colnames(object$cum)))
  out[k > 0, ] <- object$cum[k[k > 0], , drop = FALSE]; cbind(time = times, out)
}

#' @export
print.reg_aalen <- function(x, digits = 4, level = 0.95, ...) {
  cat(sprintf("Aalen additive hazards model: %d subjects, %d events; cumulative coefficients B(t)\n", x$nobs, x$nevent))
  qt <- stats::quantile(x$time, c(0.25, 0.5, 0.75, 1), type = 1); k <- match(qt, x$time); z <- stats::qnorm(1 - (1 - level) / 2)
  se <- sqrt(if (x$vcov_type == "robust") x$robvar else x$var)
  for (j in seq_len(ncol(x$cum))) {
    cat("\n", colnames(x$cum)[j], ":\n", sep = "")
    print(data.frame(time = signif(qt, digits), B = signif(x$cum[k, j], digits), se = signif(se[k, j], digits),
                     lower = signif(x$cum[k, j] - z * se[k, j], digits), upper = signif(x$cum[k, j] + z * se[k, j], digits)), row.names = FALSE)
  }
  invisible(x)
}

#' @export
plot.reg_aalen <- function(x, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(if (x$vcov_type == "robust") x$robvar else x$var)
  df <- do.call(rbind, lapply(seq_len(ncol(x$cum)), function(j) data.frame(term = colnames(x$cum)[j], time = c(0, x$time), B = c(0, x$cum[, j]),
    lo = c(0, x$cum[, j] - z * se[, j]), hi = c(0, x$cum[, j] + z * se[, j]))))
  ggplot2::ggplot(df, ggplot2::aes(.data$time, .data$B)) + ggplot2::geom_step() +
    ggplot2::geom_step(ggplot2::aes(y = .data$lo), linetype = 2) + ggplot2::geom_step(ggplot2::aes(y = .data$hi), linetype = 2) +
    ggplot2::facet_wrap(~term, scales = "free_y") + ggplot2::labs(y = "cumulative coefficient B(t)") + ggplot2::theme_minimal()
}

#' Mean cumulative function of recurrent events
#'
#' The expected number of events per subject by time t, \eqn{\mu(t) = \sum_{t_k \le t} d_k / Y_k} (Nelson 1988), with
#' each subject at risk over its observation windows (counting-process rows `Surv(start, stop, event)`, several per
#' subject, or one row `Surv(stop, event)` per event gap), for each group of the right-hand side, with the robust
#' variance of Lawless and Nadeau (1995) (each subject's residual process summed over its rows), pointwise intervals on
#' the log scale, and each group's difference from the first. It is Aalen's additive model with an intercept only,
#' clustered by subject, computed by the same one-sweep engine as [aalen_reg()].
#' @param formula `Surv(start, stop, event) ~ group` (or `~ 1`)
#' @param data data frame
#' @param id name of the subject identifier
#' @param level confidence level
#' @return an object of class `"reg_mcf"` with the curves (`curves`) and differences (`differences`)
#' @examples
#' set.seed(1)
#' one <- function(i) {
#'   g <- i %% 2
#'   tt <- cumsum(rexp(6, 0.5 + 0.5 * g)); tt <- tt[tt < 5]
#'   data.frame(id = i, g = g, start = c(0, tt), stop = c(tt, 5),
#'              event = c(rep(1, length(tt)), 0))
#' }
#' d <- do.call(rbind, lapply(1:60, one))
#' reg_mcf(Surv(start, stop, event) ~ g, d, id = "id")
#' @export
reg_mcf <- function(formula, data, id, level = 0.95) {
  data <- as.data.frame(data); yr <- eval(formula[[2]], data, environment(formula)); sv <- surv_parts(yr)
  en <- sv$start; en[!is.finite(en)] <- 0
  grp <- if (length(all.vars(formula[[3]]))) interaction(lapply(all.vars(formula[[3]]), function(v) data[[v]]), drop = TRUE) else factor(rep("all", nrow(data)))
  ids <- data[[id]]; if (is.null(ids)) stop("reg_mcf(): no column '", id, "' in data")
  z <- stats::qnorm(1 - (1 - level) / 2)
  curves <- lapply(levels(grp), function(g) { i <- which(grp == g); cl <- as.integer(factor(ids[i])) - 1L
    r <- aalen_np_cpp(as.numeric(en[i]), as.numeric(sv$stop[i]), as.integer(sv$status[i]), matrix(1, length(i), 1), cl, max(cl) + 1L)
    mu <- r$B[, 1]; se <- sqrt(r$robvar[, 1])
    data.frame(group = g, time = r$time, mcf = mu, std.error = se, conf.low = mu * exp(-z * se / pmax(mu, 1e-300)), conf.high = mu * exp(z * se / pmax(mu, 1e-300))) })
  names(curves) <- levels(grp)
  diffs <- NULL
  if (length(curves) > 1) {
    tt <- sort(unique(unlist(lapply(curves, `[[`, "time"))))
    at <- function(cv, t) { k <- findInterval(t, cv$time); list(m = ifelse(k > 0, cv$mcf[pmax(k, 1)], 0), s = ifelse(k > 0, cv$std.error[pmax(k, 1)], 0)) }
    diffs <- do.call(rbind, lapply(names(curves)[-1], function(g) { a <- at(curves[[g]], tt); b <- at(curves[[1]], tt); dm <- a$m - b$m; ds <- sqrt(a$s^2 + b$s^2)
      data.frame(group = paste(g, "-", names(curves)[1]), time = tt, difference = dm, std.error = ds, conf.low = dm - z * ds, conf.high = dm + z * ds) }))
  }
  structure(list(curves = do.call(rbind, curves), differences = diffs, level = level, nsubjects = length(unique(ids)), nevents = sum(sv$status)), class = "reg_mcf")
}

#' @export
print.reg_mcf <- function(x, digits = 4, ...) {
  cat(sprintf("Mean cumulative function: %d subjects, %d events\n", x$nsubjects, x$nevents))
  for (g in unique(x$curves$group)) { cv <- x$curves[x$curves$group == g, ]; k <- match(stats::quantile(cv$time, c(0.25, 0.5, 0.75, 1), type = 1), cv$time)
    cat("\n", g, ":\n", sep = ""); out <- cv[k, -1]; out[] <- lapply(out, signif, digits); print(out, row.names = FALSE) }
  invisible(x)
}

#' @export
plot.reg_mcf <- function(x, ...) {
  ggplot2::ggplot(x$curves, ggplot2::aes(.data$time, .data$mcf, colour = .data$group)) + ggplot2::geom_step() +
    ggplot2::geom_step(ggplot2::aes(y = .data$conf.low), linetype = 2) + ggplot2::geom_step(ggplot2::aes(y = .data$conf.high), linetype = 2) +
    ggplot2::labs(y = "mean cumulative number of events", colour = NULL) + ggplot2::theme_minimal()
}

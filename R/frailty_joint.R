# ---------------------------------------------------------------------------------------------
# Gamma-frailty models with nonparametric baselines, fitted by maximizing the profile likelihood:
#  * reg_joint_frailty(): recurrent events and a terminal event sharing a frailty (Rondeau et al. 2007);
#  * nested gamma frailties, cox(frailty = "gamma") with (1 | cluster/subgroup) (Rondeau, Filleul and Joly 2006).
# For fixed Euclidean parameters the baseline jumps solve their stationarity equations (Breslow-type ratios with
# posterior frailty means), iterated to convergence with SQUAREM; the profile log-likelihood is then maximized by
# Newton's method with its gradient from the envelope theorem (posterior expectations of the complete-data scores)
# and its Hessian from central differences of that gradient, which is also the information for the standard errors
# (Murphy and van der Vaart 2000). Posterior integrals: adaptive Gauss-Hermite quadrature (src/frailty_em.cpp).
# ---------------------------------------------------------------------------------------------

# SQUAREM (Varadhan and Roland 2008) on a fixed-point map
squarem <- function(x, fp, tol = 1e-11, maxit = 2000L) {
  it <- 0L
  repeat {
    x1 <- fp(x); x2 <- fp(x1); it <- it + 2L
    if (any(!is.finite(x1)) || any(!is.finite(x2))) return(list(x = x, iterations = it, failed = TRUE))
    r <- x1 - x; v <- x2 - x1 - r
    if (max(abs(r)) < tol || it >= maxit) return(list(x = x2, iterations = it))
    a <- -sqrt(sum(r^2)) / sqrt(sum(v^2)); if (!is.finite(a)) return(list(x = x2, iterations = it))
    a <- min(-1, a); xn <- x - 2 * a * r + a^2 * v
    x3 <- tryCatch(fp(xn), error = function(e) NULL); it <- it + 1L
    x <- if (is.null(x3) || any(!is.finite(x3))) x2 else x3
  }
}

# Newton on a profile log-likelihood: Hessian from central differences of its gradient, backtracking
profile_newton <- function(pf, psi, lower = rep(-Inf, length(psi)), upper = rep(Inf, length(psi)), maxit = 100L, tol = 1e-8, h = 1e-5) {
  d <- length(psi); cur <- pf(psi)
  hessf <- function(psi) {
    H <- matrix(0, d, d)
    g0 <- NULL
    for (j in seq_len(d)) { e <- replace(numeric(d), j, h * max(1, abs(psi[j]))); gp <- pf(psi + e)$grad; gm <- pf(psi - e)$grad
      if (anyNA(gp) || anyNA(gm)) { if (is.null(g0)) g0 <- pf(psi)$grad; H[, j] <- if (anyNA(gp)) (g0 - gm) / e[j] else (gp - g0) / e[j] }
      else H[, j] <- (gp - gm) / (2 * e[j]) }
    (H + t(H)) / 2
  }
  conv <- FALSE
  for (it in seq_len(maxit)) {
    H <- hessf(psi); g <- cur$grad
    # coordinates on a bound with the gradient pointing out are held there (projected Newton)
    held <- (psi <= lower + 1e-12 & g < 0) | (psi >= upper - 1e-12 & g > 0) | lower == upper
    fr <- which(!held); step <- numeric(d)
    if (length(fr)) {
      ee <- eigen(-H[fr, fr, drop = FALSE], symmetric = TRUE); ev <- pmax(abs(ee$values), 1e-8 * max(1, abs(ee$values)))
      step[fr] <- drop(ee$vectors %*% (crossprod(ee$vectors, g[fr]) / ev))
    }
    t <- 1; ok <- FALSE
    for (k in 1:40) {
      np <- pmin(pmax(psi + t * step, lower), upper); nw <- pf(np)
      if (is.finite(nw$loglik) && nw$loglik >= cur$loglik - 1e-10 * abs(cur$loglik)) { ok <- TRUE; break }
      t <- t / 2
    }
    if (!ok) { conv <- max(abs(g[fr])) < 1e-4; break }
    chg <- max(abs(np - psi)); psi <- np; cur <- nw
    if (chg < tol) { conv <- TRUE; break }
  }
  list(psi = psi, fit = cur, H = hessf(psi), converged = conv, iterations = it)
}

#' Joint frailty model for recurrent events and a terminal event
#'
#' Fits the joint frailty model of Rondeau, Mathoulin-Pelissier, Jacqmin-Gadda, Brouste and Soubeyran (2007): given a
#' subject's frailty \eqn{u \sim} Gamma(mean 1, variance \eqn{\theta}), recurrent events occur with intensity
#' \eqn{u\, r_0(t) \exp(x'\beta)} and the terminal event with hazard \eqn{u^\gamma \lambda_0(t) \exp(z'\alpha)}, so
#' \eqn{\gamma} measures how the frailty that drives recurrences also drives the terminal event (\eqn{\gamma = 0}: the
#' terminal event is unrelated to it). Both baselines are nonparametric (step functions with jumps at the event
#' times), as in Liu, Wolfe and Huang (2004), and are profiled out: the estimates maximize the marginal likelihood.
#'
#' Data are in counting-process form, one row per at-risk interval of a subject (`Surv(start, stop, event)`, or
#' `Surv(stop, event)` with consecutive intervals), with the recurrent-event covariates on each row (they may change
#' between rows); the terminal indicator `death` is 1 on the subject's last row when the follow-up ended with the
#' terminal event, and the terminal-event covariates are taken from that row. Follow-up for the terminal event starts
#' at the subject's first start time (left truncation).
#'
#' The posterior integrals over the frailty use adaptive Gauss-Hermite quadrature on the log scale (`nAGQ` nodes; the
#' integrand is log-concave there), and closed forms when a subject has no terminal hazard or a fixed \eqn{\gamma} is
#' 0 or 1. Standard
#' errors come from the profile likelihood (central differences of the profile score; Murphy and van der Vaart 2000).
#' @section Lifecycle:
#' Experimental: validated against limiting cases (no frailty effect on the terminal event: the gamma-frailty Andersen-Gill and Cox models; the shared gamma frailty), numerical profile derivatives and simulation (coverage); the interface and some defaults may change.
#' @param formula `Surv(start, stop, event) ~ x` for the recurrent events
#' @param data data frame in counting-process form
#' @param terminal one-sided formula of the terminal-event covariates
#' @param id subject identifier (name of a column, or a vector)
#' @param death terminal-event indicator (name of a column, or a vector), 1 on the row where the terminal event occurs
#' @param gamma `NULL` to estimate \eqn{\gamma}, or a fixed value (1: the shared frailty model of Liu et al.)
#' @param nAGQ number of quadrature nodes
#' @param control list: `maxit`, `tol`
#' @return an object of class `"reg_jointfrailty"` with `coef`, `vcov`, `theta`, `gamma`, the baseline cumulative
#'   hazards and the posterior frailty means
#' @export
reg_joint_frailty <- function(formula, data, terminal = ~ 1, id, death, gamma = NULL, nAGQ = 50L, control = list()) {
  cl <- match.call(); data <- as.data.frame(data)
  getv <- function(v) if (is.character(v) && length(v) == 1) data[[v]] else v
  idv <- getv(id); dv <- getv(death)
  if (length(idv) != nrow(data) || length(dv) != nrow(data)) stop("reg_joint_frailty(): id and death need one value per row")
  yv <- eval(formula[[2]], data, environment(formula))
  if (!inherits(yv, "Surv")) stop("reg_joint_frailty(): the response must be Surv(start, stop, event)")
  o <- order(as.integer(factor(idv, levels = unique(idv))), if (attr(yv, "type") == "counting") yv[, 1] else yv[, 1])
  data <- data[o, , drop = FALSE]; yv <- yv[o]; idv <- idv[o]; dv <- dv[o]
  if (attr(yv, "type") == "counting") { st <- as.numeric(yv[, 1]); sp <- as.numeric(yv[, 2]); ev <- as.integer(yv[, 3]) }
  else { sp <- as.numeric(yv[, 1]); ev <- as.integer(yv[, 2]); st <- stats::ave(sp, idv, FUN = function(s) c(0, s[-length(s)])) }
  if (any(sp <= st)) stop("reg_joint_frailty(): each interval needs stop > start")
  tt <- stats::delete.response(stats::terms(formula)); X <- stats::model.matrix(tt, stats::model.frame(tt, data, na.action = stats::na.pass))
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  sid <- as.integer(factor(idv, levels = unique(idv))); n <- max(sid); last <- !duplicated(sid, fromLast = TRUE)
  ttz <- stats::terms(terminal); Zf <- stats::model.matrix(ttz, stats::model.frame(ttz, data[last, , drop = FALSE], na.action = stats::na.pass))
  Zf <- Zf[, colnames(Zf) != "(Intercept)", drop = FALSE]
  if (anyNA(X) || anyNA(Zf) || anyNA(sp) || anyNA(ev)) stop("reg_joint_frailty(): missing values")
  if (any(dv[!last] != 0)) stop("reg_joint_frailty(): the terminal indicator must be 0 except on a subject's last row")
  delta <- as.numeric(dv[last]); Ti <- sp[last]; entry <- as.numeric(tapply(st, sid, min))
  p <- ncol(X); q <- ncol(Zf); m <- as.numeric(rowsum(ev, sid))
  tR <- sort(unique(sp[ev == 1])); tD <- sort(unique(Ti[delta == 1]))
  if (!length(tR)) stop("reg_joint_frailty(): no recurrent events")
  dNR <- as.numeric(table(factor(sp[ev == 1], levels = tR))); dND <- if (length(tD)) as.numeric(table(factor(Ti[delta == 1], levels = tD))) else numeric(0)
  iR_st <- findInterval(st, tR); iR_sp <- findInterval(sp, tR)            # R0(start), R0(stop) indices
  iD_en <- findInterval(entry, tD); iD_T <- findInterval(Ti, tD)
  gh <- gh_normal(nAGQ); gz <- gh$z; gw <- gh$w
  ctrl <- utils::modifyList(list(maxit = 100L, tol = 1e-8), control)
  est_gamma <- is.null(gamma)
  sumX_ev <- colSums(X[ev == 1, , drop = FALSE]); sumZ_d <- colSums(Zf[delta == 1, , drop = FALSE])
  # one profile evaluation at psi = (beta, alpha, log theta, gamma); jumps warm-started
  jumps <- new.env(parent = emptyenv()); jumps$x <- log(c(dNR / n, if (length(tD)) dND / n))
  KR <- length(tR); KD <- length(tD)
  unpack <- function(psi) list(beta = psi[seq_len(p)], alpha = psi[p + seq_len(q)], theta = exp(psi[p + q + 1]),
                              gamma = if (est_gamma) psi[p + q + 2] else gamma)
  estep <- function(lj, pp) {
    dR <- exp(lj[seq_len(KR)]); dD <- exp(lj[KR + seq_len(KD)])
    R0 <- c(0, cumsum(dR)); L0 <- c(0, cumsum(dD))
    a <- exp(drop(X %*% pp$beta)); b <- exp(drop(Zf %*% pp$alpha))
    hr_row <- a * (R0[iR_sp + 1] - R0[iR_st + 1]); HR <- as.numeric(rowsum(hr_row, sid))
    HD <- b * (L0[iD_T + 1] - L0[iD_en + 1])
    e <- joint_estep(m, HR, delta, HD, rep(1, n), pp$theta, pp$gamma, gz, gw, !est_gamma)
    list(e = e, a = a, b = b, HR = HR, HD = HD, hr_row = hr_row, dR = dR, dD = dD)
  }
  fp_jumps <- function(lj, pp) {
    s <- estep(lj, pp)
    wr <- s$a * s$e$Eu[sid]                                 # each row's weight in the recurrent risk sets
    dif <- numeric(KR + 1); lo <- iR_st + 1; hi <- iR_sp + 1
    dif <- dif + tabulate_w(lo, wr, KR + 1) - tabulate_w(hi, wr, KR + 1)
    den <- cumsum(dif)[seq_len(KR)]
    out <- log(dNR / den)
    if (KD) { wd <- s$b * s$e$Eug; dif2 <- tabulate_w(iD_en + 1, wd, KD + 1) - tabulate_w(iD_T + 1, wd, KD + 1)
      out <- c(out, log(dND / cumsum(dif2)[seq_len(KD)])) }
    out
  }
  pf <- function(psi) {
    pp <- unpack(psi)
    sq <- suppressWarnings(squarem(jumps$x, function(lj) fp_jumps(lj, pp)))
    if (isTRUE(sq$failed)) return(list(loglik = -Inf, grad = rep(NA_real_, length(psi))))
    jumps$x <- sq$x
    s <- estep(sq$x, pp)
    ll <- s$e$loglik + sum(dNR * log(s$dR)) + (if (KD) sum(dND * log(s$dD)) else 0) + sum(sumX_ev * pp$beta) + sum(sumZ_d * pp$alpha)
    gb <- sumX_ev - colSums(X * (s$hr_row * s$e$Eu[sid]))
    ga <- sumZ_d - colSums(Zf * (s$HD * s$e$Eug))
    grad <- c(gb, ga, s$e$dtheta * pp$theta, if (est_gamma) s$e$dgamma)
    list(loglik = ll, grad = grad, s = s)
  }
  if (!is.null(ctrl$profile_at)) { r <- pf(ctrl$profile_at); return(list(loglik = r$loglik, grad = r$grad)) }   # internal: one profile evaluation
  psi0 <- c(numeric(p + q), log(0.5), if (est_gamma) 1)
  lo <- c(rep(-Inf, p + q), log(1e-6), if (est_gamma) -20); up <- c(rep(Inf, p + q), log(1e3), if (est_gamma) 20)
  nt <- profile_newton(pf, psi0, lo, up, maxit = ctrl$maxit, tol = ctrl$tol)
  if (!nt$converged) warning("reg_joint_frailty(): the profile likelihood maximization did not converge")
  fit <- pf(nt$psi); psi <- nt$psi
  V <- tryCatch(solve(-nt$H), error = function(e) pinv(-nt$H))
  nms <- c(colnames(X), paste0("terminal:", colnames(Zf)), "log(theta)", if (est_gamma) "gamma")
  dimnames(V) <- list(nms, nms); names(psi) <- nms
  out <- list(call = cl, coefficients = psi[seq_len(p + q)], beta = psi[seq_len(p)], alpha = psi[p + seq_len(q)],
              theta = unname(exp(psi[p + q + 1])), gamma = unname(if (est_gamma) psi[p + q + 2] else gamma), gamma_fixed = !est_gamma,
              vcov_all = V, vcov = V[seq_len(p + q), seq_len(p + q), drop = FALSE], loglik = fit$loglik,
              n = n, n_recurrent = sum(ev), n_terminal = sum(delta),
              baseline = list(recurrent = data.frame(time = tR, cumhaz = cumsum(fit$s$dR)),
                              terminal = if (KD) data.frame(time = tD, cumhaz = cumsum(fit$s$dD)) else NULL),
              frailty = stats::setNames(fit$s$e$Eu, unique(idv)), converged = nt$converged, iterations = nt$iterations)
  class(out) <- "reg_jointfrailty"
  out
}

# weighted counts: out[k] = sum of w over idx == k (idx in 1..K)
tabulate_w <- function(idx, w, K) { out <- numeric(K); s <- rowsum(w, idx); out[as.integer(rownames(s))] <- s; out }

#' @export
print.reg_jointfrailty <- function(x, digits = 4, level = 0.95, ...) {
  cat("Joint gamma frailty model for recurrent and terminal events (nonparametric baselines) [omnireg]\n")
  cat(sprintf("%d subjects | %d recurrent events | %d terminal events | log-likelihood %.3f\n", x$n, x$n_recurrent, x$n_terminal, x$loglik))
  z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(diag(x$vcov_all)); b <- c(x$coefficients)
  tab <- data.frame(coef = signif(b, digits), SE = signif(se[names(b)], digits), HR = signif(exp(b), digits),
                    Lower = signif(exp(b - z * se[names(b)]), digits), Upper = signif(exp(b + z * se[names(b)]), digits),
                    p = fmt_p(2 * stats::pnorm(-abs(b / se[names(b)]))), check.names = FALSE)
  cat(sprintf("\nRegression coefficients (profile-likelihood SE; %g%% CI)\n", 100 * level)); print(tab)
  lt <- log(x$theta); slt <- se["log(theta)"]
  cat(sprintf("\nFrailty variance theta = %.4g (%g%% CI %.4g to %.4g)\n", x$theta, 100 * level, exp(lt - z * slt), exp(lt + z * slt)))
  if (x$gamma_fixed) cat(sprintf("gamma fixed at %g\n", x$gamma))
  else cat(sprintf("gamma = %.4g (SE %.4g; %g%% CI %.4g to %.4g)\n", x$gamma, se["gamma"], 100 * level, x$gamma - z * se["gamma"], x$gamma + z * se["gamma"]))
  invisible(x)
}
#' @export
summary.reg_jointfrailty <- function(object, ...) object
#' @export
coef.reg_jointfrailty <- function(object, ...) object$coefficients
#' @export
vcov.reg_jointfrailty <- function(object, ...) object$vcov
#' @export
logLik.reg_jointfrailty <- function(object, ...) structure(object$loglik, df = nrow(object$vcov_all), nobs = object$n, class = "logLik")
#' @export
nobs.reg_jointfrailty <- function(object, ...) object$n

# Nested gamma frailties (Rondeau, Filleul and Joly 2006): hazard Z_i W_ij lambda0(t) exp(x'beta), Z ~ Gamma(1/alpha),
# W ~ Gamma(1/eta), both with mean 1; nonparametric baseline (Breslow), profile likelihood in (beta, log alpha, log eta).
fit_nested_gamma <- function(start, stop, status, X, outer, inner, offset, nlag = 50L, control = list(), cl = NULL, names_re = NULL) {
  if (!is.null(control$offset_check) && any(offset != 0)) stop("nested gamma frailty: offsets are not available")
  n <- length(stop); p <- ncol(X)
  # subgroups ordered within clusters
  og <- as.integer(factor(outer)); sg <- as.integer(factor(paste(og, inner)))
  ord_s <- order(tapply(og, sg, `[`, 1)); sg <- match(sg, ord_s)            # subgroup ids ordered by cluster
  J <- max(sg); clus_of_sub <- as.integer(tapply(og, sg, `[`, 1)); G <- max(og)
  cstart <- c(0L, cumsum(tabulate(clus_of_sub, G)))
  tau <- sort(unique(stop[status == 1])); K <- length(tau)
  if (!K) stop("nested gamma frailty: no events")
  dN <- as.numeric(table(factor(stop[status == 1], levels = tau)))
  i_st <- findInterval(start, tau); i_sp <- findInterval(stop, tau)
  d_sub <- as.numeric(rowsum(status, sg)); sumX_ev <- colSums(X[status == 1, , drop = FALSE])
  gh <- gh_normal(nlag)
  jumps <- new.env(parent = emptyenv()); jumps$x <- log(dN / n)
  estep <- function(lj, b, al, et) {
    dL <- exp(lj); L0 <- c(0, cumsum(dL)); eb <- exp(drop(X %*% b) + offset)
    h_row <- eb * (L0[i_sp + 1] - L0[i_st + 1]); H <- as.numeric(rowsum(h_row, sg))
    e <- nested_estep(as.integer(cstart), d_sub, H, al, et, gh$z, gh$w)
    list(e = e, eb = eb, h_row = h_row, dL = dL)
  }
  fp <- function(lj, b, al, et) {
    s <- estep(lj, b, al, et); wr <- s$eb * s$e$EZW[sg]
    den <- cumsum(tabulate_w(i_st + 1, wr, K + 1) - tabulate_w(i_sp + 1, wr, K + 1))[seq_len(K)]
    log(dN / den)
  }
  pf <- function(psi) {
    b <- psi[seq_len(p)]; al <- exp(psi[p + 1]); et <- exp(psi[p + 2])
    sq <- suppressWarnings(squarem(jumps$x, function(lj) fp(lj, b, al, et)))
    if (isTRUE(sq$failed)) return(list(loglik = -Inf, grad = rep(NA_real_, length(psi))))
    jumps$x <- sq$x
    s <- estep(sq$x, b, al, et)
    ll <- s$e$loglik + sum(dN * log(s$dL)) + sum(sumX_ev * b) + sum(status * offset)
    grad <- c(sumX_ev - colSums(X * (s$h_row * s$e$EZW[sg])), s$e$dalpha * al, s$e$deta * et)
    list(loglik = ll, grad = grad, s = s)
  }
  if (!is.null(control$profile_at)) { r <- pf(control$profile_at); return(list(loglik = r$loglik, grad = r$grad)) }
  psi0 <- c(numeric(p), log(0.3), log(0.3)); lo <- c(rep(-Inf, p), log(1e-6), log(1e-6)); up <- c(rep(Inf, p), log(50), log(50))
  if (!is.null(control$alpha_fixed)) { psi0[p + 1] <- lo[p + 1] <- up[p + 1] <- log(control$alpha_fixed) }   # internal: checks
  if (!is.null(control$eta_fixed)) { psi0[p + 2] <- lo[p + 2] <- up[p + 2] <- log(control$eta_fixed) }
  nt <- profile_newton(pf, psi0, lo, up, maxit = control$maxit %||% 100L)
  if (!nt$converged) warning("nested gamma frailty: the profile likelihood maximization did not converge")
  fit <- pf(nt$psi); psi <- nt$psi
  V <- tryCatch(solve(-nt$H), error = function(e) pinv(-nt$H))
  nms <- c(colnames(X), "log(alpha)", "log(eta)"); dimnames(V) <- list(nms, nms)
  out <- list(call = cl, coefficients = stats::setNames(psi[seq_len(p)], colnames(X)), vcov = V[seq_len(p), seq_len(p), drop = FALSE], vcov_all = V,
              alpha = unname(exp(psi[p + 1])), eta = unname(exp(psi[p + 2])), loglik = fit$loglik, n = n, events = sum(status), clusters = G, subgroups = J,
              groups = names_re, baseline = data.frame(time = tau, cumhaz = cumsum(fit$s$dL)), converged = nt$converged, iterations = nt$iterations)
  class(out) <- "reg_nestedfrailty"
  out
}

#' @export
print.reg_nestedfrailty <- function(x, digits = 4, level = 0.95, ...) {
  cat("Cox model with nested gamma frailties (nonparametric baseline) [omnireg]\n")
  cat(sprintf("n = %d | %d events | %d clusters, %d subgroups%s | log-likelihood %.3f\n", x$n, x$events, x$clusters, x$subgroups,
              if (length(x$groups)) sprintf(" (%s)", paste(x$groups, collapse = " / ")) else "", x$loglik))
  z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(diag(x$vcov)); b <- x$coefficients
  cat(sprintf("\nCoefficients (profile-likelihood SE; %g%% CI)\n", 100 * level))
  print(data.frame(coef = signif(b, digits), SE = signif(se, digits), HR = signif(exp(b), digits), Lower = signif(exp(b - z * se), digits),
                   Upper = signif(exp(b + z * se), digits), p = fmt_p(2 * stats::pnorm(-abs(b / se))), check.names = FALSE))
  sa <- sqrt(x$vcov_all["log(alpha)", "log(alpha)"]); se_ <- sqrt(x$vcov_all["log(eta)", "log(eta)"])
  cat(sprintf("\nCluster frailty variance alpha = %.4g (%g%% CI %.4g to %.4g)\nSubgroup frailty variance eta = %.4g (%g%% CI %.4g to %.4g)\n",
              x$alpha, 100 * level, x$alpha * exp(-z * sa), x$alpha * exp(z * sa), x$eta, 100 * level, x$eta * exp(-z * se_), x$eta * exp(z * se_)))
  invisible(x)
}
#' @export
summary.reg_nestedfrailty <- function(object, ...) object
#' @export
coef.reg_nestedfrailty <- function(object, ...) object$coefficients
#' @export
vcov.reg_nestedfrailty <- function(object, ...) object$vcov
#' @export
logLik.reg_nestedfrailty <- function(object, ...) structure(object$loglik, df = nrow(object$vcov_all), nobs = object$n, class = "logLik")
#' @export
nobs.reg_nestedfrailty <- function(object, ...) object$n

# ---------------------------------------------------------------------------------------------
# Survival models. Cox proportional hazards (partial likelihood, Breslow or Efron ties, strata,
# counting-process data, weights, offsets, cluster-robust covariance) with random effects through
# the Laplace approximation of the integrated partial likelihood (coxme's method); the C++ core is
# src/cox.cpp. Parametric accelerated failure time models and censored regression go through the
# likelihood engine as the families in aft().
# ---------------------------------------------------------------------------------------------

#' Cox proportional hazards models
#'
#' `reg(Surv(time, status) ~ x + strata(s) + (1 | g), data)` fits a Cox model; a `Surv()` response
#' with no family gives `cox()`. The baseline hazard is left unspecified and the coefficients
#' maximize the partial likelihood. Random-effects terms (frailties, random slopes, any covariance
#' structure) are integrated out by the Laplace approximation of the partial likelihood, as coxme.
#'
#' Formula specials: `strata(...)` gives each stratum its own baseline hazard; `cluster(id)` gives
#' cluster-robust (sandwich) standard errors. `Surv(start, stop, event)` counting-process data give
#' time-varying covariates and delayed entry.
#'
#' Tied event times: "efron" (default, as coxph) and "breslow" approximate the partial likelihood; "exact" is
#' the exact partial likelihood of the discrete-time model (Kalbfleisch and Prentice 1973; coxph's "exact"): at
#' each time the tied events against the risk set form one matched set, computed by the recursion for elementary
#' symmetric polynomials. With "exact", martingale and deviance residuals and survival curves use the Breslow
#' form at the exact estimate (as survival does); case weights, `cluster()` and random effects are not available.
#'
#' Time-transformed covariates (coxph's `tt()`): a term `tt(x)` enters as `tt(x, t, ...)` evaluated at each event
#' time t for every subject at risk then, with `tt` given here (one function, or a list with one per `tt()`
#' term, called as `f(x, t, riskset, weights)` with vectors over the expanded rows). The data are split at the
#' event times of each stratum (one row per subject per event time it is at risk for), as coxph does.
#'
#' Nested gamma frailties: `frailty = "gamma"` with nested random intercepts `(1 | a/b)` fits the model of Rondeau,
#' Filleul and Joly (2006), hazard Z_a W_ab lambda0(t) exp(x'beta) with independent gamma frailties of mean 1 and
#' variances alpha (clusters) and eta (subgroups), a nonparametric baseline, the marginal likelihood maximized with the
#' baseline profiled out and profile-likelihood standard errors (class `"reg_nestedfrailty"`).
#'
#' Shared gamma frailty (`frailty = "gamma"`, coxph's `frailty(g, distribution = "gamma")`): with one random
#' intercept `(1 | g)`, the frailties exp(omega_g) are gamma with mean 1 and variance theta. For fixed theta the
#' penalized partial likelihood PL(beta, omega) - (1 / theta) sum(exp(omega_g) - omega_g) is maximized by Newton
#' steps that need one pass over the data each: the exact gradient, the exact information of beta and of beta with
#' omega (from the score and Schoenfeld residuals), and the omega block as its diagonal less one rank-one term per
#' stratum (exact along the common shift of omega, which the partial likelihood cannot see), solved by the Schur
#' complement and the Woodbury identity in O(n p + p^2 q); a line search keeps each step an ascent, so the limit is
#' the exact maximum. That maximum is the EM fixed point of the marginal likelihood (Klein 1992; Therneau, Grambsch
#' and Pankratz 2003), and theta maximizes the integrated likelihood on the partial-likelihood scale (coxph's
#' "I-likelihood"): PL(beta, omega) plus, over groups g, lgamma(1/theta + D_g) - lgamma(1/theta) + D_g log theta -
#' (1/theta + D_g) log(1 + theta A_g) - D_g omega_g + exp(omega_g) A_g, with D_g the group's events and A_g its
#' cumulative hazard. By the envelope theorem its derivative in theta is the partial derivative with A held fixed, so
#' theta is the root of that score (bracketed, then Brent's root finder, each inner fit warm-started); theta = 0 (no
#' frailty) when that is larger. Coefficient SEs are from the inverse of the exact penalized information (coxph's
#' `se(coef)` uses a diagonal approximation of the frailty block when there are more than 5 groups, so it differs
#' slightly). With `theta` given, it is held fixed. The default lognormal frailty is the Gaussian random intercept of
#' the Laplace-approximated integrated partial likelihood (coxme).
#'
#' @param ties "efron" (default, as coxph), "breslow" or "exact"
#' @param tt function (or list of functions) for `tt()` terms
#' @param frailty distribution of a random intercept's frailty: "lognormal" (default) or "gamma"
#' @param theta for `frailty = "gamma"`, a fixed frailty variance (default `NULL`: estimated)
#' @return a family object for `reg()`
#' @export
cox <- function(ties = c("efron", "breslow", "exact"), tt = NULL, frailty = c("lognormal", "gamma"), theta = NULL) {
  frailty <- match.arg(frailty)
  if (!is.null(theta) && (frailty != "gamma" || length(theta) != 1 || !is.finite(theta) || theta <= 0)) stop("`theta` is a positive frailty variance for frailty = \"gamma\"")
  structure(list(family = "cox", link = "log", ties = match.arg(ties), tt = tt, frailty = frailty, theta = theta), class = "family")
}

# shared gamma frailty for one random intercept: theta by the root of the profile score, the
# penalized partial likelihood maximized at each theta (warm starts) by cox_gamma_inner on a fixed-effects-only
# CoxData (ptr0) with the log-frailties as an offset, O(n p) per step
cox_gamma_fit <- function(ptr0, p, q, codes, status, w, theta = NULL) {
  D <- numeric(q); D[sort(unique(codes + 1L))] <- rowsum(w * (status == 1), codes + 1L, reorder = TRUE)[, 1]
  st <- list(beta = rep(0, p), omega = rep(0, q))
  inner <- function(th, s0) cox_gamma_inner(ptr0, s0$beta, s0$omega, codes, D, 1 / th)
  # integrated likelihood on the partial-likelihood scale: PL(beta, omega) plus the gamma integral with the
  # conditional frailty terms removed (exact for Breslow ties; the same form with the Efron PL for Efron ties);
  # expected = exp(omega) A
  ilik <- function(th, s) {
    nu <- 1 / th; A <- s$expected * exp(-s$omega)
    s$loglik + sum(lgamma(nu + D) - lgamma(nu) + D * log(th) - (nu + D) * log1p(th * A)) - sum(D * s$omega) + sum(s$expected)
  }
  if (!is.null(theta)) { s <- inner(theta, st); return(list(theta = theta, beta = s$beta, omega = s$omega, ilik = ilik(theta, s), converged = s$converged, fixed = TRUE)) }
  # theta: the root of the profile score in log theta. At the penalized maximum (beta, H) is the maximum of the marginal
  # likelihood at that theta (the EM fixed point), so the profile score is the partial derivative in theta with A fixed
  # (the envelope theorem); bracketed from theta = 0.5 outwards, then Brent's root finder with warm-started inner fits
  fenv <- function(lt) {
    th <- exp(lt); s <- inner(th, st); st <<- s; nu <- 1 / th; A <- s$expected * exp(-s$omega)
    th * sum(-nu^2 * (digamma(nu + D) - digamma(nu)) + D / th + nu^2 * log1p(th * A) - (nu + D) * A / (1 + th * A))
  }
  lo <- log(0.5); flo <- fenv(lo); hi <- lo; fhi <- flo; boundary <- FALSE
  if (flo > 0) { repeat { lo <- hi; flo <- fhi; hi <- hi + 1.5; fhi <- fenv(hi); if (fhi <= 0 || hi > 9) break } }
  else { repeat { hi <- lo; fhi <- flo; lo <- lo - 2; flo <- fenv(lo); if (flo >= 0) break; if (lo < -14) { boundary <- TRUE; break } } }
  if (!boundary && fhi > 0) stop("cox(frailty = \"gamma\"): the frailty variance diverges (no maximum below exp(9))")
  if (boundary) { th <- 0; s <- inner(exp(-30), list(beta = st$beta, omega = rep(0, q))); val <- s$loglik }
  else {
    r <- stats::uniroot(fenv, c(lo, hi), f.lower = flo, f.upper = fhi, tol = 1e-10)
    th <- exp(r$root); s <- inner(th, st); val <- ilik(th, s)
    # the profile likelihood's curvature in log theta (for the variance of theta)
    hh <- 1e-3; lp <- ilik(exp(r$root + hh), inner(exp(r$root + hh), s)); lm <- ilik(exp(r$root - hh), inner(exp(r$root - hh), s))
    d2 <- (lp - 2 * val + lm) / hh^2; var_lt <- if (is.finite(d2) && d2 < 0) -1 / d2 else NA_real_
    # theta -> 0 (the model without frailty) when it is the larger
    s0 <- inner(exp(-30), list(beta = s$beta, omega = rep(0, q)))
    if (s0$loglik > val + 1e-10) { th <- 0; s <- s0; val <- s0$loglik }
  }
  list(theta = th, beta = s$beta, omega = s$omega, ilik = val, converged = s$converged, fixed = FALSE,
       var_theta = if (th > 0 && exists("var_lt", inherits = FALSE)) th^2 * var_lt else NA_real_)
}

# expand the data for tt() terms: one row per subject per event time of its stratum in (start, stop], the
# tt() values computed at that time; returns NULL when the formula has no tt() term
cox_tt_expand <- function(formula, data, family, weights, offset, env) {
  split_plus <- function(e) if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) c(split_plus(e[[2]]), list(e[[3]])) else list(e)
  is_tt <- function(e) is.call(e) && deparse(e[[1]]) %in% c("tt", "survival::tt")
  parts <- split_plus(formula[[3]])
  wh <- which(vapply(parts, is_tt, NA))
  if (!length(wh)) {
    if ("tt" %in% all.names(formula[[3]])) stop("tt() must be a separate term of the formula")
    return(NULL)
  }
  ttf <- family$tt
  if (is.null(ttf)) stop("tt() terms need the time transform: cox(tt = function(x, t, ...) ...)")
  ttl <- if (is.function(ttf)) rep(list(ttf), length(wh)) else rep_len(as.list(ttf), length(wh))
  # complete cases on the model's variables, as the model frame would keep
  vars <- intersect(all.vars(formula), names(data))
  keep <- stats::complete.cases(data[vars])
  if (!is.null(weights)) keep <- keep & !is.na(weights)
  if (!is.null(offset)) keep <- keep & !is.na(offset)
  data <- data[keep, , drop = FALSE]; weights <- weights[keep]; offset <- offset[keep]
  sv <- surv_parts(eval(formula[[2]], data, env)); n <- nrow(data)
  ss <- split_specials(formula)
  strat <- if (length(ss$specials$strata)) { sl <- eval_specials(ss$specials$strata, data, env); as.integer(factor(if (length(sl) == 1) sl[[1]] else interaction(sl, drop = TRUE))) } else rep(1L, n)
  rows <- jj <- integer(0); tj <- tprev <- numeric(0)
  idx <- seq_len(n); out_rows <- vector("list", max(strat)); out_t <- out_s <- out_ev <- out_rows
  for (s in sort(unique(strat))) {
    ii <- idx[strat == s]
    et <- sort(unique(sv$stop[ii][sv$status[ii] == 1]))
    if (!length(et)) next
    lo <- findInterval(sv$start[ii], et); hi <- findInterval(sv$stop[ii], et)
    cnt <- pmax(hi - lo, 0L)
    r <- rep(ii, cnt); j <- sequence(cnt, from = lo + 1L)
    out_rows[[s]] <- r; out_t[[s]] <- et[j]
    out_s[[s]] <- ifelse(j == rep(lo + 1L, cnt), sv$start[r], et[pmax(j - 1L, 1L)])
    out_ev[[s]] <- as.integer(sv$status[r] == 1L & sv$stop[r] == et[j])
  }
  r <- unlist(out_rows); tt_t <- unlist(out_t); labs <- character(0)
  nd <- data[r, , drop = FALSE]
  nd$.tt_start <- unlist(out_s); nd$.tt_stop <- tt_t; nd$.tt_status <- unlist(out_ev)
  for (k in seq_along(wh)) {
    e <- parts[[wh[k]]]
    x <- eval(e[[2]], data, env)
    xr <- if (is.matrix(x)) x[r, , drop = FALSE] else x[r]
    v <- ttl[[k]](xr, tt_t, strat[r], if (is.null(weights)) rep(1, length(r)) else weights[r])
    nm <- paste0(".tt", k); labs[nm] <- paste(deparse(e, width.cutoff = 500L), collapse = "")
    nd[[nm]] <- v
    parts[[wh[k]]] <- as.name(nm)
  }
  f2 <- formula
  f2[[3]] <- Reduce(function(a, b) call("+", a, b), parts)
  f2[[2]] <- quote(Surv(.tt_start, .tt_stop, .tt_status))
  list(formula = f2, data = nd, weights = if (is.null(weights)) NULL else weights[r], offset = if (is.null(offset)) NULL else offset[r],
       rows = which(keep)[r], nsubjects = n, labels = labs)
}

# coefficient names: the placeholder columns of tt() terms get the terms' labels (as coxph names them)
rename_coefs <- function(fit, map) {
  rn <- function(v) { if (is.null(v)) return(v); for (k in names(map)) v <- sub(k, map[[k]], v, fixed = TRUE); v }
  names(fit$beta) <- rn(names(fit$beta)); colnames(fit$X) <- rn(colnames(fit$X))
  dn <- function(M) { if (!is.null(M) && !is.null(dimnames(M))) dimnames(M) <- lapply(dimnames(M), rn); M }
  fit$vcov <- dn(fit$vcov); fit$cox$V$model <- dn(fit$cox$V$model); fit$cox$V$robust <- dn(fit$cox$V$robust)
  fit
}

is_surv_lhs <- function(formula) {
  if (length(formula) < 3) return(FALSE)
  lhs <- formula[[2]]
  is.call(lhs) && deparse(lhs[[1]]) %in% c("Surv", "survival::Surv")
}

# split the right-hand side at top-level "+" and pull out the strata() / cluster() terms
split_specials <- function(formula, specials = c("strata", "cluster")) {
  split_plus <- function(e) if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) c(split_plus(e[[2]]), list(e[[3]])) else list(e)
  rhs <- formula[[3]]
  parts <- split_plus(rhs)
  is_sp <- function(e, nm) is.call(e) && deparse(e[[1]]) %in% c(nm, paste0("survival::", nm))
  out <- list()
  for (nm in specials) out[[nm]] <- Filter(function(e) is_sp(e, nm), parts)
  keep <- Filter(function(e) !any(vapply(specials, function(nm) is_sp(e, nm), NA)), parts)
  # a special inside an interaction is not supported
  bad <- vapply(keep, function(e) any(specials %in% all.names(e)), NA)
  if (any(bad)) stop("strata() and cluster() must be separate terms of the formula, not parts of an interaction")
  new_rhs <- if (length(keep)) Reduce(function(a, b) call("+", a, b), keep) else 1
  f2 <- formula; f2[[3]] <- new_rhs
  list(formula = f2, specials = out)
}

eval_specials <- function(sp, d, env) {
  ev <- new.env(parent = env)
  ev$strata <- function(..., sep = ", ") { a <- list(...); if (length(a) == 1) factor(a[[1]]) else interaction(a, sep = sep, drop = TRUE) }
  ev$cluster <- function(x) x
  lapply(sp, function(e) { e[[1]] <- as.name(sub("^survival::", "", deparse(e[[1]]))); eval(e, d, ev) })
}

# sparse Lambda = blockdiag(I_L (x) T) in the level-major layout of the random effects, as a triplet list
# (i, j, x, n) with every lower-triangular position of each T (zeros included, so Lambdas at different parameter
# values share one pattern and can be combined entrywise)
lambda_sparse <- function(Ts, nlev, offs) {
  ii <- jj <- integer(0); xx <- numeric(0)
  for (t in seq_along(Ts)) {
    Tm <- Ts[[t]]; k <- nrow(Tm); L <- nlev[t]
    nz <- which(lower.tri(Tm, diag = TRUE), arr.ind = TRUE)
    base <- offs[t] + rep((seq_len(L) - 1L) * k, each = nrow(nz))
    ii <- c(ii, base + rep(nz[, 1], L)); jj <- c(jj, base + rep(nz[, 2], L)); xx <- c(xx, rep(Tm[nz], L))
  }
  q <- sum(vapply(seq_along(Ts), function(t) nrow(Ts[[t]]) * nlev[t], 0))
  list(i = as.integer(ii), j = as.integer(jj), x = xx, n = as.integer(q))
}
sp_empty <- function() list(i = integer(0), j = integer(0), x = numeric(0), n = 0L)
# (A - B) / h for two triplet lists on one pattern
sp_diff <- function(A, B, h) { A$x <- (A$x - B$x) / h; A }
# diag(Lambda V Lambda') for Lambda = blockdiag(I_L (x) T): per level, diag(T V_ll T')
lambda_condvar <- function(Ts, nlev, offs, V) {
  out <- numeric(nrow(V))
  for (t in seq_along(Ts)) { Tm <- Ts[[t]]; k <- nrow(Tm)
    for (l in seq_len(nlev[t])) { r <- offs[t] + (l - 1L) * k + seq_len(k)
      out[r] <- rowSums((Tm %*% V[r, r, drop = FALSE]) * Tm) } }
  out
}

surv_parts <- function(yr) {
  if (!inherits(yr, "Surv")) stop("the response must be a Surv() object")
  ty <- attr(yr, "type")
  if (ty == "right") list(start = rep(-Inf, nrow(yr)), stop = as.numeric(yr[, "time"]), status = as.integer(yr[, "status"]), type = ty)
  else if (ty == "counting") list(start = as.numeric(yr[, "start"]), stop = as.numeric(yr[, "stop"]), status = as.integer(yr[, "status"]), type = ty)
  else stop("Cox models take right-censored Surv(time, status) or counting-process Surv(start, stop, status) data; got type '", ty, "'")
}

#' Fine-Gray competing-risks regression
#'
#' `reg(Surv(time, cause) ~ x, data, family = fine_gray("relapse"))` fits the proportional
#' subdistribution hazards model of Fine and Gray (1999) for one cause of failure, where `cause` is a
#' factor whose first level means censored. Subjects who fail from a competing cause stay in the risk
#' set with inverse-probability-of-censoring weights: the data are expanded (Geskus 2011) and fitted as a
#' weighted Cox model, so strata and random effects work as in `cox()`. Standard errors are robust by subject (models without random effects).
#'
#' Delayed entry: `Surv(entry, time, status)` (one row per subject). The weights then also carry the truncation
#' distribution (Geskus 2011): r(t) / r(T) with r(t) = Y(t) / S(t-), the number under observation over the
#' all-cause product-limit survival, which is n G(t-) without truncation; the null model's cumulative incidence is
#' then the Aalen-Johansen estimate with delayed entry. The censoring and truncation distributions use the case
#' weights. The expanded data have one row per subject plus, for each competing-cause subject, one row per run of
#' event times with a common weight (built in C++).
#' Interval-censored competing risks: `reg(Surv(left, right, type = "interval2") ~ x, data, family =
#' fine_gray(cause, event = ~ type))`, with `type` the cause of each observed event (ignored for right-censored rows),
#' fits proportional subdistribution hazards for every cause jointly, F_k(t | x) = 1 - exp(-Lambda_k(t) exp(x'beta_k)),
#' by nonparametric maximum likelihood (Mao, Lin and Zeng 2017): an event of cause k in (left, right] contributes
#' F_k(right) - F_k(left), a subject event-free at left 1 - sum_k F_k(left), an exact time (left = right) the jump of
#' F_k there. Each Lambda_k is a step function with masses at the right ends of the cause's events; the masses and
#' coefficients are found jointly by projected Newton, with the Hessian's mass blocks assembled from reverse
#' cumulative sums over the time grid (C++). Standard errors come from the profile likelihood (Zeng, Mao and Lin
#' 2016). The result (class `"reg_icfg"`) reports the coefficients of every cause; `coef()` and `vcov()` give the
#' cause of interest (`cause = "all"` for all), `predict(fit, newdata, times)` the cumulative incidence.
#' @param cause the failure type of interest (a level of the status factor)
#' @param ties "efron" (default) or "breslow" (cmprsk::crr's estimating equations)
#' @param event interval-censored data: one-sided formula of the variable giving the cause of each observed event
#' @param vcov interval-censored data: "profile" (profile-likelihood standard errors) or "none"
#' @export
fine_gray <- function(cause, ties = c("efron", "breslow"), event = NULL, vcov = c("profile", "none")) {
  structure(list(family = "cox", link = "log", ties = match.arg(ties), cause = cause, event = event, vcov = match.arg(vcov)), class = "family")
}

# Fine and Gray (1999) as a weighted Cox model on expanded data (Geskus 2011); see fg_weights_cpp(): competing-cause
# subjects stay in the risk set with weights r(t) / r(T), r(t) = Y(t) / S(t-), which are G(t-) / G(T-) without
# truncation and also carry the truncation distribution with delayed entry.
fg_expand <- function(formula, data, family, weights, env) {
  ss <- split_specials(formula)
  lhs <- formula[[2]]
  d <- as.data.frame(data)
  yv <- eval(lhs, d, env)
  if (!inherits(yv, "Surv") || !attr(yv, "type") %in% c("mright", "mcounting"))
    stop("fine_gray(): the response must be Surv(time, status) or Surv(entry, time, status) with status a factor whose first level means censored")
  states <- attr(yv, "states"); k <- match(family$cause, states)
  if (is.na(k)) stop("fine_gray(): cause '", family$cause, "' is not a level of the status factor")
  cnt <- attr(yv, "type") == "mcounting"
  tm <- as.numeric(yv[, if (cnt) "stop" else "time"]); stv <- as.integer(yv[, "status"])
  en <- if (cnt) as.numeric(yv[, "start"]) else rep(-Inf, nrow(d))
  w0 <- if (is.null(weights)) rep(1, nrow(d)) else as.numeric(weights)
  ok <- !is.na(tm) & !is.na(stv) & !is.na(w0) & !is.na(en)
  svars <- intersect(unlist(lapply(ss$specials$strata, all.vars)), names(d))
  if (length(svars)) ok <- ok & stats::complete.cases(d[, svars, drop = FALSE])
  rows <- which(ok)
  strata_v <- if (length(ss$specials$strata)) { sl <- eval_specials(ss$specials$strata, d[rows, , drop = FALSE], env)
    if (length(sl) == 1) factor(sl[[1]]) else interaction(sl, sep = ", ", drop = TRUE) } else NULL
  grp <- if (is.null(strata_v)) list(seq_along(rows)) else split(seq_along(rows), strata_v)
  tmin <- min(c(tm[rows], en[rows][is.finite(en[rows])])); t0 <- if (tmin >= 0) 0 else tmin - 1
  st3 <- ifelse(stv == 0L, 0L, ifelse(stv == k, 1L, 2L))
  labs <- if (is.null(strata_v)) "all" else names(grp)
  rho_t <- rho_v <- vector("list", length(grp)); extra <- vector("list", length(grp))
  for (g in seq_along(grp)) {
    r <- rows[grp[[g]]]; fw <- fg_weights_cpp(en[r], tm[r], st3[r], w0[r], t0)
    rho_t[[g]] <- fw$times; rho_v[[g]] <- fw$r
    # competing-cause subjects with a later event of interest: a row after T with case weight 1 / r(T)
    cj <- which(st3[r] == 2L & !is.na(fw$rT) & fw$rT > 0)
    if (length(fw$times)) cj <- cj[tm[r][cj] < max(fw$times)] else cj <- integer(0)
    extra[[g]] <- if (length(cj)) data.frame(id = r[cj], start = tm[r][cj], stop = max(fw$times), wt = 1 / fw$rT[cj]) else NULL
  }
  ex <- do.call(rbind, extra)
  ids <- c(rows, if (!is.null(ex)) ex$id); nb <- length(rows)
  out <- structure(lapply(d, function(v) v[ids]), class = "data.frame", row.names = .set_row_names(length(ids)))   # no row-name bookkeeping
  en0 <- ifelse(is.finite(en[rows]), en[rows], t0)
  out$.fgid <- ids; out$.fgstart <- c(en0, if (!is.null(ex)) ex$start); out$.fgstop <- c(tm[rows], if (!is.null(ex)) ex$stop)
  out$.fgstatus <- c(as.integer(st3[rows] == 1L), if (!is.null(ex)) rep(0L, nrow(ex)))
  out$.fgwt <- c(w0[rows], if (!is.null(ex)) ex$wt * w0[ex$id]); out$.fgflag <- c(rep(0L, nb), if (!is.null(ex)) rep(1L, nrow(ex)))
  rownames(out) <- NULL
  f2 <- formula; f2[[2]] <- quote(Surv(.fgstart, .fgstop, .fgstatus))
  list(data = out, formula = f2, rho = list(labels = labs, times = rho_t, values = rho_v))
}

fit_cox <- function(formula, data, family, weights, offset, cov, control, contrasts, cl, env, start = NULL) {
  t0 <- as.numeric(Sys.time())
  if (!is.null(family$cause)) {
    if (!is.null(offset)) stop("fine_gray(): give offsets in the formula")
    fx <- fg_expand(formula, data, family, weights, env)
    fam2 <- family; fam2$cause <- NULL
    has_re <- any(vapply(rhs_terms(formula[[3]]), function(p) is_re_term(p$expr), NA))
    f2 <- fx$formula
    if (!has_re) f2[[3]] <- call("+", f2[[3]], quote(cluster(.fgid)))
    fam2$fg <- fx$rho
    out <- fit_cox(f2, fx$data, fam2, fx$data$.fgwt, NULL, cov, control, contrasts, cl, env, start)
    out$cox$fine_gray <- list(cause = family$cause, formula = formula, nsubjects = nrow(data))
    out$formula <- formula
    return(out)
  }
  tx <- cox_tt_expand(formula, data, family, weights, offset, env)
  if (!is.null(tx)) {
    fam2 <- family; fam2$tt <- NULL
    out <- fit_cox(tx$formula, tx$data, fam2, tx$weights, tx$offset, cov, control, contrasts, cl, env, start)
    out <- rename_coefs(out, tx$labels)
    out$formula <- formula; out$family$tt <- family$tt
    out$cox$tt <- list(rows = tx$rows, nsubjects = tx$nsubjects, expanded_formula = tx$formula, labels = tx$labels)
    return(out)
  }
  if (identical(family$ties, "exact")) {
    fit <- fit_cox(formula, data, utils::modifyList(family, list(ties = "breslow")), weights, offset, cov, control, contrasts, cl, env, start)
    return(cox_exact_refine(fit))
  }
  ctrl <- utils::modifyList(list(inner_tol = 1e-10, maxit = 50L, rel_tol = 1e-10), control)
  ties <- if (is.null(family$ties)) "efron" else family$ties
  ss <- split_specials(formula)
  sp_vars <- unique(unlist(lapply(c(ss$specials$strata, ss$specials$cluster), all.vars)))
  mf <- build_frame(ss$formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula), extra_vars = sp_vars)
  n <- mf$n
  sv <- surv_parts(mf$yr)
  if (any(sv$stop <= sv$start)) stop("Surv(start, stop, event): every stop time must exceed its start time")
  if (any(!sv$status %in% c(0L, 1L))) stop("the event indicator must be 0/1 (or FALSE/TRUE); for competing risks use finegray()")
  dsub <- data[mf$rows, , drop = FALSE]
  strata_f <- if (length(ss$specials$strata)) {
    sl <- eval_specials(ss$specials$strata, dsub, env)
    if (length(sl) == 1) sl[[1]] else interaction(sl, sep = ", ", drop = TRUE)
  } else NULL
  cluster_v <- if (length(ss$specials$cluster)) eval_specials(ss$specials$cluster[1], dsub, env)[[1]] else NULL
  strat <- if (is.null(strata_f)) rep(0L, n) else as.integer(factor(strata_f)) - 1L
  X <- mf$X; asg <- mf$assign
  ic <- which(colnames(X) == "(Intercept)")
  if (length(ic)) { X <- X[, -ic, drop = FALSE]; asg <- asg[-ic] }
  attr(X, "assign") <- asg
  p <- ncol(X)
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights)
  off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  # random effects
  re <- mf$re
  if (length(re) && any(vapply(re, function(r) !identical(r$kind, "term"), NA)))
    stop("Cox models take random-effects terms; smooth terms are not available for Cox models yet")
  nore <- !length(re)
  structs <- lapply(re, function(r) {
    cu <- if (!is.null(cov) && !is.null(cov[[r$group]])) cov[[r$group]] else NULL
    cov_struct(r$structure, ncol(r$Xt), colnames(r$Xt), r$args, custom = cu, env = mf$env, lhs_info = r$lhs_info)
  })
  map <- if (nore) NULL else make_map(structs)
  nlev <- vapply(re, function(r) length(r$levels), 0L); kk <- vapply(re, function(r) ncol(r$Xt), 0L)
  offs <- c(0L, cumsum(nlev * kk)); q <- if (nore) 0L else as.integer(sum(nlev * kk))
  zterms <- lapply(seq_along(re), function(t) list(codes = as.integer(re[[t]]$codes), Xt = as.matrix(re[[t]]$Xt), off = as.integer(offs[t])))
  fgarg <- NULL
  if (!is.null(family$fg)) {
    lv <- if (is.null(strata_f)) "all" else levels(factor(strata_f))
    k <- match(lv, family$fg$labels); if (anyNA(k)) stop("internal: Fine-Gray strata do not match")
    fgarg <- list(flag = as.integer(data$.fgflag[mf$rows]), times = family$fg$times[k], values = family$fg$values[k])
  }
  ptr <- cox_new(sv$start, sv$stop, sv$status, as.integer(strat), w, off, X, zterms, q, ties == "efron", fgarg)
  t1 <- as.numeric(Sys.time())
  # null partial likelihood
  ll0 <- cox_eval(ptr, rep(0, p), rep(0, q), FALSE)$loglik
  st <- new.env(parent = emptyenv())
  st$beta <- if (!is.null(start$beta)) rep_len(start$beta, p) else rep(0, p); st$u <- rep(0, q)
  Ts_of <- function(psi) lapply(seq_along(structs), function(t) structs[[t]]$Tfun(psi[map$poff[t] + seq_len(structs[[t]]$npar)]))
  mode_at <- function(psi) {
    L <- if (nore) sp_empty() else lambda_sparse(Ts_of(psi), nlev, offs)
    m <- cox_mode(ptr, st$beta, st$u, L, ctrl$maxit, ctrl$inner_tol)
    if (all(is.finite(m$beta)) && all(is.finite(m$u))) { st$beta <- m$beta; st$u <- m$u }
    m$L <- L
    m
  }
  objective <- function(psi) {
    m <- mode_at(psi)
    v <- -2 * (m$ppl - 0.5 * m$logdet)
    if (!is.finite(v)) 1e100 else v
  }
  psi <- numeric(0); Hpsi <- matrix(0, 0, 0); conv <- 0L; msg <- "converged"
  gamma_fr <- identical(family$frailty, "gamma")
  if (gamma_fr && length(re) == 2 && all(vapply(re, function(r) ncol(r$Xt) == 1 && all(r$Xt == 1), NA))) {
    # nested random intercepts, (1 | a/b): the finer grouping must sit within the coarser one
    c1 <- as.integer(re[[1]]$codes); c2 <- as.integer(re[[2]]$codes)
    nest12 <- all(tapply(c2, c1, function(v) length(unique(v))) == 1)   # each level of term 1 inside one level of term 2
    nest21 <- all(tapply(c1, c2, function(v) length(unique(v))) == 1)
    if (!(nest12 || nest21)) stop("cox(frailty = \"gamma\") with two random intercepts: one grouping must be nested in the other, (1 | a/b)")
    if (length(unique(strat)) > 1) stop("nested gamma frailty: strata are not available")
    if (!is.null(family$theta)) stop("nested gamma frailty: theta cannot be fixed")
    if (any(w != 1)) stop("nested gamma frailty: case weights are not available")
    io <- if (nest12) 2L else 1L; ii <- 3L - io
    return(fit_nested_gamma(sv$start, sv$stop, sv$status, X, re[[io]]$codes, re[[ii]]$codes, off, cl = cl,
                            names_re = c(re[[io]]$group, re[[ii]]$group)))
  }
  if (gamma_fr) {
    if (length(re) != 1 || ncol(re[[1]]$Xt) != 1 || any(re[[1]]$Xt != 1)) stop("cox(frailty = \"gamma\"): one random intercept (1 | g), or nested intercepts (1 | a/b)")
    codes_g <- as.integer(re[[1]]$codes)
    ptr0 <- cox_new(sv$start, sv$stop, sv$status, as.integer(strat), w, off, X, list(), 0L, ties == "efron", fgarg)
    gf <- cox_gamma_fit(ptr0, p, q, codes_g, sv$status, w, family$theta)
    psi <- sqrt(gf$theta); npsi <- 1L; Hpsi <- matrix(NA_real_, 1, 1)
    # the information of the penalized partial likelihood at the maximum (coefficient SEs as coxph's se(coef))
    Ig <- cox_eval(ptr, gf$beta, gf$omega, TRUE)$info
    if (gf$theta > 0) { ii <- p + seq_len(q); Ig[cbind(ii, ii)] <- Ig[cbind(ii, ii)] + exp(gf$omega) / gf$theta }
    mode_at <- function(psi) list(beta = gf$beta, u = gf$omega, b = gf$omega, info = Ig, ppl = gf$ilik, logdet = 0,
                                  loglik = cox_eval(ptr, gf$beta, gf$omega, FALSE)$loglik, converged = gf$converged, L = sp_empty())
    if (!isTRUE(gf$converged)) { conv <- 1L; msg <- "Newton iterations for the penalized partial likelihood did not converge" }
  }
  if (!nore && !gamma_fr) {
    lo <- map$lower; up <- pmin(map$upper, ifelse(map$sdpar, 20, map$upper))
    p0 <- pmin(pmax(map$start, lo), up)
    o <- stats::nlminb(p0, objective, lower = lo, upper = up, control = list(rel.tol = ctrl$rel_tol, eval.max = 400, iter.max = 200))
    psi <- o$par; conv <- o$convergence; msg <- o$message
    # restart from a different scale once: the integrated likelihood can be flat near zero variance
    o2 <- stats::nlminb(pmin(pmax(p0 * 3 + 0.1 * map$sdpar, lo), up), objective, lower = lo, upper = up,
                        control = list(rel.tol = ctrl$rel_tol, eval.max = 400, iter.max = 200))
    if (o2$objective < o$objective - 1e-8) { psi <- o2$par; conv <- o2$convergence; msg <- o2$message }
    # Hessian of the objective (deviance scale) over the variance parameters, one-sided at bounds
    npsi <- length(psi); Hpsi <- matrix(0, npsi, npsi)
    f0 <- objective(psi)
    hh <- 1e-4 * pmax(abs(psi), 0.05)
    shift <- function(v, j, s) { v[j] <- v[j] + s; v }
    dir <- ifelse(psi - hh < lo, 1, ifelse(psi + hh > up, -1, 0))
    for (j in seq_len(npsi)) for (k in seq_len(j)) {
      hj <- hh[j]; hk <- hh[k]
      if (dir[j] == 0 && dir[k] == 0) {
        fpp <- objective(shift(shift(psi, j, hj), k, hk)); fpm <- objective(shift(shift(psi, j, hj), k, -hk))
        fmp <- objective(shift(shift(psi, j, -hj), k, hk)); fmm <- objective(shift(shift(psi, j, -hj), k, -hk))
        Hpsi[j, k] <- Hpsi[k, j] <- (fpp - fpm - fmp + fmm) / (4 * hj * hk)
      } else Hpsi[j, k] <- Hpsi[k, j] <- NA_real_
    }
  }
  m <- mode_at(psi)
  if (!isTRUE(m$converged)) warning("the Newton iterations for the coefficients did not converge")
  t2 <- as.numeric(Sys.time())
  cn <- colnames(X)
  beta <- stats::setNames(m$beta, cn)
  Vfull <- tryCatch(chol2inv(chol(m$info)), error = function(e) tryCatch(solve(m$info), error = function(e) pinv(m$info)))
  Vb <- Vfull[seq_len(p), seq_len(p), drop = FALSE]; dimnames(Vb) <- list(cn, cn)
  det <- cox_details(ptr, m$beta, m$b)
  # robust (sandwich) covariance from the score residuals (fixed effects only)
  Vrob <- NULL; G <- NULL
  nonint_w <- any(abs(w - round(w)) > 1e-8)
  if (nore && p) {
    D <- (det$score %*% Vb) * w
    if (!is.null(cluster_v)) { D <- rowsum(D, cluster_v, reorder = FALSE); G <- nrow(D) } else G <- n
    Vrob <- crossprod(D); dimnames(Vrob) <- list(cn, cn)
  } else if (!is.null(cluster_v) && !nore) stop("cluster() with random effects: the random effects already model the clustering")
  vdefault <- if (!is.null(Vrob) && (!is.null(cluster_v) || nonint_w)) "robust" else "model"
  # random effects, their covariances and conditional variances
  varcor <- ranef <- psi_list <- list(); condvar <- NULL
  if (!nore) {
    Ts <- Ts_of(psi)
    for (t in seq_along(re)) {
      k <- kk[t]; cnr <- colnames(re[[t]]$Xt)
      S <- tcrossprod(Ts[[t]]); dimnames(S) <- list(cnr, cnr); varcor[[t]] <- S
      ranef[[t]] <- matrix(m$b[offs[t] + seq_len(k * nlev[t])], ncol = k, byrow = TRUE, dimnames = list(re[[t]]$levels, cnr))
      psi_list[[t]] <- stats::setNames(psi[map$poff[t] + seq_len(structs[[t]]$npar)], structs[[t]]$names)
    }
    nm <- vapply(re, `[[`, "", "group"); names(varcor) <- names(ranef) <- names(psi_list) <- nm
    Vu <- Vfull[p + seq_len(q), p + seq_len(q), drop = FALSE]
    condvar <- if (gamma_fr) list(diag(Vu)) else lambda_condvar(Ts, nlev, offs, Vu)
  }
  ll <- if (nore) m$loglik else m$ppl - 0.5 * m$logdet
  npsi <- length(psi)
  # global tests against the null model (no covariates, no random effects)
  # (at b = 0 the coefficient block is that of the model without random effects: no (p + q)^2 information needed)
  ptr_fx <- if (!q) ptr else if (gamma_fr) ptr0 else cox_new(sv$start, sv$stop, sv$status, as.integer(strat), w, off, X, list(), 0L, ties == "efron", fgarg)
  sc <- cox_eval(ptr_fx, rep(0, p), numeric(0), TRUE)
  score_test <- if (p) tryCatch(drop(crossprod(sc$gradient[seq_len(p)], solve(sc$info[seq_len(p), seq_len(p), drop = FALSE], sc$gradient[seq_len(p)]))), error = function(e) NA_real_) else NA_real_
  wald <- if (p) tryCatch(drop(crossprod(m$beta, solve(Vb, m$beta))), error = function(e) NA_real_) else NA_real_

  fam <- list(family = "cox", link = "log", code = -2L, ties = ties, linkfun = log, linkinv = exp, mu.eta = exp, ordinal = FALSE,
              jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  re_Xt <- lapply(re, `[[`, "Xt"); re_codes <- lapply(re, `[[`, "codes")
  eta_fixed <- drop(X %*% m$beta) + off
  out <- list(call = cl, formula = formula, family = fam, type = "cox",
              beta = beta, vcov = if (vdefault == "robust") Vrob else Vb, sigma = 1,
              cox = list(ties = ties, V = list(model = Vb, robust = Vrob), vdefault = vdefault, clusters = G,
                         frailty = if (gamma_fr) list(distribution = "gamma", theta = gf$theta, fixed = gf$fixed, group = re[[1]]$group,
                                                      var_theta = if (isTRUE(gf$fixed)) 0 else gf$var_theta) else NULL,
                         loglik_null = ll0, loglik_ppl = m$ppl, loglik_fixed = m$loglik, nevent = sum(sv$status),
                         surv = sv, strata = strata_f, strat = strat, cluster = cluster_v, details = det,
                         tests = c(LRT = if (nore) 2 * (m$loglik - ll0) else 2 * (ll - ll0), Wald = wald, score = score_test, df = p),
                         concordance = NULL, ptr = ptr, Lambda = if (nore) NULL else m$L, u = m$u, b = m$b,
                         info = m$info, iterations = m$iterations, special_formula = ss$formula,
                         new_args = list(sv$start, sv$stop, sv$status, as.integer(strat), w, off, X, zterms, q, ties == "efron", fgarg), offs = offs),
              varcor = varcor, ranef = ranef, psi = psi_list, condvar = condvar, smooth_coef = list(), smooth_var = list(),
              thresholds = NULL, extra = numeric(0), REML = FALSE, deviance = -2 * ll, logLik = ll, npar = p + npsi,
              nobs = n, ngrps = if (nore) integer(0) else stats::setNames(nlev, vapply(re, `[[`, "", "group")),
              y = mf$yr, trials = NULL, weights = mf$weights, offset = mf$offset, X = X,
              eta = det$eta, eta_fixed = eta_fixed, fitted = exp(det$eta),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = asg, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = re, re_codes = re_codes, re_Xt = re_Xt, structs = structs, map = map, opt_par = psi, H = Hpsi,
              free = seq_along(psi), smooths = list(), nore = nore, penalty = "none", nAGQ = 1L,
              convergence = conv, message = msg,
              time = c(frontend = t1 - t0, setup = 0, optimize = t2 - t1, finish = as.numeric(Sys.time()) - t2,
                       total = as.numeric(Sys.time()) - t0),
              cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

cox_header <- function(x, digits = 4) {
  cat(model_title(x), " [omnireg]\n", sep = "")
  cat("Formula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  lab <- if (x$nore) "partial logLik" else "integrated partial logLik"
  nlab <- if (!is.null(x$cox$fine_gray)) sprintf("subjects = %d (%d weighted rows)", x$cox$fine_gray$nsubjects, x$nobs) else sprintf("n = %d", x$nobs)
  cat(sprintf("%s, events = %g%s | %s %.2f | AIC %.2f", nlab, x$cox$nevent,
              if (!is.null(x$cox$strata)) sprintf(", strata = %d", nlevels(factor(x$cox$strata))) else "",
              lab, x$logLik, -2 * x$logLik + 2 * x$npar))
  if (length(x$ngrps)) cat(" | groups: ", paste(sprintf("%s %d", names(x$ngrps), x$ngrps), collapse = ", "), sep = "")
  cat("\n")
}

print_cox <- function(x, digits = 4) {
  cox_header(x, digits)
  if (!is.null(x$cox$frailty)) cat(sprintf("\nShared gamma frailty for %s: variance theta = %.4g%s (integrated likelihood %.4f)\n", x$cox$frailty$group, x$cox$frailty$theta,
                                         if (isTRUE(x$cox$frailty$fixed)) " (fixed)" else "", x$logLik))
  else if (length(x$varcor)) {
    cat("\nRandom effects (SD on the diagonal, correlations below):\n")
    for (g in names(x$varcor)) { cat(" ", g, "\n"); print(round(sdcor_mat(x$varcor[[g]]), digits), na.print = "") }
  }
  if (!length(x$beta)) { cat("\nNo covariates (null model)\n"); return(invisible(x)) }
  cat(sprintf("\nCoefficients (log %s ratios):\n", if (identical(x$family$family, "clogit")) "odds" else "hazard")); print(round(x$beta, digits))
  invisible(x)
}

print_cox_summary <- function(x, digits = 4) {
  fit <- x$fit
  cox_header(fit, digits)
  if (!is.null(fit$cox$frailty)) cat(sprintf("\nShared gamma frailty for %s: variance theta = %.4g%s (integrated likelihood %.4f)\n",
                                             fit$cox$frailty$group, fit$cox$frailty$theta, if (isTRUE(fit$cox$frailty$fixed)) " (fixed)" else "", fit$logLik))
  else if (!is.null(x$random) && nrow(x$random)) {
    cat(sprintf("\nRandom effects (Wald %g%% CIs on the log-SD / atanh-correlation scale)\n", 100 * x$level))
    rt <- x$random
    print(data.frame(Group = rt$group, Term = rt$term, ` ` = rt$type, Estimate = signif(rt$estimate, digits), Lower = signif(rt$conf.low, digits),
                     Upper = signif(rt$conf.high, digits), check.names = FALSE), row.names = FALSE)
  }
  fx <- x$fixed; vt <- attr(fx, "vcov")
  vlab <- if (vt == "robust") { if (!is.null(fit$cox$cluster)) sprintf("robust SE, %d clusters", fit$cox$clusters) else "robust SE" } else "model-based SE"
  cl_ <- identical(fit$family$family, "clogit")
  cat(sprintf("\nCoefficients (z tests; %s; %g%% CI for the %s ratio)\n", vlab, 100 * x$level, if (cl_) "odds" else "hazard"))
  tab <- data.frame(`log HR` = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), HR = signif(exp(fx$estimate), digits),
                    z = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value), Lower = signif(exp(fx$conf.low), digits),
                    Upper = signif(exp(fx$conf.high), digits), row.names = fx$term, check.names = FALSE)
  if (cl_) names(tab)[c(1, 3)] <- c("log OR", "OR")
  print(tab)
  ts <- fit$cox$tests; cc <- cox_conc(fit)
  cat(sprintf("\nConcordance %.3f", cc["C"]))
  if (ts["df"] > 0) {
    if (fit$nore) cat(sprintf(" | likelihood ratio %.2f on %d df, p = %s | Wald %.2f, p = %s | score %.2f, p = %s",
                              ts["LRT"], ts["df"], fmt_p(stats::pchisq(ts["LRT"], ts["df"], lower.tail = FALSE)),
                              ts["Wald"], fmt_p(stats::pchisq(ts["Wald"], ts["df"], lower.tail = FALSE)),
                              ts["score"], fmt_p(stats::pchisq(ts["score"], ts["df"], lower.tail = FALSE))))
    else cat(sprintf(" | Wald %.2f on %d df, p = %s", ts["Wald"], ts["df"], fmt_p(stats::pchisq(ts["Wald"], ts["df"], lower.tail = FALSE))))
  }
  cat("\n")
  if (length(fit$frame$dropped)) cat("Dropped (aliased) columns:", paste(fit$frame$dropped, collapse = ", "), "\n")
  invisible(x)
}

# ---- residuals, proportional-hazards test, predictions and survival curves ----------------------

cox_residuals <- function(fit, type = c("martingale", "deviance", "score", "schoenfeld", "dfbeta", "dfbetas", "scaledsch")) {
  type <- match.arg(type)
  if (is.null(fit$cox$details)) stop("residuals are not available for exact conditional logistic fits (use clogistic('efron'))")
  if (identical(fit$cox$ties, "exact") && !type %in% c("martingale", "deviance"))
    stop(type, " residuals are not available for the exact partial likelihood (martingale and deviance residuals are)")
  det <- fit$cox$details; st <- fit$cox$surv$status
  w <- if (is.null(fit$weights)) rep(1, fit$nobs) else fit$weights
  mart <- st - exp(det$eta - det$shift) * det$cumhaz
  cn <- names(fit$beta); V <- fit$cox$V$model
  switch(type,
    martingale = mart,
    deviance = sign(mart) * sqrt(-2 * (mart + ifelse(st == 1, log(pmax(st - mart, 1e-300)), 0))),
    score = { S <- det$score; colnames(S) <- cn; S },
    dfbeta = { D <- (det$score %*% V) * w; colnames(D) <- cn; D },
    dfbetas = { D <- (det$score %*% V) * w; D <- sweep(D, 2, sqrt(diag(V)), "/"); colnames(D) <- cn; D },
    schoenfeld = { S <- det$schoenfeld; o <- order(fit$cox$strat[det$schoenfeld_row + 1L], fit$cox$surv$stop[det$schoenfeld_row + 1L], det$schoenfeld_row)
      S <- S[o, , drop = FALSE]; dimnames(S) <- list(fit$cox$surv$stop[det$schoenfeld_row + 1L][o], cn); S },
    scaledsch = { S <- det$schoenfeld; o <- order(fit$cox$strat[det$schoenfeld_row + 1L], fit$cox$surv$stop[det$schoenfeld_row + 1L], det$schoenfeld_row)
      S <- sweep(S[o, , drop = FALSE] %*% V * nrow(S), 2, fit$beta, "+"); dimnames(S) <- list(fit$cox$surv$stop[det$schoenfeld_row + 1L][o], cn); S })
}

# weighted Kaplan-Meier (pooled over strata), right-censored or counting-process data
km_curve <- function(start, stop, status, w) { k <- km_fast(start, stop, status, w); list(time = k$time, surv = k$surv) }

#' Test of proportional hazards for a Cox model
#'
#' The score test of Grambsch and Therneau for adding an interaction of each covariate with a
#' transform of time, with the full information matrix of the expanded model (as survival's
#' `cox.zph` from version 3), one test per model term and a global test.
#' @param fit a Cox fit from `reg()`
#' @param transform "km" (1 minus the Kaplan-Meier estimate just before each time; default), "rank",
#'   "identity", "log", or a function of time
#' @param terms one test per model term (TRUE) or per coefficient
#' @return a list of class "reg_zph": the table of tests, the transformed event times and the scaled
#'   Schoenfeld residuals
#' @export
reg_zph <- function(fit, transform = "km", terms = TRUE) {
  if (!identical(fit$type, "cox") || identical(fit$family$family, "clogit")) stop("reg_zph() is for Cox models")
  sv <- fit$cox$surv; w <- if (is.null(fit$weights)) rep(1, fit$nobs) else fit$weights
  times <- sv$stop; ev <- sv$status == 1
  tname <- if (is.character(transform)) transform else "user"
  tt <- if (is.function(transform)) transform(times) else switch(transform, identity = times, rank = rank(times), log = log(times),
    km = { k <- km_curve(sv$start, sv$stop, sv$status, rep(1, length(w))); idx <- findInterval(times, k$time, left.open = TRUE); 1 - c(1, k$surv)[idx + 1] },
    stop("transform: km, rank, identity, log or a function"))
  g <- tt - mean(tt[ev])
  z <- cox_zph(fit$cox$ptr, fit$beta, if (fit$nore) numeric(0) else fit$cox$b, g)
  p <- length(fit$beta); cn <- names(fit$beta)
  asg <- fit$frame$assign
  tl <- attr(fit$frame$terms, "term.labels")
  groups <- if (terms) split(seq_len(p), factor(tl[asg], levels = unique(tl[asg]))) else stats::setNames(as.list(seq_len(p)), cn)
  test <- df <- numeric(0)
  for (nm in names(groups)) { jj <- groups[[nm]]; kk <- c(seq_len(p), jj + p)
    u <- c(rep(0, p), z$u[jj]); test[nm] <- drop(solve(z$imat[kk, kk], u) %*% u); df[nm] <- length(jj) }
  u <- c(rep(0, p), z$u); test["GLOBAL"] <- drop(solve(z$imat, u) %*% u); df["GLOBAL"] <- p
  tab <- data.frame(chisq = test, df = df, p = stats::pchisq(test, df, lower.tail = FALSE))
  ss <- cox_residuals(fit, "scaledsch")
  evt <- as.numeric(rownames(ss))
  sr <- fit$cox$details$schoenfeld_row + 1L
  ttv <- tt[sr][order(fit$cox$strat[sr], times[sr])]
  structure(list(table = tab, x = ttv, time = evt, y = ss, transform = tname), class = "reg_zph")
}

#' @export
print.reg_zph <- function(x, digits = 4, ...) {
  cat(sprintf("Test of proportional hazards (score test, %s transform of time)\n", x$transform))
  tab <- x$table; tab$chisq <- signif(tab$chisq, digits); tab$p <- fmt_p(tab$p)
  print(tab)
  invisible(x)
}

# linear predictor of new data (fixed effects, plus random effects of known levels when re.form is NULL)
cox_eta_new <- function(fit, newdata, re.form = NULL) {
  f2 <- fit; f2$type <- "coxlp"
  eta <- stats::predict(f2, newdata, re.form = re.form, type = "link")
  eta
}

predict_cox <- function(fit, newdata = NULL, type = c("lp", "risk", "expected", "survival"), re.form = NULL, se.fit = FALSE, times = NULL, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    eta <- if (is.null(re.form)) fit$eta else fit$eta_fixed
    if (type == "lp" && se.fit) {
      X <- fit$X; se <- sqrt(rowSums((X %*% fit$cox$V$model) * X))
      return(list(fit = eta, se.fit = se))
    }
    if (type == "lp") return(eta)
    if (type == "risk") return(exp(eta))
    det <- fit$cox$details
    H <- exp(eta - det$shift) * det$cumhaz      # cumulative hazard over each observation's own time at risk
    return(if (type == "expected") H else exp(-H))
  }
  f2 <- fit; f2$type <- "coxlp"
  pr <- stats::predict(f2, newdata, re.form = re.form, type = "link", se.fit = se.fit && type == "lp")
  eta <- if (is.list(pr)) pr$fit else pr
  if (type == "lp") return(pr)
  if (type == "risk") return(exp(eta))
  # cumulative hazard at each new row's time (from its Surv() columns, or 'times')
  nd <- as.data.frame(newdata)
  tt <- if (!is.null(times)) rep_len(times, nrow(nd)) else {
    lhs <- fit$formula[[2]]; sv <- eval(lhs, nd, fit$frame$env)
    if (ncol(sv) == 2) sv[, 1] else sv[, 2] }
  sc <- cox_strata_new(fit, nd)
  bh <- cox_basehaz(fit)
  H <- vapply(seq_len(nrow(nd)), function(i) {
    b <- bh[bh$stratum == sc[i], ]; sum(b$hazard[b$time <= tt[i]]) * exp(eta[i]) }, 0)
  if (type == "expected") H else exp(-H)
}

cox_strata_new <- function(fit, nd) {
  if (is.null(fit$cox$strata)) return(rep(0L, nrow(nd)))
  ss <- split_specials(fit$formula)$specials$strata
  sl <- eval_specials(ss, nd, fit$frame$env)
  sf <- if (length(sl) == 1) as.character(sl[[1]]) else as.character(interaction(sl, sep = ", ", drop = TRUE))
  lv <- levels(factor(fit$cox$strata))
  m <- match(sf, lv) - 1L
  if (anyNA(m)) stop("newdata has strata not in the fitted model")
  m
}

# baseline hazard increments (Breslow or Efron), per stratum, on the scale of exp(eta) = 1
cox_basehaz <- function(fit) {
  det <- fit$cox$details
  data.frame(stratum = det$stratum, time = det$time, hazard = det$hazard * exp(-det$shift), hazard2 = det$hazard2 * exp(-2 * det$shift),
             ndeath = det$ndeath, nrisk_w = det$S0)[order(det$stratum, det$time), ]
}

#' Survival curves from a survival model
#'
#' For parametric models (`aft()`, `flexsurv_rp()`, `pw_exp()`, `psurv()`) the curves are the model's, with
#' delta-method standard errors of the log cumulative hazard from the parameters' joint covariance (for AFT models,
#' the coefficients and log sigma together), at `times` (default a grid over follow-up). For restricted mean
#' survival times of the same profiles, see [reg_rmst()] with a fitted model.
#' For Cox models:
#' Predicted survival curves S(t | x) = exp(-H0(t) exp(eta)) for each row of `newdata`, with the
#' baseline hazard estimated as in the fit (Breslow or Efron) and standard errors of the cumulative
#' hazard that include the uncertainty of the coefficients (Tsiatis), as survfit.coxph. Confidence
#' intervals are on the log-survival scale. Random effects enter for known levels when re.form is NULL.
#' @param fit a Cox or parametric survival fit
#' @param newdata covariate profiles (one curve per row); with strata, the strata variables too
#' @param times optional times at which to report the curves (step function values)
#' @param level confidence level
#' @param re.form NULL (include random effects of known levels) or NA (population level, b = 0)
#' @param marginal for Cox models with random intercepts or a gamma frailty: population-averaged survival, the
#'   conditional survival integrated over the frailty distribution of a new cluster (gamma: (1 + theta H)^(-1/theta);
#'   log-normal: by Gauss-Hermite, with the baseline weighted by the posterior means of the frailties), with
#'   delta-method SEs that include the frailty variance's uncertainty. [reg_rmst()] with such a fit gives the
#'   marginal restricted mean survival time
#' @return a data frame: curve, stratum, time, surv, cumhaz, std.err (of the cumulative hazard), lower, upper
#' @export
reg_survfit <- function(fit, newdata, times = NULL, level = 0.95, re.form = NA, marginal = FALSE) {
  if (isTRUE(marginal)) {
    if (!identical(fit$type, "cox") || isTRUE(fit$nore)) stop("reg_survfit(marginal = TRUE): a Cox model with random intercepts or a gamma frailty")
    return(frailty_marginal(fit, as.data.frame(newdata), times, level)$curves)
  }
  if (identical(fit$type, "rp") || !is.null(fit$pwexp)) return(param_survfit(fit, newdata, times, level))
  if (identical(fit$type, "psurv")) return(psurv_survfit(fit, as.data.frame(newdata), times, level))
  if (isTRUE(grepl("^aft_", fit$family$family))) return(aft_survfit(fit, as.data.frame(newdata), times, level))
  if (identical(fit$type, "cure")) return(cure_survfit(fit, as.data.frame(newdata), times, level))
  if (!identical(fit$type, "cox") || identical(fit$family$family, "clogit")) stop("reg_survfit() is for Cox, AFT, flexible parametric, piecewise exponential and other parametric survival models")
  nd <- as.data.frame(newdata)
  f2 <- fit; f2$type <- "coxlp"
  eta <- stats::predict(f2, nd, re.form = re.form, type = "link")
  # design rows of the new data for the coefficient part of the variance
  X0 <- pop_L(fit, nd)$L
  sc <- cox_strata_new(fit, nd)
  det <- fit$cox$details; V <- if (identical(fit$cox$vdefault, "robust") && !is.null(fit$cox$V$robust)) fit$cox$V$robust else fit$cox$V$model
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- vector("list", nrow(nd))
  for (i in seq_len(nrow(nd))) {
    j <- which(det$stratum == sc[i]); j <- j[order(det$time[j])]
    r0 <- exp(eta[i] - det$shift)
    h <- det$hazard[j] * r0; H <- cumsum(h)
    v1 <- cumsum(det$hazard2[j] * r0^2)
    dm <- r0 * (outer(det$hazard[j], X0[i, ]) - det$xbar_h[j, , drop = FALSE])
    D <- apply(dm, 2, cumsum); if (!is.matrix(D)) D <- matrix(D, nrow = length(j))
    v2 <- rowSums((D %*% V) * D)
    se <- sqrt(v1 + v2)
    res <- data.frame(curve = i, stratum = if (is.null(fit$cox$strata)) NA else levels(factor(fit$cox$strata))[sc[i] + 1],
                      time = det$time[j], surv = exp(-H), cumhaz = H, std.err = se,
                      lower = exp(-H) * exp(-z * se), upper = pmin(1, exp(-H) * exp(z * se)))
    if (!is.null(times)) {
      k <- findInterval(times, res$time)
      res <- data.frame(curve = i, stratum = res$stratum[1], time = times,
                        surv = c(1, res$surv)[k + 1], cumhaz = c(0, res$cumhaz)[k + 1], std.err = c(0, res$std.err)[k + 1],
                        lower = c(1, res$lower)[k + 1], upper = c(1, res$upper)[k + 1])
    }
    out[[i]] <- res
  }
  do.call(rbind, out)
}

#' Conditional logistic regression
#'
#' `reg(case ~ x + strata(set), data, family = clogistic())` fits the conditional likelihood of matched sets
#' (as survival's `clogit()`): with `method = "exact"` (default) the exact conditional likelihood, which handles
#' sets with several cases; "efron" and "breslow" are the Cox-model approximations (identical to the exact
#' likelihood when every set has one case). Coefficients are log odds ratios within sets.
#' @param method "exact", "efron" or "breslow"
#' @export
clogistic <- function(method = c("exact", "efron", "breslow")) structure(list(family = "clogit", link = "logit", method = match.arg(method)), class = "family")

fit_clogit <- function(formula, data, family, weights, offset, cov, control, contrasts, cl, env, start = NULL) {
  if (!is.null(weights)) stop("clogistic(): weights are not supported")
  lhs <- formula[[2]]
  d <- data; d$.clogit_time <- 1
  f2 <- formula; f2[[2]] <- call("Surv", as.name(".clogit_time"), lhs)
  if (!length(split_specials(f2)$specials$strata)) stop("clogistic(): give the matched sets as strata(set) in the formula")
  exact <- identical(family$method, "exact")
  fit <- fit_cox(f2, d, cox(ties = if (exact) "breslow" else family$method), NULL, offset, cov, control, contrasts, cl, env, start)
  fit$formula <- formula; fit$family$family <- "clogit"; fit$cox$ties <- family$method
  if (!exact || !isTRUE(fit$nore)) { if (exact && !isTRUE(fit$nore)) stop("clogistic(method = 'exact') with random effects is not available; use method = 'efron'"); return(fit) }
  st <- fit$cox$surv$status; strat <- fit$cox$strat
  ncase <- tapply(st, strat, sum)
  if (all(ncase <= 1)) return(fit)                         # one case per set: the Breslow fit is the exact likelihood
  o <- order(strat); X <- fit$X[o, , drop = FALSE]; off <- (if (is.null(fit$offset)) rep(0, fit$nobs) else fit$offset)[o]
  sto <- as.integer(st[o]); sgo <- as.integer(strat[o])
  ev <- function(b) clogit_exact_cpp(drop(X %*% b) + off, X, sgo, sto)
  b <- fit$beta; r <- ev(b)
  for (it in 1:100) {
    step <- tryCatch(solve(-r$hessian, r$gradient), error = function(e) pinv(-r$hessian) %*% r$gradient)
    hl <- 1; repeat { bn <- b + hl * drop(step); rn <- ev(bn); if (is.finite(rn$loglik) && rn$loglik >= r$loglik - 1e-10) break; hl <- hl / 2; if (hl < 1e-8) break }
    conv <- abs(rn$loglik - r$loglik) < 1e-12 * (1 + abs(r$loglik)); b <- bn; r <- rn
    if (conv) break
  }
  V <- solve(-r$hessian); dimnames(V) <- list(names(fit$beta), names(fit$beta))
  r0 <- ev(rep(0, length(b)))
  b <- stats::setNames(b, names(fit$beta))
  fit$beta <- b; fit$vcov <- V; fit$cox$V$model <- V; fit$cox$V$robust <- NULL; fit$cox$vdefault <- "model"
  fit$logLik <- r$loglik; fit$deviance <- -2 * r$loglik; fit$cox$loglik_null <- r0$loglik; fit$cox$loglik_fixed <- r$loglik
  fit$cox$tests <- c(LRT = 2 * (r$loglik - r0$loglik), Wald = drop(crossprod(b, solve(V, b))),
                     score = tryCatch(drop(crossprod(r0$gradient, solve(-r0$hessian, r0$gradient))), error = function(e) NA_real_), df = length(b))
  eta <- drop(fit$X %*% b) + (if (is.null(fit$offset)) 0 else fit$offset)
  fit$eta <- fit$eta_fixed <- eta; fit$fitted <- exp(eta); fit$cox$info <- -r$hessian; fit$cox$iterations <- it
  sv <- fit$cox$surv
  conc <- cox_concordance(sv$start, sv$stop, sv$status, eta, as.integer(strat), rep(1, fit$nobs))
  fit$cox$concordance <- c(C = unname((conc["concordant"] + conc["tied.x"] / 2) / (conc["concordant"] + conc["discordant"] + conc["tied.x"])), conc)
  fit$cox$details <- NULL                                  # Breslow pieces no longer apply
  fit
}


# exact partial likelihood for tied event times: Newton from the Breslow fit (cox_exact_cpp)
cox_exact_refine <- function(fit) {
  if (!isTRUE(fit$nore)) stop("cox(ties = 'exact') with random effects is not available; use ties = 'efron'")
  if (!is.null(fit$cox$cluster)) stop("cox(ties = 'exact'): cluster-robust standard errors are not available with the exact likelihood")
  if (!is.null(fit$weights) && any(fit$weights != 1)) stop("cox(ties = 'exact'): case weights are not available with the exact likelihood")
  fit$family$ties <- fit$cox$ties <- "exact"
  sv <- fit$cox$surv; strat <- fit$cox$strat
  ev_t <- paste(strat, sv$stop)[sv$status == 1]
  if (!anyDuplicated(ev_t)) return(fit)                    # no tied events: the Breslow fit is the exact likelihood
  X <- fit$X; off <- if (is.null(fit$offset)) rep(0, fit$nobs) else fit$offset
  ev <- function(b) cox_exact_cpp(sv$start, sv$stop, as.integer(sv$status), as.integer(strat), drop(X %*% b) + off, X)
  b <- fit$beta; r <- ev(b); it <- 0L
  for (it in seq_len(100)) {
    step <- tryCatch(solve(-r$hessian, r$gradient), error = function(e) pinv(-r$hessian) %*% r$gradient)
    hl <- 1; repeat { bn <- b + hl * drop(step); rn <- ev(bn); if (is.finite(rn$loglik) && rn$loglik >= r$loglik - 1e-10) break; hl <- hl / 2; if (hl < 1e-8) break }
    conv <- abs(rn$loglik - r$loglik) < 1e-12 * (1 + abs(r$loglik)); b <- bn; r <- rn
    if (conv) break
  }
  V <- tryCatch(solve(-r$hessian), error = function(e) pinv(-r$hessian)); dimnames(V) <- list(names(fit$beta), names(fit$beta))
  r0 <- ev(rep(0, length(b)))
  b <- stats::setNames(b, names(fit$beta))
  fit$beta <- b; fit$vcov <- V; fit$cox$V <- list(model = V, robust = NULL); fit$cox$vdefault <- "model"
  fit$logLik <- r$loglik; fit$deviance <- -2 * r$loglik; fit$cox$loglik_null <- r0$loglik; fit$cox$loglik_fixed <- fit$cox$loglik_ppl <- r$loglik
  fit$cox$tests <- c(LRT = 2 * (r$loglik - r0$loglik), Wald = drop(crossprod(b, solve(V, b))),
                     score = tryCatch(drop(crossprod(r0$gradient, solve(-r0$hessian, r0$gradient))), error = function(e) NA_real_), df = length(b))
  # martingale residuals and survival curves in the Breslow form at the exact estimate
  fit$cox$details <- cox_details(fit$cox$ptr, unname(b), numeric(0))
  eta <- fit$cox$details$eta
  fit$eta <- fit$eta_fixed <- eta; fit$fitted <- exp(eta); fit$cox$info <- -r$hessian; fit$cox$iterations <- it
  conc <- cox_concordance(sv$start, sv$stop, sv$status, eta, as.integer(strat), rep(1, fit$nobs))
  fit$cox$concordance <- c(C = unname((conc["concordant"] + conc["tied.x"] / 2) / (conc["concordant"] + conc["discordant"] + conc["tied.x"])), conc)
  fit
}

# survival curves of AFT fits: S(t | x) and its gradient in (beta, log sigma) from the standardization kernel, one
# profile at a time; delta-method SEs on log H
aft_survfit <- function(fit, nd, times, level) {
  sp <- surv_param_spec(fit); z <- stats::qnorm(1 - (1 - level) / 2)
  if (is.null(times)) { yy <- fit$y; tt <- as.numeric(if (inherits(yy, "Surv") || is.matrix(yy)) yy[, if (ncol(yy) == 3) 2 else 1] else yy)
    lo <- if (sp$positive) max(tt) / 100 else min(tt); times <- seq(lo, max(tt), length.out = 100) }
  times <- sort(times); m <- length(times); W <- diag(m)
  des <- sp$design(nd)
  out <- lapply(seq_len(nrow(nd)), function(i) {
    r <- surv_spec_eval(sp, des$L[i, , drop = FALSE], des$eta[i], times, W)
    S <- drop(r$G); H <- -log(S); J <- t(r$J) / (S * log(S))
    se <- sqrt(pmax(rowSums((J %*% sp$V) * J), 0))
    data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)))
  })
  do.call(rbind, out)
}

# survival curves of parametric survival fits (Royston-Parmar, piecewise exponential), delta-method SEs on log H
param_survfit <- function(fit, newdata, times, level) {
  nd <- as.data.frame(newdata); z <- stats::qnorm(1 - (1 - level) / 2)
  if (identical(fit$type, "rp")) {
    tmax <- exp(fit$rp$knots[length(fit$rp$knots)])
    if (is.null(times)) times <- seq(tmax / 100, tmax, length.out = 100)
    X0 <- pop_L(fit, nd)$L; eta <- drop(X0 %*% fit$beta)
    ng <- length(fit$rp$gamma); sc <- rp_scale[[fit$rp$scale]]
    B <- rp_basis(log(times), fit$rp$knots)
    par <- c(fit$rp$gamma, fit$beta); V <- fit$rp$vcov_all
    out <- lapply(seq_len(nrow(nd)), function(i) {
      u <- drop(B %*% fit$rp$gamma) + eta[i]; S <- sc$S(u); H <- -log(S)
      # d log H / d par through u: d(-log S)/du / H times [B, x]
      dH <- -sc$dlogS(u) / H
      J <- cbind(B, matrix(X0[i, ], length(times), length(fit$beta), byrow = TRUE)) * dH
      se <- sqrt(pmax(rowSums((J %*% V) * J), 0))
      data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)))
    })
    return(do.call(rbind, out))
  }
  # piecewise exponential: H(t) = sum_k exp(alpha_k + eta) * exposure_k(t)
  pw <- fit$pwexp; brk <- c(0, pw$cuts, Inf); K <- length(brk) - 1
  if (is.null(times)) times <- seq(0, max(c(pw$cuts * 1.5, 1)), length.out = 100)
  nd$.interval <- factor(pw$intervals[1], levels = pw$intervals); nd$.exposure <- 1
  X0 <- pop_L(fit, nd)$L
  ia <- grep("^\\.interval", names(fit$beta)); ib <- setdiff(seq_along(fit$beta), ia)
  V <- fit$vcov
  E <- vapply(seq_len(K), function(k) pmax(0, pmin(times, brk[k + 1]) - brk[k]), numeric(length(times)))
  if (!is.matrix(E)) E <- matrix(E, nrow = length(times))
  out <- lapply(seq_len(nrow(nd)), function(i) {
    eta <- sum(X0[i, ib] * fit$beta[ib]); lam <- exp(fit$beta[ia] + eta)
    Hk <- sweep(E, 2, lam, "*"); H <- rowSums(Hk)
    J <- matrix(0, length(times), length(fit$beta)); J[, ia] <- Hk; J[, ib] <- outer(H, X0[i, ib]); J <- J / pmax(H, 1e-300)
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0)); S <- exp(-H)
    data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)))
  })
  do.call(rbind, out)
}

# concordance of a Cox fit, computed when first asked for (it costs as much as the fit itself) and cached
cox_conc <- function(fit) {
  if (!is.null(fit$cox$concordance)) return(fit$cox$concordance)
  if (!is.null(fit$cache) && exists("concordance", envir = fit$cache, inherits = FALSE)) return(get("concordance", envir = fit$cache))
  sv <- fit$cox$surv; w <- if (is.null(fit$weights)) rep(1, length(sv$stop)) else as.numeric(fit$weights)
  conc <- cox_concordance(sv$start, sv$stop, sv$status, fit$eta, as.integer(fit$cox$strat), w)
  out <- c(C = unname((conc["concordant"] + conc["tied.x"] / 2) / (conc["concordant"] + conc["discordant"] + conc["tied.x"])), conc)
  if (!is.null(fit$cache)) assign("concordance", out, envir = fit$cache)
  out
}

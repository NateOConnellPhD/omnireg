# ---------------------------------------------------------------------------------------------
# Kaplan-Meier, restricted mean survival time, cumulative incidence (Aalen-Johansen) and Gray's test.
# ---------------------------------------------------------------------------------------------

# Kaplan-Meier (counting-process data allowed) in O(n log n): numbers at risk from sorted entry and exit
# times, Greenwood variance of the cumulative hazard
km_fast <- function(start, stop, status, w = NULL) {
  if (is.null(w)) w <- rep(1, length(stop))
  ev <- status == 1
  et <- sort(unique(stop[ev]))
  if (!length(et)) return(data.frame(time = numeric(0), n.risk = numeric(0), n.event = numeric(0), surv = numeric(0), varH = numeric(0)))
  dth <- as.numeric(tapply(w[ev], factor(stop[ev], levels = et), sum)); dth[is.na(dth)] <- 0
  # at risk at t: entered before t (start < t) and not yet left (stop >= t)
  os <- order(stop); ss <- stop[os]; ws <- cumsum(w[os]); W <- ws[length(ws)]
  ostart <- order(start); st <- start[ostart]; wst <- cumsum(w[ostart])
  left_before <- c(0, ws)[findInterval(et, ss, left.open = TRUE) + 1]        # stop < t
  entered <- c(0, wst)[findInterval(et, st, left.open = TRUE) + 1]          # start < t
  nr <- entered - left_before
  surv <- cumprod(1 - dth / nr)
  data.frame(time = et, n.risk = nr, n.event = dth, surv = surv, varH = cumsum(ifelse(nr > dth, dth / (nr * (nr - dth)), Inf)))
}

# step function S(t) of a KM table evaluated at t (right-continuous)
km_at <- function(k, t) c(1, k$surv)[findInterval(t, k$time) + 1]

# RMST of one KM table up to tau, with the Greenwood-type variance
km_rmst <- function(k, tau) {
  tt <- k$time[k$time <= tau]; s <- k$surv[k$time <= tau]
  grid <- c(0, tt, tau); sv <- c(1, s)
  area <- diff(grid) * sv
  rm <- sum(area)
  # area from each event time to tau
  A <- rev(cumsum(rev(area)))[-1]
  d <- k$n.event[k$time <= tau]; nr <- k$n.risk[k$time <= tau]
  v <- sum(ifelse(nr > d, A^2 * d / (nr * (nr - d)), 0))
  c(rmst = rm, var = v)
}

#' Restricted mean survival time
#'
#' Kaplan-Meier restricted mean survival time (and restricted mean time lost) up to `tau` for each group of
#' the right-hand side, with the Greenwood-type variance (Klein and Moeschberger; as survival's `rmean` and
#' survRM2), and each group against the first: the difference in RMST and the ratios of RMST and of RMTL
#' (CIs on the log scale for ratios). The default `tau` is the smallest of the groups' largest observed times.
#'
#' Given a fitted survival model instead of a formula, `reg_rmst(fit, newdata, tau)` gives the model's RMST for
#' each covariate profile (row of `newdata`): for parametric models (`aft()`, `flexsurv_rp()`, `pw_exp()`,
#' `psurv()`) the integral of the model's survival curve, by adaptive Gauss-Kronrod quadrature in log time, with
#' delta-method SEs from the parameters' joint covariance; for Cox models the integral of the Breslow curve with
#' influence-function SEs (coefficients and baseline hazard). For RMST standardized over the sample's covariates,
#' see [reg_surv_ate()].
#'
#' With `cluster`, the variances come from the Kaplan-Meier RMST's influence function, -sum_k (dN_i(t_k) -
#' Y_i(t_k) dLambda(t_k)) A(t_k) / Y(t_k) with A(t_k) the area under the curve from t_k to tau, summed within
#' clusters (clustered or recurrent data, cluster-randomized trials); contrasts take each cluster's rows in both
#' groups together. One sorted pass per group.
#' @param formula Surv(time, status) ~ group (or ~ 1), or a fitted survival model
#' @param data data frame (with a fitted model: the covariate profiles)
#' @param tau truncation time
#' @param level confidence level
#' @param cluster cluster identifier: a column name or a vector (cluster-robust variances)
#' @export
reg_rmst <- function(formula, data, tau = NULL, level = 0.95, cluster = NULL) {
  if (inherits(formula, "regfit")) return(rmst_profiles(formula, data, tau, level = level))
  if (is.character(cluster) && length(cluster) == 1) cluster <- data[[cluster]]
  if (!is.null(cluster)) { if (length(cluster) != nrow(data)) stop("cluster: one value per row of data"); data$.rmst_cl <- cluster
    mf <- stats::model.frame(stats::update(formula, . ~ . + .rmst_cl), data); cl <- mf$.rmst_cl; mf$.rmst_cl <- NULL }
  else mf <- stats::model.frame(formula, data)
  sv <- mf[[1]]; if (!inherits(sv, "Surv")) stop("the left-hand side must be a Surv() object")
  if (ncol(sv) == 3) { start <- sv[, 1]; stop <- sv[, 2]; status <- sv[, 3] } else { start <- rep(-Inf, nrow(sv)); stop <- sv[, 1]; status <- sv[, 2] }
  grp <- if (ncol(mf) > 1) interaction(mf[-1], drop = TRUE, sep = ", ") else factor(rep("all", nrow(mf)))
  lv <- levels(grp)
  if (is.null(tau)) tau <- min(vapply(lv, function(l) max(stop[grp == l]), 0))
  else if (any(vapply(lv, function(l) max(stop[grp == l]) < tau, NA))) warning("tau is beyond the last observed time of a group: its RMST extrapolates the last value of the curve")
  z <- stats::qnorm(1 - (1 - level) / 2)
  est <- t(vapply(lv, function(l) { i <- grp == l; km_rmst(km_fast(start[i], stop[i], status[i]), tau) }, numeric(2)))
  se <- sqrt(est[, "var"]); rm <- est[, "rmst"]
  IFs <- NULL
  if (!is.null(cluster)) {
    IFs <- lapply(lv, function(l) { i <- which(grp == l); v <- numeric(length(grp)); v[i] <- km_rmst_if(start[i], stop[i], status[i], tau); v })
    se <- vapply(IFs, function(v) sqrt(sum(rowsum(v, cl)^2)), 0)
  }
  groups <- data.frame(group = lv, rmst = rm, se = se, conf.low = rm - z * se, conf.high = rm + z * se,
                       rmtl = tau - rm, rmtl.conf.low = tau - (rm + z * se), rmtl.conf.high = tau - (rm - z * se), row.names = NULL)
  cmp <- NULL
  if (length(lv) > 1) cmp <- do.call(rbind, lapply(lv[-1], function(l) {
    a <- groups[groups$group == l, ]; b <- groups[groups$group == lv[1], ]
    dif <- a$rmst - b$rmst; sd_ <- sqrt(a$se^2 + b$se^2)
    lr <- log(a$rmst / b$rmst); sr <- sqrt(a$se^2 / a$rmst^2 + b$se^2 / b$rmst^2)
    ll <- log(a$rmtl / b$rmtl); sl <- sqrt(a$se^2 / a$rmtl^2 + b$se^2 / b$rmtl^2)
    if (!is.null(IFs)) { ia <- IFs[[match(l, lv)]]; ib <- IFs[[1]]; csd <- function(v) sqrt(sum(rowsum(v, cl)^2))
      sd_ <- csd(ia - ib); sr <- csd(ia / a$rmst - ib / b$rmst); sl <- csd(-ia / a$rmtl + ib / b$rmtl) }
    data.frame(contrast = paste(l, "vs", lv[1]), measure = c("RMST difference", "RMST ratio", "RMTL ratio"),
               estimate = c(dif, exp(lr), exp(ll)), conf.low = c(dif - z * sd_, exp(lr - z * sr), exp(ll - z * sl)),
               conf.high = c(dif + z * sd_, exp(lr + z * sr), exp(ll + z * sl)),
               p.value = 2 * stats::pnorm(-abs(c(dif / sd_, lr / sr, ll / sl))))
  }))
  structure(list(groups = groups, contrasts = cmp, tau = tau, level = level, clustered = !is.null(cluster)), class = "reg_rmst")
}

# influence function of the Kaplan-Meier RMST to tau for each row (delayed entry allowed)
km_rmst_if <- function(start, stop, status, tau) {
  n <- length(stop); start[!is.finite(start)] <- -Inf
  et <- sort(unique(stop[status == 1 & stop <= tau])); K <- length(et)
  if (!K) return(numeric(n))
  d <- tabulate(match(stop[status == 1 & stop <= tau], et), K)
  so <- sort(stop); sa <- sort(start)
  Y <- (n - findInterval(et, so, left.open = TRUE)) - (n - findInterval(et, sa, left.open = TRUE))   # entry < t <= exit
  S <- cumprod(1 - d / Y)
  A <- rev(cumsum(rev(S * diff(c(et, tau)))))                     # area under S from each event time to tau
  C <- cumsum(A * d / Y^2)
  Ct <- function(t) { k <- findInterval(t, et); ifelse(k == 0, 0, C[pmax(k, 1)]) }
  ev <- status == 1 & stop <= tau; k <- match(stop, et)
  - ifelse(ev, A[k] / Y[k], 0) + Ct(pmin(stop, tau)) - Ct(start)
}

#' @export
print.reg_rmst <- function(x, digits = 4, ...) {
  cat(sprintf("Restricted mean survival time up to tau = %s (Kaplan-Meier; %g%% CI%s)\n\n", signif(x$tau, digits), 100 * x$level,
              if (isTRUE(x$clustered)) ", cluster-robust SEs" else ""))
  g <- x$groups; num <- vapply(g, is.numeric, NA); g[num] <- lapply(g[num], signif, digits); print(g, row.names = FALSE)
  if (!is.null(x$contrasts)) { cat("\n"); cc <- x$contrasts; cc$p.value <- fmt_p(cc$p.value); num <- vapply(cc, is.numeric, NA)
    cc[num] <- lapply(cc[num], signif, digits); print(cc, row.names = FALSE) }
  invisible(x)
}

# Breslow / Efron baseline pieces per stratum for the influence functions: event times, hazard increments,
# risk-set sums S0 and the cumulative integral h(t) of S1 / S0 dH (derivative of H0 in beta, sign flipped)
cox_if_base <- function(start, stop, status, strat, eta, X, efron) {
  S <- max(strat) + 1L; p <- ncol(X); out <- vector("list", S)
  for (s in seq_len(S)) {
    i <- which(strat == s - 1L); r <- exp(eta[i]); Xi <- X[i, , drop = FALSE]
    ev <- status[i] == 1; et <- sort(unique(stop[i][ev])); m <- length(et)
    if (!m) { out[[s]] <- list(time = numeric(0), dH = numeric(0), jump = numeric(0), dC2 = numeric(0), dC2d = numeric(0), h = matrix(0, 0, p)); next }
    # risk-set sums at each event time: entered (start < t) minus left (stop < t)
    os <- order(stop[i]); oa <- order(start[i])
    cr_s <- c(0, cumsum(r[os])); cr_a <- c(0, cumsum(r[oa]))
    cx_s <- rbind(0, apply(Xi[os, , drop = FALSE] * r[os], 2, cumsum)); cx_a <- rbind(0, apply(Xi[oa, , drop = FALSE] * r[oa], 2, cumsum))
    ls <- findInterval(et, stop[i][os], left.open = TRUE) + 1; la <- findInterval(et, start[i][oa], left.open = TRUE) + 1
    S0 <- cr_a[la] - cr_s[ls]; S1 <- cx_a[la, , drop = FALSE] - cx_s[ls, , drop = FALSE]
    fe <- factor(stop[i][ev], levels = et)
    d <- as.numeric(tabulate(fe, m))
    if (efron && any(d > 1)) {
      # Efron: dH = sum_k 1 / (S0 - f_k S0d), f_k = k / d; exact derivatives in the weights of the subjects at risk
      # (dC2) and of the tied deaths (dC2d), and in the coefficients (h)
      S0d <- as.numeric(tapply(r[ev], fe, sum)); S0d[is.na(S0d)] <- 0
      S1d <- rowsum(Xi[ev, , drop = FALSE] * r[ev], fe, reorder = TRUE)[as.character(et), , drop = FALSE]
      dH <- dC2 <- dC2d <- numeric(m); hinc <- matrix(0, m, p)
      for (k in seq_len(m)) { f <- (seq_len(d[k]) - 1) / d[k]; den <- S0[k] - f * S0d[k]
        dH[k] <- sum(1 / den); dC2[k] <- sum(1 / den^2); dC2d[k] <- sum((1 - f) / den^2)
        hinc[k, ] <- colSums(outer(1 / den^2, S1[k, ]) - outer(f / den^2, S1d[k, ])) }
      out[[s]] <- list(time = et, dH = dH, jump = dH / d, dC2 = dC2, dC2d = dC2d, h = apply(hinc, 2, cumsum))
    } else {
      dH <- d / S0
      out[[s]] <- list(time = et, dH = dH, jump = 1 / S0, dC2 = d / S0^2, dC2d = d / S0^2, h = apply(S1 / S0 * dH, 2, cumsum))
    }
    if (!is.matrix(out[[s]]$h)) out[[s]]$h <- matrix(out[[s]]$h, ncol = p)
  }
  out
}

#' Adjusted survival, risk and restricted mean survival time from a survival model
#'
#' g-computation: the survival curve of the whole sample with `treatment` set to each level, averaged over the
#' observed covariates, at `times`, and its integral up to `tau` (the adjusted RMST). Contrasts against the first
#' level: risk differences and ratios, RMST differences and ratios.
#'
#' - Cox models: standard errors from the influence functions of the coefficients, the baseline hazard and the
#'   covariate distribution (as riskRegression's `ate()`; cluster-robust when the model has `cluster()`).
#' - Parametric models (`aft()` with Weibull, exponential, lognormal or log-logistic errors, `flexsurv_rp()`,
#'   `pw_exp()`, `psurv()`): the model's survival function averaged over the rows, the RMST by adaptive
#'   Gauss-Kronrod quadrature in log time (nodes shared by all rows, refined until the 7- and 15-point rules agree
#'   to 1e-12 tau), and standard errors from the delta method with the parameters' joint covariance plus the
#'   variance of the covariate sample. One pass over the rows per arm in C++, with the gradient in every parameter
#'   accumulated in the same pass. Survival at `times` also works for AFT models on the time scale (gaussian,
#'   logistic errors).
#' @param fit a survival model from reg() without random effects: Cox or parametric
#' @param treatment the treatment variable (a factor or binary variable of the model, not a strata variable)
#' @param times times for survival and risk
#' @param tau truncation time for RMST (NULL: none)
#' @param level confidence level
#' @export
reg_surv_ate <- function(fit, treatment, times = NULL, tau = NULL, level = 0.95) {
  if (is.null(times) && is.null(tau)) stop("give times and/or tau")
  sp <- surv_param_spec(fit)
  if (!is.null(sp)) return(surv_ate_param(fit, sp, treatment, times, tau, level))
  if (!identical(fit$type, "cox")) stop("reg_surv_ate(): Cox models or parametric survival models (aft(), flexsurv_rp(), pw_exp(), psurv())")
  if (!isTRUE(fit$nore)) stop("reg_surv_ate(): Cox models without random effects")
  if (!is.null(fit$weights) && any(fit$weights != 1)) stop("reg_surv_ate(): unweighted Cox models")
  if (is.null(times) && is.null(tau)) stop("give times and/or tau")
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]; x <- d[[treatment]]
  if (is.null(x)) stop("treatment '", treatment, "' is not in the data")
  lv <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(x))
  sv <- fit$cox$surv; strat <- as.integer(fit$cox$strat); n <- fit$nobs
  start <- if (is.null(sv$start)) rep(-Inf, n) else sv$start; start[!is.finite(start)] <- -1e300
  eta_f <- as.numeric(fit$eta); X <- fit$X
  base <- cox_if_base(start, sv$stop, sv$status, strat, eta_f, X, identical(fit$cox$ties, "efron"))
  dfb <- as.matrix(cox_residuals(fit, "dfbeta"))
  off <- if (is.null(fit$offset)) 0 else fit$offset
  # RMST grid: event times below tau, with interval widths to the next time (tau last)
  if (!is.null(tau)) { ug <- sort(unique(unlist(lapply(base, `[[`, "time")))); ug <- ug[ug < tau]
    wts <- diff(c(ug, tau)); first <- if (length(ug)) ug[1] else tau }
  arms <- lapply(lv, function(a) {
    nd <- d; nd[[treatment]] <- if (is.factor(x)) factor(rep(a, n), levels = levels(x)) else rep(a, n)
    La <- pop_L(fit, nd)$L; eta_a <- drop(La %*% fit$beta) + off
    out <- list()
    if (!is.null(times)) out$pt <- cox_gcomp_cpp(eta_a, La, strat, base, eta_f, start, sv$stop, as.numeric(sv$status), dfb, sort(times), numeric(0), omni_threads())
    if (!is.null(tau)) { r <- if (length(ug)) cox_gcomp_cpp(eta_a, La, strat, base, eta_f, start, sv$stop, as.numeric(sv$status), dfb, ug, wts, omni_threads())
                         else list(value = 0, IF = rep(0, n))
      out$rmst <- list(value = first + r$value, IF = r$IF) }
    out
  })
  # cluster-robust: influence functions summed within clusters
  agg <- if (!is.null(fit$cox$cluster)) function(v) rowsum(as.matrix(v), fit$cox$cluster) else function(v) as.matrix(v)
  z <- stats::qnorm(1 - (1 - level) / 2)
  se_of <- function(v) sqrt(colSums(agg(v)^2))
  tabs <- list()
  if (!is.null(times)) {
    tt <- sort(times)
    tabs$risk <- do.call(rbind, lapply(seq_along(lv), function(k) { S <- arms[[k]]$pt$surv; se <- se_of(arms[[k]]$pt$IF)
      data.frame(treatment = as.character(lv[k]), time = tt, survival = S, risk = 1 - S, std.error = se,
                 conf.low = pmax(0, 1 - S - z * se), conf.high = pmin(1, 1 - S + z * se)) }))
    tabs$risk_contrasts <- do.call(rbind, lapply(seq_along(lv)[-1], function(k) {
      S1 <- arms[[k]]$pt$surv; S0 <- arms[[1]]$pt$surv; I1 <- arms[[k]]$pt$IF; I0 <- arms[[1]]$pt$IF
      rd <- (1 - S1) - (1 - S0); se_rd <- se_of(I0 - I1)
      lrr <- log((1 - S1) / (1 - S0)); se_lrr <- se_of(-I1 / (1 - S1)[col(I1)] + I0 / (1 - S0)[col(I0)])
      rbind(data.frame(contrast = paste(lv[k], "vs", lv[1]), time = tt, measure = "risk difference", estimate = rd, std.error = se_rd,
                       conf.low = rd - z * se_rd, conf.high = rd + z * se_rd, p.value = 2 * stats::pnorm(-abs(rd / se_rd))),
            data.frame(contrast = paste(lv[k], "vs", lv[1]), time = tt, measure = "risk ratio", estimate = exp(lrr), std.error = exp(lrr) * se_lrr,
                       conf.low = exp(lrr - z * se_lrr), conf.high = exp(lrr + z * se_lrr), p.value = 2 * stats::pnorm(-abs(lrr / se_lrr)))) }))
  }
  if (!is.null(tau)) {
    tabs$rmst <- do.call(rbind, lapply(seq_along(lv), function(k) { v <- arms[[k]]$rmst$value; se <- se_of(arms[[k]]$rmst$IF)
      data.frame(treatment = as.character(lv[k]), rmst = v, std.error = se, conf.low = v - z * se, conf.high = v + z * se) }))
    if (length(lv) > 1) tabs$rmst_contrasts <- do.call(rbind, lapply(seq_along(lv)[-1], function(k) {
      a <- arms[[k]]$rmst; b <- arms[[1]]$rmst; dif <- a$value - b$value; se <- se_of(a$IF - b$IF)
      lr <- log(a$value / b$value); sl <- se_of(a$IF / a$value - b$IF / b$value)
      data.frame(contrast = paste(lv[k], "vs", lv[1]), measure = c("RMST difference", "RMST ratio"), estimate = c(dif, exp(lr)),
                 std.error = c(se, exp(lr) * sl), conf.low = c(dif - z * se, exp(lr - z * sl)), conf.high = c(dif + z * se, exp(lr + z * sl)),
                 p.value = 2 * stats::pnorm(-abs(c(dif / se, lr / sl)))) }))
  }
  structure(c(tabs, list(treatment = treatment, levels = lv, tau = tau, level = level, model = "Cox model", se = "influence-function SEs")), class = "reg_surv_ate")
}

#' @export
print.reg_surv_ate <- function(x, digits = 4, ...) {
  cat(sprintf("Adjusted (g-computation) estimates from a %s for %s; %s, %g%% CIs\n", if (is.null(x$model)) "Cox model" else x$model,
              x$treatment, if (is.null(x$se)) "influence-function SEs" else x$se, 100 * x$level))
  show <- function(lab, d) if (!is.null(d)) { cat("\n", lab, ":\n", sep = ""); y <- d; if (!is.null(y$p.value)) y$p.value <- fmt_p(y$p.value)
    num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], signif, digits); print(y, row.names = FALSE) }
  show("Survival and risk", x$risk); show("Contrasts", x$risk_contrasts)
  if (!is.null(x$tau)) { show(sprintf("Restricted mean survival time up to %s", signif(x$tau, digits)), x$rmst); show("RMST contrasts", x$rmst_contrasts) }
  invisible(x)
}

#' Cumulative incidence (Aalen-Johansen) and Gray's test
#'
#' Cumulative incidence of each cause by group, with Aalen's (1978) variance, and Gray's (1988) K-sample test of
#' the cumulative incidence of each cause across groups (optionally stratified; weight (1 - F)^rho). `plot()` draws the curves with pointwise CIs (log(-log) scale).
#' @param formula Surv(time, status) ~ group (or ~ 1), where status codes censoring by `cencode` and causes by
#'   other values (numbers or factor levels)
#' @param data data frame
#' @param strata optional variable (name) for a stratified test
#' @param cencode the censoring code
#' @param rho power of the weight of Gray's test
#' @param level confidence level
#' @export
reg_cif <- function(formula, data, strata = NULL, cencode = 0, rho = 0, level = 0.95) {
  lhs <- formula[[2]]; if (!is.call(lhs) || length(lhs) < 3) stop("left-hand side: Surv(time, status)")
  tm <- eval(lhs[[2]], data, environment(formula)); st <- eval(lhs[[3]], data, environment(formula))
  rhs <- attr(stats::terms(stats::delete.response(formula)), "term.labels")
  grp <- if (length(rhs)) interaction(lapply(rhs, function(v) eval(str2lang(v), data, environment(formula))), drop = TRUE, sep = ", ") else factor(rep("all", length(tm)))
  sg <- if (is.null(strata)) rep(1L, length(tm)) else as.integer(factor(data[[strata]]))
  ok <- !is.na(tm) & !is.na(st) & !is.na(grp) & !is.na(sg); tm <- tm[ok]; st <- st[ok]; grp <- droplevels(grp[ok]); sg <- sg[ok]
  # integer codes: 0 censored, 1..K the causes (labels kept for output)
  cen <- as.character(st) == as.character(cencode)
  causes <- sort(unique(as.character(st[!cen]))); code <- integer(length(st)); code[!cen] <- match(as.character(st[!cen]), causes)
  gi <- as.integer(grp); o <- order(gi, tm); lv <- levels(grp)
  starts <- c(0L, cumsum(tabulate(gi, length(lv))))
  parts <- list()
  for (g in seq_along(lv)) { i <- o[(starts[g] + 1L):starts[g + 1L]]
    cc <- cif_cpp(tm[i], code[i], length(causes))
    for (k in seq_along(causes)) parts[[length(parts) + 1L]] <- list(group = lv[g], cause = causes[k], d = cc[[k]]) }
  len <- vapply(parts, function(p) length(p$d$time), 0L)
  curves <- data.frame(group = rep(vapply(parts, `[[`, "", "group"), len), cause = rep(vapply(parts, `[[`, "", "cause"), len),
                       time = unlist(lapply(parts, function(p) p$d$time)), est = unlist(lapply(parts, function(p) p$d$est)),
                       var = unlist(lapply(parts, function(p) p$d$var)), stringsAsFactors = FALSE)
  z <- stats::qnorm(1 - (1 - level) / 2)
  se <- sqrt(curves$var); lf <- log(-log(curves$est)); sl <- se / abs(curves$est * log(curves$est))
  curves$conf.low <- ifelse(curves$est > 0 & curves$est < 1, exp(-exp(lf + z * sl)), NA)
  curves$conf.high <- ifelse(curves$est > 0 & curves$est < 1, exp(-exp(lf - z * sl)), NA)
  tests <- NULL; ng <- nlevels(grp)
  so <- if (ng > 1) lapply(split(seq_along(tm), sg), function(i) i[order(tm[i])])       # time order within strata, once
  if (ng > 1) tests <- do.call(rbind, lapply(seq_along(causes), function(k) {
    s <- numeric(ng - 1); V <- matrix(0, ng - 1, ng - 1)
    for (o in so) {
      cz <- as.integer(code[o] != 0L) * (2L - as.integer(code[o] == k))
      r <- gray_test_cpp(tm[o], cz, as.integer(grp[o]) - 1L, ng, rho); s <- s + r$score; V <- V + r$var }
    stat <- drop(crossprod(s, solve(V, s)))
    data.frame(cause = causes[k], statistic = stat, df = ng - 1, p.value = stats::pchisq(stat, ng - 1, lower.tail = FALSE)) }))
  structure(list(curves = curves, tests = tests, level = level, rho = rho, causes = causes, groups = levels(grp)), class = "reg_cif")
}

#' @export
print.reg_cif <- function(x, digits = 4, ...) {
  cat("Cumulative incidence (Aalen-Johansen) with Gray's variance\n")
  if (!is.null(x$tests)) { cat(sprintf("\nGray's test (rho = %g):\n", x$rho)); y <- x$tests; y$p.value <- fmt_p(y$p.value); y$statistic <- signif(y$statistic, digits)
    print(y, row.names = FALSE) }
  cat("\nEstimates at quartiles of follow-up:\n")
  tq <- stats::quantile(x$curves$time, c(0.25, 0.5, 0.75), names = FALSE)
  tab <- do.call(rbind, lapply(split(x$curves, list(x$curves$group, x$curves$cause), drop = TRUE), function(cc)
    data.frame(group = cc$group[1], cause = cc$cause[1], t(vapply(tq, function(t) { i <- findInterval(t, cc$time); if (i == 0) 0 else cc$est[i] }, 0)))))
  names(tab)[3:5] <- paste0("t=", signif(tq, 3)); num <- vapply(tab, is.numeric, NA); tab[num] <- lapply(tab[num], round, digits)
  print(tab, row.names = FALSE); invisible(x)
}

#' @export
plot.reg_cif <- function(x, ci = TRUE, ...) {
  d <- x$curves
  st <- do.call(rbind, lapply(split(d, list(d$group, d$cause), drop = TRUE), function(cc) { z <- cc[1, ]; z$time <- 0; z$est <- 0; z$conf.low <- 0; z$conf.high <- 0; rbind(z, cc) }))
  st$curve <- if (length(x$groups) > 1) st$group else st$cause
  g <- ggplot2::ggplot(st, ggplot2::aes(.data$time, .data$est, colour = .data$curve, fill = .data$curve))
  if (ci) g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), alpha = 0.15, colour = NA, stat = "identity")
  g <- g + ggplot2::geom_step(linewidth = 0.9) + ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Time", y = "Cumulative incidence", colour = NULL, fill = NULL, title = "Cumulative incidence",
                  subtitle = if (!is.null(x$tests)) paste(sprintf("Gray's test, cause %s: p %s", x$tests$cause, fmt_p(x$tests$p.value)), collapse = "; ")) + reg_theme()
  if (length(x$groups) > 1 && length(x$causes) > 1) g <- g + ggplot2::facet_wrap(~ cause, labeller = ggplot2::label_both)
  g
}

# reverse Kaplan-Meier (censoring distribution) evaluated just before each time (left limit) and at t
censor_km <- function(time, status) {
  # censorings as the events; a death at a censoring time leaves the risk set first (prodlim's reverse KM)
  ct <- sort(unique(time[status == 0]))
  if (!length(ct)) return(list(left = function(t) rep(1, length(t)), at = function(t) rep(1, length(t))))
  dc <- tabulate(match(time[status == 0], ct), length(ct))
  st <- sort(time); nr <- length(time) - findInterval(ct, st)             # T > s
  nr <- nr + dc                                                            # plus the censored at s
  k <- list(time = ct, surv = cumprod(1 - dc / nr))
  list(left = function(t) c(1, k$surv)[findInterval(t, k$time, left.open = TRUE) + 1],
       at = function(t) c(1, k$surv)[findInterval(t, k$time) + 1])
}

# IPCW time-dependent AUC (cumulative cases / dynamic controls) of a marker, and the Brier score of risks
td_auc_brier <- function(time, status, marker, risk, t, Gl, Ga) {
  case <- time <= t & status == 1; ctrl <- time > t
  wc <- ifelse(case, 1 / Gl(time), 0); w0 <- if (any(ctrl)) 1 / Ga(t) else 0
  # AUC: sum over case-control pairs of w_i w_j [1(M_i > M_j) + 0.5 1(M_i = M_j)], by ranking
  mc <- marker[case]; m0 <- marker[ctrl]; wcc <- wc[case]
  auc <- NA_real_
  if (length(mc) && length(m0)) {
    s0 <- sort(m0); lt <- findInterval(mc, s0, left.open = TRUE); le <- findInterval(mc, s0)
    auc <- sum(wcc * (lt + 0.5 * (le - lt))) / (sum(wcc) * length(m0))
  }
  F <- risk
  br <- if (!is.null(risk)) mean(ifelse(case, (1 - F)^2 * wc, 0) + ifelse(ctrl, F^2 * w0, 0)) else NA_real_
  # reference: the marginal Kaplan-Meier risk for everyone
  km <- km_fast(rep(-Inf, length(time)), time, status); F0 <- 1 - km_at(km, t)
  br0 <- mean(ifelse(case, (1 - F0)^2 * wc, 0) + ifelse(ctrl, F0^2 * w0, 0))
  c(AUC = auc, Brier = br, Brier_null = br0)
}

#' Time-dependent prediction accuracy of survival models
#'
#' At each of `times`: the cumulative/dynamic AUC with inverse probability of censoring weights (Kaplan-Meier
#' censoring model; as timeROC's `weighting = "marginal"`), the IPCW Brier score of the predicted risks (as
#' riskRegression's `Score(cens.model = "km")`), the null model's Brier score (Kaplan-Meier risk) and the index of
#' prediction accuracy IPA = 1 - Brier / Brier_null; calibration in deciles of predicted risk against
#' Kaplan-Meier risk (`plot()`). Bootstrap CIs (`B > 0`; the model held fixed, in parallel under future.apply).
#' @param fit a Cox, flexible parametric or piecewise exponential fit
#' @param times evaluation times
#' @param newdata optional validation data (with the survival outcome)
#' @param B bootstrap samples for CIs (0 for none)
#' @param level confidence level
#' @export
reg_td_accuracy <- function(fit, times, newdata = NULL, B = 0, level = 0.95) {
  d <- if (is.null(newdata)) fit$frame$data_orig[fit$frame$rows, , drop = FALSE] else as.data.frame(newdata)
  lhs <- if (!is.null(fit$pwexp)) fit$pwexp$formula[[2]] else fit$formula[[2]]
  sv <- eval(lhs, d, fit$frame$env); tt <- sv[, ncol(sv) - 1]; st <- sv[, ncol(sv)]
  lp <- if (identical(fit$type, "cox")) { f2 <- fit; f2$type <- "coxlp"; as.numeric(stats::predict(f2, d, type = "link", re.form = NA)) } else NULL
  # predicted survival at each time for each subject
  Smat <- if (identical(fit$type, "cox")) {
    if (identical(fit$family$family, "clogit")) stop("not for conditional logistic models")
    bh <- cox_basehaz(fit); sc <- cox_strata_new(fit, d)
    vapply(times, function(t) { H0 <- vapply(sort(unique(sc)), function(s) sum(bh$hazard[bh$stratum == s & bh$time <= t]), 0)
      exp(-H0[match(sc, sort(unique(sc)))] * exp(lp - 0)) }, numeric(nrow(d)))
  } else { sf <- reg_survfit(fit, d, times = times); matrix(sf$surv, ncol = length(times), byrow = TRUE) }
  if (!is.matrix(Smat)) Smat <- matrix(Smat, ncol = length(times))
  G <- censor_km(tt, st)
  est <- t(vapply(seq_along(times), function(k) td_auc_brier(tt, st, 1 - Smat[, k], 1 - Smat[, k], times[k], G$left, G$at), numeric(3)))
  res <- data.frame(time = times, est); res$IPA <- 1 - res$Brier / res$Brier_null
  if (B > 0) {
    one <- function(b) { i <- sample.int(length(tt), replace = TRUE); Gb <- censor_km(tt[i], st[i])
      v <- t(vapply(seq_along(times), function(k) td_auc_brier(tt[i], st[i], 1 - Smat[i, k], 1 - Smat[i, k], times[k], Gb$left, Gb$at), numeric(3)))
      cbind(v, 1 - v[, 2] / v[, 3]) }
    bs <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(B), one, future.seed = TRUE) else lapply(seq_len(B), one)
    a <- (1 - level) / 2; arr <- simplify2array(bs)
    for (j in 1:4) { nm <- c("AUC", "Brier", "Brier_null", "IPA")[j]
      q <- apply(arr[, j, , drop = FALSE], 1, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE)
      res[[paste0(nm, ".low")]] <- q[1, ]; res[[paste0(nm, ".high")]] <- q[2, ] }
  }
  # calibration: deciles of predicted risk at each time vs Kaplan-Meier risk in the decile
  cal <- do.call(rbind, lapply(seq_along(times), function(k) { F <- 1 - Smat[, k]; g <- cut(rank(F, ties.method = "first"), 10, labels = FALSE)
    do.call(rbind, lapply(sort(unique(g)), function(q) { i <- g == q; km <- km_fast(rep(-Inf, sum(i)), tt[i], st[i])
      data.frame(time = times[k], decile = q, predicted = mean(F[i]), observed = 1 - km_at(km, times[k])) })) }))
  structure(list(table = res, calibration = cal, B = B, level = level), class = "reg_td_accuracy")
}

#' @export
print.reg_td_accuracy <- function(x, digits = 4, ...) {
  cat("Time-dependent accuracy (IPCW, Kaplan-Meier censoring)", if (x$B) sprintf("; %d bootstrap samples, %g%% CIs", x$B, 100 * x$level), "\n")
  y <- x$table; num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], signif, digits); print(y, row.names = FALSE); invisible(x)
}

#' @export
plot.reg_td_accuracy <- function(x, ...) {
  cd <- x$calibration; cd$time <- factor(paste("t =", signif(cd$time, 3)), levels = unique(paste("t =", signif(cd$time, 3))))
  ggplot2::ggplot(cd, ggplot2::aes(.data$predicted, .data$observed)) + ggplot2::geom_abline(linetype = "dashed", colour = "grey55") +
    ggplot2::geom_line(colour = "#1F3A5F") + ggplot2::geom_point(colour = "#1F3A5F") + ggplot2::facet_wrap(~ time) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Predicted risk", y = "Observed risk (Kaplan-Meier)", title = "Calibration at each time (deciles of predicted risk)") + reg_theme()
}

# group codes of one or more variables as a factor, without converting numbers to strings for every row: codes
# from the sorted distinct values (factor levels kept as they are), crossed in lexicographic order
fast_groups <- function(vars) {
  cd <- lapply(vars, function(x) {
    if (is.factor(x)) list(code = as.integer(x), lab = levels(x))
    else { u <- sort(unique(x)); list(code = match(x, u), lab = as.character(u)) } })
  mkf <- function(code, labs) structure(as.integer(code), levels = labs, class = "factor")    # factor() would coerce to character
  if (length(cd) == 1) { co <- cd[[1]]$code; used <- sort(unique(co)); return(mkf(match(co, used), cd[[1]]$lab[used])) }
  key <- 0; mult <- 1
  for (j in rev(seq_along(cd))) { key <- key + (cd[[j]]$code - 1) * mult; mult <- mult * length(cd[[j]]$lab) }
  uk <- sort(unique(key)); code <- match(key, uk)
  labs <- vapply(uk, function(k) { parts <- character(length(cd)); rem <- k
    for (j in rev(seq_along(cd))) { nl <- length(cd[[j]]$lab); parts[j] <- cd[[j]]$lab[rem %% nl + 1]; rem <- rem %/% nl }
    paste(parts, collapse = ", ") }, "")
  mkf(code, labs)
}

#' Log-rank and Fleming-Harrington tests
#'
#' Tests whether survival differs between the groups of the right-hand side: the log-rank test (Mantel 1966;
#' `rho = 0, gamma = 0`), the Peto-Peto / Prentice test (`rho = 1`), and any Fleming-Harrington G(rho, gamma)
#' test, whose weight at time t is S(t-)^rho (1 - S(t-))^gamma with S the pooled Kaplan-Meier estimate. The
#' statistic is the weighted observed minus expected events per group, referred to a chi-square with K - 1
#' degrees of freedom through the hypergeometric covariance (summed over strata for `strata()` terms). Delayed
#' entry (`Surv(start, stop, status)`) and case weights are allowed; `trend = TRUE` tests a trend across ordered
#' groups (scores 1, ..., K, or the group values when numeric) with one degree of freedom.
#' @param formula `Surv(time, status) ~ group` (several variables are crossed), optionally `+ strata(s)`
#' @param data data frame
#' @param rho,gamma Fleming-Harrington weight exponents
#' @param weights optional case weights
#' @param trend test for trend across ordered groups
#' @return an object of class `reg_logrank`: per group the number at risk at the start, observed and expected
#'   (weighted) events; the chi-square statistic, df and p-value
#' @export
reg_logrank <- function(formula, data, rho = 0, gamma = 0, weights = NULL, trend = FALSE) {
  if (!inherits(formula, "formula") || length(formula) != 3) stop("reg_logrank: formula must be Surv(...) ~ groups")
  sp <- split_specials(formula, "strata")
  data <- as.data.frame(data); rownames(data) <- NULL
  if (length(sp$specials$strata)) {                 # rows with a missing stratum are dropped too
    st0 <- interaction(eval_specials(sp$specials$strata, data, environment(formula)), drop = TRUE)
    data <- data[!is.na(st0), , drop = FALSE]; rownames(data) <- NULL
  }
  mf <- stats::model.frame(sp$formula, data, na.action = stats::na.omit)
  yr <- mf[[1]]; if (!inherits(yr, "Surv")) stop("reg_logrank: the response must be a Surv() object")
  pp <- surv_parts(yr)
  rhs <- attr(stats::terms(sp$formula), "term.labels")
  na <- attr(mf, "na.action"); rows <- if (is.null(na)) seq_len(nrow(data)) else seq_len(nrow(data))[-as.integer(na)]
  one <- function(lab) structure(rep(1L, nrow(mf)), levels = lab, class = "factor")
  g <- if (length(rhs)) fast_groups(lapply(rhs, function(v) mf[[v]])) else one("all")
  st <- if (length(sp$specials$strata)) fast_groups(eval_specials(sp$specials$strata, data[rows, , drop = FALSE], environment(formula))) else one("1")
  w <- if (is.null(weights)) rep(1, nrow(mf)) else as.numeric(weights)[rows]
  if (any(w < 0)) stop("reg_logrank: negative weights")
  K <- nlevels(g)
  if (K < 2) stop("reg_logrank: the right-hand side has fewer than two groups")
  r <- logrank_cpp(pp$start, pp$stop, pp$status, as.integer(g) - 1L, as.integer(st) - 1L, w, K, rho, gamma)
  U <- r$obs - r$exp; V <- r$var
  if (trend) {
    sc <- if (length(rhs) == 1 && is.numeric(mf[[rhs]])) as.numeric(levels(g)) else seq_len(K)
    stat <- sum(sc * U)^2 / drop(crossprod(sc, V %*% sc)); df <- 1
  } else {
    e <- eigen((V + t(V)) / 2, symmetric = TRUE); keep <- e$values > max(e$values) * 1e-10
    Vi <- e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
    stat <- drop(crossprod(U, Vi %*% U)); df <- sum(keep)
  }
  n0 <- as.numeric(tapply(w, g, sum))
  out <- list(table = data.frame(group = levels(g), n = n0, observed = r$obs, expected = r$exp,
                                 `(O-E)^2/E` = U^2 / r$exp, `(O-E)^2/V` = U^2 / diag(V), check.names = FALSE),
              statistic = stat, df = df, p.value = stats::pchisq(stat, df, lower.tail = FALSE), rho = rho, gamma = gamma,
              trend = trend, var = V, stratified = nlevels(st) > 1)
  class(out) <- "reg_logrank"
  out
}

#' @export
print.reg_logrank <- function(x, digits = 4, ...) {
  lab <- if (x$rho == 0 && x$gamma == 0) "Log-rank test" else if (x$rho == 1 && x$gamma == 0) "Peto-Peto test" else sprintf("Fleming-Harrington G(%g, %g) test", x$rho, x$gamma)
  cat(lab, if (x$stratified) "(stratified)", if (x$trend) "for trend", "\n\n")
  print(x$table, digits = digits, row.names = FALSE)
  cat(sprintf("\nChisq = %.*g on %d degrees of freedom, p = %s\n", digits, x$statistic, x$df, format.pval(x$p.value, digits = digits)))
  invisible(x)
}

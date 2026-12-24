# ---------------------------------------------------------------------------------------------
# summary(), anova(), confint(): coefficient tables with SE, df, test statistic, p and CI under
# a choice of denominator df (Satterthwaite, Kenward-Roger, between-within, residual, asymptotic)
# and covariance (model-based or cluster-robust); random-effects tables with Wald CIs.
# ---------------------------------------------------------------------------------------------

# A data frame from columns of one common length (length-one columns recycled) without data.frame()'s checks and
# conversions, and a row-bind of such frames with the same columns: the summary tables are built often (simulation
# loops, tidy()), where data.frame() and rbind() cost more than the computations behind them.
df_fast <- function(...) {
  x <- list(...); n <- if (length(x)) max(lengths(x)) else 0L
  for (j in seq_along(x)) { v <- x[[j]]; if (!is.null(names(v))) names(v) <- NULL; if (length(v) == 1L && n != 1L) v <- rep(v, n); x[[j]] <- v }
  structure(x, class = "data.frame", row.names = .set_row_names(n))
}
rbind_fast <- function(rows) {
  if (length(rows) == 1L) return(rows[[1]])
  nm <- names(rows[[1]])
  if (any(vapply(rows, function(r) !identical(names(r), nm) || any(vapply(r, function(v) is.object(v) || !is.atomic(v) || !is.null(dim(v)), NA)), NA)))
    return(do.call(rbind, rows))                          # classed (factor, Date), matrix or list columns, other orders: rbind()
  out <- lapply(nm, function(v) unlist(lapply(rows, `[[`, v), use.names = FALSE)); names(out) <- nm
  structure(out, class = "data.frame", row.names = .set_row_names(length(out[[1]])))
}

coef_table <- function(fit, ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95) {
  if (identical(fit$type, "bayes")) {       # posterior means, SDs and equal-tailed credible intervals
    bt <- bayes_table(fit, level); bt <- bt[match(names(fit$beta), bt$term), ]
    tab <- data.frame(term = bt$term, estimate = bt$estimate, std.error = bt$std.error, df = NA_real_, statistic = NA_real_, p.value = NA_real_,
                      conf.low = bt$conf.low, conf.high = bt$conf.high, pd = bt$pd, rhat = bt$rhat, ess_bulk = bt$ess_bulk, row.names = NULL)
    attr(tab, "ddf") <- "posterior"; attr(tab, "vcov") <- "posterior"; attr(tab, "level") <- level
    return(tab)
  }
  ddf <- norm_ddf(fit, ddf); vcov <- vtype_resolve(fit, vcov)
  V <- beta_vcov(fit, ddf, vcov, cluster)
  G <- attr(V, "clusters")
  b <- fit$beta; p <- length(b)
  L <- diag(p); dimnames(L) <- list(names(b), names(b))
  se <- sqrt(diag(V))
  df <- contrast_df(fit, L, ddf, vcov, G)
  stat <- ifelse(se > 0, b / se, NA_real_)           # a coefficient fixed by map has no test
  pv <- ifelse(is.finite(df), 2 * stats::pt(-abs(stat), df), 2 * stats::pnorm(-abs(stat)))
  crit <- ifelse(is.finite(df), stats::qt(1 - (1 - level) / 2, df), stats::qnorm(1 - (1 - level) / 2))
  tab <- df_fast(term = names(b) %||% character(0), estimate = unname(b), std.error = unname(se), df = unname(df),
                 statistic = unname(stat), p.value = unname(pv), conf.low = unname(b - crit * se), conf.high = unname(b + crit * se))
  attr(tab, "ddf") <- ddf; attr(tab, "vcov") <- vcov; attr(tab, "level") <- level; attr(tab, "clusters") <- G
  if (!is.null(fit$thresholds)) {
    Vt <- if (identical(fit$type, "gee") && !is.null(fit$gee$Vth)) fit$gee$Vth[[gee_vtype(vcov, fit$gee$vdefault)]] else fit$vcov_thresholds
    st <- sqrt(diag(Vt)); z <- stats::qnorm(1 - (1 - level) / 2)
    attr(tab, "thresholds") <- data.frame(term = names(fit$thresholds), estimate = unname(fit$thresholds), std.error = st,
                                          statistic = fit$thresholds / st, p.value = 2 * stats::pnorm(-abs(fit$thresholds / st)),
                                          conf.low = fit$thresholds - z * st, conf.high = fit$thresholds + z * st, row.names = NULL)
  }
  tab
}

# covariance of the variance parameters (psi, residual-structure parameters, [sigma]) for delta-method CIs
varpar_cov <- function(fit) {
  if (fit$family$code == 0) { vp <- lmm_vp(fit); return(list(est = vp$vp, V = vp$A, names = vp$names, sigma = TRUE)) }
  np <- if (fit$nore) 0 else fit$map$npsi
  if (!np) return(NULL)
  V <- matrix(NA_real_, length(fit$opt_par), length(fit$opt_par))
  if (!is.null(fit$Vpar)) V <- fit$Vpar
  else { Hf <- fit$H[fit$free, fit$free, drop = FALSE]; V[fit$free, fit$free] <- tryCatch(2 * solve(Hf), error = function(e) NA) }
  list(est = fit$opt_par[seq_len(np)], V = V[seq_len(np), seq_len(np), drop = FALSE], names = fit$map$names, sigma = FALSE)
}

re_table <- function(fit, level = 0.95) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  vc <- varpar_cov(fit)
  rows <- list()
  map <- fit$map; np <- if (fit$nore) 0 else map$npsi
  # SDs and correlations as functions of the variance-parameter vector
  f_all <- function(v) {
    psi <- v[seq_len(np)]; s <- if (isTRUE(vc$sigma)) v[length(v)] else 1
    out <- c()
    for (i in seq_along(fit$structs)) {
      if (fit$re[[i]]$kind %in% c("dummy", "fixed", "smooth") || !is.null(fit$re[[i]]$aux_smooth)) next     # smooths: reg_smooths()
      if (isTRUE(fit$structs[[i]]$spatial)) {     # SD, range and smoothness rather than k x k correlations
        p <- psi[map$poff[i] + seq_len(fit$structs[[i]]$npar)]; out <- c(out, log(pmax(s * p[1], 1e-300)), p[-1]); next }
      S <- s^2 * fit$structs[[i]]$cov(psi[map$poff[i] + seq_len(fit$structs[[i]]$npar)])
      sd <- sqrt(pmax(diag(S), 0)); out <- c(out, log(pmax(sd, 1e-300)))
      if (nrow(S) > 1) { R <- S / outer(pmax(sd, 1e-300), pmax(sd, 1e-300)); r <- R[lower.tri(R)]; out <- c(out, atanh(pmin(pmax(r, -1 + 1e-12), 1 - 1e-12))) }
    }
    if (isTRUE(vc$sigma) && fit$family$code == 0) out <- c(out, log(s))
    out
  }
  est <- f_all(vc$est)
  J <- matrix(0, length(est), length(vc$est))
  for (j in seq_along(vc$est)) { h <- 1e-6 * max(1, abs(vc$est[j])); a <- b <- vc$est; a[j] <- a[j] + h; b[j] <- b[j] - h
    J[, j] <- (f_all(a) - f_all(b)) / (2 * h) }
  Vt <- J %*% vc$V %*% t(J); se <- sqrt(pmax(diag(Vt), 0))
  k <- 0
  for (i in seq_along(fit$structs)) {
    r <- fit$re[[i]]; if (r$kind %in% c("dummy", "fixed", "smooth") || !is.null(r$aux_smooth)) next
    grp <- r$group
    if (isTRUE(fit$structs[[i]]$spatial)) {
      lab <- c("sd", "range", "smoothness")[seq_len(fit$structs[[i]]$npar)]
      for (a in seq_along(lab)) { k <- k + 1; bad <- !is.finite(se[k]) || se[k] == 0
        rows[[length(rows) + 1]] <- df_fast(group = grp, term = paste0(fit$structs[[i]]$type, "(", paste(deparse(r$lhs), collapse = ""), ")"),
                                               type = lab[a], estimate = exp(est[k]), conf.low = if (bad) NA else exp(est[k] - z * se[k]),
                                               conf.high = if (bad) NA else exp(est[k] + z * se[k])) }
      next
    }
    cn <- colnames(fit$re_Xt[[i]]); kk <- length(cn)
    idx_sd <- k + seq_len(kk); k <- k + kk
    for (a in seq_len(kk)) {
      j <- idx_sd[a]; s <- exp(est[j]); bad <- s < 1e-6 || !is.finite(se[j]) || se[j] == 0
      rows[[length(rows) + 1]] <- df_fast(group = grp, term = cn[a], type = "sd", estimate = if (s < 1e-100) 0 else s,
                                             conf.low = if (bad) NA else exp(est[j] - z * se[j]), conf.high = if (bad) NA else exp(est[j] + z * se[j]))
    }
    if (kk > 1) {
      nmat <- outer(cn, cn, function(x, y) paste(y, x, sep = " , ")); labs <- nmat[lower.tri(nmat)]
      for (a in seq_along(labs)) { k <- k + 1; rr <- tanh(est[k]); bad <- !is.finite(se[k]) || se[k] == 0
        rows[[length(rows) + 1]] <- df_fast(group = grp, term = labs[a], type = "cor", estimate = rr,
                                               conf.low = if (bad) NA else tanh(est[k] - z * se[k]), conf.high = if (bad) NA else tanh(est[k] + z * se[k])) }
    }
  }
  if (fit$family$code == 0) {
    j <- length(est); s <- fit$sigma
    rows[[length(rows) + 1]] <- df_fast(group = "Residual", term = "", type = "sd", estimate = s,
                                           conf.low = exp(log(s) - z * se[j]), conf.high = exp(log(s) + z * se[j]))
  }
  out <- if (length(rows)) rbind_fast(rows) else data.frame()
  # structure parameters (correlation of ar1 / cs / toeplitz terms, residual-structure parameters)
  extra <- list()
  if (np) for (i in seq_along(fit$structs)) {
    st <- fit$structs[[i]]; if (st$type %in% c("us", "diag", "homdiag", "rr") || isTRUE(st$spatial) || fit$re[[i]]$kind != "term") next
    nmp <- st$names; pv <- fit$psi[[i]]; ii <- map$poff[i] + seq_len(st$npar)
    sev <- sqrt(pmax(diag(vc$V)[ii], 0))
    for (j in seq_along(nmp)) if (!startsWith(nmp[j], "sd")) extra[[length(extra) + 1]] <-
      data.frame(group = fit$re[[i]]$group, parameter = paste0(st$type, ": ", nmp[j]), estimate = pv[j], std.error = sev[j])
  }
  if (!is.null(fit$rs_par)) {
    ii <- np + seq_along(fit$rs_par); sev <- sqrt(pmax(diag(vc$V)[ii], 0))
    for (j in seq_along(fit$rs_par)) extra[[length(extra) + 1]] <- data.frame(group = "Residual", parameter = names(fit$rs_par)[j],
                                                                               estimate = unname(fit$rs_par[j]), std.error = sev[j])
  }
  attr(out, "structure_parameters") <- if (length(extra)) do.call(rbind, extra) else NULL
  out
}

#' Summary of a fitted model
#'
#' @param object a model fitted by reg()
#' @param ddf denominator df: "Satterthwaite" (default for linear mixed models), "Kenward-Roger",
#'   "between-within", "residual", or "asymptotic" (z tests; default for non-gaussian families)
#' @param vcov "model" (default) or cluster-robust "CR0", "CR1", "CR2" (Bell-McCaffrey / Pustejovsky-Tipton) or "CR3" (models without random effects)
#' @param cluster cluster for robust covariance: vector, column name or one-sided formula; default
#'   the random-effects grouping factor with the fewest levels
#' @param level confidence level
#' @param ... unused
#' @export
summary.regfit <- function(object, ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95, ...) {
  if (identical(object$type, "bayes")) return(structure(list(fit = object, fixed = coef_table(object, level = level), random = NULL, level = level,
                                                             posterior = bayes_table(object, level)), class = "summary.regfit"))
  fx <- coef_table(object, ddf, vcov, cluster, level)
  if (identical(object$type, "gee")) return(structure(list(fit = object, fixed = fx, random = NULL, level = level, fitstats = object$gee$qic), class = "summary.regfit"))
  if (identical(object$type, "clm")) return(structure(list(fit = object, fixed = fx, level = level), class = "summary.regfit"))
  if (object$type %in% c("rq", "lqmm", "rlmm")) return(structure(list(fit = object, fixed = fx, level = level), class = "summary.regfit"))
  if (identical(object$type, "categorical")) return(structure(list(fit = object, fixed = fx, level = level,
                                                            random = if (length(object$varcor)) tryCatch(re_table(object, level), error = function(e) NULL) else NULL),
                                                       class = "summary.regfit"))
  if (identical(object$type, "cox")) return(structure(list(fit = object, fixed = fx, level = level,
                                                            random = if (length(object$varcor)) tryCatch(re_table(object, level), error = function(e) NULL) else NULL),
                                                       class = "summary.regfit"))
  rt <- if (length(object$varcor) || object$family$code == 0) tryCatch(re_table(object, level), error = function(e) NULL) else NULL
  st <- if (length(object$smooth_var)) tryCatch(reg_smooths(object), error = function(e) NULL) else NULL
  structure(list(fit = object, fixed = fx, random = rt, smooth = st, level = level,
                 fitstats = c(logLik = object$logLik, AIC = -2 * object$logLik + 2 * object$npar,
                              BIC = -2 * object$logLik + log(object$nobs) * object$npar, deviance = object$deviance, npar = object$npar)),
            class = "summary.regfit")
}

fmt_p <- function(p) ifelse(is.na(p), "", format.pval(p, digits = 3, eps = 1e-4))

#' @export
print.summary.regfit <- function(x, digits = 4, ...) {
  fit <- x$fit
  if (identical(fit$type, "bayes")) return(invisible(print_bayes(fit, TRUE, x$level, digits)))
  if (identical(fit$type, "cox")) return(invisible(print_cox_summary(x, digits)))
  if (identical(fit$type, "categorical")) return(invisible(print_categorical(fit, x, digits, x$level)))
  if (identical(fit$type, "clm")) return(invisible(print_clm(fit, TRUE, digits, x$level)))
  if (identical(fit$type, "lqmm")) return(invisible(print_lqmm(fit, x, digits)))
  if (identical(fit$type, "rlmm")) return(invisible(print_rlmm(fit, x, digits)))
  if (identical(fit$type, "rq")) {
    cat(sprintf("Quantile regression, tau = %g [omnireg]\n", fit$rq$tau))
    cat("Formula: ", paste(deparse(fit$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
    fx <- x$fixed
    vl <- c(nid = "Hendricks-Koenker sandwich (nid)", iid = "iid sparsity", ker = "Powell kernel sandwich", boot = "bootstrap", model = "Hendricks-Koenker sandwich (nid)")[attr(fx, "vcov")]
    cat(sprintf("n = %d | check-loss objective %.4f\n\nCoefficients (z tests; %s SE; %g%% CI)\n", fit$nobs, fit$rq$objective, vl, 100 * x$level))
    print(data.frame(Estimate = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), z = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value),
                     Lower = signif(fx$conf.low, digits), Upper = signif(fx$conf.high, digits), row.names = fx$term, check.names = FALSE))
    return(invisible(x))
  }
  if (identical(fit$type, "gee")) {
    cat(model_title(fit), " [omnireg]\n", sep = "")
    cat("Formula: ", paste(deparse(fit$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
    gee_header(fit, digits)
    fx <- x$fixed; vt <- attr(fx, "vcov")
    vlab <- switch(vt, robust = "robust (sandwich) SE", model = "model-based (naive) SE", MD = "Mancl-DeRouen bias-corrected robust SE",
                   KC = "Kauermann-Carroll bias-corrected robust SE", FG = "Fay-Graubard bias-corrected robust SE", MBN = "Morel-Bokossa-Neerchal small-sample robust SE", ipw = "robust SE with the dropout weights' estimation (IPW)", CR1 = "robust SE x G/(G-1)")
    cat(sprintf("\nCoefficients (%s; %s; %g%% CI)\n", vlab, if (attr(fx, "ddf") == "cluster") sprintf("t tests, %d df", fit$gee$clusters - length(fit$beta)) else "z tests", 100 * x$level))
    tab <- data.frame(Estimate = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), stat = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value),
                      Lower = signif(fx$conf.low, digits), Upper = signif(fx$conf.high, digits), row.names = fx$term, check.names = FALSE)
    names(tab)[3] <- if (attr(fx, "ddf") == "cluster") "t" else "z"
    print(tab)
    th <- attr(fx, "thresholds")
    if (!is.null(th)) { cat("\nThresholds\n"); print(data.frame(Estimate = signif(th$estimate, digits), SE = signif(th$std.error, digits),
                                                                Lower = signif(th$conf.low, digits), Upper = signif(th$conf.high, digits), row.names = th$term, check.names = FALSE)) }
    if (length(fit$frame$dropped)) cat("Dropped (aliased) columns:", paste(fit$frame$dropped, collapse = ", "), "\n")
    return(invisible(x))
  }
  cat(model_title(fit), " [omnireg]\n", sep = "")
  cat("Formula: ", paste(deparse(fit$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  fs <- x$fitstats
  if (!is.null(fit$svy)) cat(sprintf("n = %d | %d PSUs in %d strata, %d stage%s%s | design-weighted pseudo-likelihood", fit$nobs, fit$svy$nPSU, fit$svy$nstrata,
                                     fit$svy$stages, if (fit$svy$stages > 1) "s" else "", if (fit$svy$domain) " | domain estimate" else ""))
  else if (identical(fit$type, "rglm")) cat(sprintf("n = %d | %d Newton iterations", fit$nobs, fit$robust$iterations))
  else if (identical(fit$type, "rlm")) cat(sprintf("robust residual scale %.4g | n = %d | %s", fit$sigma, fit$nobs,
                                              if (fit$robust$method == "MM") sprintf("S-estimate scale %.4g", fit$robust$init$scale) else sprintf("%d IRLS iterations", fit$robust$iterations)))
  else cat(sprintf("%s %.2f | logLik %.2f | AIC %.2f | BIC %.2f | n = %d", if (fit$REML) "REML criterion" else "deviance",
              fit$deviance, fs["logLik"], fs["AIC"], fs["BIC"], fit$nobs))
  if (length(fit$ngrps)) cat(" | groups: ", paste(sprintf("%s %d", names(fit$ngrps), fit$ngrps), collapse = ", "), sep = "")
  cat("\n")
  rt <- if (is.null(fit$svy)) x$random else NULL
  if (!is.null(rt) && nrow(rt)) {
    if (fit$nore) cat(sprintf("\nResidual standard deviation (Wald %g%% CI on the log scale)\n", 100 * x$level))
    else cat(sprintf("\nRandom effects (Wald %g%% CIs on the log-SD / atanh-correlation%s scale)\n", 100 * x$level,
                     if (any(rt$type %in% c("range", "smoothness"))) " / log-range" else ""))
    r2 <- rt; r2$estimate <- signif(r2$estimate, digits); r2$conf.low <- signif(r2$conf.low, digits); r2$conf.high <- signif(r2$conf.high, digits)
    names(r2) <- c("Group", "Term", "", "Estimate", "Lower", "Upper")
    r2[[3]] <- ifelse(r2[[3]] == "sd", "SD", ifelse(r2[[3]] == "cor", "Corr", ifelse(r2[[3]] == "range", "Range", "Smoothness")))
    print(r2, row.names = FALSE, na.print = "")
    sp <- attr(rt, "structure_parameters")
    if (!is.null(sp)) { cat("Structure parameters:\n"); sp$estimate <- signif(sp$estimate, digits); sp$std.error <- signif(sp$std.error, digits); print(sp, row.names = FALSE) }
  }
  fx <- x$fixed
  ddf_lab <- c(satterthwaite = "Satterthwaite df", `kenward-roger` = "Kenward-Roger df and adjusted SE",
               `kenward-roger-observed` = "Kenward-Roger df and adjusted SE (observed information)",
               `between-within` = "between-within df", residual = "residual df", asymptotic = "z tests")[attr(fx, "ddf")]
  vlab <- if (isTRUE(fit$ipw_print)) "M-estimation SE including the propensity model" else if (attr(fx, "vcov") == "design") sprintf("design-based SE by linearization (%d PSUs, %d strata, %d df)", fit$svy$nPSU, fit$svy$nstrata, fit$svy$df)
    else if (attr(fx, "vcov") == "model") "model-based SE" else if (attr(fx, "vcov") == "CR2")
    sprintf("cluster-robust CR2 SE (%d clusters, Bell-McCaffrey Satterthwaite df)", attr(fx, "clusters")) else
    sprintf("cluster-robust %s SE (%d clusters, df = clusters - 1)", attr(fx, "vcov"), attr(fx, "clusters"))
  cat(sprintf("\nFixed effects (%s; %s; %g%% CI)\n", if (attr(fx, "vcov") == "model") ddf_lab else "t tests", vlab, 100 * x$level))
  tab <- data.frame(Estimate = signif(fx$estimate, digits), SE = signif(fx$std.error, digits),
                    df = ifelse(is.finite(fx$df), sprintf("%.1f", fx$df), "Inf"),
                    stat = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value),
                    Lower = signif(fx$conf.low, digits), Upper = signif(fx$conf.high, digits), row.names = fx$term, check.names = FALSE)
  names(tab)[4] <- if (all(!is.finite(fx$df))) "z" else "t"
  if (all(!is.finite(fx$df))) tab$df <- NULL
  nsc <- unlist(lapply(fit$smooths, `[[`, "fixnames"))       # null-space columns belong to their smooth's test
  if (!is.null(x$smooth) && length(nsc)) tab <- tab[!rownames(tab) %in% nsc, , drop = FALSE]
  if (nrow(tab)) print(tab) else cat("(none outside the smooth terms)\n")
  if (!is.null(st <- x$smooth)) {
    sname <- attr(st, "statistic")
    cat(sprintf("\nSmooth terms (edf; Wood 2013 test of each whole smooth, null space included%s)\n",
                if (sname == "F") sprintf("; residual df %.1f", attr(st, "residual.df")) else ""))
    stab <- data.frame(edf = sprintf("%.2f", st$edf), Ref.df = sprintf("%.2f", st$ref.df), stat = sprintf("%.3f", st$statistic),
                       p = fmt_p(st$p.value), row.names = st$term, check.names = FALSE)
    names(stab)[3] <- sname
    print(stab)
  }
  th <- attr(fx, "thresholds")
  if (!is.null(th)) {
    cat("\nThresholds (cut-points on the latent scale)\n")
    print(data.frame(Estimate = signif(th$estimate, digits), SE = signif(th$std.error, digits), Lower = signif(th$conf.low, digits),
                     Upper = signif(th$conf.high, digits), row.names = th$term))
  }
  aux_tab <- function(b, V, lab) {
    z <- stats::qnorm(1 - (1 - x$level) / 2); se <- sqrt(pmax(diag(V), 0)); st <- b / se
    cat(sprintf("\n%s\n", lab))
    print(data.frame(Estimate = signif(b, digits), SE = signif(se, digits), z = sprintf("%.3f", st), p = fmt_p(2 * stats::pnorm(-abs(st))),
                     Lower = signif(b - z * se, digits), Upper = signif(b + z * se, digits), row.names = names(b), check.names = FALSE))
  }
  aux_smooth_tab <- function(part) {                 # smooths of the zero / dispersion model: edf and Wood (2013) tests
    st <- tryCatch(reg_smooths(fit, part), error = function(e) NULL); if (is.null(st)) return(invisible())
    cat("Smooth terms of this part (edf; Wood 2013 test, null space included)\n")
    print(data.frame(edf = sprintf("%.2f", st$edf), Ref.df = sprintf("%.2f", st$ref.df), Chi.sq = sprintf("%.3f", st$statistic),
                     p = fmt_p(st$p.value), row.names = st$term, check.names = FALSE))
  }
  hide_null <- function(b, V, part) { nsc <- unlist(lapply(smooth_index(fit, part), `[[`, "fixnames"))
    keep <- !names(b) %in% nsc; list(b = b[keep], V = V[keep, keep, drop = FALSE]) }
  if (!is.null(fit$zi)) { h <- hide_null(fit$zi, fit$vcov_zi, "zi")
    if (length(h$b)) aux_tab(h$b, h$V, if (fit$family$zero == "hurdle") "Hurdle model (logit of P(y = 0))"
                                       else "Zero-inflation model (logit of the structural-zero probability)")
    else cat(if (fit$family$zero == "hurdle") "\nHurdle model (logit of P(y = 0))\n" else "\nZero-inflation model (logit of the structural-zero probability)\n")
    aux_smooth_tab("zi") }
  for (blk in fit$aux_blocks) aux_tab(blk$est, blk$V, blk$title)
  if (isTRUE(fit$aux$user_disp)) { h <- hide_null(fit$disp_coef, fit$vcov_disp, "disp")
    if (length(h$b)) aux_tab(h$b, h$V, sprintf("Dispersion model (log of %s)", fit$family$disp_name))
    else cat(sprintf("\nDispersion model (log of %s)\n", fit$family$disp_name))
    aux_smooth_tab("disp") }
  if (!is.null(fit$dispersion)) {
    z <- stats::qnorm(1 - (1 - x$level) / 2); d <- fit$dispersion
    if (!is.finite(d[2]) || d[2] == 0) cat(sprintf("\n%s: %.4g  (fixed)\n", fit$family$disp_name, d[1]))
    else cat(sprintf("\n%s: %.4g  (%g%% CI %.4g to %.4g)\n", fit$family$disp_name, d[1], 100 * x$level, d[1] * exp(-z * d[2]), d[1] * exp(z * d[2])))
  }
  if (!is.null(fp <- fit$family_params)) {          # intervals on the unconstrained scale, mapped back
    z <- stats::qnorm(1 - (1 - x$level) / 2); se <- sqrt(pmax(diag(fp$vcov_raw), 0)); tr <- fit$family$params$tr
    lo <- tr(fp$raw - z * se); hi <- tr(fp$raw + z * se)
    cat(if (is.null(fit$dispersion)) "\n", sprintf("%s: %.4g  (%g%% CI %.4g to %.4g)\n", names(fp$estimate), fp$estimate, 100 * x$level,
                                                   pmin(lo, hi), pmax(lo, hi)), sep = "")
  }
  if (!fit$nore && length(fit$psi)) {
    sdz <- unlist(lapply(seq_along(fit$structs), function(i) { st <- fit$structs[[i]]; p <- fit$psi[[i]]
      if (!length(p) || fit$re[[i]]$kind == "smooth" || !is.null(fit$re[[i]]$aux_smooth)) return(FALSE); if (st$type == "us") { k <- st$k; d <- if (k == 1) 1 else cumsum(c(1, k:2)); p[d] <= 1e-6 } else p[st$lower == 0 & is.finite(st$lower)] <= 1e-6 }))
    sg <- reg_singular(fit)
    if (isTRUE(sg)) cat("\nNote: singular fit (boundary estimate):", paste(attr(sg, "detail"), collapse = "; "), "\n")
  }
  r2 <- if (fit$type %in% c("rlm", "rglm", "rp", "ic_cox") || !is.null(fit$svy) || !is.null(fit$ipw) || !is.null(fit$pwexp)) NULL else tryCatch(reg_r2(fit), error = function(e) NULL)
  if (!is.null(r2) && is.finite(r2$R2_marginal)) {
    cat(sprintf("\nR-squared (Nakagawa): marginal %.3f, conditional %.3f", r2$R2_marginal, r2$R2_conditional))
    if (length(r2$ICC)) cat(sprintf("; ICC %s", paste(sprintf("%s %.3f", names(r2$ICC), r2$ICC), collapse = ", ")))
    cat("\n")
  }
  if (length(fit$frame$dropped)) cat("Dropped (aliased) columns:", paste(fit$frame$dropped, collapse = ", "), "\n")
  if (!identical(fit$convergence, 0L) && !identical(fit$convergence, 0)) cat("Optimizer message:", fit$message, "\n")
  cv <- if (!fit$type %in% c("lm")) tryCatch(conv_check(fit, cached_only = TRUE), error = function(e) NULL) else NULL
  if (!is.null(cv) && is.finite(cv$max_grad_se %||% NA))
    cat(sprintf("Convergence: %s (largest gradient x SE %s; smallest eigenvalue of the scaled Hessian %s)\n", cv$status,
                format(signif(cv$max_grad_se, 2)), if (is.finite(cv$min_eigen)) format(signif(cv$min_eigen, 2)) else "none"))
  invisible(x)
}

#' Tidy coefficient table
#' @param fit a model fitted by reg()
#' @param effects "fixed", "random" or "all"
#' @param ... passed to summary(): ddf, vcov, cluster, level
#' @export
reg_tidy <- function(fit, effects = c("fixed", "random", "all"), ...) {
  effects <- match.arg(effects); s <- summary(fit, ...)
  if (effects == "fixed") return(s$fixed)
  if (effects == "random") return(s$random)
  list(fixed = s$fixed, random = s$random)
}

#' Confidence intervals
#'
#' @param object a model fitted by reg()
#' @param parm optional subset of parameter names
#' @param level confidence level
#' @param method "Wald" (fixed effects, with the chosen df and covariance), "profile" (profile
#'   likelihood for fixed effects and variance parameters) or "boot" (bootstrap intervals from [reg_boot()]: rows, or
#'   clusters for mixed models and GEE, percentile unless `ci` is given)
#' @param ddf,vcov,cluster settings for Wald intervals (see summary.regfit)
#' @param B,seed bootstrap settings (replicates, seed)
#' @param ... with method = "boot", further arguments to reg_boot() (type, ci, cluster, statistic)
#' @export
confint.regfit <- function(object, parm, level = 0.95, method = c("Wald", "profile", "boot"), ddf = NULL, vcov = NULL,
                          cluster = NULL, B = 500, seed = NULL, ...) {
  method <- match.arg(method)
  if (method != "Wald" && identical(object$type, "bayes")) stop("Bayesian fits: the intervals are posterior credible intervals (method = \"Wald\" returns them)")
  if (method == "profile" && identical(object$type, "gee")) stop("GEE fits have no likelihood: use method = \"Wald\" or \"boot\"")
  if (method != "Wald") {
    tab <- if (method == "profile") reg_profile(object, level) else reg_boot(object, B, seed, level, ...)$ci
    out <- cbind(tab$conf.low, tab$conf.high); rownames(out) <- tab$term
    colnames(out) <- sprintf("%.1f %%", 100 * c((1 - level) / 2, 1 - (1 - level) / 2))
    if (!missing(parm)) out <- out[parm, , drop = FALSE]
    return(out)
  }
  fx <- coef_table(object, ddf, vcov, cluster, level)
  out <- cbind(fx$conf.low, fx$conf.high); rownames(out) <- fx$term
  colnames(out) <- sprintf("%.1f %%", 100 * c((1 - level) / 2, 1 - (1 - level) / 2))
  if (!missing(parm)) out <- out[parm, , drop = FALSE]
  out
}

# ---- Type III hypothesis matrices (coding-invariant: sum-to-zero contrasts mapped to the fit's coding)
type3_L <- function(fit) {
  if (!is.null(fit$cache$type3)) return(fit$cache$type3)
  tt <- fit$frame$terms; d <- fit$frame$data
  labs <- attr(tt, "term.labels")
  Xo <- fit$X
  mf <- stats::model.frame(tt, d)
  fac <- names(which(vapply(mf, function(v) is.factor(v) || is.character(v) || is.logical(v), NA)))
  fac <- setdiff(fac, names(mf)[1])
  ctr <- stats::setNames(rep(list("contr.sum"), length(fac)), fac)
  sm_cols <- unlist(lapply(fit$smooths, `[[`, "fixnames")); sm_cols <- intersect(sm_cols, colnames(Xo))
  build <- function(rows) {
    mm <- if (is.null(rows)) mf else mf[rows, , drop = FALSE]
    Xs <- stats::model.matrix(tt, mm, contrasts.arg = if (length(fac)) ctr else NULL)
    asg <- attr(Xs, "assign")
    Xr <- if (is.null(rows)) Xo else Xo[rows, , drop = FALSE]
    if (length(sm_cols)) { Xs <- cbind(Xs, Xr[, sm_cols, drop = FALSE]); asg <- c(asg, rep(-1L, length(sm_cols))) }
    # models without an intercept column in X (ordinal: thresholds take its place): map onto [1, X] so the
    # map stays exact, then drop the intercept column (zero in every non-intercept row)
    if ("(Intercept)" %in% colnames(Xs) && !"(Intercept)" %in% colnames(Xr)) Xr <- cbind(`(Intercept)` = 1, Xr)
    list(Xs = Xs, asg = asg, Xr = Xr)
  }
  # The map Xo = Xs %*% map holds row by row, so a subset of rows with the same rank determines it:
  # every observed combination of the factors plus an evenly spaced sample (no RNG use).
  b <- NULL
  if (nrow(mf) > 4000 && nrow(mf) == nrow(Xo)) {
    code <- numeric(nrow(mf))
    for (v in fac) { z <- as.integer(factor(mf[[v]])); code <- code * (max(z, na.rm = TRUE) + 1) + z }
    rows <- sort(unique(c(if (length(fac)) which(!duplicated(code)), round(seq(1, nrow(mf), length.out = 3000)))))
    b <- build(rows)
    if (qr(b$Xs)$rank != ncol(b$Xr) || qr(b$Xr)$rank != ncol(b$Xr)) b <- NULL
  }
  if (is.null(b)) b <- build(NULL)
  Xs <- b$Xs; asg <- b$asg
  map <- qr.coef(qr(Xs), b$Xr); map[is.na(map)] <- 0
  if (ncol(map) > ncol(Xo)) map <- map[, colnames(Xo), drop = FALSE]
  out <- list()
  for (i in seq_along(labs)) {
    rows <- which(asg == i)
    if (!length(rows)) next
    L <- map[rows, , drop = FALSE]; L <- L[rowSums(abs(L)) > 1e-10, , drop = FALSE]
    if (nrow(L)) { L <- zapsmall(L); out[[labs[i]]] <- L }
  }
  smooth_lab <- unique(sub("\\.lin[0-9]+$", "", sm_cols))
  for (s in smooth_lab) { cols <- which(startsWith(colnames(Xo), paste0(s, ".lin"))); L <- matrix(0, length(cols), ncol(Xo)); L[cbind(seq_along(cols), cols)] <- 1
    colnames(L) <- colnames(Xo); out[[paste0(s, " (linear part)")]] <- L }
  fit$cache$type3 <- out
  out
}

# F (or chi-square) test of L beta = 0
wald_F <- function(fit, L, ddf, vtype = "model", cluster = NULL) {
  L <- rbind(L)
  if (identical(fit$type, "gee")) {
    V <- beta_vcov(fit, ddf, vtype); q <- lrank(L); d <- L %*% fit$beta
    Fv <- drop(t(d) %*% pinv(L %*% V %*% t(L)) %*% d) / q
    return(c(F = Fv, numdf = q, dendf = if (ddf == "cluster") fit$gee$clusters - length(fit$beta) else Inf))
  }
  if (vtype == "model" && ddf %in% c("kenward-roger", "kenward-roger-observed")) { k <- kr_test(fit, L, info = if (ddf == "kenward-roger") "expected" else "observed")
    return(c(F = k$F, numdf = k$numdf, dendf = k$dendf)) }
  if (vtype == "model" && ddf == "satterthwaite") { s <- satt_F(fit, L); return(c(F = s$F, numdf = s$numdf, dendf = s$dendf)) }
  V <- beta_vcov(fit, ddf, vtype, cluster)
  if (vtype == "CR2") return(cr2_htz(fit$cache$cr2_last, L, fit$beta))
  q <- lrank(L)
  d <- L %*% fit$beta
  VL <- L %*% V %*% t(L)
  Fv <- drop(t(d) %*% pinv(VL) %*% d) / q
  dendf <- if (identical(vtype, "design")) fit$svy$df else if (vtype != "model") attr(V, "clusters") - 1 else if (ddf == "asymptotic") Inf else if (ddf == "residual") fit$nobs - length(fit$beta)
           else { bw <- bw_df(fit); nz <- which(colSums(abs(L)) > 1e-12); min(bw[nz]) }
  c(F = Fv, numdf = q, dendf = dendf)
}

#' Analysis of variance / deviance
#'
#' With one model: Type III tests of each fixed-effect term (coding-invariant), with the chosen
#' denominator df. With several models: likelihood-ratio tests (REML fits of linear mixed models
#' with different fixed effects are refitted by ML).
#' @param object a model fitted by reg()
#' @param ... further regfit objects for likelihood-ratio tests
#' @param type "III" (default; tests that do not depend on the contrast coding), "II" (hierarchical, SAS / lmerTest
#'   containment) or "I" (sequential); also 3, 2, 1
#' @param ddf,vcov,cluster as in summary.regfit
#' @export
anova.regfit <- function(object, ..., type = c("III", "II", "I"), ddf = NULL, vcov = NULL, cluster = NULL) {
  type <- match.arg(as.character(type)[1], c("III", "II", "I", "3", "2", "1"))
  type <- c(`3` = "III", `2` = "II", `1` = "I", III = "III", II = "II", I = "I")[[type]]
  if (identical(object$type, "bayes")) stop("Bayesian fits: use effects() for posterior contrasts, or reg_draws() for the draws")
  others <- list(...)
  vcov <- vtype_resolve(object, vcov)
  others <- others[vapply(others, inherits, NA, "regfit")]
  if (length(others) && identical(object$type, "gee")) stop("GEE fits have no likelihood: compare them with reg_qic()")
  if (length(others)) return(lrt_table(c(list(object), others), deparse_names = c(deparse(substitute(object)), vapply(substitute(list(...))[-1], deparse, ""))))
  ddf <- norm_ddf(object, ddf)
  Ls <- switch(type, III = type3_L(object), II = type2_L(object), I = type1_L(object))
  W <- vapply(Ls, function(L) wald_F(object, L, ddf, vcov, cluster)[c("F", "numdf", "dendf")], numeric(3))
  W <- matrix(W, 3)
  pv <- ifelse(is.finite(W[3, ]), stats::pf(W[1, ], W[2, ], W[3, ], lower.tail = FALSE), stats::pchisq(W[1, ] * W[2, ], W[2, ], lower.tail = FALSE))
  tab <- data.frame(term = names(Ls) %||% character(0), NumDF = W[2, ], DenDF = W[3, ], F = W[1, ], p.value = pv, stringsAsFactors = FALSE)
  if (all(!is.finite(tab$DenDF))) { tab$Chisq <- tab$F * tab$NumDF }
  structure(tab, class = c("reg_anova", "data.frame"), ddf = ddf, vcov = vcov, type = type)
}

fixed_term_cols <- function(fit) {
  X <- fit$X; asg <- fit$frame$assign; if (length(asg) != ncol(X)) asg <- attr(X, "assign")
  labs <- attr(fit$frame$terms, "term.labels")
  list(X = X, asg = asg, labs = labs)
}

# Type I (sequential) hypotheses: the rows of L' from X'X = L D L' (L unit lower triangular, no pivoting), so each term's
# hypothesis is adjusted for the terms before it and not for those after
# the metric of the Type I / II hypotheses: X'X for gaussian models (lm, lmerTest), the information (inverse
# covariance of the coefficients) otherwise, as car's Wald tests
hyp_metric <- function(fit, X) if (isTRUE(fit$family$code == 0) || fit$type %in% c("lm", "gls", "lmm")) crossprod(X) else {
  V <- fit$vcov; tryCatch(solve(V[colnames(X), colnames(X)]), error = function(e) crossprod(X)) }

type1_L <- function(fit) {
  tc <- fixed_term_cols(fit); X <- tc$X
  L <- if (ncol(X) == 1) matrix(1) else t(unit_lower_cpp(as.matrix(hyp_metric(fit, X)), 1e-6))
  dimnames(L) <- list(colnames(X), colnames(X))
  out <- list()
  for (i in seq_along(tc$labs)) { r <- which(tc$asg == i); if (length(r)) out[[tc$labs[i]]] <- L[r, , drop = FALSE] }
  out
}

# Type II hypotheses: each term adjusted for every term that does not contain it (marginality), L = X2'(I - P1) X
type2_L <- function(fit) {
  tc <- fixed_term_cols(fit); X <- tc$X; asg <- tc$asg; labs <- tc$labs
  fm <- attr(fit$frame$terms, "factors")
  # containment as SAS and lmerTest: the bigger term has every variable of the smaller one, more variables, and the
  # same continuous variables (so x:f does not contain f when x is numeric)
  dcl <- attr(fit$frame$terms, "dataClasses")
  vars <- lapply(stats::setNames(labs, labs), function(t) rownames(fm)[fm[, t] == 1])
  nums <- lapply(vars, function(v) v[which(dcl[v] == "numeric")])
  contains <- function(big, small) all(vars[[small]] %in% vars[[big]]) && length(setdiff(vars[[big]], vars[[small]])) > 0 && setequal(nums[[small]], nums[[big]])
  out <- list()
  A <- hyp_metric(fit, X)
  # with A positive definite, the rows of term i in L are those of the Schur complement of A[c1, c1], which is the
  # inverse of A^-1 on the columns B outside c1: one inversion of A instead of one of A[c1, c1] per term
  Ai <- tryCatch(chol2inv(chol(A)), error = function(e) NULL)
  for (i in seq_along(labs)) {
    c2 <- which(asg == i); if (!length(c2)) next
    keep_terms <- c(0, which(!vapply(seq_along(labs), function(j) contains(labs[j], labs[i]), NA) & seq_along(labs) != i))
    c1 <- which(asg %in% keep_terms)
    if (!is.null(Ai) && length(c1)) {
      B <- setdiff(seq_len(ncol(X)), c1); SB <- solve(Ai[B, B, drop = FALSE])
      L <- matrix(0, length(c2), ncol(X)); L[, B] <- SB[match(c2, B), , drop = FALSE]
    } else {
      L <- A[c2, , drop = FALSE]
      if (length(c1)) L <- L - A[c2, c1, drop = FALSE] %*% pinv(A[c1, c1, drop = FALSE]) %*% A[c1, , drop = FALSE]
      L[, c1] <- 0
    }
    L <- zapsmall(L); colnames(L) <- colnames(X)
    out[[labs[i]]] <- L
  }
  out
}

#' Drop each term: likelihood-ratio tests
#'
#' Refits the model without each fixed-effect term that no other term contains (marginality) and compares
#' it with the full model by a likelihood-ratio test (REML fits are compared by ML).
#' @param object a fitted model
#' @param scope unused (all droppable terms)
#' @param ... unused
#' @export
drop1.regfit <- function(object, scope, ...) {
  labs <- attr(object$frame$terms, "term.labels"); fm <- attr(object$frame$terms, "factors")
  droppable <- labs[vapply(labs, function(t) !any(vapply(setdiff(labs, t), function(o) all((fm[, o] > 0)[fm[, t] > 0]), NA)), NA)]
  full <- if (isTRUE(object$REML)) stats::update(object, REML = FALSE) else object
  rows <- lapply(droppable, function(t) {
    f2 <- stats::update(full, formula = stats::as.formula(paste(". ~ . -", t)))
    lr <- 2 * (full$logLik - f2$logLik); df <- full$npar - f2$npar
    data.frame(term = t, df = df, AIC = -2 * f2$logLik + 2 * f2$npar, LRT = lr, p.value = stats::pchisq(lr, df, lower.tail = FALSE))
  })
  out <- rbind(data.frame(term = "<none>", df = NA, AIC = -2 * full$logLik + 2 * full$npar, LRT = NA, p.value = NA), do.call(rbind, rows))
  rownames(out) <- NULL
  structure(out, class = c("reg_drop1", "data.frame"))
}

#' @export
print.reg_drop1 <- function(x, digits = 4, ...) {
  cat("Single-term deletions (likelihood-ratio tests)\n"); y <- as.data.frame(x); y$p.value <- fmt_p(y$p.value)
  y$AIC <- round(y$AIC, 2); y$LRT <- round(y$LRT, digits); print(y, row.names = FALSE); invisible(x)
}

#' @export
print.reg_anova <- function(x, digits = 4, ...) {
  ty <- attr(x, "type"); if (is.null(ty)) ty <- "III"
  lab <- c(satterthwaite = "Satterthwaite", `kenward-roger` = "Kenward-Roger", `kenward-roger-observed` = "Kenward-Roger (observed information)", `between-within` = "between-within",
           residual = "residual", asymptotic = "asymptotic (Wald chi-square)")[attr(x, "ddf")]
  if (!is.null(attr(x, "lrt"))) { cat("Likelihood-ratio tests\n"); y <- as.data.frame(unclass(x)); print(y, digits = digits, row.names = FALSE)
    if (!is.null(x$reference)) cat("Added variance components are tested against the chi-bar-square mixture in 'reference' (the null SD is on\nthe boundary; Self and Liang 1987, Stram and Lee 1994); p.naive uses chi2(Df).\n")
    return(invisible(x)) }
  if (identical(attr(x, "ddf"), "cluster")) lab <- "clusters - p"
  cat(sprintf("Type %s tests of fixed effects (%s)\n", ty, if (attr(x, "vcov") == "CR2") "CR2 covariance, Hotelling T-squared approximation (HTZ)" else
    paste0(lab, " df", if (attr(x, "vcov") != "model") paste0(", ", attr(x, "vcov"), " covariance") else "")))
  y <- data.frame(NumDF = x$NumDF, DenDF = ifelse(is.finite(x$DenDF), sprintf("%.2f", x$DenDF), "Inf"), F = sprintf("%.4f", x$F),
                  p = fmt_p(x$p.value), row.names = x$term)
  if (!is.null(x$Chisq)) { y$DenDF <- NULL; y$F <- NULL; y$Chisq <- sprintf("%.4f", x$Chisq); y <- y[, c("NumDF", "Chisq", "p")] }
  print(y)
  invisible(x)
}

lrt_table <- function(fits, deparse_names) {
  lmm <- vapply(fits, function(f) f$family$code == 0, NA)
  reml <- vapply(fits, function(f) isTRUE(f$REML), NA)
  if (any(reml) && all(lmm)) {
    Xs <- lapply(fits, function(f) sort(colnames(f$X)))
    if (length(unique(Xs)) > 1 || !all(reml)) {
      message(if (length(unique(Xs)) > 1) "refitting REML fits with ML (fixed effects differ)" else "refitting REML fits with ML (some fits are ML)")
      fits <- lapply(fits, function(f) if (isTRUE(f$REML)) stats::update(f, REML = FALSE) else f)
    }
  }
  o <- order(vapply(fits, `[[`, 0, "npar")); fits <- fits[o]; nm <- deparse_names[o]
  ll <- vapply(fits, `[[`, 0, "logLik"); np <- vapply(fits, `[[`, 0, "npar"); nobs <- vapply(fits, `[[`, 0, "nobs")
  if (length(unique(nobs)) > 1) warning("models are fitted to different numbers of observations")
  chisq <- c(NA, 2 * diff(ll)); dfd <- c(NA, diff(np))
  pv <- stats::pchisq(chisq, dfd, lower.tail = FALSE); pnaive <- pv; how <- rep(NA_character_, length(fits))
  # a model that adds variance components to the one before it, with the same fixed effects: the null value of each
  # added standard deviation is on the boundary, so the reference distribution is a chi-bar-square mixture
  for (i in seq_along(fits)[-1]) {
    a <- fits[[i - 1]]; b <- fits[[i]]
    same_fixed <- identical(sort(colnames(a$X)), sort(colnames(b$X))) && identical(a$family$family, b$family$family) && a$nobs == b$nobs
    sa <- re_signature(a); sb <- re_signature(b); m <- sb$nsd - sa$nsd
    nested <- all(vapply(sa$terms, function(t) any(vapply(sb$terms, function(u) u$group == t$group && all(t$cols %in% u$cols), NA)), NA))
    if (same_fixed && m >= 1 && nested && dfd[i] >= m && isTRUE(a$REML) == isTRUE(b$REML)) {
      pv[i] <- chibar_p(chisq[i], dfd[i], m)
      how[i] <- if (m == 1) sprintf("0.5 chi2(%d) + 0.5 chi2(%d)", dfd[i] - 1, dfd[i]) else sprintf("chi-bar-square, %d boundary parameters", m)
    }
  }
  tab <- data.frame(model = nm, npar = np, AIC = -2 * ll + 2 * np, BIC = -2 * ll + log(nobs) * np, logLik = ll,
                    deviance = -2 * ll, Chisq = chisq, Df = dfd, p.value = pv)
  if (any(!is.na(how))) { tab$p.naive <- pnaive; tab$reference <- how }
  structure(tab, class = c("reg_anova", "data.frame"), lrt = TRUE)
}

#' @export
update.regfit <- function(object, ..., evaluate = TRUE) {
  cl <- object$call; extras <- match.call(expand.dots = FALSE)$...
  if (length(extras)) {
    if (!is.null(extras$formula)) {
      nf <- extras$formula
      if (!(is.call(nf) && identical(nf[[1]], as.name("~")))) nf <- eval(nf, parent.frame())
      extras$formula <- stats::update.formula(object$formula, nf)
    }
    pf <- parent.frame()
    for (a in names(extras)) {
      # new arguments are evaluated where update() is called (so local data and starting values work inside functions)
      cl[[a]] <- if (a == "formula" || !evaluate) extras[[a]] else { v <- eval(extras[[a]], pf); if (is.null(v)) NULL else v }
    }
  }
  if (evaluate) eval(cl, object$frame$env) else cl
}

#' Is a mixed-model fit singular?
#'
#' A fit is singular when an estimated random-effect covariance matrix is singular: a standard deviation at zero, or
#' (unstructured terms) a correlation at plus or minus one, seen as a zero on the diagonal of the term's Cholesky factor
#' (relative to the residual SD for linear mixed models), as lme4's `isSingular()`.
#' @param fit a fitted model
#' @param tol tolerance on the Cholesky diagonal / standard deviations
#' @return `TRUE` or `FALSE`, with attribute `"detail"`: one line per singular term
#' @export
reg_singular <- function(fit, tol = 1e-4) {
  det <- character(0)
  if (!inherits(fit, "regfit") || isTRUE(fit$nore) || !length(fit$psi) || is.null(fit$structs)) return(structure(FALSE, detail = det))
  for (i in seq_along(fit$structs)) {
    st <- fit$structs[[i]]; p <- fit$psi[[i]]; r <- fit$re[[i]]
    if (!length(p) || identical(r$kind, "smooth") || identical(r$kind, "fixed") || !is.null(r$aux_smooth)) next
    grp <- r$group; cn <- colnames(fit$varcor[[grp]]) %||% colnames(r$Xt) %||% paste0("V", seq_len(st$k %||% 1L))   # varcor by name: it leaves out smooth terms
    if (identical(st$type, "us")) {
      k <- st$k; L <- matrix(0, k, k); L[lower.tri(L, diag = TRUE)] <- p
      for (j in seq_len(k)) if (abs(L[j, j]) <= tol) {
        det <- c(det, if (sum(L[j, seq_len(j - 1)]^2) <= tol^2) sprintf("%s: the SD of %s is zero", grp, cn[j])
                      else sprintf("%s: %s is perfectly correlated with the other terms (correlation at +/-1)", grp, cn[j]))
      }
    } else {
      sdp <- is.finite(st$lower) & st$lower == 0
      if (any(sdp & p <= tol)) det <- c(det, sprintf("%s: %s at zero", grp, paste(st$names[sdp & p <= tol], collapse = ", ")))
    }
  }
  structure(length(det) > 0, detail = det)
}

# number of variance (standard-deviation) parameters of a fit's random effects, and its terms, for boundary LRTs
re_signature <- function(fit) {
  if (!inherits(fit, "regfit") || isTRUE(fit$nore) || is.null(fit$structs)) return(list(nsd = 0L, terms = list()))
  nsd <- 0L; terms <- list()
  for (i in seq_along(fit$structs)) {
    st <- fit$structs[[i]]; r <- fit$re[[i]]
    if (identical(r$kind, "smooth") || identical(r$kind, "fixed") || !is.null(r$aux_smooth)) next
    nsd <- nsd + sum(is.finite(st$lower) & st$lower == 0)
    terms[[length(terms) + 1]] <- list(group = paste(sort(strsplit(r$group, ":", fixed = TRUE)[[1]]), collapse = ":"),
                                       cols = colnames(fit$varcor[[r$group]]) %||% colnames(r$Xt) %||% character(0))
  }
  list(nsd = nsd, terms = terms)
}

# chi-bar-square p-value for adding m variance components and dfd parameters in all (Self and Liang 1987; Stram and
# Lee 1994): sum_j choose(m, j) 2^-m P(chi2_{dfd - m + j} > lr), chi2_0 a point mass at zero
chibar_p <- function(lr, dfd, m) {
  if (!is.finite(lr)) return(NA_real_)
  if (lr <= 0) return(1)
  w <- stats::dbinom(0:m, m, 0.5); df <- dfd - m + 0:m
  sum(w * ifelse(df == 0, 0, stats::pchisq(lr, pmax(df, 1), lower.tail = FALSE)))
}

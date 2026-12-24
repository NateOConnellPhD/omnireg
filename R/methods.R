# ---------------------------------------------------------------------------------------------
# Basic accessors
# ---------------------------------------------------------------------------------------------

#' @export
fixef.regfit <- function(object, ...) object$beta
#' @export
ranef.regfit <- function(object, condVar = FALSE, ...) {
  out <- object$ranef
  if (!isTRUE(condVar) || !length(out)) return(out)
  cv <- ranef_condvar(object)
  for (g in names(out)) if (!is.null(cv[[g]])) attr(out[[g]], "postVar") <- cv[[g]]
  out
}
# conditional covariances of the random effects given the data at the estimates (lme4's condVar): the k x k diagonal
# blocks of s^2 Lambda M^{-1} Lambda' per level, M = Lambda'Z'WZ Lambda + I at the conditional modes (s^2 = sigma^2
# for linear mixed models, 1 otherwise; Laplace for GLMMs), by solves with M's factor in blocks of columns
ranef_condvar <- function(fit) {
  ptr <- engine_ptr(fit); invisible(engine_dev(ptr, fit$epar))
  sz <- vapply(seq_along(fit$re), function(i) ncol(fit$re_Xt[[i]]) * length(fit$re[[i]]$levels), 0)
  off <- c(0, cumsum(sz)); q <- sum(sz); s2 <- if (fit$family$code == 0) fit$sigma^2 else 1
  out <- list()
  for (i in which(vapply(fit$re, function(r) identical(r$kind, "term"), NA))) {
    g <- fit$re[[i]]$group; if (is.null(fit$ranef[[g]])) next
    k <- ncol(fit$re_Xt[[i]]); J <- length(fit$re[[i]]$levels); A <- array(0, c(k, k, J))
    lv_per <- max(1L, floor(256 / k))
    for (j0 in seq(1, J, by = lv_per)) {
      js <- j0:min(J, j0 + lv_per - 1); cols <- off[i] + as.vector(outer(seq_len(k), (js - 1) * k, `+`))
      E <- matrix(0, q, length(cols)); E[cbind(cols, seq_along(cols))] <- 1
      C <- engine_lambda(ptr, engine_solveM(ptr, engine_lambda(ptr, E, TRUE)), FALSE)
      for (t in seq_along(js)) { rr <- off[i] + (js[t] - 1) * k + seq_len(k); A[, , js[t]] <- s2 * C[rr, (t - 1) * k + seq_len(k), drop = FALSE] }
    }
    dimnames(A) <- list(colnames(fit$ranef[[g]]), colnames(fit$ranef[[g]]), rownames(fit$ranef[[g]]))
    out[[g]] <- A
  }
  out
}
#' @export
VarCorr.regfit <- function(x, sigma = 1, ...) x$varcor
#' @export
vcov.regfit <- function(object, type = c("model", "CR0", "CR1", "CR2", "CR3"), cluster = NULL, ...) {
  if (identical(object$type, "bayes")) return(object$vcov)    # posterior covariance of the fixed effects
  if (identical(object$type, "gee")) return(object$gee$V[[gee_vtype(if (missing(type)) NULL else type, object$gee$vdefault)]])
  type <- match.arg(type)
  if (type == "model") return(object$vcov)
  vcov_robust(object, type = type, cluster = cluster)
}
#' @export
sigma.regfit <- function(object, ...) object$sigma
#' @export
logLik.regfit <- function(object, ...) structure(object$logLik, df = object$npar, nobs = object$nobs, class = "logLik")
#' @export
nobs.regfit <- function(object, ...) object$nobs
#' @export
deviance.regfit <- function(object, ...) object$deviance
#' @export
formula.regfit <- function(x, ...) x$formula
#' @export
model.matrix.regfit <- function(object, ...) object$X
#' @export
df.residual.regfit <- function(object, ...) object$nobs - length(object$beta) - (if (object$family$code == 0) 0 else 0)
#' @export
coef.regfit <- function(object, ...) {
  if (object$nore || !length(object$ranef)) return(with_aliased(object, object$beta))
  lapply(object$ranef, function(R) {
    B <- matrix(object$beta, nrow(R), length(object$beta), byrow = TRUE, dimnames = list(rownames(R), names(object$beta)))
    for (cn in colnames(R)) if (cn %in% colnames(B)) B[, cn] <- B[, cn] + R[, cn]
    as.data.frame(B, check.names = FALSE)
  })
}
#' @export
fitted.regfit <- function(object, ...) stats::naresid(object$na.action, fitted_core(object))
fitted_core <- function(object) {
  if (object$family$ordinal) return(stats::predict(object, type = "mean"))
  tr <- if (identical(object$family$family, "binomial")) { if (!is.null(object$trials)) object$trials else object$eng$trials } else NULL
  if (!is.null(tr) && length(tr) == length(object$fitted)) return(object$fitted / tr)   # proportions, as glm and lme4
  object$fitted
}
# coefficients of a model whose design was rank deficient: the aliased columns as NA, in the design's column order (lm)
with_aliased <- function(object, b) {
  al <- object$frame$dropped; xa <- object$frame$xnames_all
  if (!length(al) || is.null(xa) || !all(names(b) %in% xa)) return(b)
  out <- stats::setNames(rep(NA_real_, length(xa)), xa); out[names(b)] <- b; out
}

# SD / correlation display of a covariance matrix
sdcor_mat <- function(S) {
  out <- diag(sqrt(pmax(diag(S), 0)), nrow(S))
  if (nrow(S) > 1) { R <- suppressWarnings(stats::cov2cor(S)); out[lower.tri(out)] <- R[lower.tri(R)]; out[upper.tri(out)] <- NA }
  dimnames(out) <- dimnames(S); out
}

model_title <- function(x) {
  if (identical(x$type, "bayes")) { y <- x; y$type <- x$bayes$base_type; y$REML <- FALSE; y$nAGQ <- 1L
    lab <- model_title(y); lab <- sub(" fit by (REML|ML)$", "", lab); lab <- sub(", Laplace approximation$", "", lab)
    return(sub("^(Linear|Generalized|Ordinal|Zero-inflated|Hurdle)", "Bayesian \\L\\1", lab, perl = TRUE)) }
  fam <- x$family
  if (identical(x$type, "gee")) {
    if (isTRUE(x$gee$ordinal)) return(sprintf("Ordinal generalized estimating equations (cumulative %s; %s working association)", fam$link,
                                             switch(x$gee$corstr, independence = "independence", exchangeable = "exchangeable global odds ratio",
                                                    unstructured = "wave-pair global odds ratio")))
    return(sprintf("Generalized estimating equations (%s, %s link; %s working correlation)", fam$family, fam$link,
                   if (x$gee$corstr == "m-dependent") sprintf("%d-dependent", x$gee$Mv) else x$gee$corstr)) }
  if (!is.null(x$nl)) return(if (is.null(x$nl$random)) "Nonlinear least squares" else
    sprintf("Nonlinear mixed-effects model (Lindstrom-Bates) fit by %s", if (isTRUE(x$REML)) "REML" else "ML"))
  if (identical(x$type, "categorical")) return(cat_title(x))
  if (identical(x$type, "cox") && !is.null(x$cox$fine_gray)) return(sprintf("Fine-Gray subdistribution hazards model for cause '%s'%s (%s ties)",
                                               x$cox$fine_gray$cause, if (x$nore) "" else " with random effects", x$cox$ties))
  if (identical(x$type, "rglm")) return(sprintf("Robust generalized linear model (%s, %s link; Huber quasi-likelihood, c = %g)", fam$family, fam$link, x$robust$tuning))
  if (identical(x$type, "rlm")) return(if (x$robust$method == "MM") "Robust linear regression, MM-estimator (bisquare, 50% breakdown, 95% efficiency)"
                                        else sprintf("Robust linear regression, M-estimator (%s psi, MAD scale)", x$robust$psi))
  if (identical(x$type, "cure")) return(sprintf("%s cure model, %s latency (AFT)", if (x$cure$type == "mixture") "Mixture" else "Promotion-time (non-mixture)",
                                               c(weibull = "Weibull", lognormal = "lognormal", loglogistic = "log-logistic", exponential = "exponential")[[x$cure$dist]]))
  if (identical(x$type, "psurv")) return(sprintf("Parametric survival model (%s)", switch(x$psurv$dist, gengamma = "generalized gamma", genf = "generalized F", gompertz = "Gompertz")))
  if (identical(x$type, "rp")) return(sprintf("Flexible parametric %s model (Royston-Parmar, %s scale, %d internal knots)",
                                              if (isTRUE(x$rp$relative)) "relative survival (excess hazard)" else "survival", x$rp$scale, length(x$rp$knots) - 2L))
  if (identical(x$type, "ic_cox")) return(sprintf("Proportional hazards model for interval-censored data (NPMLE baseline on %d Turnbull intervals; %s SE)",
                                                  x$iccox$nint, if (identical(x$iccox$vcov_type, "boot")) sprintf("bootstrap, B = %d", x$iccox$B) else "information"))
  if (identical(x$type, "cox") && identical(x$family$family, "clogit"))
    return(sprintf("Conditional logistic regression (%s likelihood)%s", if (x$cox$ties == "exact") "exact conditional" else paste(x$cox$ties, "approximation to the conditional"),
                   if (x$nore) "" else " with random effects"))
  if (identical(x$type, "cox") && !is.null(x$cox$frailty)) return(sprintf("Cox model with shared gamma frailty (%s ties; penalized partial likelihood, theta by the integrated likelihood)", x$cox$ties))
  if (identical(x$type, "cox")) return(sprintf("%s (%s ties)%s", if (x$nore) "Cox proportional hazards model" else "Mixed-effects Cox model",
                                               x$cox$ties, if (x$nore) "" else ", Laplace approximation of the partial likelihood"))
  if (!is.null(x$svy)) { y <- x; y$svy <- NULL; return(paste0(model_title(y), ", complex survey design")) }
  lab <- switch(x$type,
    lm = "Linear model", gls = "Generalized least squares (REML)", lmm = sprintf("Linear mixed model fit by %s", if (x$REML) "REML" else "ML"),
    glm = sprintf("Generalized linear model (%s, %s link)", fam$family, fam$link),
    glmm = sprintf("Generalized linear mixed model (%s, %s link), %s", fam$family, fam$link,
                   if (!is.null(x$pql)) sprintf("penalized quasi-likelihood (%s working model)", if (isTRUE(x$REML)) "REML" else "ML")
                   else if (x$nAGQ > 1) sprintf("adaptive Gauss-Hermite, %d points", x$nAGQ) else "Laplace approximation"))
  if (isTRUE(fam$aft)) {
    dn <- switch(as.character(fam$code), `42` = "Weibull", `43` = "Lognormal", `44` = "Log-logistic", `47` = "Exponential", `45` = "Gaussian", `46` = "Logistic")
    lab <- sub("^Generalized linear (mixed )?model \\([^)]*\\)", if (!is.null(fam$tobit)) "Tobit (censored normal) \\1model"
               else if (fam$code %in% c(45L, 46L)) paste0(dn, " censored-response \\1model") else paste0(dn, " accelerated failure time \\1model"), lab)
  }
  if (fam$family == "cumulative") lab <- sub("Generalized linear", "Ordinal cumulative-link", lab)
  if (fam$family == "cratio") lab <- sub("Generalized linear", "Ordinal continuation-ratio", lab)
  if (identical(x$penalty, "firth")) lab <- paste(lab, "with Firth penalty")
  zl <- if (fam$zero == "hurdle") "Hurdle" else "Zero-inflated"
  if (!is.null(x$zi)) lab <- sub("(Generalized linear( mixed)? model \\()", paste0(zl, " \\1"), lab)
  if (!is.null(x$zi)) lab <- sub(paste0("^", zl, " Generalized"), paste0(zl, " generalized"), lab)
  lab
}

#' @export
print.regfit <- function(x, digits = 4, ...) {
  if (identical(x$type, "bayes")) return(invisible(print_bayes(x, FALSE, digits = digits)))
  if (identical(x$type, "cox")) return(invisible(print_cox(x, digits)))
  if (identical(x$type, "categorical")) return(invisible(print_categorical(x, NULL, digits)))
  if (identical(x$type, "clm")) return(invisible(print_clm(x, FALSE, digits)))
  if (identical(x$type, "lqmm")) return(invisible(print_lqmm(x, NULL, digits)))
  if (identical(x$type, "rlmm")) return(invisible(print_rlmm(x, NULL, digits)))
  if (identical(x$type, "rq")) { cat(sprintf("Quantile regression, tau = %g [omnireg]\nFormula: %s\n\nCoefficients:\n", x$rq$tau, paste(deparse(x$formula, width.cutoff = 500L), collapse = " ")))
    print(round(x$beta, digits)); return(invisible(x)) }
  if (identical(x$type, "gee")) {
    cat(model_title(x), " [omnireg]\n", sep = "")
    cat("Formula:", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n")
    gee_header(x, digits)
    cat("\nCoefficients:\n"); print(round(x$beta, digits))
    if (!is.null(x$thresholds)) { cat("Thresholds:\n"); print(round(x$thresholds, digits)) }
    return(invisible(x))
  }
  cat(model_title(x), " [omnireg]\n", sep = "")
  cat("Formula:", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n")
  if (identical(x$type, "rlm")) cat(sprintf("robust residual scale %.4g   n = %d\n", x$sigma, x$nobs))
  else if (identical(x$type, "rglm")) cat(sprintf("n = %d\n", x$nobs))
  else cat(sprintf("%s %.4f   logLik %.4f   AIC %.2f   n = %d\n", if (x$REML) "REML criterion" else "deviance",
              x$deviance, x$logLik, -2 * x$logLik + 2 * x$npar, x$nobs))
  if (length(x$varcor)) {
    cat("\nRandom effects (SD on the diagonal, correlations below):\n")
    for (g in names(x$varcor)) {
      st <- x$structs[[which(vapply(x$re, function(r) r$group == g && r$kind == "term", NA))[1]]]
      if (isTRUE(st$spatial)) { p <- x$psi[[g]]
        cat(sprintf("  %s: %s, %d positions, SD %.*f, range %.*g%s\n", g, st$type, st$k, digits, p[1] * (if (x$family$code == 0) x$sigma else 1),
                    digits, exp(p[2]), if (st$type == "mat") sprintf(", smoothness %.*g", digits, exp(p[3])) else ""))
        next }
      cat(" ", g, "\n"); print(round(sdcor_mat(x$varcor[[g]]), digits), na.print = "") }
  }
  if (x$family$code == 0) cat(sprintf("  Residual SD: %.*f\n", digits, x$sigma))
  sg <- tryCatch(reg_singular(x), error = function(e) FALSE)
  if (isTRUE(sg)) cat("  Singular fit (boundary estimate):", paste(attr(sg, "detail"), collapse = "; "), "\n")
  if (length(x$smooth_var)) { se <- tryCatch(smooth_edf(x), error = function(e) NULL)
    if (!is.null(se)) cat(sprintf("Smooth terms: %s\n", paste(sprintf("%s (edf %.2f)", names(se$edf), se$edf), collapse = ", "))) }
  cat("\nFixed effects:\n"); print(round(x$beta, digits))
  if (!is.null(x$thresholds)) { cat("Thresholds:\n"); print(round(x$thresholds, digits)) }
  if (!is.null(x$zi)) { cat(if (x$family$zero == "hurdle") "Hurdle, P(y = 0) (logit):\n" else "Zero-inflation (logit):\n"); print(round(x$zi, digits)) }
  if (isTRUE(x$aux$user_disp)) { cat(sprintf("Dispersion model (log %s):\n", x$family$disp_name)); print(round(x$disp_coef, digits)) }
  if (!is.null(x$dispersion)) cat(sprintf("%s: %.4g\n", x$family$disp_name, x$dispersion[1]))
  if (!is.null(x$family_params)) cat(sprintf("%s: %.4g\n", names(x$family_params$estimate), x$family_params$estimate), sep = "")
  invisible(x)
}

gee_header <- function(x, digits = 4) {
  g <- x$gee; cs <- g$cluster_sizes
  if (isTRUE(g$ordinal)) {
    cat(sprintf("n = %d in %d clusters (size %d to %d, mean %.1f) | %s\n", x$nobs, g$clusters, as.integer(cs["min"]), as.integer(cs["max"]), cs["mean"],
                if (identical(x$convergence, 0L)) sprintf("converged in %d iterations", g$iterations) else "NOT converged"))
    if (g$corstr == "exchangeable") cat(sprintf("Global odds ratio between responses of a cluster: %.*f\n", digits, g$alpha))
    if (g$corstr == "unstructured") cat("Global odds ratios by pair of waves:", paste(sprintf("%s %.*f", names(g$alpha), digits, g$alpha), collapse = ", "), "\n")
    cat(sprintf("QIC %.2f | QICu %.2f\n", g$qic["QIC"], g$qic["QICu"]))
    return(invisible())
  }
  cat(sprintf("n = %d in %d clusters (size %d to %d, mean %.1f) | scale%s %.*g | %s\n", x$nobs, g$clusters, as.integer(cs["min"]), as.integer(cs["max"]),
              cs["mean"], if (g$scale_fix) " (fixed)" else "", digits, g$phi, if (identical(x$convergence, 0L)) sprintf("converged in %d iterations", g$iterations) else "NOT converged"))
  if (g$corstr %in% c("exchangeable", "ar1")) cat(sprintf("Working correlation (%s): alpha = %.*f\n", g$corstr, digits, g$alpha))
  if (g$corstr == "m-dependent") cat(sprintf("Working correlation (m-dependent): %s\n", paste(sprintf("lag %d: %.*f", seq_along(g$alpha), digits, g$alpha), collapse = ", ")))
  if (g$corstr == "unstructured") { cat("Working correlation (unstructured):\n"); print(round(g$R_unstructured, digits)) }
  cat(sprintf("QIC %.2f | QICu %.2f\n", g$qic["QIC"], g$qic["QICu"]))
}

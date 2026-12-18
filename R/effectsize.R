# ---------------------------------------------------------------------------------------------
# Effect sizes: partial eta^2 / omega^2 / epsilon^2 and Cohen's f^2 for the terms of the ANOVA table,
# standardized coefficients, and standardized mean differences (Cohen's d) for contrasts.
# ---------------------------------------------------------------------------------------------

#' Effect sizes for model terms
#'
#' From the Wald F tests of `anova(fit, type)`: partial eta squared F df1 / (F df1 + df2); partial
#' epsilon squared (F - 1) df1 / (F df1 + df2); partial omega squared (F - 1) df1 / (F df1 + N - df1) for
#' linear models (the sums-of-squares definition) and (F - 1) df1 / (F df1 + df2 + 1) otherwise, as
#' effectsize's F_to_omega2 for mixed models; Cohen's f^2 = eta^2 / (1 - eta^2). Confidence intervals by
#' inverting the noncentral F (one-sided, as the effectsize package, so the upper limit is 1).
#' Negative epsilon and omega estimates are truncated at 0.
#' @param fit a fitted model
#' @param type ANOVA type ("III", "II" or "I")
#' @param level confidence level
#' @param ... passed to anova() (ddf, vcov, cluster)
#' @export
reg_eta2 <- function(fit, type = "III", level = 0.95, ...) {
  a <- anova(fit, type = type, ...)
  if (!"F" %in% names(a)) stop("reg_eta2(): needs F tests (models with an asymptotic chi-square test have no df2)")
  Fv <- a$F; d1 <- a$NumDF; d2 <- a$DenDF; N <- fit$nobs
  eta <- Fv * d1 / (Fv * d1 + d2)
  eps <- pmax((Fv - 1) * d1 / (Fv * d1 + d2), 0)
  om <- if (fit$type %in% c("lm") && identical(fit$family$family, "gaussian") && is.null(fit$weights))
          pmax((Fv - 1) * d1 / (Fv * d1 + N - d1), 0) else pmax((Fv - 1) * d1 / (Fv * d1 + d2 + 1), 0)
  # one-sided CI: the noncentrality at which F is the level quantile, mapped to eta^2 = ncp / (ncp + df2) (effectsize)
  lo <- mapply(function(f, a1, a2) {
    if (!is.finite(a2)) a2 <- 1e8
    g <- function(ncp) stats::pf(f, a1, a2, ncp) - level
    if (g(0) < 0) return(0)
    hi <- max(10, f * a1 * 4); while (g(hi) > 0) hi <- hi * 2
    ncp <- stats::uniroot(g, c(0, hi), tol = 1e-10)$root
    ncp / (ncp + a2) }, Fv, d1, d2)
  out <- data.frame(term = a$term, F = Fv, NumDF = d1, DenDF = d2, eta2_partial = eta, CI_low = lo, CI_high = 1,
                    epsilon2_partial = eps, omega2_partial = om, cohens_f2 = eta / (1 - eta), row.names = NULL)
  structure(out, class = c("reg_eta2", "data.frame"), type = attr(a, "type"), level = level)
}

#' @export
print.reg_eta2 <- function(x, digits = 3, ...) {
  cat(sprintf("Effect sizes from the Type %s tests (partial; %g%% one-sided CI for eta^2)\n", attr(x, "type"), 100 * attr(x, "level")))
  y <- as.data.frame(unclass(x)); num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], round, digits)
  print(y, row.names = FALSE); invisible(x)
}

#' Standardized coefficients
#'
#' `method = "refit"` standardizes the numeric predictors (and a gaussian response) in the data and refits,
#' so interactions and polynomials are standardized consistently (effectsize's default); `"basic"` scales each
#' coefficient by the SD of its model-matrix column (and of the response for gaussian models), and `"posthoc"`
#' does the same for numeric columns only (numeric interactions by the product of their variables' SDs,
#' which reproduces the refit coefficient), leaving factor contrasts on the response-SD scale. Confidence
#' intervals use the model's df rule.
#' @param fit a fitted model
#' @param method "refit", "basic" or "posthoc"
#' @param level confidence level
#' @param ... passed to summary() (ddf, vcov, cluster)
#' @export
reg_std_coef <- function(fit, method = c("refit", "basic", "posthoc"), level = 0.95, ...) {
  method <- match.arg(method)
  gauss <- identical(fit$family$family, "gaussian") && !fit$type %in% c("cox", "categorical", "clm", "rq", "lqmm")
  if (method == "refit") {
    d <- fit$frame$data_orig
    yv <- all.vars(fit$formula[[2]])
    for (v in setdiff(all.vars(stats::delete.response(fit$frame$terms)), character(0)))
      if (!is.null(d[[v]]) && is.numeric(d[[v]]) && !is.factor(d[[v]]) && length(unique(stats::na.omit(d[[v]]))) > 2) d[[v]] <- as.numeric(scale(d[[v]]))
    if (gauss && length(yv) == 1 && is.numeric(d[[yv]])) d[[yv]] <- as.numeric(scale(d[[yv]]))
    f2 <- stats::update(fit, data = d)
    s <- summary(f2, level = level, ...)$fixed
    out <- data.frame(term = s$term, std_coef = s$estimate, std.error = s$std.error, conf.low = s$conf.low, conf.high = s$conf.high)
  } else {
    s <- summary(fit, level = level, ...)$fixed; X <- fit$X
    sx <- apply(X, 2, stats::sd); sy <- if (gauss) stats::sd(fit$y) else 1
    sc <- sx
    if (method == "posthoc") { asg <- attr(X, "assign"); tl <- attr(fit$frame$terms, "term.labels"); fac <- attr(fit$frame$terms, "factors")
      # numeric columns: SD of the column; numeric interactions: product of the SDs of their variables (equal to
      # the refit result); columns involving a factor stay on the response-SD scale
      sc <- vapply(seq_along(sx), function(j) { if (is.null(asg) || asg[j] == 0) return(1)
        vars <- rownames(fac)[fac[, asg[j]] > 0]; vals <- lapply(vars, function(v) eval(str2lang(v), fit$frame$data, environment(fit$formula)))
        if (!all(vapply(vals, function(x) is.numeric(x) && !is.factor(x) && !is.matrix(x), NA))) return(1)
        if (length(vars) == 1) sx[j] else prod(vapply(vals, stats::sd, 0)) }, 0) }
    k <- sc / sy; k[s$term == "(Intercept)"] <- 0
    out <- data.frame(term = s$term, std_coef = s$estimate * k, std.error = s$std.error * k, conf.low = s$conf.low * k, conf.high = s$conf.high * k)
  }
  structure(out, class = c("reg_stdcoef", "data.frame"), method = method)
}

#' @export
print.reg_stdcoef <- function(x, digits = 4, ...) {
  cat(sprintf("Standardized coefficients (method: %s)\n", attr(x, "method")))
  y <- as.data.frame(unclass(x)); num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], signif, digits)
  print(y, row.names = FALSE); invisible(x)
}

#' Standardized mean differences for contrasts
#'
#' Cohen's d for the contrasts of `effects(fit, specs)`: each contrast and its CI divided by sigma. For
#' mixed models sigma is by default the total SD, the square root of the residual variance plus the
#' random-intercept variances (Westfall, Kenny and Judd 2014); `sigma = "residual"` uses the residual SD
#' only, or give a number. The SE treats sigma as known, as emmeans::eff_size(edf = Inf).
#' @param fit a fitted gaussian model
#' @param specs passed to effects()
#' @param sigma "total", "residual" or a positive number
#' @param ... passed to effects()
#' @export
reg_cohens_d <- function(fit, specs, sigma = c("total", "residual"), ...) {
  if (!identical(fit$family$family, "gaussian")) stop("reg_cohens_d(): gaussian models")
  sg <- if (is.numeric(sigma)) sigma else {
    sigma <- match.arg(sigma); s2 <- fit$sigma^2
    if (sigma == "total" && length(fit$varcor)) s2 <- s2 + sum(vapply(fit$varcor, function(S) { S <- as.matrix(S); if ("(Intercept)" %in% rownames(S)) S["(Intercept)", "(Intercept)"] else 0 }, 0))
    sqrt(s2) }
  e <- effects(fit, specs, ...)
  ct <- e$contrasts; if (is.null(ct)) stop("no contrasts for these specs")
  y <- as.data.frame(ct)
  out <- data.frame(contrast = y$contrast, d = y$estimate / sg, std.error = y$std.error / sg, conf.low = y$conf.low / sg, conf.high = y$conf.high / sg)
  if (!is.null(y$by)) out$by <- y$by
  structure(out, class = c("reg_cohens_d", "data.frame"), sigma = sg, adjust = unique(y$adjust))
}

#' @export
print.reg_cohens_d <- function(x, digits = 4, ...) {
  cat(sprintf("Cohen's d (sigma = %s; CI adjusted: %s)\n", signif(attr(x, "sigma"), digits), paste(attr(x, "adjust"), collapse = ", ")))
  y <- as.data.frame(unclass(x)); num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], signif, digits)
  print(y, row.names = FALSE); invisible(x)
}

# ---------------------------------------------------------------------------------------------
# broom-style tidiers: tidy(), glance() and augment() methods for reg() fits and omnireg result objects,
# registered on the generics package's generics when it is installed (broom and broom.mixed use them).
# Column names follow broom.mixed.
# ---------------------------------------------------------------------------------------------

#' Tidy a fitted model
#'
#' One row per coefficient (`effects = "fixed"`), variance parameter (`"ran_pars"`: sd__, cor__ terms and the
#' residual SD, as broom.mixed), or random-effect prediction (`"ran_vals"`, with conditional SDs).
#' @param x a fitted model
#' @param effects any of "fixed", "ran_pars", "ran_vals"
#' @param conf.int,conf.level include confidence intervals and their level
#' @param exponentiate exponentiate fixed effects and their CIs (the SE becomes the delta-method SE of the
#'   exponentiated estimate, exp(b) SE(b), as broom.mixed; broom's glm tidier leaves it on the link scale)
#' @param ddf,vcov,cluster as summary()
#' @param ... unused
#' @method tidy regfit
#' @export
tidy.regfit <- function(x, effects = c("fixed", "ran_pars"), conf.int = TRUE, conf.level = 0.95, exponentiate = FALSE, ddf = NULL, vcov = NULL, cluster = NULL, ...) {
  out <- list(); mixed <- has_vc(x)
  if ("fixed" %in% effects) {
    tb <- coef_table(x, ddf, vcov, cluster, conf.level)
    f <- df_fast(effect = "fixed", group = NA_character_, term = tb$term, estimate = tb$estimate, std.error = tb$std.error,
                 statistic = tb$statistic, df = tb$df, p.value = tb$p.value, conf.low = tb$conf.low, conf.high = tb$conf.high)
    if (exponentiate) { f$std.error <- exp(f$estimate) * f$std.error; for (v in c("estimate", "conf.low", "conf.high")) f[[v]] <- exp(f[[v]]) }
    if (!conf.int) f$conf.low <- f$conf.high <- NULL
    out$fixed <- f
  }
  if ("ran_pars" %in% effects && mixed) {
    rows <- list()
    for (g in names(Filter(Negate(is.null), x$varcor))) { S <- as.matrix(x$varcor[[g]]); nm <- rownames(S); sd <- sqrt(diag(S))
      rows[[length(rows) + 1]] <- df_fast(group = g, term = paste0("sd__", nm), estimate = sd)
      if (length(nm) > 1) { cr <- stats::cov2cor(S); ij <- which(upper.tri(S), arr.ind = TRUE); ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
        rows[[length(rows) + 1]] <- df_fast(group = g, term = paste0("cor__", nm[ij[, 1]], ".", nm[ij[, 2]]), estimate = cr[ij]) } }
    if (identical(x$family$family, "gaussian") && !is.null(x$sigma)) rows[[length(rows) + 1]] <- df_fast(group = "Residual", term = "sd__Observation", estimate = x$sigma)
    rp <- rbind_fast(rows); rp$effect <- "ran_pars"
    out$ran_pars <- rp[, c("effect", "group", "term", "estimate")]
  }
  if ("ran_vals" %in% effects && mixed) {
    rv <- do.call(rbind, reg_ranef(x))
    out$ran_vals <- data.frame(effect = "ran_vals", group = rv$group, level = as.character(rv$level), term = rv$term, estimate = rv$estimate, std.error = rv$cond.sd)
  }
  res <- do.call(rbind_cols_fill, unname(out)); rownames(res) <- NULL
  if (!mixed) res$effect <- res$group <- NULL
  tibble_or_df(res)
}

has_vc <- function(x) !isTRUE(x$nore) && length(Filter(Negate(is.null), x$varcor)) > 0
rbind_cols_fill <- function(...) {
  ds <- list(...); ds <- ds[!vapply(ds, is.null, NA)]; if (!length(ds)) return(data.frame())
  cols <- unique(unlist(lapply(ds, names)))
  rbind_fast(lapply(ds, function(d) { for (v in setdiff(cols, names(d))) d[[v]] <- NA; d[cols] }))
}
tibble_or_df <- function(d) if (requireNamespace("tibble", quietly = TRUE)) tibble::as_tibble(d) else d

#' Glance at a fitted model
#'
#' One row of model statistics: nobs, sigma, logLik, AIC, BIC, deviance, df.residual; for linear models
#' also r.squared, adj.r.squared and the overall F test; for mixed models the marginal and conditional R2.
#' @param x a fitted model
#' @param ... unused
#' @method glance regfit
#' @export
glance.regfit <- function(x, ...) {
  ll <- x$logLik; k <- x$npar; n <- x$nobs
  out <- data.frame(nobs = n, sigma = if (is.null(x$sigma)) NA_real_ else x$sigma, logLik = ll, AIC = -2 * ll + 2 * k, BIC = -2 * ll + log(n) * k,
                    deviance = if (is.null(x$deviance)) NA_real_ else x$deviance, df.residual = n - (if (has_vc(x)) k else length(x$beta)))
  if (identical(x$type, "lm") && identical(x$family$family, "gaussian") && is.null(x$rs)) {
    y <- x$y; w <- if (is.null(x$weights)) rep(1, n) else x$weights; r <- y - x$fitted
    int <- "(Intercept)" %in% names(x$beta); my <- if (int) sum(w * y) / sum(w) else 0
    rss <- sum(w * r^2); tss <- sum(w * (y - my)^2); p <- length(x$beta); dfm <- p - int
    r2 <- 1 - rss / tss; out$r.squared <- r2; out$adj.r.squared <- 1 - (1 - r2) * (n - int) / (n - p)
    Fs <- (tss - rss) / dfm / (rss / (n - p)); out$statistic <- Fs; out$p.value <- stats::pf(Fs, dfm, n - p, lower.tail = FALSE); out$df <- dfm
    out$deviance <- rss
  } else if (has_vc(x)) {
    r2 <- tryCatch(reg_r2(x), error = function(e) NULL)
    if (!is.null(r2)) { out$r2.marginal <- r2$marginal; out$r2.conditional <- r2$conditional }
  }
  tibble_or_df(out)
}

#' Augment data with fitted values and residuals
#'
#' The model frame (or `newdata`) with .fitted (response scale), .resid (response residuals), and for linear
#' and generalized linear models without random effects .hat, .cooksd and .std.resid; for mixed models
#' .fixed, the population-level fitted value.
#' @param x a fitted model
#' @param data data to add the columns to (default the fitting data)
#' @param newdata new data to predict for (no residuals)
#' @param type.predict "response" or "link"
#' @param ... unused
#' @method augment regfit
#' @export
augment.regfit <- function(x, data = NULL, newdata = NULL, type.predict = c("response", "link"), ...) {
  type.predict <- match.arg(type.predict)
  if (!is.null(newdata)) { d <- as.data.frame(newdata); d$.fitted <- as.numeric(stats::predict(x, newdata, type = type.predict)); return(tibble_or_df(d)) }
  d <- if (is.null(data)) x$frame$data_orig[x$frame$rows, , drop = FALSE] else as.data.frame(data)[x$frame$rows, , drop = FALSE]
  d$.fitted <- as.numeric(if (type.predict == "response") fitted_core(x) else x$eta)
  d$.resid <- as.numeric(resid_core(x, "response"))
  if (has_vc(x)) d$.fixed <- as.numeric(if (type.predict == "response" && x$family$code != 0) x$family$linkinv(x$eta_fixed) else x$eta_fixed)
  else if (x$type %in% c("lm", "glm")) {
    inf <- tryCatch(influence_closed(x), error = function(e) NULL)
    if (!is.null(inf)) { d$.hat <- inf$hat; d$.cooksd <- inf$cooks
      n <- x$nobs; p <- length(x$beta)
      d$.std.resid <- if (x$type == "lm") { w <- if (is.null(x$weights)) 1 else x$weights; (x$y - x$fitted) * sqrt(w) / (x$sigma * sqrt(1 - inf$hat)) } else {
        phi <- if (x$family$family %in% c("binomial", "poisson")) 1 else sum(resid_core(x, "pearson")^2) / (n - p)
        as.numeric(resid_core(x, "deviance")) / sqrt(phi * (1 - inf$hat)) } }
  }
  rownames(d) <- NULL
  tibble_or_df(d)
}

#' @rdname tidy.regfit
#' @export
tidy.reg_effects <- function(x, ...) {
  parts <- list(means = x$means, slopes = x$slopes, contrasts = x$contrasts)
  out <- lapply(names(parts), function(k) if (!is.null(parts[[k]])) { d <- as.data.frame(parts[[k]]); d$component <- k; d })
  tibble_or_df(do.call(rbind_cols_fill, out))
}
#' @rdname tidy.regfit
#' @export
tidy.reg_anova <- function(x, ...) tibble_or_df(as.data.frame(unclass(x)))
#' @rdname tidy.regfit
#' @export
tidy.reg_mfx <- function(x, ...) tibble_or_df(as.data.frame(unclass(x)))
#' @rdname tidy.regfit
#' @export
tidy.reg_mi <- function(x, ...) tibble_or_df(x$pooled)

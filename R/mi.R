# ---------------------------------------------------------------------------------------------
# Multiple imputation: fit the model to each completed data set and pool with Rubin's rules, with the
# Barnard-Rubin (1999) small-sample df, as mice::pool; pooled marginal means and contrasts from effects().
# ---------------------------------------------------------------------------------------------

#' Fit to multiply imputed data and pool
#'
#' `reg_mi(y ~ x + (1 | g), imp)` fits `reg()` to every completed data set of a mice `mids` object (or a
#' list of data frames) and pools the fixed effects by Rubin's rules: total variance T = U + (1 + 1/m) B,
#' Barnard-Rubin degrees of freedom with the complete-data df `dfcom` (residual df for models without
#' random effects, the model's df rule otherwise), relative increase in variance, and fraction of missing
#' information. `reg_mi_effects()` pools marginal means and contrasts of effects() the same way.
#' @param formula model formula, passed to reg()
#' @param data a mids object or a list of completed data frames
#' @param dfcom complete-data degrees of freedom (default from the fits)
#' @param level confidence level
#' @export
reg_mi <- function(formula, data, ..., dfcom = NULL, level = 0.95) {
  ds <- if (inherits(data, "mids")) { if (!requireNamespace("mice", quietly = TRUE)) stop("reg_mi() with a mids object needs the mice package")
    lapply(seq_len(data$m), function(i) mice::complete(data, i)) } else data
  if (!is.list(ds) || !all(vapply(ds, is.data.frame, NA))) stop("data must be a mids object or a list of data frames")
  fits <- lapply(ds, function(d) reg(formula, d, ...))
  out <- mi_pool(lapply(fits, function(f) f$beta), lapply(fits, function(f) f$vcov), dfcom_of(fits[[1]], dfcom), level)
  structure(list(fits = fits, pooled = out, m = length(fits), formula = formula, call = match.call()), class = "reg_mi")
}

dfcom_of <- function(fit, dfcom) {
  if (!is.null(dfcom)) return(dfcom)
  if (fit$type %in% c("lm", "gls")) return(fit$nobs - length(fit$beta))
  if (fit$type %in% c("glm")) return(fit$nobs - length(fit$beta))
  Inf
}

mi_pool <- function(Q, U, dfcom, level, terms = NULL) {
  Q <- do.call(rbind, Q); m <- nrow(Q); nm <- if (is.null(terms)) colnames(Q) else terms
  qbar <- colMeans(Q); ubar <- if (is.list(U)) Reduce(`+`, lapply(U, function(u) diag(as.matrix(u)))) / m else colMeans(U)
  B <- if (m > 1) apply(Q, 2, stats::var) else rep(0, ncol(Q))
  Tv <- ubar + (1 + 1 / m) * B
  lambda <- (1 + 1 / m) * B / Tv; riv <- (1 + 1 / m) * B / ubar
  dfold <- (m - 1) / lambda^2
  df <- if (is.finite(dfcom)) { dfobs <- (dfcom + 1) / (dfcom + 3) * dfcom * (1 - lambda); dfold * dfobs / (dfold + dfobs) } else dfold
  df[!is.finite(df)] <- if (is.finite(dfcom)) dfcom else Inf
  fmi <- (riv + 2 / (df + 3)) / (1 + riv)
  se <- sqrt(Tv); tt <- qbar / se; cr <- ifelse(is.finite(df), stats::qt(1 - (1 - level) / 2, df), stats::qnorm(1 - (1 - level) / 2))
  data.frame(term = nm, estimate = qbar, std.error = se, df = df, statistic = tt,
             p.value = ifelse(is.finite(df), 2 * stats::pt(-abs(tt), df), 2 * stats::pnorm(-abs(tt))),
             conf.low = qbar - cr * se, conf.high = qbar + cr * se, ubar = ubar, b = B, riv = riv, lambda = lambda, fmi = fmi, row.names = NULL)
}

#' @export
print.reg_mi <- function(x, digits = 4, ...) {
  cat(sprintf("Multiple imputation: %d fits pooled by Rubin's rules (Barnard-Rubin df) [omnireg]\n", x$m))
  cat(model_title(x$fits[[1]]), "\nFormula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n\n", sep = "")
  p <- x$pooled
  print(data.frame(Estimate = signif(p$estimate, digits), SE = signif(p$std.error, digits), df = round(p$df, 1), t = sprintf("%.3f", p$statistic),
                   p = fmt_p(p$p.value), Lower = signif(p$conf.low, digits), Upper = signif(p$conf.high, digits), FMI = round(p$fmi, 3), row.names = p$term))
  invisible(x)
}

#' @export
summary.reg_mi <- function(object, ...) object$pooled

#' @rdname reg_mi
#' @param fit a reg_mi result
#' @param specs passed to effects()
#' @param ... further arguments to reg() (reg_mi) or effects() (reg_mi_effects)
#' @export
reg_mi_effects <- function(fit, specs, ..., level = 0.95) {
  ef <- lapply(fit$fits, function(f) effects(f, specs, ...))
  pool_tab <- function(key) {
    tabs <- lapply(ef, function(e) as.data.frame(e[[key]])); if (is.null(tabs[[1]]) || !nrow(tabs[[1]])) return(NULL)
    lab <- tabs[[1]][!vapply(tabs[[1]], is.numeric, NA)]
    df1 <- if (!is.null(tabs[[1]]$df)) min(tabs[[1]]$df) else Inf
    pt <- mi_pool(lapply(tabs, `[[`, "estimate"), lapply(tabs, function(t) diag(t$std.error^2, nrow(t))), if (is.finite(df1)) df1 else Inf, level,
                  terms = seq_len(nrow(tabs[[1]])))
    cbind(lab, pt[, -1])
  }
  structure(list(means = pool_tab("means"), contrasts = pool_tab("contrasts"), m = fit$m), class = "reg_mi_effects")
}

#' @export
print.reg_mi_effects <- function(x, digits = 4, ...) {
  cat(sprintf("Pooled over %d imputations (Rubin's rules)\n", x$m))
  for (k in c("means", "contrasts")) if (!is.null(x[[k]])) { cat("\n", k, ":\n", sep = ""); y <- x[[k]]; num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], signif, digits); print(y[, intersect(names(y), c(names(y)[!num], "estimate", "std.error", "df", "p.value", "conf.low", "conf.high", "fmi"))], row.names = FALSE) }
  invisible(x)
}

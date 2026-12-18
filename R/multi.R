# ---------------------------------------------------------------------------------------------
# Multivariate (multi-response) linear mixed models: several Gaussian outcomes measured on the same rows, each with
# its own fixed effects, random effects correlated across outcomes, and an unstructured residual covariance across
# outcomes within a row. Fitted as one stacked mixed model.
# ---------------------------------------------------------------------------------------------

#' Multi-response linear mixed model
#'
#' Fits several Gaussian outcomes jointly: outcome k has its own fixed effects (`formulas[[k]]`) and random effects
#' (`random`, the same terms for every outcome), the random effects of all outcomes for a group are correlated, and the
#' residuals of the outcomes on the same row have an unstructured covariance (`residual = "us"`) or independent
#' outcome-specific variances ("diag"). Rows where an outcome is missing still contribute their other outcomes. The
#' stacked model is the one glmmTMB fits with `us(0 + outcome | id)` terms; the result carries the fit (`$fit`) and
#' the covariance matrices across outcomes.
#' @param formulas list of two-sided formulas, one per outcome (`y1 ~ x + time`, `y2 ~ x`)
#' @param data data frame (wide: one column per outcome)
#' @param random random-effects formula shared by the outcomes, e.g. `~ 1 | id` or `~ 1 + time | id`
#' @param residual "us" (correlated residuals across outcomes on a row) or "diag"
#' @param REML REML (default) or ML
#' @param ... further arguments to `reg()`
#' @export
reg_multi <- function(formulas, data, random, residual = c("us", "diag"), REML = TRUE, ...) {
  residual <- match.arg(residual); data <- as.data.frame(data)
  if (!is.list(formulas) || length(formulas) < 2) stop("reg_multi(): a list of two or more formulas")
  ys <- vapply(formulas, function(f) deparse(f[[2]]), "")
  if (!inherits(random, "formula") || length(random) != 2 || !is.call(random[[2]]) || !identical(random[[2]][[1]], as.name("|")))
    stop("reg_multi(): random = ~ terms | group")
  rlhs <- random[[2]][[2]]; grp <- random[[2]][[3]]
  K <- length(formulas); n <- nrow(data)
  # per-outcome designs (fixed and random) on all rows; a row enters an outcome's block when that outcome and its
  # covariates are observed
  Xs <- list(); Zs <- list(); keep <- list(); yv <- list()
  for (k in seq_len(K)) {
    mf <- stats::model.frame(formulas[[k]], data, na.action = stats::na.pass)
    X <- stats::model.matrix(formulas[[k]], mf)
    zf <- stats::as.formula(call("~", rlhs)); Z <- stats::model.matrix(zf, stats::model.frame(zf, data, na.action = stats::na.pass))
    y <- stats::model.response(mf)
    ok <- stats::complete.cases(X, Z) & !is.na(y) & !is.na(eval(grp, data, environment(random)))
    Xs[[k]] <- X; Zs[[k]] <- Z; keep[[k]] <- which(ok); yv[[k]] <- y
  }
  pk <- vapply(Xs, ncol, 0L); qz <- ncol(Zs[[1]])
  xnames <- unlist(lapply(seq_len(K), function(k) paste0(ys[k], ":", colnames(Xs[[k]]))))
  znames <- unlist(lapply(seq_len(K), function(k) paste0(ys[k], ":", colnames(Zs[[1]]))))
  xc <- paste0(".x", seq_along(xnames)); zc <- paste0(".z", seq_along(znames))
  st <- do.call(rbind, lapply(seq_len(K), function(k) {
    i <- keep[[k]]; B <- matrix(0, length(i), sum(pk)); B[, sum(pk[seq_len(k - 1)]) + seq_len(pk[k])] <- Xs[[k]][i, , drop = FALSE]
    C <- matrix(0, length(i), K * qz); C[, (k - 1) * qz + seq_len(qz)] <- Zs[[k]][i, , drop = FALSE]
    d <- data.frame(.y = as.numeric(yv[[k]][i]), .outcome = factor(ys[k], levels = ys), .row = i, B, C)
    names(d)[3 + seq_len(sum(pk))] <- xc; names(d)[3 + sum(pk) + seq_len(K * qz)] <- zc
    d[[".group"]] <- eval(grp, data, environment(random))[i]; d }))
  st <- st[order(st$.row, st$.outcome), , drop = FALSE]
  st$.row <- factor(st$.row)
  fx <- paste(".y ~ 0 +", paste(xc, collapse = " + "))
  ff <- stats::as.formula(paste(fx, "+ (0 +", paste(zc, collapse = " + "), "| .group)"))
  environment(ff) <- environment()
  fit <- if (residual == "us") reg(ff, st, REML = REML, correlation = us(.outcome | .row), ...)
         else reg(ff, st, REML = REML, weights = nlme::varIdent(form = ~ 1 | .outcome), ...)
  # covariances across outcomes
  G <- as.matrix(fit$varcor[[1]]); dimnames(G) <- list(znames, znames)
  Se <- if (residual == "us") { S <- visit_sigma(fit$rs, c(log(fit$sigma), fit$rs_par)); dimnames(S) <- list(ys, ys); S }
        else { s <- fit$sigma * rs_sd_levels(fit, ys); diag(s^2, K, K, names = TRUE) }
  if (residual != "us") dimnames(Se) <- list(ys, ys)
  b <- fit$beta; names(b) <- xnames[match(names(fit$beta), xc)]
  structure(list(fit = fit, coefficients = b, outcomes = ys, xnames = xnames, xcols = xc, G = G, Sigma = Se, residual = residual,
                 nobs = nrow(st), nrows = length(unique(st$.row)), ngroups = fit$ngrps), class = "reg_multi")
}

rs_sd_levels <- function(fit, ys) {
  s <- rs_sd(fit$rs, fit$rs_par); lv <- fit$frame$data$.outcome
  vapply(ys, function(y) s[which(lv == y)[1]], 0)
}

#' @export
print.reg_multi <- function(x, digits = 4, ...) {
  cat(sprintf("Multi-response linear mixed model [omnireg]: %s\n%d rows, %d outcome values; %s; logLik %.3f (%s)\n\n",
              paste(x$outcomes, collapse = ", "), x$nrows, x$nobs, if (x$residual == "us") "correlated residuals across outcomes" else "independent residuals",
              x$fit$logLik, if (x$fit$REML) "REML" else "ML"))
  s <- summary(x$fit)$fixed; s$term <- x$xnames[match(s$term, x$xcols)]
  s$p.value <- fmt_p(s$p.value); num <- vapply(s, is.numeric, NA); s[num] <- lapply(s[num], signif, digits)
  print(s, row.names = FALSE)
  cat("\nRandom-effects SD and correlations across outcomes:\n"); sdg <- sqrt(diag(x$G)); R <- stats::cov2cor(x$G)
  print(round(cbind(SD = sdg, R), 3))
  cat("\nResidual SD and correlations across outcomes:\n"); print(round(cbind(SD = sqrt(diag(x$Sigma)), stats::cov2cor(x$Sigma)), 3))
  invisible(x)
}
#' @export
coef.reg_multi <- function(object, ...) object$coefficients
#' @export
vcov.reg_multi <- function(object, ...) { V <- object$fit$vcov; nm <- object$xnames[match(colnames(V), object$xcols)]; dimnames(V) <- list(nm, nm); V }
#' @export
logLik.reg_multi <- function(object, ...) stats::logLik(object$fit)

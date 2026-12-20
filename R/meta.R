#' Meta-analysis and meta-regression
#'
#' `reg(yi ~ mods, data, family = meta_reg(~ vi))` fits the random-effects (or fixed-effect) meta-analysis model
#' y_i = x_i'beta + u_i + e_i, u_i ~ N(0, tau^2), e_i ~ N(0, v_i) with known sampling variances v_i (as metafor's
#' `rma()`). `yi ~ 1` is the meta-analysis of the average effect; covariates give a meta-regression.
#'
#' Estimators of tau^2 (`method`): "REML" (default) and "ML" by Fisher scoring on the exact score to 1e-12;
#' "DL" (DerSimonian-Laird; Raudenbush's generalized form for meta-regression), "HE" (Hedges), "SJ"
#' (Sidik-Jonkman), "PM" (Paule-Mandel: the generalized Q statistic equal to its degrees of freedom), "EB"
#' (Morris's empirical Bayes, the same estimating equation), "HS" (Hunter-Schmidt), and "FE" (tau^2 = 0).
#' Coefficients are weighted least squares with weights 1 / (v_i + tau^2); `test = "knha"` gives the
#' Knapp-Hartung adjustment (t and F tests with k - p degrees of freedom). The SE of tau^2 is the inverse expected
#' information (REML and ML); for every estimator the Q-profile intervals of `confint()`. Heterogeneity: the residual Q test, I^2
#' and H^2 with the "typical" within-study variance (k - p) / tr(P), and confidence intervals for tau^2, I^2 and
#' H^2 by the Q-profile method (Viechtbauer 2007). Every step costs O(k p^2): no k x k matrix is formed.
#'
#' Methods: `print()`, `summary()`, `coef()`, `vcov()`, `confint()` (heterogeneity), `predict()` (pooled or
#' moderator-specific effects with confidence and prediction intervals), `plot()` (forest plot), [reg_funnel()],
#' [reg_egger()] (regression test for funnel-plot asymmetry) and [reg_leave1out()].
#' @param vi sampling variances: a one-sided formula or column name (or give `sei` for standard errors)
#' @param method tau^2 estimator
#' @param test "z" or "knha"
#' @param sei standard errors instead of `vi`
#' @param slab study labels: a one-sided formula or column name
#' @param random multilevel meta-analysis: random intercepts such as `~ 1 | study/estimate` (nested) or a list of
#'   such terms (crossed), each level with its own variance (REML or ML, as metafor's `rma.mv()`); levels with one
#'   row each join the diagonal of the sampling covariance and the others enter through the Woodbury identity
#' @param V a known sampling covariance matrix (multivariate meta-analysis), instead of `vi`
#' @param struct for `~ inner | outer` terms in `random` (in order; recycled): "CS" (compound symmetry, default), "HCS",
#'   "UN", "ID", "DIAG", "AR", "HAR", "CAR" (continuous-time AR; `time | outer`), "SPEXP", "SPGAU", "SPLIN", "SPRAT",
#'   "SPSPH" (spatial; `x + y | outer`), or "GEN" (random intercepts and slopes `x | outer`, unstructured), as metafor's
#'   `rma.mv()`. The marginal covariance is block diagonal over the clusters the terms define; blocks are factored in
#'   C++ and the REML or ML likelihood is maximized with its exact gradient
#' @param R named list of known correlation matrices for `~ 1 | id` terms (phylogenetic or genetic correlation), with
#'   row and column names matching the levels of `id`
#' @param Rscale scaling of `R`: "cor" (cov2cor), "none", "cor0" or "cov0" (as metafor)
#' @param fix list with one entry per random-effects component (in the order the terms expand), each `NULL` or a vector
#'   of that component's parameters with `NA` for those to estimate and values for those held fixed (variances; for
#'   the heteroscedastic structures, SDs; correlations; CAR/spatial: tau^2 and rho)
#' @export
meta_reg <- function(vi = NULL, method = c("REML", "ML", "DL", "HE", "SJ", "PM", "EB", "HS", "FE"), test = c("z", "knha"), sei = NULL, slab = NULL,
                     random = NULL, V = NULL, struct = "CS", R = NULL, Rscale = c("cor", "none", "cor0", "cov0"), fix = NULL) {
  if (is.null(vi) && is.null(sei) && is.null(V)) stop("meta_reg(): give the sampling variances vi (or standard errors sei, or the covariance V)")
  structure(list(family = "meta", link = "identity", vi = vi, sei = sei, method = match.arg(method), test = match.arg(test), slab = slab,
                 random = random, V = V, struct = struct, R = R, Rscale = match.arg(Rscale), fix = fix), class = "family")
}

meta_col <- function(spec, d) {
  if (is.null(spec)) return(NULL)
  if (inherits(spec, "formula")) eval(spec[[length(spec)]], d, environment(spec)) else if (is.character(spec) && length(spec) == 1) d[[spec]] else spec
}

# weighted pieces at tau2: W, the WLS fit, r'Wr (the generalized Q), tr(P), and for the score: r'W^2 r and tr(P^2)
meta_pieces <- function(y, X, v, tau2, more = FALSE) {
  w <- 1 / (v + tau2); XW <- X * w
  A <- crossprod(X, XW); Ai <- solve(A); b <- drop(Ai %*% crossprod(XW, y)); r <- drop(y - X %*% b)
  out <- list(w = w, b = b, vb = Ai, r = r, Q = sum(w * r^2))
  B2 <- crossprod(XW, X * w)                                     # X'W^2 X
  out$trP <- sum(w) - sum(Ai * B2)
  if (more) {
    B3 <- crossprod(XW * w, X * w)                               # X'W^3 X
    AB <- Ai %*% B2
    out$rW2r <- sum((w * r)^2); out$trPP <- sum(w^2) - 2 * sum(Ai * B3) + sum(AB * t(AB))
  }
  out
}

meta_tau2 <- function(y, X, v, method) {
  k <- length(y); p <- ncol(X)
  if (method == "FE") return(list(tau2 = 0, iter = 0))
  P0 <- meta_pieces(y, X, v, 0)
  if (method == "DL") return(list(tau2 = max(0, (P0$Q - (k - p)) / P0$trP), iter = 0))
  if (method == "HE") {
    H <- X %*% solve(crossprod(X), t(X)); rr <- drop(y - H %*% y)
    return(list(tau2 = max(0, (sum(rr^2) - sum(diag(diag(k) - H) * v)) / (k - p)), iter = 0))
  }
  if (method == "HS") return(list(tau2 = max(0, (P0$Q - k) / sum(P0$w)), iter = 0))
  if (method == "SJ") {
    t0 <- sum((y - mean(y))^2) / k                                # Sidik and Jonkman's start: the unweighted variance
    if (t0 <= 0) return(list(tau2 = 0, iter = 0))
    ps <- meta_pieces(y, X, v, t0)                                # weights 1 / (v + tau0) are proportional to 1 / q_i
    return(list(tau2 = t0 * ps$Q / (k - p), iter = 0))
  }
  if (method == "EB") {
    # Morris (1983): tau2 = sum w (k / (k - p) r^2 - v) / sum w at the current weights, iterated to its fixed point
    t <- max(0, meta_tau2(y, X, v, "DL")$tau2)
    for (it in 1:10000) { ps <- meta_pieces(y, X, v, t)
      tn <- max(0, sum(ps$w * (k / (k - p) * ps$r^2 - v)) / sum(ps$w)); if (abs(tn - t) < 1e-15 * (1 + t)) { t <- tn; break }; t <- tn }
    return(list(tau2 = t, iter = it))
  }
  if (method == "PM") {
    f <- function(t) meta_pieces(y, X, v, t)$Q - (k - p)
    if (f(0) <= 0) return(list(tau2 = 0, iter = 0))
    hi <- max(1, 10 * stats::var(y)); while (f(hi) > 0) hi <- hi * 10
    rt <- stats::uniroot(f, c(0, hi), tol = 1e-15, maxiter = 1000)
    return(list(tau2 = rt$root, iter = rt$iter))
  }
  # ML / REML: Fisher scoring on the exact score, step halving, truncation at 0
  start <- meta_tau2(y, X, v, "DL")$tau2; t <- max(start, 0)
  obj <- function(t) { ps <- meta_pieces(y, X, v, t)
    -0.5 * (sum(log(v + t)) + ps$Q + if (method == "REML") as.numeric(determinant(solve(ps$vb), logarithm = TRUE)$modulus) else 0) }
  val <- obj(t)
  for (it in 1:1000) {
    ps <- meta_pieces(y, X, v, t, TRUE)
    if (method == "REML") { g <- 0.5 * (ps$rW2r - ps$trP); I <- 0.5 * ps$trPP }
    else { g <- 0.5 * (ps$rW2r - sum(ps$w)); I <- 0.5 * sum(ps$w^2) }
    if (t == 0 && g <= 0) break
    step <- g / I; s <- 1
    repeat { tn <- max(0, t + s * step); vn <- obj(tn); if (vn >= val - 1e-14 * (1 + abs(val)) || s < 1e-10) break; s <- s / 2 }
    done <- abs(tn - t) < 1e-13 * (1 + t); t <- tn; val <- vn
    if (done) break
  }
  list(tau2 = t, iter = it)
}

fit_meta <- function(formula, data, family, cl) {
  if (!is.null(family$random) || !is.null(family$V)) return(fit_meta_mv(formula, data, family, cl))
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass); y <- stats::model.response(mf)
  X <- stats::model.matrix(formula, mf)
  v <- meta_col(family$vi, data); if (is.null(v)) { s <- meta_col(family$sei, data); v <- s^2 }
  v <- as.numeric(v); slab <- meta_col(family$slab, data)
  ok <- !is.na(y) & !is.na(v) & stats::complete.cases(X)
  if (any(v[ok] < 0)) stop("meta_reg(): negative sampling variances")
  y <- y[ok]; X <- X[ok, , drop = FALSE]; v <- v[ok]
  slab <- if (is.null(slab)) paste("Study", which(ok)) else as.character(slab)[ok]
  k <- length(y); p <- ncol(X); if (k <= p) stop("meta_reg(): fewer studies than coefficients")
  tm <- meta_tau2(y, X, v, family$method); tau2 <- tm$tau2
  ps <- meta_pieces(y, X, v, tau2); P0 <- meta_pieces(y, X, v, 0)
  vb <- ps$vb; s2 <- 1
  if (family$test == "knha") { s2 <- ps$Q / (k - p); vb <- vb * s2 }
  dimnames(vb) <- list(colnames(X), colnames(X)); b <- stats::setNames(ps$b, colnames(X))
  # heterogeneity: residual Q (fixed-effect weights), typical within-study variance, I^2, H^2
  QE <- P0$Q; s2t <- (k - p) / P0$trP
  if (family$method == "FE") { I2 <- 100 * max(0, (QE - (k - p)) / QE); H2 <- QE / (k - p) }
  else { I2 <- 100 * tau2 / (tau2 + s2t); H2 <- (tau2 + s2t) / s2t }
  # test of moderators (all but the intercept)
  ic <- which(colnames(X) == "(Intercept)"); jm <- setdiff(seq_len(p), ic); QM <- NA_real_; QMdf <- c(length(jm), k - p)
  if (length(jm)) QM <- drop(crossprod(b[jm], solve(vb[jm, jm, drop = FALSE], b[jm]))) / if (family$test == "knha") length(jm) else 1
  # SE of tau2 (REML/ML: inverse expected information; others: as metafor's, from the same formula)
  pm <- meta_pieces(y, X, v, tau2, TRUE)
  se_tau2 <- if (family$method %in% c("REML", "ML")) sqrt(1 / (0.5 * if (family$method == "ML") sum(pm$w^2) else pm$trPP)) else NA_real_
  out <- list(call = cl, formula = formula, family = family, type = "meta", beta = b, vcov = vb, tau2 = tau2, se.tau2 = se_tau2, k = k, p = p,
              QE = QE, QEp = stats::pchisq(QE, k - p, lower.tail = FALSE), QM = QM, QMdf = QMdf,
              QMp = if (is.na(QM)) NA_real_ else if (family$test == "knha") stats::pf(QM, QMdf[1], QMdf[2], lower.tail = FALSE) else stats::pchisq(QM, QMdf[1], lower.tail = FALSE),
              I2 = I2, H2 = H2, s2w = s2t, s2 = s2, yi = y, vi = v, X = X, slab = slab, weights = ps$w / sum(ps$w) * 100, method = family$method,
              test = family$test, df = k - p, iter = tm$iter, logLik = meta_loglik(y, X, v, tau2, family$method == "REML"))
  class(out) <- "reg_meta"
  out
}

meta_loglik <- function(y, X, v, tau2, reml) {
  ps <- meta_pieces(y, X, v, tau2)
  ll <- -0.5 * (length(y) * log(2 * pi) + sum(log(v + tau2)) + ps$Q)
  if (reml) ll <- ll + 0.5 * ncol(X) * log(2 * pi) + 0.5 * as.numeric(determinant(crossprod(X), logarithm = TRUE)$modulus) -
    0.5 * as.numeric(determinant(solve(ps$vb), logarithm = TRUE)$modulus)
  ll
}

meta_coef_table <- function(x, level = 0.95) {
  se <- sqrt(diag(x$vcov)); st <- x$beta / se
  q <- if (x$test == "knha") stats::qt(1 - (1 - level) / 2, x$df) else stats::qnorm(1 - (1 - level) / 2)
  pv <- if (x$test == "knha") 2 * stats::pt(-abs(st), x$df) else 2 * stats::pnorm(-abs(st))
  data.frame(term = names(x$beta), estimate = unname(x$beta), std.error = unname(se), statistic = unname(st), p.value = unname(pv),
             conf.low = unname(x$beta - q * se), conf.high = unname(x$beta + q * se))
}

#' @export
print.reg_meta <- function(x, digits = 4, ...) {
  re <- x$method != "FE"
  cat(sprintf("%s (k = %d; tau^2 estimator: %s%s) [omnireg]\n", if (x$p > 1) { if (re) "Mixed-effects meta-regression" else "Fixed-effects meta-regression" }
              else if (re) "Random-effects meta-analysis" else "Fixed-effect meta-analysis", x$k, x$method, if (x$test == "knha") "; Knapp-Hartung" else ""))
  if (re) cat(sprintf("\ntau^2 %.4g%s, tau %.4g; I^2 %.2f%%, H^2 %.4g\n", x$tau2, if (is.na(x$se.tau2)) "" else sprintf(" (SE %.4g)", x$se.tau2),
                      sqrt(x$tau2), x$I2, x$H2))
  cat(sprintf("%s heterogeneity: Q(df = %d) = %.4f, p %s\n", if (x$p > 1) "Residual" else "Test for", x$df, x$QE, fmt_p(x$QEp)))
  if (!is.na(x$QM)) cat(sprintf("Test of moderators: %s = %.4f, p %s\n", if (x$test == "knha") sprintf("F(%d, %d)", x$QMdf[1], x$QMdf[2]) else sprintf("QM(df = %d)", x$QMdf[1]), x$QM, fmt_p(x$QMp)))
  tb <- meta_coef_table(x); cat("\n")
  out <- data.frame(Estimate = signif(tb$estimate, digits), SE = signif(tb$std.error, digits), z = sprintf("%.3f", tb$statistic), p = fmt_p(tb$p.value),
                    Lower = signif(tb$conf.low, digits), Upper = signif(tb$conf.high, digits), row.names = tb$term, check.names = FALSE)
  if (x$test == "knha") names(out)[3] <- sprintf("t(%d)", x$df)
  print(out)
  invisible(x)
}
#' @export
summary.reg_meta <- function(object, ...) object
#' @export
coef.reg_meta <- function(object, ...) object$beta
#' @export
vcov.reg_meta <- function(object, ...) object$vcov
#' @export
nobs.reg_meta <- function(object, ...) object$k
#' @export
logLik.reg_meta <- function(object, ...) structure(object$logLik, df = object$p + (object$method != "FE"), class = "logLik")

#' @export
confint.reg_meta <- function(object, parm, level = 0.95, ...) {
  x <- object; k <- x$k; p <- x$p; y <- x$yi; X <- x$X; v <- x$vi
  if (x$method == "FE") stop("confint(): no heterogeneity parameter in a fixed-effect model")
  Qg <- function(t) meta_pieces(y, X, v, t)$Q
  lo_q <- stats::qchisq(1 - (1 - level) / 2, k - p); hi_q <- stats::qchisq((1 - level) / 2, k - p)
  root <- function(target) { if (Qg(0) <= target) return(0); hi <- max(1, 10 * stats::var(y)); while (Qg(hi) > target) hi <- hi * 10
    stats::uniroot(function(t) Qg(t) - target, c(0, hi), tol = 1e-15, maxiter = 2000)$root }
  tl <- root(lo_q); tu <- root(hi_q); s2 <- x$s2w
  est <- c(x$tau2, sqrt(x$tau2), x$I2, x$H2)
  data.frame(estimate = est, conf.low = c(tl, sqrt(tl), 100 * tl / (tl + s2), (tl + s2) / s2),
             conf.high = c(tu, sqrt(tu), 100 * tu / (tu + s2), (tu + s2) / s2), row.names = c("tau^2", "tau", "I^2(%)", "H^2"))
}

#' @export
predict.reg_meta <- function(object, newmods = NULL, level = 0.95, ...) {
  x <- object; X0 <- if (is.null(newmods)) { if (x$p == 1) matrix(1, 1, 1) else x$X } else { m <- as.matrix(newmods); if (x$p > ncol(m)) cbind(1, m) else m }
  pr <- drop(X0 %*% x$beta); se <- sqrt(rowSums((X0 %*% x$vcov) * X0))
  q <- if (x$test == "knha") stats::qt(1 - (1 - level) / 2, x$df) else stats::qnorm(1 - (1 - level) / 2)
  sp <- sqrt(se^2 + x$tau2)
  data.frame(pred = pr, se = se, ci.lb = pr - q * se, ci.ub = pr + q * se, pi.lb = pr - q * sp, pi.ub = pr + q * sp)
}

#' Funnel plot and regression test for funnel-plot asymmetry
#'
#' `reg_funnel(fit)` plots the effects against their standard errors with the pseudo-confidence region around the
#' pooled estimate. `reg_egger(fit)` adds the standard error as a moderator to the model (Egger's test, its
#' mixed-effects version: same tau^2 estimator and test), reporting the test of its coefficient and the limit
#' estimate as the standard error goes to 0 (as metafor's `regtest()`).
#' @param fit a meta-analysis from `reg(..., family = meta_reg())`
#' @param level confidence level
#' @export
reg_egger <- function(fit, level = 0.95) {
  sei <- sqrt(fit$vi); X <- cbind(fit$X, sei = sei)
  d <- data.frame(.y = fit$yi, X[, -1, drop = FALSE], .v = fit$vi, check.names = FALSE)
  fam <- fit$family; fam$vi <- ~ .v; fam$sei <- NULL; fam$slab <- NULL
  f2 <- fit_meta(stats::reformulate(c(colnames(X)[-1]), response = ".y"), d, fam, NULL)
  tb <- meta_coef_table(f2, level); j <- nrow(tb)
  structure(list(statistic = tb$statistic[j], p.value = tb$p.value[j], df = if (fit$test == "knha") f2$df else NA, limit = tb[1, ],
                 test = fit$test, fit = f2), class = "reg_egger")
}
#' @export
print.reg_egger <- function(x, digits = 4, ...) {
  cat(sprintf("Regression test for funnel-plot asymmetry (predictor: standard error)\n%s = %.4f%s, p %s\nLimit estimate (as se -> 0): %.4f (CI %.4f to %.4f)\n",
              if (x$test == "knha") "t" else "z", x$statistic, if (x$test == "knha") sprintf(", df = %d", x$df) else "", fmt_p(x$p.value),
              x$limit$estimate, x$limit$conf.low, x$limit$conf.high))
  invisible(x)
}

#' @rdname reg_egger
#' @export
reg_funnel <- function(fit, level = 0.95) {
  sei <- sqrt(fit$vi); est <- if (fit$p == 1) fit$beta[[1]] else NA
  d <- data.frame(y = fit$yi, se = sei)
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$y, .data$se)) + ggplot2::geom_point() + ggplot2::scale_y_reverse() +
    ggplot2::labs(x = "Effect", y = "Standard error", title = "Funnel plot") + ggplot2::theme_minimal()
  if (is.finite(est)) { z <- stats::qnorm(1 - (1 - level) / 2); ss <- seq(0, max(sei), length.out = 50)
    g <- g + ggplot2::geom_vline(xintercept = est) +
      ggplot2::geom_line(data = data.frame(y = est - z * ss, se = ss), linetype = 2) + ggplot2::geom_line(data = data.frame(y = est + z * ss, se = ss), linetype = 2) }
  g
}

#' Leave-one-out meta-analysis
#'
#' The model refitted without each study in turn: estimates, CIs, tau^2, I^2 and the heterogeneity test.
#' @param fit a meta-analysis from `reg(..., family = meta_reg())`
#' @export
reg_leave1out <- function(fit) {
  fam <- fit$family; fam$vi <- ~ .v; fam$sei <- NULL; fam$slab <- NULL
  do.call(rbind, lapply(seq_len(fit$k), function(i) {
    d <- data.frame(.y = fit$yi[-i], fit$X[-i, -1, drop = FALSE], .v = fit$vi[-i], check.names = FALSE)
    f <- fit_meta(if (fit$p > 1) stats::reformulate(colnames(fit$X)[-1], response = ".y") else .y ~ 1, d, fam, NULL)
    tb <- meta_coef_table(f)[1, ]
    data.frame(left_out = fit$slab[i], estimate = tb$estimate, std.error = tb$std.error, conf.low = tb$conf.low, conf.high = tb$conf.high,
               tau2 = f$tau2, I2 = f$I2, Q = f$QE, Qp = f$QEp)
  }))
}

#' @export
plot.reg_meta <- function(x, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(x$vi)
  d <- data.frame(study = factor(x$slab, levels = rev(x$slab)), y = x$yi, lo = x$yi - z * se, hi = x$yi + z * se, w = x$weights)
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$y, .data$study)) + ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), width = 0.2, orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(size = .data$w), shape = 15) + ggplot2::scale_size_area(max_size = 4, guide = "none") +
    ggplot2::labs(x = "Effect", y = NULL, title = "Forest plot") + ggplot2::theme_minimal()
  if (x$p == 1) { tb <- meta_coef_table(x, level)
    g <- g + ggplot2::geom_vline(xintercept = tb$estimate, linetype = 2) +
      ggplot2::annotate("rect", xmin = tb$conf.low, xmax = tb$conf.high, ymin = 0.2, ymax = 0.6, alpha = 0.4) }
  g
}

#' Mantel-Haenszel and Peto meta-analysis of 2 x 2 tables
#'
#' `reg(cbind(ai, bi, ci, di) ~ 1, data, family = meta_mh("OR"))` pools 2 x 2 tables (ai, bi: events and non-events
#' in the first group; ci, di in the second) with the Mantel-Haenszel estimator of the common odds ratio (variance of
#' Robins, Breslow and Greenland 1986), risk ratio (Greenland and Robins 1985) or risk difference (Sato, Greenland
#' and Robins 1989), or with Peto's one-step odds ratio (`"PETO"`). Also: Cochran's Q about the pooled estimate
#' (per-study estimates with 1/2 added to the cells of tables with a zero cell), I^2, the Cochran-Mantel-Haenszel
#' test (with continuity correction when `correct = TRUE`) and Tarone's test of homogeneous odds ratios. As metafor's
#' `rma.mh()` and `rma.peto()`.
#' @param measure "OR", "RR", "RD" or "PETO"
#' @param correct continuity correction of the CMH test
#' @param slab study labels: a one-sided formula or column name
#' @export
meta_mh <- function(measure = c("OR", "RR", "RD", "PETO"), correct = TRUE, slab = NULL)
  structure(list(family = "meta_mh", link = "identity", measure = match.arg(measure), correct = correct, slab = slab), class = "family")

fit_meta_mh <- function(formula, data, family, cl) {
  mf <- stats::model.frame(formula, data, na.action = stats::na.omit); Y <- stats::model.response(mf)
  if (!is.matrix(Y) || ncol(Y) != 4) stop("meta_mh(): the response must be cbind(ai, bi, ci, di)")
  a <- as.numeric(Y[, 1]); b <- as.numeric(Y[, 2]); c <- as.numeric(Y[, 3]); d <- as.numeric(Y[, 4])
  slab <- meta_col(family$slab, data); slab <- if (is.null(slab)) paste("Study", seq_along(a)) else as.character(slab)[seq_along(a)]
  n1 <- a + b; n2 <- c + d; m1 <- a + c; m2 <- b + d; n <- n1 + n2; ms <- family$measure
  # per-study estimates for Cochran's Q (1/2 added to tables with a zero cell; tables without events in both arms dropped)
  z <- (a == 0 | b == 0 | c == 0 | d == 0); aa <- a + 0.5 * z; bb <- b + 0.5 * z; cc <- c + 0.5 * z; dd <- d + 0.5 * z
  yi <- switch(ms, OR = log(aa * dd / (bb * cc)), PETO = log(aa * dd / (bb * cc)), RR = log(aa / (aa + bb)) - log(cc / (cc + dd)), RD = aa / (aa + bb) - cc / (cc + dd))
  vi <- switch(ms, OR = , PETO = 1 / aa + 1 / bb + 1 / cc + 1 / dd, RR = 1 / aa - 1 / (aa + bb) + 1 / cc - 1 / (cc + dd),
               RD = aa * bb / (aa + bb)^3 + cc * dd / (cc + dd)^3)
  keep <- if (ms %in% c("OR", "RR", "PETO")) !(m1 == 0 | m2 == 0) else rep(TRUE, length(a))
  E <- n1 * m1 / n; Vh <- n1 * n2 * m1 * m2 / (n^2 * (n - 1))
  if (ms == "OR") {
    R <- a * d / n; S <- b * c / n; P <- (a + d) / n; Q <- (b + c) / n
    est <- log(sum(R) / sum(S)); v <- sum(P * R) / (2 * sum(R)^2) + sum(P * S + Q * R) / (2 * sum(R) * sum(S)) + sum(Q * S) / (2 * sum(S)^2)
  } else if (ms == "RR") {
    num <- a * n2 / n; den <- c * n1 / n
    est <- log(sum(num) / sum(den)); v <- sum((n1 * n2 * m1 - a * c * n) / n^2) / (sum(num) * sum(den))
  } else if (ms == "RD") {
    W <- n1 * n2 / n; est <- sum((a * n2 - c * n1) / n) / sum(W)
    Pi <- (n1^2 * c - n2^2 * a + n1 * n2 * (n2 - n1) / 2) / n^2; Qi <- (a * (n2 - c) + c * (n1 - a)) / (2 * n)
    v <- (est * sum(Pi) + sum(Qi)) / sum(W)^2
  } else {
    est <- sum((a - E)[keep]) / sum(Vh[keep]); v <- 1 / sum(Vh[keep])
  }
  se <- sqrt(v)
  w <- 1 / vi[keep]; k <- sum(keep)
  QE <- if (ms == "PETO") sum(((a - E)^2 / Vh)[keep]) - sum((a - E)[keep])^2 / sum(Vh[keep]) else sum(w * (yi[keep] - est)^2)
  I2 <- if (k > 1) 100 * max(0, (QE - (k - 1)) / QE) else NA_real_
  out <- list(call = cl, formula = formula, family = family, type = "meta_mh", measure = ms, estimate = est, se = se, k = k, yi = yi, vi = vi, slab = slab,
              QE = QE, QEp = stats::pchisq(QE, k - 1, lower.tail = FALSE), I2 = I2, H2 = if (k > 1) QE / (k - 1) else NA_real_)
  if (ms %in% c("OR", "PETO")) {
    cmh <- (abs(sum(a - E)) - if (isTRUE(family$correct)) 0.5 else 0)^2 / sum(Vh); out$CMH <- cmh; out$CMHp <- stats::pchisq(cmh, 1, lower.tail = FALSE)
  }
  if (ms == "OR") {
    # Tarone's test: the expected first cell under the common Mantel-Haenszel odds ratio (the root of a quadratic
    # inside the cell's range) and its conditional variance
    psi <- exp(est); lo <- pmax(0, m1 - n2); hi <- pmin(n1, m1)
    qa <- 1 - psi; qb <- (n2 - m1) + psi * (n1 + m1); qc <- -psi * n1 * m1
    Ahat <- if (abs(qa) < 1e-12) -qc / qb else { r1 <- (-qb + sqrt(qb^2 - 4 * qa * qc)) / (2 * qa); r2 <- (-qb - sqrt(qb^2 - 4 * qa * qc)) / (2 * qa)
      ifelse(r1 >= lo - 1e-9 & r1 <= hi + 1e-9, r1, r2) }
    VA <- 1 / (1 / Ahat + 1 / (n1 - Ahat) + 1 / (m1 - Ahat) + 1 / (n2 - m1 + Ahat))
    ok <- keep & is.finite(VA) & VA > 0
    ta <- sum(((a - Ahat)^2 / VA)[ok]) - sum((a - Ahat)[ok])^2 / sum(VA[ok])
    out$TA <- ta; out$TAp <- stats::pchisq(ta, k - 1, lower.tail = FALSE)
  }
  class(out) <- "reg_meta_mh"
  out
}

#' @export
print.reg_meta_mh <- function(x, digits = 4, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2); lab <- c(OR = "odds ratio", RR = "risk ratio", RD = "risk difference", PETO = "odds ratio")[[x$measure]]
  cat(sprintf("%s meta-analysis of 2 x 2 tables (k = %d) [omnireg]\n", if (x$measure == "PETO") "Peto" else "Mantel-Haenszel", x$k))
  cat(sprintf("Test for heterogeneity: Q(df = %d) = %.4f, p %s; I^2 %.2f%%\n", x$k - 1, x$QE, fmt_p(x$QEp), x$I2))
  if (!is.null(x$CMH)) cat(sprintf("Cochran-Mantel-Haenszel test: %.4f (df = 1), p %s\n", x$CMH, fmt_p(x$CMHp)))
  if (!is.null(x$TA)) cat(sprintf("Tarone's test for heterogeneity: %.4f (df = %d), p %s\n", x$TA, x$k - 1, fmt_p(x$TAp)))
  ci <- x$estimate + c(-1, 1) * z * x$se
  if (x$measure == "RD") cat(sprintf("\nPooled %s %.4g (SE %.4g; CI %.4g to %.4g), z = %.3f, p %s\n", lab, x$estimate, x$se, ci[1], ci[2], x$estimate / x$se, fmt_p(2 * stats::pnorm(-abs(x$estimate / x$se)))))
  else cat(sprintf("\nPooled log %s %.4g (SE %.4g), z = %.3f, p %s\nPooled %s %.4g (CI %.4g to %.4g)\n", lab, x$estimate, x$se, x$estimate / x$se,
                   fmt_p(2 * stats::pnorm(-abs(x$estimate / x$se))), lab, exp(x$estimate), exp(ci[1]), exp(ci[2])))
  invisible(x)
}
#' @export
coef.reg_meta_mh <- function(object, ...) c(estimate = object$estimate)
#' @export
vcov.reg_meta_mh <- function(object, ...) matrix(object$se^2, 1, 1, dimnames = list("estimate", "estimate"))

#' Trim and fill
#'
#' Duval and Tweedie's (2000) nonparametric trim-and-fill analysis of a meta-analysis without moderators: the number
#' of studies missing on one side of the funnel plot is estimated from the signed ranks of the centered effects
#' (`"L0"`, `"R0"` or `"Q0"`), the model (the same tau^2 estimator) is refitted without that many of the most
#' extreme studies on the other side until the count is stable, and the missing studies are imputed as mirror images
#' of the trimmed ones about the trimmed estimate. The side defaults to the one indicated by Egger's test. The SE of
#' the count is Duval and Tweedie's; with `"R0"`, the test of no missing studies has p = 2^-(R0 + 1).
#' @param fit a meta-analysis from `reg(yi ~ 1, data, family = meta_reg(~ vi))`
#' @param side "left" or "right" (side of the missing studies)
#' @param estimator "L0", "R0" or "Q0"
#' @param maxiter maximum iterations
#' @export
reg_trimfill <- function(fit, side = NULL, estimator = c("L0", "R0", "Q0"), maxiter = 100) {
  estimator <- match.arg(estimator)
  if (!inherits(fit, "reg_meta") || fit$p != 1) stop("reg_trimfill(): a meta-analysis without moderators")
  if (is.null(side)) side <- if (reg_egger(fit)$statistic > 0) "left" else "right"
  sg <- if (side == "left") 1 else -1                             # orient so that the missing studies are on the left
  y <- sg * fit$yi; v <- fit$vi; k <- length(y); o <- order(y); y <- y[o]; v <- v[o]
  fam <- fit$family; fam$vi <- ~ .v; fam$sei <- NULL; fam$slab <- NULL
  refit <- function(yy, vv) fit_meta(.y ~ 1, data.frame(.y = yy, .v = vv), fam, NULL)
  k0 <- 0L; it <- 0L; est0 <- NA
  repeat {
    it <- it + 1L
    keep <- seq_len(k - k0); f <- refit(y[keep], v[keep]); b <- f$beta[[1]]
    yc <- y - b; r <- rank(abs(yc)); Tn <- sum(r[yc > 0])
    est0 <- switch(estimator, L0 = (4 * Tn - k * (k + 1)) / (2 * k - 1),
                   R0 = { sgn <- sign(yc)[order(r)]; run <- 0; for (j in rev(seq_along(sgn))) { if (sgn[j] > 0) run <- run + 1 else break }; run - 1 },
                   Q0 = k - 0.5 - sqrt(2 * k^2 - 4 * Tn + 0.25))
    kn <- max(0L, as.integer(round(est0)))
    if (kn == k0 || it >= maxiter) { k0 <- kn; break }
    k0 <- kn
  }
  if (k0 > 0) { f <- refit(y[seq_len(k - k0)], v[seq_len(k - k0)]); b <- f$beta[[1]]; yf <- 2 * b - y[(k - k0 + 1):k]; vf <- v[(k - k0 + 1):k] }
  else { yf <- numeric(0); vf <- numeric(0) }
  final <- refit(sg * c(y, yf), c(v, vf))
  kk <- max(0, est0)                                               # the unrounded estimate in the variance
  VT <- (k * (k + 1) * (2 * k + 1) + 10 * kk^3 + 27 * kk^2 + 17 * kk - 18 * k * kk^2 - 18 * k * kk + 6 * k^2 * kk) / 24
  vk <- switch(estimator, R0 = 2 * k0 + 2, L0 = 16 * VT / (2 * k - 1)^2, Q0 = 4 * VT / (2 * k^2 - 4 * Tn + 0.25))
  structure(list(k0 = k0, se.k0 = sqrt(vk), p.k0 = if (estimator == "R0") 0.5^(k0 + 1) else NA_real_, side = side, estimator = estimator,
                 iterations = it, fit = final, filled = sg * yf, filled_vi = vf), class = "reg_trimfill")
}

#' @export
print.reg_trimfill <- function(x, digits = 4, ...) {
  cat(sprintf("Trim and fill (%s): estimated %d missing studies on the %s side%s%s\n\n", x$estimator, x$k0, x$side,
              if (is.na(x$se.k0)) "" else sprintf(" (SE %.4f)", x$se.k0), if (is.na(x$p.k0)) "" else sprintf("; test of none missing p %s", fmt_p(x$p.k0))))
  print(x$fit, digits = digits)
  invisible(x)
}

# ---- multilevel meta-analysis: y = X b + sum_j Z_j u_j + e, u_j ~ N(0, sigma_j^2 I), e ~ N(0, V) known ----
# Random-effect levels with one row per level join V's diagonal; the others enter through the Woodbury identity, so
# with a diagonal V each evaluation costs O(k q^2 + q^3) for q grouped levels instead of O(k^3).
meta_levels <- function(random, d) {
  terms <- if (inherits(random, "formula")) list(random) else random
  out <- list()
  for (tm in terms) {
    rhs <- tm[[length(tm)]]
    if (!is.call(rhs) || !identical(rhs[[1]], as.name("|"))) stop("meta_reg(random =): terms like ~ 1 | study or ~ 1 | study/estimate")
    g <- rhs[[3]]
    parts <- list(); walk <- function(e) if (is.call(e) && identical(e[[1]], as.name("/"))) { walk(e[[2]]); parts[[length(parts) + 1]] <<- e[[3]] } else parts[[length(parts) + 1]] <<- e
    walk(g)
    for (i in seq_along(parts)) {
      vars <- parts[seq_len(i)]; lab <- paste(vapply(vars, deparse, ""), collapse = "/")
      f <- interaction(lapply(vars, function(v) eval(v, d, environment(tm))), drop = TRUE, lex.order = TRUE)
      out[[lab]] <- f
    }
  }
  out
}

meta_mv_eval <- function(sig2, y, X, vdiag, Vfull, levs, reml, grad = TRUE) {
  k <- length(y); p <- ncol(X); m <- length(levs)
  single <- vapply(levs, function(f) nlevels(f) == k, NA)
  fi <- lapply(levs, as.integer)
  if (is.null(Vfull)) {
    D <- vdiag + sum(sig2[single]); Di <- 1 / D
    gi <- which(!single); nl <- vapply(gi, function(j) nlevels(levs[[j]]), 0L); off <- c(0L, cumsum(nl)); q <- sum(nl)
    # Z (one indicator per grouped level and row) is never formed: Z'A by group sums, Z M by row indexing
    Zt <- function(A) do.call(rbind, lapply(seq_along(gi), function(a) rowsum(A, fi[[gi[a]]], reorder = TRUE)))
    Zm <- function(Mq) { out <- 0; for (a in seq_along(gi)) out <- out + Mq[off[a] + fi[[gi[a]]], , drop = FALSE]; out }
    diagS <- q > 0 && length(gi) == 1
    if (diagS) {
      # one grouped level: S, C and K are diagonal, so every step is O(k p)
      f1 <- fi[[gi]]; sv <- drop(rowsum(Di, f1, reorder = TRUE)); lam <- sig2[gi]; kv <- lam / (1 + lam * sv)
      S <- NULL; K <- NULL
      Bmul <- function(A) { A <- as.matrix(A); DA <- A * Di; DA - Di * (kv[f1] * rowsum(DA, f1, reorder = TRUE)[f1, , drop = FALSE]) }
      logdetM <- sum(log(D)) + sum(log1p(lam * sv))
    } else if (q) {
      S <- matrix(0, q, q)
      for (a in seq_along(gi)) for (b2 in seq_along(gi)) {
        key <- (off[a] + fi[[gi[a]]] - 1) * q + off[b2] + fi[[gi[b2]]]
        agg <- rowsum(Di, key); S[as.integer(rownames(agg))] <- S[as.integer(rownames(agg))] + agg[, 1]
      }
      L <- sqrt(rep(sig2[gi], nl)); C <- diag(q) + outer(L, L) * S; Ch <- chol(C)
      K <- outer(L, L) * chol2inv(Ch)                                   # L C^-1 L
      Bmul <- function(A) { A <- as.matrix(A); DA <- A * Di; DA - Di * Zm(K %*% Zt(DA)) }
      logdetM <- sum(log(D)) + 2 * sum(log(diag(Ch)))
    } else { Bmul <- function(A) as.matrix(A) * Di; logdetM <- sum(log(D)) }
  } else {
    M <- Vfull; for (j in seq_len(m)) M <- M + sig2[j] * outer(fi[[j]], fi[[j]], "==")
    Ch <- chol(M); Mi <- chol2inv(Ch); Bmul <- function(A) Mi %*% A; logdetM <- 2 * sum(log(diag(Ch)))
  }
  BX <- Bmul(X); By <- drop(Bmul(y)); F <- crossprod(X, BX); Fi <- solve(F)
  b <- drop(Fi %*% crossprod(X, By)); Br <- By - drop(BX %*% b); rBr <- sum((y - X %*% b) * Br)
  ll <- if (reml) -0.5 * ((k - p) * log(2 * pi) - as.numeric(determinant(crossprod(X), logarithm = TRUE)$modulus) + logdetM +
                         as.numeric(determinant(F, logarithm = TRUE)$modulus) + rBr)
        else -0.5 * (k * log(2 * pi) + logdetM + rBr)
  out <- list(ll = ll, b = b, vb = Fi, Br = Br)
  if (!grad) return(out)
  g <- numeric(m)
  if (is.null(Vfull) && q) { ZBZd <- if (diagS) sv - sv^2 * kv else diag(S) - rowSums((S %*% K) * S); ZBX <- Zt(BX); ZBr <- Zt(matrix(Br)) }
  for (j in seq_len(m)) {
    if (is.null(Vfull)) {
      if (single[j]) {
        # Z_j is a permutation of the identity: tr(B), tr(F^-1 X'B B X) and ||B r||^2
        dK <- 0
        if (q && diagS) dK <- kv[fi[[gi]]]
        else if (q) for (a in seq_along(gi)) for (b2 in seq_along(gi)) dK <- dK + K[cbind(off[a] + fi[[gi[a]]], off[b2] + fi[[gi[b2]]])]
        dB <- Di - Di^2 * dK
        trPZZ <- if (reml) sum(dB) - sum(Fi * crossprod(BX)) else sum(dB)
        g[j] <- -0.5 * (trPZZ - sum(Br^2))
      } else {
        a <- match(j, gi); J <- off[a] + seq_len(nl[a])
        XBZ <- t(ZBX[J, , drop = FALSE]); trPZZ <- sum(ZBZd[J]) - if (reml) sum(Fi * tcrossprod(XBZ)) else 0
        g[j] <- -0.5 * (trPZZ - sum(ZBr[J]^2))
      }
    } else {
      Zj <- matrix(0, k, nlevels(levs[[j]])); Zj[cbind(seq_len(k), fi[[j]])] <- 1
      BZ <- Bmul(Zj); XBZ <- crossprod(X, BZ); trBZZ <- sum(Zj * BZ)
      trPZZ <- if (reml) trBZZ - sum(Fi * tcrossprod(XBZ)) else trBZZ
      g[j] <- -0.5 * (trPZZ - sum(crossprod(Zj, Br)^2))
    }
  }
  out$grad <- g
  out
}

fit_meta_mv <- function(formula, data, family, cl) {
  terms <- if (inherits(family$random, "formula")) list(family$random) else family$random
  structured <- any(vapply(terms, function(tm) { r <- tm[[length(tm)]]; is.call(r) && identical(r[[1]], as.name("|")) && !(identical(r[[2]], 1) || identical(r[[2]], 1L)) }, NA))
  if (structured || !is.null(family$R) || !is.null(family$fix)) return(fit_meta_struct(formula, data, family, cl))
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass); y <- stats::model.response(mf); X <- stats::model.matrix(formula, mf)
  v <- meta_col(family$vi, data); Vfull <- family$V; if (is.null(v) && !is.null(family$sei)) v <- meta_col(family$sei, data)^2
  if (is.null(v) && is.null(Vfull)) stop("meta_reg(): give vi or V")
  levs <- meta_levels(family$random, data)
  ok <- !is.na(y) & stats::complete.cases(X) & Reduce(`&`, lapply(levs, function(f) !is.na(f)))
  if (!is.null(v)) ok <- ok & !is.na(v)
  y <- y[ok]; X <- X[ok, , drop = FALSE]; levs <- lapply(levs, function(f) droplevels(f[ok]))
  if (!is.null(Vfull)) { Vfull <- as.matrix(Vfull)[ok, ok, drop = FALSE]; v <- diag(Vfull)
    if (all(Vfull[upper.tri(Vfull)] == 0)) Vfull <- NULL } else v <- as.numeric(v)[ok]
  k <- length(y); p <- ncol(X); m <- length(levs); reml <- family$method != "ML"
  if (!family$method %in% c("REML", "ML")) stop("meta_reg(random =): method REML or ML")
  obj <- function(s) -meta_mv_eval(s, y, X, v, Vfull, levs, reml, FALSE)$ll
  gr <- function(s) -meta_mv_eval(s, y, X, v, Vfull, levs, reml, TRUE)$grad
  s0 <- rep(max(stats::var(y) / (m + 1), 1e-4), m)
  o <- stats::nlminb(s0, obj, gr, lower = rep(0, m), control = list(rel.tol = 1e-15, x.tol = 1e-14, eval.max = 2000, iter.max = 1000))
  sig2 <- o$par; ev <- meta_mv_eval(sig2, y, X, v, Vfull, levs, reml, TRUE)
  b <- stats::setNames(ev$b, colnames(X)); vb <- ev$vb; dimnames(vb) <- list(colnames(X), colnames(X))
  # residual heterogeneity: Q with the known sampling covariance only
  e0 <- meta_mv_eval(rep(0, m), y, X, v, Vfull, lapply(levs, function(f) f), FALSE, FALSE)
  QE <- sum((y - X %*% e0$b) * e0$Br)
  ic <- which(colnames(X) == "(Intercept)"); jm <- setdiff(seq_len(p), ic)
  QM <- if (length(jm)) drop(crossprod(b[jm], solve(vb[jm, jm, drop = FALSE], b[jm]))) else NA_real_
  out <- list(call = cl, formula = formula, family = family, type = "meta_mv", beta = b, vcov = vb, sigma2 = stats::setNames(sig2, names(levs)),
              nlevels = vapply(levs, nlevels, 0L), k = k, p = p, QE = QE, QEp = stats::pchisq(QE, k - p, lower.tail = FALSE),
              QM = QM, QMdf = length(jm), QMp = if (is.na(QM)) NA_real_ else stats::pchisq(QM, length(jm), lower.tail = FALSE),
              logLik = ev$ll, method = family$method, test = "z", df = k - p, convergence = o$convergence)
  class(out) <- "reg_meta_mv"
  out
}

#' @export
print.reg_meta_mv <- function(x, digits = 4, ...) {
  cat(sprintf("Multilevel meta-analysis (k = %d; %s) [omnireg]\n\nVariance components:\n", x$k, x$method))
  print(data.frame(sigma2 = signif(x$sigma2, digits), sd = signif(sqrt(x$sigma2), digits), levels = x$nlevels, row.names = names(x$sigma2)))
  cat(sprintf("\nResidual heterogeneity: Q(df = %d) = %.4f, p %s\n", x$df, x$QE, fmt_p(x$QEp)))
  if (!is.na(x$QM)) cat(sprintf("Test of moderators: QM(df = %d) = %.4f, p %s\n", x$QMdf, x$QM, fmt_p(x$QMp)))
  tb <- meta_coef_table(x); cat("\n")
  print(data.frame(Estimate = signif(tb$estimate, digits), SE = signif(tb$std.error, digits), z = sprintf("%.3f", tb$statistic), p = fmt_p(tb$p.value),
                   Lower = signif(tb$conf.low, digits), Upper = signif(tb$conf.high, digits), row.names = tb$term, check.names = FALSE))
  invisible(x)
}
#' @export
coef.reg_meta_mv <- function(object, ...) object$beta
#' @export
vcov.reg_meta_mv <- function(object, ...) object$vcov
#' @export
logLik.reg_meta_mv <- function(object, ...) structure(object$logLik, df = object$p + length(object$sigma2), class = "logLik")

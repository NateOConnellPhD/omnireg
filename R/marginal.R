# ---------------------------------------------------------------------------------------------
# Average predictions, comparisons and slopes over the observed data (g-computation), with delta-method
# standard errors from the exact Jacobian in the coefficients, as marginaleffects' avg_predictions(),
# avg_comparisons() and avg_slopes(). Population-level predictions (random effects at zero) by default.
# ---------------------------------------------------------------------------------------------

# linear predictor and its design for (counterfactual) data
mfx_design <- function(fit, nd, re.form) {
  L <- pop_L(fit, nd)
  eta <- as.numeric(stats::predict(fit, nd, type = "link", re.form = re.form))
  X <- L$L; cn <- names(fit$beta)
  if (ncol(X) != length(cn)) stop("average marginal effects: the design does not match the coefficients")
  list(X = X, eta = eta)
}

mfx_resp <- function(fit, type) {
  fam <- fit$family
  if (type == "link") return(list(f = identity, d = function(e) rep(1, length(e))))
  if (!is.null(fit$zi) || isTRUE(fam$ordinal)) stop("average marginal effects on the response scale: models without zero-inflation, for non-ordinal families")
  list(f = fam$linkinv, d = fam$mu.eta)
}

mfx_vcov <- function(fit, vcov, cluster) {
  vt <- vtype_resolve(fit, vcov); ddf <- "asymptotic"
  V <- beta_vcov(fit, ddf, vt, cluster)
  V[names(fit$beta), names(fit$beta)]
}

mfx_data <- function(fit, newdata) if (is.null(newdata)) fit$frame$data_orig[fit$frame$rows, , drop = FALSE] else as.data.frame(newdata)

mfx_table <- function(est, J, V, level, lab, null = 0) {
  se <- sqrt(pmax(rowSums((J %*% V) * J), 0)); z <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(lab, estimate = est, std.error = se, statistic = (est - null) / se, p.value = 2 * stats::pnorm(-abs((est - null) / se)),
             conf.low = est - z * se, conf.high = est + z * se, row.names = NULL, check.names = FALSE)
}

#' Average predictions, comparisons and slopes
#'
#' g-computation over the observed (or given) data: `reg_avg_predictions()` averages the predictions, overall
#' or within groups of `by`; `reg_avg_comparisons()` averages the change in prediction when a variable moves
#' from each level to the reference (factors) or by `step` (numeric), as a difference (risk difference) or a
#' ratio of averages (risk ratio, "ratio", tested against 1) or log ratio; `reg_avg_slopes()` averages the derivative of the
#' prediction with respect to numeric variables. Standard errors by the delta method with the exact
#' Jacobian in the coefficients and any covariance of summary() (`vcov = "CR2"`, robust...). Random effects
#' are set to zero (`re.form = NA`) unless `re.form = NULL`.
#' @param fit a fitted model
#' @param variables variables for comparisons / slopes (default: all predictors)
#' @param by grouping variables for the averages
#' @param type "response" (default) or "link"
#' @param comparison "difference", "ratio" (ratio of average predictions) or "lnratio"
#' @param step change of a numeric variable for comparisons (default 1)
#' @param newdata data to average over (default the fitting data)
#' @param re.form NA (population level, default) or NULL (with the random effects)
#' @param vcov,cluster covariance of the coefficients, as summary()
#' @param level confidence level
#' @export
reg_avg_predictions <- function(fit, by = NULL, type = "response", newdata = NULL, re.form = NA, vcov = NULL, cluster = NULL, level = 0.95) {
  d <- mfx_data(fit, newdata); g <- mfx_resp(fit, type); V <- mfx_vcov(fit, vcov, cluster)
  ds <- mfx_design(fit, d, re.form); mu <- g$f(ds$eta); dm <- g$d(ds$eta) * ds$X
  grp <- if (is.null(by)) rep("all", nrow(d)) else interaction(d[by], drop = TRUE, sep = ", ")
  lv <- levels(factor(grp))
  est <- vapply(lv, function(l) mean(mu[grp == l]), 0)
  J <- t(vapply(lv, function(l) colMeans(dm[grp == l, , drop = FALSE]), numeric(ncol(dm))))
  lab <- if (is.null(by)) data.frame(term = "average prediction") else { u <- unique(d[by][!duplicated(grp), , drop = FALSE]); u[match(lv, as.character(interaction(u, drop = TRUE, sep = ", "))), , drop = FALSE] }
  structure(mfx_table(unname(est), J, V, level, lab), class = c("reg_mfx", "data.frame"), what = "Average predictions", type = type)
}

#' @rdname reg_avg_predictions
#' @export
reg_avg_comparisons <- function(fit, variables = NULL, by = NULL, type = "response", comparison = c("difference", "ratio", "lnratio"), step = 1,
                                newdata = NULL, re.form = NA, vcov = NULL, cluster = NULL, level = 0.95) {
  comparison <- match.arg(comparison)
  d <- mfx_data(fit, newdata); g <- mfx_resp(fit, type); V <- mfx_vcov(fit, vcov, cluster)
  if (is.null(variables)) variables <- setdiff(all.vars(stats::delete.response(fit$frame$terms)), character(0))
  grp <- if (is.null(by)) rep("all", nrow(d)) else interaction(d[by], drop = TRUE, sep = ", ")
  lv <- levels(factor(grp))
  rows <- list()
  for (v in variables) {
    x <- d[[v]]
    pairs <- if (is.numeric(x) && !is.factor(x)) list(list(lo = x, hi = x + step, lab = sprintf("+%g", step)))
             else { lev <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
               lapply(lev[-1], function(l) list(lo = if (is.factor(x)) factor(rep(lev[1], nrow(d)), levels = lev) else rep(lev[1], nrow(d)),
                                                 hi = if (is.factor(x)) factor(rep(l, nrow(d)), levels = lev) else rep(l, nrow(d)), lab = paste(l, "-", lev[1]))) }
    for (pr in pairs) {
      dl <- d; dl[[v]] <- pr$lo; dh <- d; dh[[v]] <- pr$hi
      sl <- mfx_design(fit, dl, re.form); sh <- mfx_design(fit, dh, re.form)
      ml <- g$f(sl$eta); mh <- g$f(sh$eta); Jl <- g$d(sl$eta) * sl$X; Jh <- g$d(sh$eta) * sh$X
      for (l in lv) { i <- grp == l
        a <- mean(mh[i]); b <- mean(ml[i]); ja <- colMeans(Jh[i, , drop = FALSE]); jb <- colMeans(Jl[i, , drop = FALSE])
        est <- switch(comparison, difference = a - b, ratio = a / b, lnratio = log(a / b))
        jac <- switch(comparison, difference = ja - jb, ratio = ja / b - a * jb / b^2, lnratio = ja / a - jb / b)
        rows[[length(rows) + 1]] <- list(term = v, contrast = if (comparison == "difference") pr$lab else sub(" - ", " / ", pr$lab), by = l, est = est, jac = jac)
      }
    }
  }
  J <- t(vapply(rows, `[[`, numeric(length(fit$beta)), "jac"))
  lab <- data.frame(term = vapply(rows, `[[`, "", "term"), contrast = vapply(rows, `[[`, "", "contrast"))
  if (!is.null(by)) lab$by <- vapply(rows, `[[`, "", "by")
  structure(mfx_table(vapply(rows, `[[`, 0, "est"), J, V, level, lab, null = if (comparison == "ratio") 1 else 0), class = c("reg_mfx", "data.frame"),
            what = paste0("Average comparisons (", comparison, if (comparison == "ratio") "; tests against 1" else "", ")"), type = type)
}

#' @rdname reg_avg_predictions
#' @export
reg_avg_slopes <- function(fit, variables = NULL, by = NULL, type = "response", newdata = NULL, re.form = NA, vcov = NULL, cluster = NULL, level = 0.95) {
  d <- mfx_data(fit, newdata); g <- mfx_resp(fit, type); V <- mfx_vcov(fit, vcov, cluster)
  if (is.null(variables)) variables <- all.vars(stats::delete.response(fit$frame$terms))
  variables <- variables[vapply(variables, function(v) is.numeric(d[[v]]) && !is.factor(d[[v]]), NA)]
  grp <- if (is.null(by)) rep("all", nrow(d)) else interaction(d[by], drop = TRUE, sep = ", ")
  lv <- levels(factor(grp)); rows <- list()
  s0 <- mfx_design(fit, d, re.form)
  for (v in variables) {
    h <- 1e-5 * max(1, diff(range(d[[v]], na.rm = TRUE)))
    dh <- d; dh[[v]] <- d[[v]] + h; dl <- d; dl[[v]] <- d[[v]] - h
    sh <- mfx_design(fit, dh, re.form); sl <- mfx_design(fit, dl, re.form)
    deta <- (sh$eta - sl$eta) / (2 * h); dX <- (sh$X - sl$X) / (2 * h)
    gp <- g$d(s0$eta)
    # d mu / dx = g'(eta) d eta/dx; its gradient in beta: g''(eta) X d eta/dx + g'(eta) dX/dx (g'' by differences)
    gpp <- (g$d(s0$eta + 1e-6) - g$d(s0$eta - 1e-6)) / 2e-6
    sl_i <- gp * deta; J_i <- gpp * deta * s0$X + gp * dX
    for (l in lv) { i <- grp == l
      rows[[length(rows) + 1]] <- list(term = v, by = l, est = mean(sl_i[i]), jac = colMeans(J_i[i, , drop = FALSE])) }
  }
  J <- t(vapply(rows, `[[`, numeric(length(fit$beta)), "jac"))
  lab <- data.frame(term = vapply(rows, `[[`, "", "term"), contrast = "dY/dX")
  if (!is.null(by)) lab$by <- vapply(rows, `[[`, "", "by")
  structure(mfx_table(vapply(rows, `[[`, 0, "est"), J, V, level, lab), class = c("reg_mfx", "data.frame"), what = "Average slopes", type = type)
}

#' @export
print.reg_mfx <- function(x, digits = 4, ...) {
  cat(sprintf("%s (%s scale; delta-method SE) [omnireg]\n", attr(x, "what"), attr(x, "type")))
  y <- as.data.frame(unclass(x)); num <- vapply(y, is.numeric, NA)
  y[num] <- lapply(y[num], signif, digits); y$p.value <- fmt_p(x$p.value)
  print(y, row.names = FALSE); invisible(x)
}

#' Delta-method inference for functions of the coefficients
#'
#' `reg_hypothesis(fit, "b_wt / b_hp")` or with a function: estimate, delta-method SE (numerical Jacobian),
#' z (or t with the model's df rule) test of equality to `null`, and CI, as car::deltaMethod /
#' marginaleffects::hypotheses. In a string, coefficients are referred to by name (backticks for names that
#' are not syntactic) or as b1, b2, ... in order.
#' @param fit a fitted model
#' @param expr a string expression or a function of the coefficient vector
#' @param null value under the null hypothesis
#' @param vcov,cluster covariance options as summary()
#' @param level confidence level
#' @export
reg_hypothesis <- function(fit, expr, null = 0, vcov = NULL, cluster = NULL, level = 0.95) {
  b <- fit$beta; V <- mfx_vcov(fit, vcov, cluster)
  f <- if (is.function(expr)) expr else {
    ex <- str2lang(expr)
    function(bb) { env <- c(as.list(stats::setNames(bb, names(b))), as.list(stats::setNames(bb, paste0("b", seq_along(bb))))); eval(ex, env, baseenv()) }
  }
  est <- f(b); k <- length(est)
  J <- vapply(seq_along(b), function(j) { h <- 1e-7 * max(1, abs(b[j])); a <- c <- b; a[j] <- a[j] + h; c[j] <- c[j] - h; (f(a) - f(c)) / (2 * h) }, numeric(k))
  J <- matrix(J, k)
  lab <- data.frame(term = if (is.function(expr)) paste0("f", seq_len(k)) else rep(expr, k))
  out <- mfx_table(est - null, J, V, level, lab); out$estimate <- est; out$conf.low <- out$conf.low + null; out$conf.high <- out$conf.high + null
  structure(out, class = c("reg_mfx", "data.frame"), what = sprintf("Delta-method test (null = %g)", null), type = "coefficient")
}

#' Equivalence and non-inferiority tests (TOST)
#'
#' Two one-sided tests that an estimate lies within `bounds` (Schuirmann 1987): p = max of the two one-sided
#' p-values, with the (1 - 2 alpha) confidence interval. Works on the coefficients of a fit, on the
#' contrasts or means of effects(), or on any table with estimate, std.error and df columns.
#' @param fit a fit, an effects() result, or a data frame with estimate, std.error (and df)
#' @param bounds c(lower, upper) equivalence margins; a single value m means c(-m, m)
#' @param alpha significance level of each one-sided test
#' @param which for effects() results, "contrasts" (default) or "means"
#' @export
reg_equivalence <- function(fit, bounds, alpha = 0.05, which = c("contrasts", "means")) {
  which <- match.arg(which)
  if (length(bounds) == 1) bounds <- c(-abs(bounds), abs(bounds))
  tab <- if (inherits(fit, "regfit")) summary(fit)$fixed
         else if (inherits(fit, "reg_effects")) { tb <- fit[[which]]; if (is.null(tb)) stop("no ", which, " in this effects object"); as.data.frame(tb) }
         else as.data.frame(fit)
  if (!all(c("estimate", "std.error") %in% names(tab))) stop("need estimate and std.error columns")
  df <- if (!is.null(tab$df)) tab$df else rep(Inf, nrow(tab))
  pt_ <- function(q, d) ifelse(is.finite(d), stats::pt(q, d), stats::pnorm(q))
  qt_ <- function(p, d) ifelse(is.finite(d), stats::qt(p, d), stats::qnorm(p))
  tl <- (tab$estimate - bounds[1]) / tab$std.error; tu <- (tab$estimate - bounds[2]) / tab$std.error
  p_l <- 1 - pt_(tl, df); p_u <- pt_(tu, df)
  cr <- qt_(1 - alpha, df)
  lab <- intersect(c("term", "contrast", names(tab)[!vapply(tab, is.numeric, NA)]), names(tab))
  out <- data.frame(tab[lab], estimate = tab$estimate, std.error = tab$std.error, df = df, lower_bound = bounds[1], upper_bound = bounds[2],
                    p.lower = p_l, p.upper = p_u, p.equivalence = pmax(p_l, p_u),
                    conf.low = tab$estimate - cr * tab$std.error, conf.high = tab$estimate + cr * tab$std.error, check.names = FALSE)
  out$equivalent <- out$p.equivalence < alpha
  structure(out, class = c("reg_equiv", "data.frame"), alpha = alpha)
}

#' @export
print.reg_equiv <- function(x, digits = 4, ...) {
  cat(sprintf("Equivalence tests (TOST), bounds [%g, %g], %g%% CI\n", x$lower_bound[1], x$upper_bound[1], 100 * (1 - 2 * attr(x, "alpha"))))
  y <- as.data.frame(unclass(x)); y$lower_bound <- y$upper_bound <- NULL
  num <- vapply(y, is.numeric, NA); y[num] <- lapply(y[num], signif, digits)
  for (p in c("p.lower", "p.upper", "p.equivalence")) y[[p]] <- fmt_p(x[[p]])
  print(y, row.names = FALSE); invisible(x)
}

#' Johnson-Neyman intervals
#'
#' For a model with an interaction of `pred` with a continuous `modx`, the slope of `pred` as a function of
#' `modx`, its confidence band, and the values of `modx` where the slope's (1 - alpha) interval excludes zero
#' (Johnson and Neyman 1936; Bauer and Curran 2005), on the link scale with the model's df rule.
#' `plot()` draws the slope and band with the significance regions shaded.
#' @param fit a fitted model
#' @param pred the focal numeric predictor
#' @param modx the continuous moderator
#' @param alpha significance level
#' @param vcov,cluster covariance options as summary()
#' @export
reg_jn <- function(fit, pred, modx, alpha = 0.05, vcov = NULL, cluster = NULL) {
  b <- fit$beta; V <- mfx_vcov(fit, vcov, cluster); cn <- names(b)
  ip <- match(pred, cn); im <- c(match(paste0(pred, ":", modx), cn), match(paste0(modx, ":", pred), cn)); im <- im[!is.na(im)][1]
  if (is.na(ip) || is.na(im)) stop("reg_jn(): the model needs '", pred, "' and its interaction with '", modx, "' as coefficients")
  df <- { ct <- summary(fit, vcov = vcov, cluster = cluster)$fixed; ct$df[match(pred, ct$term)] }
  crit <- if (is.finite(df)) stats::qt(1 - alpha / 2, df) else stats::qnorm(1 - alpha / 2)
  b1 <- b[ip]; b3 <- b[im]; v11 <- V[ip, ip]; v33 <- V[im, im]; v13 <- V[ip, im]
  # (b1 + b3 m)^2 = crit^2 (v11 + 2 m v13 + m^2 v33): a m^2 + bq m + c = 0
  a <- b3^2 - crit^2 * v33; bq <- 2 * (b1 * b3 - crit^2 * v13); cc <- b1^2 - crit^2 * v11
  disc <- bq^2 - 4 * a * cc
  roots <- if (disc < 0) numeric(0) else sort(c((-bq - sqrt(disc)) / (2 * a), (-bq + sqrt(disc)) / (2 * a)))
  mv <- fit$frame$data[[modx]]; rng <- range(mv, na.rm = TRUE)
  grid <- seq(rng[1], rng[2], length.out = 200)
  se <- sqrt(pmax(v11 + 2 * grid * v13 + grid^2 * v33, 0)); sl <- b1 + b3 * grid
  band <- data.frame(modx = grid, slope = sl, std.error = se, conf.low = sl - crit * se, conf.high = sl + crit * se, significant = abs(sl / se) > crit)
  inside <- if (a > 0) "outside" else "inside"   # where the slope is significant relative to the roots
  structure(list(pred = pred, modx = modx, bounds = unname(roots), significant_where = if (length(roots)) inside else if (cc > 0) "everywhere" else "nowhere",
                 range = rng, band = band, alpha = alpha, df = df), class = "reg_jn")
}

#' @export
print.reg_jn <- function(x, digits = 4, ...) {
  cat(sprintf("Johnson-Neyman interval for the slope of %s across %s (alpha = %g)\n", x$pred, x$modx, x$alpha))
  if (length(x$bounds)) cat(sprintf("The slope is significant %s [%s, %s] (observed range of %s: %s to %s)\n", x$significant_where,
                                   signif(x$bounds[1], digits), signif(x$bounds[2], digits), x$modx, signif(x$range[1], digits), signif(x$range[2], digits)))
  else cat("The slope is significant ", x$significant_where, "\n", sep = "")
  invisible(x)
}

#' @export
plot.reg_jn <- function(x, ...) {
  bd <- x$band
  ggplot2::ggplot(bd, ggplot2::aes(.data$modx, .data$slope)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high, fill = .data$significant, group = 1), alpha = 0.35) +
    ggplot2::geom_line(colour = "#1F3A5F") + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    (if (length(x$bounds)) ggplot2::geom_vline(xintercept = x$bounds[x$bounds >= x$range[1] & x$bounds <= x$range[2]], linetype = "dotted", colour = "#C44E52")) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#4C72B0", `FALSE` = "grey70"), name = sprintf("p < %g", x$alpha)) +
    ggplot2::labs(x = x$modx, y = paste("Slope of", x$pred), title = "Johnson-Neyman plot") + ggplot2::theme_bw()
}

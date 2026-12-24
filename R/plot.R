# ---------------------------------------------------------------------------------------------
# ggplot2 graphics: forest plots of coefficients and contrasts, marginal-mean / interaction plots,
# slope plots, effect curves for splines and smooths, random-effect caterpillar plots, diagnostics.
# ---------------------------------------------------------------------------------------------

reg_theme <- function() ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), strip.background = ggplot2::element_rect(fill = "grey95"),
                 legend.position = "bottom")

#' Conditional modes of the random effects with their conditional SDs
#' @param fit a model fitted by reg()
#' @export
reg_ranef <- function(fit) {
  if (fit$nore) return(list())
  ptr <- engine_ptr(fit); mb <- engine_minv_blocks(ptr, fit$epar)
  s2 <- if (fit$family$code == 0) fit$sigma^2 else 1
  out <- list()
  for (i in seq_along(fit$re)) {
    r <- fit$re[[i]]; if (r$kind != "term") next
    k <- ncol(fit$re_Xt[[i]]); th <- fit$theta[fit$map$toff[i] + seq_len(k * (k + 1) / 2)]
    Tm <- matrix(0, k, k); Tm[lower.tri(Tm, diag = TRUE)] <- th
    B <- fit$ranef[[r$group]]; cn <- colnames(B)
    Mb <- matrix(mb[[i]], k * k)                       # unit blocks of M^{-1}, one column per level
    sdv <- vapply(seq_len(k), function(a) sqrt(pmax(s2 * drop(crossprod(as.vector(outer(Tm[a, ], Tm[a, ])), Mb)), 0)), numeric(nrow(B)))
    sdv <- matrix(sdv, nrow(B), k)
    out[[r$group]] <- data.frame(group = r$group, level = rep(rownames(B), k), term = rep(cn, each = nrow(B)),
                                 estimate = as.vector(B), cond.sd = as.vector(sdv))
  }
  out
}

#' Plot a fitted model
#'
#' @param x a reg() fit
#' @param type "forest" (fixed effects with CIs), "ranef" (caterpillar plot of random effects),
#'   "diagnostics" (residuals vs fitted, normal QQ, scale-location, random-effects QQ),
#'   "curve" (effect of one numeric predictor, e.g. a spline or smooth, with a CI band),
#'   "effects" (marginal means for specs), "smooths" (partial effect of each smooth term with its
#'   interval band; filled contours for two-variable smooths; see \code{reg_smooth_estimates}), or
#'   "derivatives" (first or second derivatives of one-variable smooths; see \code{reg_derivatives}),
#'   "partial" (component + residual plots; \code{reg_plot_partial}), "added-variable" (\code{reg_plot_av}),
#'   "spaghetti" (trajectories over var; \code{reg_plot_spaghetti}), "roc" (\code{reg_roc}), "calibration"
#'   (\code{reg_plot_calibration}), "survival" (Cox models; \code{reg_plot_survival}), "probabilities" (stacked
#'   category probabilities of ordinal and multinomial models over var; \code{reg_plot_ordinal})
#' @param var predictor for type = "curve", "spaghetti" and "probabilities"; variables for "partial" and
#'   coefficients for "added-variable"
#' @param by optional factor for separate curves
#' @param specs formula for type = "effects"
#' @param intercept include the intercept in the forest plot
#' @param exponentiate show exp(estimate) (odds ratios / rate ratios) in the forest plot
#' @param ddf,vcov,cluster,level inference settings (see summary.regfit)
#' @param scale "link" or "response" for curves and effects
#' @param n number of grid points for curves
#' @param data for type = "curve": add the data (partial residuals for gaussian models, binned observed means
#'   otherwise)
#' @param ... passed to effects() for type = "effects"; for type = "smooths": term, residuals (add
#'   partial residuals), n2, too_far, unconditional, rug, part ("cond", "zi", "disp"); for type = "derivatives": term, order,
#'   interval ("pointwise" or "simultaneous"), nsim, seed
#' @return a ggplot object (a list of them for diagnostics)
#' @export
plot.regfit <- function(x, type = c("forest", "ranef", "diagnostics", "curve", "effects", "smooths", "derivatives", "trace", "rank", "density",
                                    "partial", "added-variable", "spaghetti", "roc", "calibration", "survival", "probabilities"), var = NULL, by = NULL, specs = NULL,
                       intercept = FALSE, exponentiate = FALSE, ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95,
                       scale = c("response", "link"), n = 100, data = FALSE, ...) {
  type <- match.arg(type); scale <- match.arg(scale); fit <- x
  if (type %in% c("trace", "rank", "density")) {
    if (!identical(fit$type, "bayes")) stop("trace, rank and density plots are for Bayesian fits")
    return(reg_mcmc_plot(fit, type, ...))
  }
  if (type == "smooths") return(smooth_plots(fit, level = level, n = n, ...))
  if (type == "partial") return(reg_plot_partial(fit, var, ...))
  if (type == "added-variable") return(reg_plot_av(fit, var))
  if (type == "spaghetti") { if (is.null(var)) stop("give var = the time variable"); return(reg_plot_spaghetti(fit, var, by = by, level = level, ...)) }
  if (type == "roc") return(plot(reg_roc(fit, level = level, ...)))
  if (type == "calibration") return(reg_plot_calibration(fit, level = level, ...))
  if (type == "survival") return(reg_plot_survival(fit, by = by, level = level, ...))
  if (type == "probabilities") { if (is.null(var)) stop("give var = the predictor on the x axis"); return(reg_plot_ordinal(fit, var, by = by, n = n)) }
  if (type == "derivatives") return(deriv_plot(fit, level = level, n = n, ...))
  if (type == "forest") {
    tab <- coef_table(fit, ddf, vcov, cluster, level)
    if (!intercept) tab <- tab[tab$term != "(Intercept)", , drop = FALSE]
    tab$term <- factor(tab$term, levels = rev(tab$term))
    ref <- 0
    if (exponentiate) { for (v in c("estimate", "conf.low", "conf.high")) tab[[v]] <- exp(tab[[v]]); ref <- 1 }
    lab <- if (exponentiate) switch(fit$family$link, logit = "Odds ratio", log = "Ratio", "exp(estimate)") else "Estimate"
    g <- ggplot2::ggplot(tab, ggplot2::aes(x = estimate, y = term)) +
      ggplot2::geom_vline(xintercept = ref, linetype = 2, colour = "grey50") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = conf.low, xmax = conf.high), width = 0.2, orientation = "y") +
      ggplot2::geom_point(size = 2) + ggplot2::labs(x = sprintf("%s (%g%% CI)", lab, 100 * level), y = NULL) + reg_theme()
    if (exponentiate) g <- g + ggplot2::scale_x_log10()
    return(g)
  }
  if (type == "ranef") {
    rc <- reg_ranef(fit); if (!length(rc)) stop("no random effects")
    z <- stats::qnorm(1 - (1 - level) / 2)
    df <- do.call(rbind, rc)
    df$panel <- paste(df$group, df$term, sep = ": ")
    df <- df[order(df$panel, df$estimate), ]
    df$rank <- stats::ave(df$estimate, df$panel, FUN = seq_along)
    return(ggplot2::ggplot(df, ggplot2::aes(x = estimate, y = rank)) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = estimate - z * cond.sd, xmax = estimate + z * cond.sd), width = 0, orientation = "y", colour = "grey45") +
      ggplot2::geom_point(size = 1.2) + ggplot2::facet_wrap(~ panel, scales = "free") +
      ggplot2::labs(x = sprintf("Conditional mode (%g%% interval from conditional SD)", 100 * level), y = "Level (ranked)") + reg_theme())
  }
  if (type == "diagnostics") {
    fv <- unname(if (fit$family$code == 0) fit$fitted else fit$eta)
    r <- unname(if (fit$family$code == 0) resid_core(fit, "pearson") / fit$sigma else tryCatch(resid_core(fit, "pearson"), error = function(e) resid_core(fit, "response")))
    nobs_ <- length(r); big <- nobs_ > 5000
    # Large data: points are an evenly spaced subsample of 5000 (no RNG use); the trend line is the mean
    # within 100 equal-count bins of the x variable over all observations, and the QQ plots use 2000
    # quantiles of all residuals. Small data: every point and a loess line.
    pts <- if (big) round(seq(1, nobs_, length.out = 5000)) else seq_len(nobs_)
    d1 <- data.frame(fitted = fv[pts], resid = r[pts])
    trend <- function(x, y) { o <- order(x); b <- ceiling(seq_along(o) * 100 / length(o))
      m <- rowsum(cbind(x[o], y[o]), b, reorder = FALSE) / tabulate(b); data.frame(x = m[, 1], y = m[, 2]) }
    qgrid <- function(v, pr) { v <- sort(v); h <- (length(v) - 1) * pr + 1; lo <- floor(h); hi <- pmin(lo + 1, length(v))
      v[lo] + (h - lo) * (v[hi] - v[lo]) }
    smooth_layer <- function(x, y) if (big) ggplot2::geom_line(data = trend(x, y), ggplot2::aes(x = x, y = y), colour = "firebrick", linewidth = 0.7, inherit.aes = FALSE)
                                   else ggplot2::geom_smooth(method = "loess", formula = y ~ x, method.args = list(control = stats::loess.control(trace.hat = "approximate")), se = FALSE, colour = "firebrick", linewidth = 0.7)
    qq_layers <- function(v) {
      if (!big) return(list(ggplot2::stat_qq(alpha = 0.4, size = 1), ggplot2::stat_qq_line(colour = "firebrick")))
      pr <- (seq_len(2000) - 0.5) / 2000; qq <- qgrid(v, c(pr, .25, .75)); qe <- qq[seq_along(pr)]; qt <- stats::qnorm(pr)
      sl <- (qq[2002] - qq[2001]) / diff(stats::qnorm(c(.25, .75))); ic <- qq[2001] - sl * stats::qnorm(.25)
      list(ggplot2::geom_point(data = data.frame(qt = qt, qe = qe), ggplot2::aes(x = .data$qt, y = .data$qe), alpha = 0.4, size = 1, inherit.aes = FALSE),
           ggplot2::geom_abline(intercept = ic, slope = sl, colour = "firebrick"))
    }
    sub <- if (big) sprintf("%s of %s points shown; trend over all observations", format(5000, big.mark = ","), format(nobs_, big.mark = ",")) else NULL
    p1 <- ggplot2::ggplot(d1, ggplot2::aes(x = fitted, y = resid)) + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
      ggplot2::geom_point(alpha = 0.4, size = 1) + smooth_layer(fv, r) +
      ggplot2::labs(x = if (fit$family$code == 0) "Fitted" else "Linear predictor", y = "Pearson residual", title = "Residuals vs fitted", subtitle = sub) + reg_theme()
    p2 <- (if (big) ggplot2::ggplot() else ggplot2::ggplot(d1, ggplot2::aes(sample = resid))) + qq_layers(r) +
      ggplot2::labs(x = "Normal quantile", y = "Pearson residual", title = "Normal QQ: residuals", subtitle = if (big) "2,000 quantiles of all residuals" else NULL) + reg_theme()
    p3 <- ggplot2::ggplot(d1, ggplot2::aes(x = fitted, y = sqrt(abs(resid)))) + ggplot2::geom_point(alpha = 0.4, size = 1) +
      smooth_layer(fv, sqrt(abs(r))) +
      ggplot2::labs(x = if (fit$family$code == 0) "Fitted" else "Linear predictor", y = "sqrt(|Pearson residual|)", title = "Scale-location", subtitle = sub) + reg_theme()
    out <- list(p1, p2, p3)
    if (length(fit$ranef)) {
      re <- do.call(rbind, lapply(names(fit$ranef), function(g) { B <- fit$ranef[[g]]
        data.frame(panel = paste(g, rep(colnames(B), each = nrow(B)), sep = ": "), b = as.vector(B)) }))
      # QQ points per panel: every level up to 2000, else 2000 quantiles; reference line through the quartiles
      pq <- do.call(rbind, lapply(split(re$b, re$panel), function(v) {
        m <- min(length(v), 2000); pr <- (seq_len(m) - 0.5) / m
        qe <- if (m == length(v)) sort(v) else qgrid(v, pr); q4 <- qgrid(v, c(.25, .75))
        sl <- (q4[2] - q4[1]) / diff(stats::qnorm(c(.25, .75)))
        data.frame(qt = stats::qnorm(pr), qe = qe, slope = sl, intercept = q4[1] - sl * stats::qnorm(.25)) }))
      pq$panel <- rep(names(split(re$b, re$panel)), vapply(split(re$b, re$panel), function(v) min(length(v), 2000), 0))
      ab <- unique(pq[, c("panel", "slope", "intercept")])
      out[[4]] <- ggplot2::ggplot(pq, ggplot2::aes(x = .data$qt, y = .data$qe)) + ggplot2::geom_point(alpha = 0.6, size = 1) +
        ggplot2::geom_abline(data = ab, ggplot2::aes(slope = .data$slope, intercept = .data$intercept), colour = "firebrick") +
        ggplot2::facet_wrap(~ panel, scales = "free") + ggplot2::labs(x = "Normal quantile", y = "Random effect", title = "Normal QQ: random effects") + reg_theme()
    }
    class(out) <- "reg_plots"
    return(out)
  }
  if (type == "curve") {
    if (is.null(var)) stop("give var = the numeric predictor to plot")
    d <- fit$frame$data; xr <- range(d[[var]], na.rm = TRUE)
    at <- list(); at[[var]] <- seq(xr[1], xr[2], length.out = n)
    sp <- if (is.null(by)) stats::reformulate(var) else stats::reformulate(c(var, by))
    em <- reg_means(fit, sp, at = at, type = if (scale == "response" && fit$family$code != 0 && !fit$family$ordinal) "response" else "link",
                     ddf = ddf, vcov = vcov, cluster = cluster, level = level)
    em <- as.data.frame(em)
    g <- ggplot2::ggplot(em, ggplot2::aes(x = .data[[var]], y = estimate))
    if (is.null(by)) g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) + ggplot2::geom_line(linewidth = 0.8)
    else g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high, fill = .data[[by]]), alpha = 0.15) +
      ggplot2::geom_line(ggplot2::aes(colour = .data[[by]]), linewidth = 0.8)
    yl <- if ((scale == "response" && !fit$family$ordinal) || fit$family$code == 0) "Predicted mean" else "Linear predictor"
    if (isTRUE(data)) {
      # gaussian models: partial residuals (the curve at each observation's x plus its residual); other families:
      # mean observed response in 10 equal-count bins of x (per `by` group)
      d0 <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]; grp <- if (is.null(by)) rep("all", nrow(d0)) else as.character(d0[[by]])
      emg <- if (is.null(by)) rep("all", nrow(em)) else as.character(em[[by]])
      pts <- do.call(rbind, lapply(unique(grp), function(gv) { i <- grp == gv; e <- em[emg == gv, ]; xv <- d0[[var]][i]
        if (identical(fit$family$family, "gaussian") && fit$family$code == 0) {
          yv <- stats::approx(e[[var]], e$estimate, xv, rule = 2)$y + as.numeric(resid_core(fit, "response"))[i]
          out <- data.frame(x = xv, y = yv)
        } else { yy <- as.numeric(fit$y / (if (!is.null(fit$trials) && max(fit$y) > 1) fit$trials else 1))[i]
          if (scale == "link") stop("data = TRUE on the link scale: gaussian models only")
          b <- cut(rank(xv, ties.method = "first"), min(10, length(xv)), labels = FALSE)
          out <- data.frame(x = tapply(xv, b, mean), y = tapply(yy, b, mean)) }
        if (!is.null(by)) out[[by]] <- gv; out }))
      g <- g + (if (is.null(by)) ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$x, y = .data$y), inherit.aes = FALSE, alpha = 0.45, size = 1.2)
                else ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$x, y = .data$y, colour = .data[[by]]), inherit.aes = FALSE, alpha = 0.45, size = 1.2))
    }
    g <- g + ggplot2::geom_rug(data = d, ggplot2::aes(x = .data[[var]]), inherit.aes = FALSE, alpha = 0.3, sides = "b") +
      ggplot2::labs(x = var, y = sprintf("%s (%g%% CI)", yl, 100 * level)) + reg_theme()
    return(g)
  }
  if (type == "effects") {
    if (is.null(specs)) stop("give specs, e.g. ~ A * B")
    return(plot(effects(fit, specs, ddf = ddf, vcov = vcov, cluster = cluster, level = level,
                        type = if (scale == "response" && fit$family$code != 0 && !fit$family$ordinal) "response" else "link", ...)))
  }
}

#' @export
print.reg_plots <- function(x, ...) {
  k <- length(x); nc <- if (k > 1) 2 else 1; nr <- ceiling(k / nc)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nr, nc)))
  for (i in seq_len(k)) print(x[[i]], vp = grid::viewport(layout.pos.row = (i - 1) %/% nc + 1, layout.pos.col = (i - 1) %% nc + 1))
  invisible(x)
}

#' Plot marginal means, slopes and contrasts
#'
#' @param x an object from effects()
#' @param which "means" (marginal means or slopes; interaction plot for two factors) or "contrasts"
#'   (forest plot of the contrasts, with adjusted CIs)
#' @param ... unused
#' @export
plot.reg_effects <- function(x, which = c("means", "contrasts"), ...) {
  which <- match.arg(which)
  if (which == "contrasts") {
    con <- if (!is.null(x$contrasts)) x$contrasts else if (!is.null(x$interaction)) x$interaction else stop("no contrasts in this object")
    return(plot(con))
  }
  plot(if (!is.null(x$means)) x$means else x$slopes)
}

#' @export
plot.reg_means <- function(x, ...) {
  df <- as.data.frame(x); vars <- attr(x, "vars"); byv <- attr(x, "by")
  lv <- attr(x, "level"); ylab <- sprintf("%s (%g%% CI)", if (identical(attr(x, "est_type"), "mean")) {
    if (attr(x, "scale") == "response") "Mean" else if (attr(x, "family")$code == 0) "Marginal mean" else "Linear predictor" } else
    if (identical(attr(x, "est_type"), "prob")) "Probability" else paste("Estimated", attr(x, "est_type")), 100 * lv)
  if (identical(attr(x, "est_type"), "prob")) {
    xv <- vars[1]
    return(ggplot2::ggplot(df, ggplot2::aes(x = .data[[xv]], y = estimate, colour = category, group = category)) +
      ggplot2::geom_pointrange(ggplot2::aes(ymin = conf.low, ymax = conf.high), position = ggplot2::position_dodge(0.4)) +
      ggplot2::geom_line(position = ggplot2::position_dodge(0.4)) + ggplot2::labs(y = ylab) + reg_theme())
  }
  allv <- c(vars, byv)
  if (!length(allv)) { df$overall <- "overall"; allv <- "overall" }
  xv <- allv[1]; cv <- if (length(allv) >= 2) allv[2] else NULL; fv <- if (length(allv) >= 3) allv[-(1:2)] else NULL
  num_x <- is.numeric(df[[xv]]) && length(unique(df[[xv]])) > 6
  pd <- ggplot2::position_dodge(width = if (is.null(cv) || num_x) 0 else 0.35)
  g <- if (is.null(cv)) ggplot2::ggplot(df, ggplot2::aes(x = .data[[xv]], y = estimate, group = 1))
       else ggplot2::ggplot(df, ggplot2::aes(x = .data[[xv]], y = estimate, colour = .data[[cv]], group = .data[[cv]]))
  if (num_x) {
    g <- g + (if (is.null(cv)) ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, colour = NA)
              else ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high, fill = .data[[cv]]), alpha = 0.15, colour = NA)) +
      ggplot2::geom_line(linewidth = 0.8)
  } else {
    g <- g + ggplot2::geom_errorbar(ggplot2::aes(ymin = conf.low, ymax = conf.high), width = 0.15, position = pd) +
      ggplot2::geom_point(size = 2.2, position = pd)
    if (!is.null(cv)) g <- g + ggplot2::geom_line(position = pd, alpha = 0.6)
  }
  if (!is.null(fv)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", paste(fv, collapse = "+"))), labeller = ggplot2::label_both)
  g + ggplot2::labs(y = ylab, x = xv) + reg_theme()
}

#' @export
plot.reg_contrasts <- function(x, ...) {
  df <- as.data.frame(x)
  labcols <- setdiff(names(df), c("estimate", "std.error", "df", "statistic", "p.value", "conf.low", "conf.high", "adjust"))
  df$label <- do.call(paste, c(df[labcols], sep = " | "))
  df$label <- factor(df$label, levels = rev(unique(df$label)))
  ref <- if (attr(x, "scale") %in% c("ratio", "odds ratio")) 1 else 0
  g <- ggplot2::ggplot(df, ggplot2::aes(x = estimate, y = label)) + ggplot2::geom_vline(xintercept = ref, linetype = 2, colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = conf.low, xmax = conf.high), width = 0.2, orientation = "y") + ggplot2::geom_point(size = 2) +
    ggplot2::labs(x = sprintf("%s (%g%% CI, %s adjusted)", switch(attr(x, "scale"), ratio = "Ratio", `odds ratio` = "Odds ratio", "Difference"),
                              100 * attr(x, "level"), paste(unique(df$adjust), collapse = "/")), y = NULL) + reg_theme()
  if (ref == 1) g <- g + ggplot2::scale_x_log10()
  g
}

utils::globalVariables(c("estimate", "term", "conf.low", "conf.high", "cond.sd", "rank", "fitted", "resid", "b", "label",
                         "category", ".data"))

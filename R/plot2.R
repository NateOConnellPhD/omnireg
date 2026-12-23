# ---------------------------------------------------------------------------------------------
# More plots: partial-residual (component + residual) and added-variable plots, spaghetti plots of
# longitudinal data, ROC and calibration plots, survival curves for Cox models, stacked category
# probabilities for ordinal and multinomial models.
# ---------------------------------------------------------------------------------------------

# data at typical values: `vary` columns as given (crossed), numeric variables at their means, factors at the
# reference level (ggeffects' convention), character at the first sorted value
typical_data <- function(fit, vary) {
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]; vars <- model_vars(fit)
  g <- expand.grid(vary, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  for (v in setdiff(vars, names(vary))) {
    x <- d[[v]]; if (is.null(x)) next
    g[[v]] <- if (is.factor(x)) factor(levels(x)[1], levels = levels(x)) else if (is.character(x)) sort(unique(x))[1]
              else if (is.logical(x)) FALSE else mean(x, na.rm = TRUE)
  }
  for (v in names(vary)) if (is.factor(d[[v]])) g[[v]] <- factor(g[[v]], levels = levels(d[[v]]))
  g
}

# columns of the fixed-effects design belonging to terms that involve only `var`
var_columns <- function(fit, var) {
  tt <- fit$frame$terms; fac <- attr(tt, "factors"); tl <- attr(tt, "term.labels"); asg <- attr(fit$X, "assign")
  if (is.null(asg)) asg <- fit$frame$assign
  rv <- rownames(fac); uses <- vapply(rv, function(r) var %in% all.vars(str2lang(r)), NA)
  if (!any(uses)) stop("'", var, "' is not a predictor of the fixed effects")
  tin <- which(colSums(fac[uses, , drop = FALSE]) > 0)
  if (any(colSums(fac[!uses, tin, drop = FALSE]) > 0)) stop("'", var, "' is in an interaction: use plot(fit, type = \"curve\", var = , by = ) instead")
  which(asg %in% tin)
}

#' Partial-residual and added-variable plots
#'
#' `reg_plot_partial()`: component + residual plots (as car::crPlots) for numeric predictors: the working
#' residual plus the centered contribution of all terms that involve the variable (so spline and polynomial
#' terms are shown whole), against the variable, with the fitted component (line) and a loess smooth of the
#' partial residuals (dashed). For mixed models the residuals are conditional on the random effects.
#' `reg_plot_av()`: added-variable plots (as car::avPlots) for each coefficient of models without random
#' effects: the response and the coefficient's column, each residualized on the other columns (with the IRLS
#' working weights for generalized linear models); the fitted line has slope equal to the coefficient.
#' @param fit a fitted model
#' @param vars variables (partial) or coefficient names (added-variable); default all numeric ones
#' @param span loess span
#' @export
reg_plot_partial <- function(fit, vars = NULL, span = 0.75) {
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]
  if (is.null(vars)) vars <- Filter(function(v) is.numeric(d[[v]]) && !is.factor(d[[v]]) && length(unique(d[[v]])) > 2 &&
                                       !inherits(try(var_columns(fit, v), silent = TRUE), "try-error"), model_vars(fit))
  if (!length(vars)) stop("no numeric predictor outside interactions")
  rw <- as.numeric(resid_core(fit, "working"))
  plots <- lapply(vars, function(v) {
    j <- var_columns(fit, v); Xj <- fit$X[, j, drop = FALSE]
    comp <- drop(sweep(Xj, 2, colMeans(Xj)) %*% fit$beta[j])
    pd <- data.frame(x = d[[v]], comp = comp, pres = comp + rw)
    ggplot2::ggplot(pd, ggplot2::aes(.data$x, .data$pres)) + ggplot2::geom_point(alpha = 0.4, size = 1) +
      ggplot2::geom_line(ggplot2::aes(y = .data$comp), data = pd[order(pd$x), ], colour = "#4C72B0", linewidth = 0.9) +
      ggplot2::geom_smooth(method = "loess", formula = y ~ x, method.args = list(control = stats::loess.control(trace.hat = "approximate")), span = span, se = FALSE, colour = "#C44E52", linetype = "dashed", linewidth = 0.7) +
      ggplot2::labs(x = v, y = "Component + residual", title = paste("Partial residuals:", v)) + reg_theme()
  })
  structure(plots, class = "reg_plots")
}

#' @rdname reg_plot_partial
#' @export
reg_plot_av <- function(fit, vars = NULL) {
  if (!isTRUE(fit$nore) || !fit$type %in% c("lm", "glm")) stop("added-variable plots: linear and generalized linear models without random effects")
  X <- fit$X; cn <- colnames(X); if (is.null(vars)) vars <- setdiff(cn, "(Intercept)")
  pw <- if (is.null(fit$weights)) rep(1, nrow(X)) else fit$weights
  if (fit$type == "lm") { w <- pw; z <- fit$y }
  else { fam <- fit$family; m <- if (!is.null(fit$trials)) fit$trials else 1
    mu <- fit$fitted / m; me <- fam$mu.eta(fit$eta)
    vf <- switch(fam$family, binomial = mu * (1 - mu), poisson = mu, Gamma = mu^2, gaussian = rep(1, length(mu)), inverse.gaussian = mu^3,
                 nbinom2 = mu + mu^2 / fit$dispersion[1], stop("added-variable plots: gaussian, binomial, poisson, Gamma or NB2 models"))
    w <- pw * m * me^2 / vf
    yy <- fit$y / (if (!is.null(fit$trials) && max(fit$y) > 1) fit$trials else 1)
    z <- fit$eta - (if (is.null(fit$offset)) 0 else fit$offset) + (yy - mu) / me }
  sw <- sqrt(w)
  res_on <- function(v, A) { q <- qr(A * sw); (sw * v - qr.fitted(q, sw * v)) / sw }
  plots <- lapply(vars, function(v) {
    j <- match(v, cn); A <- X[, -j, drop = FALSE]
    pd <- data.frame(ex = res_on(X[, j], A), ey = res_on(z, A), w = w)
    sl <- sum(pd$w * pd$ex * pd$ey) / sum(pd$w * pd$ex^2)
    ggplot2::ggplot(pd, ggplot2::aes(.data$ex, .data$ey)) + ggplot2::geom_point(alpha = 0.5, size = 1) +
      ggplot2::geom_abline(intercept = 0, slope = sl, colour = "#4C72B0", linewidth = 0.9) +
      ggplot2::labs(x = paste(v, "| others"), y = paste(if (fit$type == "lm") deparse(fit$formula[[2]]) else "working response", "| others"),
                    title = sprintf("Added-variable plot: %s (slope %s)", v, signif(sl, 4))) + reg_theme()
  })
  structure(plots, class = "reg_plots")
}

#' Spaghetti plot of longitudinal data
#'
#' Each cluster's observed trajectory over `time` (thin lines), with the model's population-level mean curve
#' and confidence band over it (for a numeric `time` that is in the model), optionally by a factor.
#' @param fit a fitted model with a grouping factor
#' @param time the time (or other within-cluster) variable
#' @param group the cluster variable (default the first grouping factor of the random effects)
#' @param by optional factor for colours and separate mean curves
#' @param max_clusters most trajectories drawn (evenly spaced over the clusters; all when fewer)
#' @param level confidence level of the mean curve
#' @export
reg_plot_spaghetti <- function(fit, time, group = NULL, by = NULL, max_clusters = 300, level = 0.95) {
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]
  if (is.null(group)) { if (!length(fit$ngrps)) stop("give group = the cluster variable"); group <- all.vars(str2lang(names(fit$ngrps)[1]))[1] }
  for (v in c(time, group, by)) if (is.null(d[[v]])) stop("'", v, "' is not a column of the model's data")
  yv <- if (is.numeric(fit$y)) fit$y / (if (!is.null(fit$trials) && max(fit$y) > 1) fit$trials else 1) else as.numeric(fit$y)
  pd <- data.frame(time = d[[time]], y = yv, cl = d[[group]]); if (!is.null(by)) pd$by <- d[[by]]
  lv <- unique(pd$cl); if (length(lv) > max_clusters) { keep <- lv[round(seq(1, length(lv), length.out = max_clusters))]; pd <- pd[pd$cl %in% keep, ] }
  pd <- pd[order(pd$cl, pd$time), ]
  g <- ggplot2::ggplot(pd, ggplot2::aes(.data$time, .data$y, group = .data$cl)) +
    (if (is.null(by)) ggplot2::geom_line(alpha = 0.25, colour = "grey35") else ggplot2::geom_line(ggplot2::aes(colour = .data$by), alpha = 0.25))
  in_model <- time %in% all.vars(stats::delete.response(fit$frame$terms))
  if (is.numeric(d[[time]]) && in_model) {
    xr <- range(d[[time]], na.rm = TRUE); at <- list(); at[[time]] <- seq(xr[1], xr[2], length.out = 60)
    sp <- if (is.null(by)) stats::reformulate(time) else stats::reformulate(c(time, by))
    em <- as.data.frame(reg_means(fit, sp, at = at, type = if (fit$family$code != 0 && !fit$family$ordinal) "response" else "link", level = level))
    em$cl <- if (is.null(by)) "mean" else em[[by]]
    g <- g + (if (is.null(by)) ggplot2::geom_ribbon(data = em, ggplot2::aes(x = .data[[time]], ymin = .data$conf.low, ymax = .data$conf.high), inherit.aes = FALSE, fill = "#4C72B0", alpha = 0.25)
              else ggplot2::geom_ribbon(data = em, ggplot2::aes(x = .data[[time]], ymin = .data$conf.low, ymax = .data$conf.high, fill = .data[[by]]), inherit.aes = FALSE, alpha = 0.25)) +
      (if (is.null(by)) ggplot2::geom_line(data = em, ggplot2::aes(x = .data[[time]], y = .data$estimate), inherit.aes = FALSE, colour = "#1F3A5F", linewidth = 1.1)
       else ggplot2::geom_line(data = em, ggplot2::aes(x = .data[[time]], y = .data$estimate, colour = .data[[by]]), inherit.aes = FALSE, linewidth = 1.1))
  }
  g + ggplot2::labs(x = time, y = deparse(fit$formula[[2]]), colour = by, fill = by,
                    title = if (in_model) "Individual trajectories and population mean" else "Individual trajectories",
                    subtitle = sprintf("%d clusters shown%s", length(unique(pd$cl)), if (in_model || !is.numeric(d[[time]])) "" else sprintf("; no mean curve: '%s' is not in the model", time))) + reg_theme()
}

# ROC points and DeLong standard error of the AUC
roc_curve <- function(y, p) {
  o <- order(p, decreasing = TRUE); ys <- y[o]; ps <- p[o]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  last <- c(diff(ps) != 0, TRUE)
  tp <- cumsum(ys == 1)[last]; fp <- cumsum(ys == 0)[last]
  pts <- data.frame(threshold = c(Inf, ps[last]), tpr = c(0, tp / n1), fpr = c(0, fp / n0))
  pos <- p[y == 1]; neg <- p[y == 0]
  # DeLong placement values: V10_i = P(neg < pos_i) + 0.5 P(tie), V01_j = P(pos > neg_j) + 0.5 P(tie)
  rn <- rank(c(pos, neg)); rp <- rank(pos); rq <- rank(neg)
  v10 <- (rn[seq_len(n1)] - rp) / n0; v01 <- 1 - (rn[n1 + seq_len(n0)] - rq) / n1
  auc <- mean(v10)
  list(points = pts, auc = auc, se = sqrt(stats::var(v10) / n1 + stats::var(v01) / n0))
}

#' ROC curve and calibration plot for binary outcomes
#'
#' `reg_roc()`: the ROC curve of the model's predicted probabilities (population level unless
#' `re.form = NULL`), its AUC with the DeLong standard error and CI (as pROC), and `plot()`.
#' `reg_plot_calibration()`: observed against predicted outcome: the mean observed outcome in equal-count
#' bins of the prediction (with binomial or t CIs), a loess curve over all observations, and the identity line;
#' the calibration intercept and slope (logistic recalibration for binary outcomes) in the subtitle.
#' @param fit a fitted binary (or, for calibration, any) model
#' @param newdata optional data to evaluate on
#' @param re.form NA (population level) or NULL (with the random effects)
#' @param level confidence level
#' @export
reg_roc <- function(fit, newdata = NULL, re.form = NA, level = 0.95) {
  yp <- perf_data(fit, newdata, re.form)
  if (!all(yp$y %in% c(0, 1))) stop("reg_roc(): a binary outcome")
  r <- roc_curve(yp$y, yp$p); z <- stats::qnorm(1 - (1 - level) / 2)
  structure(list(points = r$points, auc = r$auc, se = r$se, conf.low = max(0, r$auc - z * r$se), conf.high = min(1, r$auc + z * r$se),
                 level = level, n = c(events = sum(yp$y == 1), nonevents = sum(yp$y == 0))), class = "reg_roc")
}

perf_data <- function(fit, newdata, re.form) {
  if (is.null(newdata)) {
    p <- if (isTRUE(is.na(re.form)) && !isTRUE(fit$nore)) fit$family$linkinv(fit$eta_fixed) else fit$fitted / (if (!is.null(fit$trials)) fit$trials else 1)
    y <- fit$y / (if (!is.null(fit$trials) && max(fit$y) > 1) fit$trials else 1)
  } else {
    p <- as.numeric(stats::predict(fit, newdata, type = "response", re.form = re.form))
    y <- stats::model.response(stats::model.frame(stats::update(stats::formula(fit$frame$terms), . ~ 1), newdata))
    if (is.factor(y)) y <- as.numeric(y != levels(y)[1])
  }
  list(y = as.numeric(y), p = as.numeric(p))
}

#' @export
print.reg_roc <- function(x, ...) {
  cat(sprintf("ROC: AUC %.4f (SE %.4f; %g%% DeLong CI %.4f to %.4f); %d events, %d non-events\n", x$auc, x$se, 100 * x$level, x$conf.low, x$conf.high, x$n[1], x$n[2]))
  invisible(x)
}

#' @export
plot.reg_roc <- function(x, ...) {
  ggplot2::ggplot(x$points, ggplot2::aes(.data$fpr, .data$tpr)) + ggplot2::geom_abline(linetype = "dashed", colour = "grey55") +
    ggplot2::geom_step(colour = "#1F3A5F", linewidth = 0.9, direction = "vh") + ggplot2::coord_equal() +
    ggplot2::labs(x = "1 - specificity", y = "Sensitivity", title = "ROC curve",
                  subtitle = sprintf("AUC %.3f (%g%% CI %.3f to %.3f)", x$auc, 100 * x$level, x$conf.low, x$conf.high)) + reg_theme()
}

#' @rdname reg_roc
#' @param nbins number of equal-count bins
#' @param span loess span
#' @export
reg_plot_calibration <- function(fit, newdata = NULL, re.form = NA, nbins = 10, span = 0.75, level = 0.95) {
  yp <- perf_data(fit, newdata, re.form); y <- yp$y; p <- yp$p
  binary <- all(y %in% c(0, 1)); z <- stats::qnorm(1 - (1 - level) / 2)
  b <- cut(rank(p, ties.method = "first"), nbins, labels = FALSE)
  bd <- do.call(rbind, lapply(sort(unique(b)), function(k) { i <- b == k; m <- sum(i); o <- mean(y[i])
    ci <- if (binary) stats::binom.test(sum(y[i]), m, conf.level = level)$conf.int else o + c(-1, 1) * stats::qt(1 - (1 - level) / 2, m - 1) * stats::sd(y[i]) / sqrt(m)
    data.frame(pred = mean(p[i]), obs = o, lo = ci[1], hi = ci[2]) }))
  idx <- perf_indices(y, p, binary)
  # the curve needs only the fitted surface: the approximate trace of the hat matrix (which the curve does not use)
  # changes nothing in it and avoids the exact trace, quadratic in n (3 s at n = 32,000)
  sm <- stats::loess(y ~ p, span = span, degree = 2, control = stats::loess.control(trace.hat = "approximate")); pg <- seq(min(p), max(p), length.out = 100)
  ld <- data.frame(pred = pg, obs = stats::predict(sm, data.frame(p = pg)))
  lim <- range(c(bd$lo, bd$hi, p, if (binary) c(0, 1)), na.rm = TRUE)
  ggplot2::ggplot(bd, ggplot2::aes(.data$pred, .data$obs)) + ggplot2::geom_abline(linetype = "dashed", colour = "grey55") +
    ggplot2::geom_line(data = ld, colour = "#C44E52", linewidth = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0) + ggplot2::geom_point(size = 2, colour = "#1F3A5F") +
    ggplot2::geom_rug(data = data.frame(pred = p), ggplot2::aes(x = .data$pred), inherit.aes = FALSE, sides = "b", alpha = 0.2) +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(x = if (binary) "Predicted probability" else "Predicted", y = "Observed",
                  title = "Calibration", subtitle = sprintf("%d equal-count bins with %g%% CIs; loess curve in red\ncalibration intercept %.3f, slope %.3f",
                                                            nbins, 100 * level, round(idx[["cal_intercept"]], 3) + 0, round(idx[["cal_slope"]], 3) + 0)) + reg_theme()
}

#' Survival curves from a Cox model
#'
#' Model-based survival curves with pointwise CIs (reg_survfit) for the rows of `newdata`, or for each level
#' of `by` with the other covariates at typical values (means; reference levels); with `by` the Kaplan-Meier
#' curves of the groups are overlaid (dashed) to compare model and data.
#' @param fit a Cox model
#' @param newdata rows to draw curves for
#' @param by a factor of the model whose levels define the curves
#' @param km overlay Kaplan-Meier curves by `by`
#' @param level confidence level
#' @export
reg_plot_survival <- function(fit, newdata = NULL, by = NULL, km = TRUE, level = 0.95) {
  if (!identical(fit$type, "cox")) stop("reg_plot_survival(): Cox models")
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]
  if (is.null(newdata)) { vary <- if (is.null(by)) list() else stats::setNames(list(if (is.factor(d[[by]])) levels(d[[by]]) else sort(unique(d[[by]]))), by)
    newdata <- if (length(vary)) typical_data(fit, vary) else typical_data(fit, list(.one = 1)) }
  sf <- reg_survfit(fit, newdata, level = level)
  lab <- if (!is.null(by)) as.character(newdata[[by]]) else if (nrow(newdata) > 1) paste("row", seq_len(nrow(newdata))) else "typical values"
  sf$curve_lab <- factor(lab[sf$curve], levels = unique(lab))
  st <- do.call(rbind, lapply(split(sf, sf$curve), function(s) { s0 <- s[1, ]; s0$time <- 0; s0$surv <- s0$lower <- s0$upper <- 1; rbind(s0, s) }))
  g <- ggplot2::ggplot(st, ggplot2::aes(.data$time, .data$surv, colour = .data$curve_lab, fill = .data$curve_lab)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.15, colour = NA, stat = "identity") +
    ggplot2::geom_step(linewidth = 0.9)
  if (km && !is.null(by)) {
    sv <- fit$cox$surv; grp <- d[[by]]
    kd <- do.call(rbind, lapply(split(seq_along(grp), grp), function(i) { k <- km_curve(sv$start[i], sv$stop[i], sv$status[i], rep(1, length(i)))
      data.frame(time = c(0, k$time), surv = c(1, k$surv), curve_lab = as.character(grp[i[1]])) }))
    kd$curve_lab <- factor(kd$curve_lab, levels = levels(st$curve_lab))
    g <- g + ggplot2::geom_step(data = kd, linetype = "dashed", linewidth = 0.5)
  }
  g + ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Time", y = "Survival probability", colour = by, fill = by, title = "Model-based survival",
                  subtitle = if (km && !is.null(by)) "Solid: Cox model with pointwise CI; dashed: Kaplan-Meier" else NULL) + reg_theme()
}

#' Stacked category probabilities
#'
#' For ordinal (cumulative, continuation-ratio, adjacent-category) and multinomial models: predicted category
#' probabilities across a numeric `var` (stacked areas) or across the levels of a factor (stacked bars), with
#' the other predictors at typical values; `by` adds facets.
#' @param fit an ordinal or multinomial model
#' @param var the predictor on the x axis
#' @param by optional factor for facets
#' @param n grid size for numeric `var`
#' @export
reg_plot_ordinal <- function(fit, var, by = NULL, n = 100) {
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]; x <- d[[var]]
  num <- is.numeric(x) && !is.factor(x)
  vary <- stats::setNames(list(if (num) seq(min(x, na.rm = TRUE), max(x, na.rm = TRUE), length.out = n) else if (is.factor(x)) levels(x) else sort(unique(x))), var)
  if (!is.null(by)) vary[[by]] <- if (is.factor(d[[by]])) levels(d[[by]]) else sort(unique(d[[by]]))
  nd <- typical_data(fit, vary)
  P <- as.matrix(stats::predict(fit, nd, type = "prob"))
  K <- ncol(P); cats <- if (!is.null(colnames(P))) colnames(P) else paste("category", seq_len(K))
  long <- data.frame(nd[rep(seq_len(nrow(nd)), K), c(var, by), drop = FALSE], category = factor(rep(cats, each = nrow(nd)), levels = rev(cats)), prob = as.vector(P))
  pal <- grDevices::colorRampPalette(c("#1F3A5F", "#4C72B0", "#A6BDDB", "#F2C57C", "#C44E52"))(K)
  g <- ggplot2::ggplot(long, ggplot2::aes(.data[[var]], .data$prob, fill = .data$category)) +
    (if (num) ggplot2::geom_area(position = "stack", colour = "white", linewidth = 0.2) else ggplot2::geom_col(position = "stack", colour = "white", width = 0.7)) +
    ggplot2::scale_fill_manual(values = rev(pal), name = "Category") + ggplot2::scale_y_continuous(limits = c(0, 1.0000001), expand = c(0, 0)) +
    ggplot2::labs(x = var, y = "Predicted probability", title = "Predicted category probabilities", subtitle = "Other predictors at typical values") + reg_theme()
  if (!is.null(by)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", by)))
  g
}

# ---------------------------------------------------------------------------------------------
# Covariate balance before and after weighting: standardized mean differences with the denominator of the
# unweighted sample (Stuart 2010; Austin 2009; Austin and Stuart 2015), variance ratios and Kolmogorov-Smirnov
# statistics of the weighted distributions, effective sample sizes, and the love plot.
# ---------------------------------------------------------------------------------------------

#' Covariate balance of a weighted comparison
#'
#' The balance table of a propensity-score weighting: for each covariate, the treated and control means (or
#' proportions) before and after weighting, the standardized mean difference (SMD), the variance ratio and the
#' Kolmogorov-Smirnov statistic, with the effective sample sizes. `plot()` draws the love plot.
#'
#' The SMD is the difference of the (weighted) group means divided by a standard deviation of the unweighted sample,
#' the same before and after weighting, so the two SMDs differ only through the weights (Stuart 2010; Austin and
#' Stuart 2015): by default the treated SD for the ATT, the control SD for the ATC, and the root of the average of
#' the two group variances otherwise. For a binary covariate the SD is \eqn{\sqrt{p(1-p)}}{sqrt(p(1-p))} of the
#' group proportions (Austin 2009), or, with `binary = "raw"`, the SMD is the plain difference of proportions.
#' Factor and character covariates are split into one indicator per level (one row for a two-level factor). The
#' variance ratio (continuous covariates) is the weighted treated variance over the weighted control variance, with
#' the unbiased weighted variance \eqn{\sum w (x - \bar x_w)^2 / (\sum w - \sum w^2 / \sum w)}; the
#' Kolmogorov-Smirnov statistic is the largest distance between the weighted empirical distribution functions of
#' the two groups (the difference of proportions for a binary covariate). The effective sample size of a group is
#' \eqn{(\sum w)^2 / \sum w^2}{(sum w)^2 / sum w^2} (Kish 1965).
#'
#' The table shows the means, SMDs and variance ratios; all the numbers, the Kolmogorov-Smirnov statistics included,
#' are in `attr(x, "data")`.
#' @param fit a fit from [reg_ipw()] or [reg_aipw()] (covariates, treatment, weights and estimand are taken from it),
#'   or a formula `treatment ~ covariates` with `data` and `weights`
#' @param data data frame, for a formula
#' @param weights for a formula: a vector of weights, or the name of a column of `data` (NULL: balance before
#'   weighting only); matching weights and weights from other software work as well
#' @param estimand for a formula: "ATE" (default), "ATT", "ATC" or "ATO"; it sets the default `sd_denom`
#' @param covariates optional formula `~ x1 + x2` or character vector: the covariates to check instead of those of
#'   the propensity model (they are taken from the data of the fit)
#' @param binary "std" (standardized) or "raw" (difference of proportions) for binary covariates
#' @param sd_denom "pooled" (root of the average of the unweighted group variances), "treated", "control" or "all"
#'   (SD of the whole unweighted sample); NULL: treated for the ATT, control for the ATC, pooled otherwise
#' @param poly add the squares (2) or cubes too (3) of the continuous covariates
#' @param interactions add the products of all pairs of covariates (indicators of different factors included)
#' @param threshold |SMD| below which a covariate counts as balanced
#' @param digits decimals of the table
#' @param format,file,title as [reg_table1()]
#' @references Austin PC (2009). Balance diagnostics for comparing the distribution of baseline covariates between
#'   treatment groups in propensity-score matched samples. Statistics in Medicine 28:3083-3107.
#'
#'   Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting
#'   (IPTW) using the propensity score to estimate causal treatment effects in observational studies. Statistics in
#'   Medicine 34:3661-3679.
#'
#'   Stuart EA (2010). Matching methods for causal inference: a review and a look forward. Statistical Science
#'   25:1-21.
#' @examples
#' set.seed(1); n <- 400
#' d <- data.frame(age = rnorm(n, 60, 8), sex = factor(sample(c("F", "M"), n, TRUE)),
#'                 bmi = rnorm(n, 28, 4))
#' d$treat <- rbinom(n, 1, plogis(-0.5 + 0.05 * (d$age - 60) + 0.4 * (d$sex == "M")))
#' d$y <- 1 + 0.5 * d$treat + 0.03 * d$age + rnorm(n)
#' f <- reg_ipw(y ~ treat, treat ~ age + sex + bmi, d)
#' b <- reg_balance(f, format = "data.frame")
#' b
#' plot(reg_balance(f))
#' @export
reg_balance <- function(fit, data = NULL, weights = NULL, estimand = NULL, covariates = NULL, binary = c("std", "raw"),
                        sd_denom = NULL, poly = 1, interactions = FALSE, threshold = 0.1, digits = 3,
                        format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL, title = NULL) {
  binary <- match.arg(binary); format <- match.arg(format)
  if (!is.null(sd_denom)) sd_denom <- match.arg(sd_denom, c("pooled", "treated", "control", "all"))
  if (!(length(poly) == 1 && poly %in% 1:3)) stop("reg_balance(): poly is 1, 2 or 3")
  if (!(is.numeric(threshold) && length(threshold) == 1 && threshold > 0)) stop("reg_balance(): threshold is a positive number")
  src <- bal_source(fit, data, weights, estimand)
  d <- src$data; tt <- src$treat; w <- src$weights; est <- src$estimand
  cv <- if (is.null(covariates)) src$covariates else if (inherits(covariates, "formula")) all.vars(covariates) else as.character(covariates)
  miss <- setdiff(cv, names(d)); if (length(miss)) stop("reg_balance(): not in the data: ", paste(miss, collapse = ", "))
  if (!length(cv)) stop("reg_balance(): no covariates")
  ok <- stats::complete.cases(d[, cv, drop = FALSE])
  if (!all(ok)) { d <- d[ok, , drop = FALSE]; tt <- tt[ok]; if (!is.null(w)) w <- w[ok] }
  M <- bal_matrix(d, cv, poly, interactions)
  if (is.null(sd_denom)) sd_denom <- switch(est, ATT = "treated", ATC = "control", "pooled")
  st <- bal_stats(M$X, M$binary, tt, w, binary, sd_denom)
  st$balanced <- if (is.null(w)) abs(st$smd_un) < threshold else abs(st$smd) < threshold
  tab <- data.frame(variable = M$label, type = ifelse(M$binary, "binary", "continuous"), st, stringsAsFactors = FALSE)
  rownames(tab) <- NULL
  ess <- function(v) sum(v)^2 / sum(v^2)
  nn <- data.frame(group = c("treated", "control"), n = c(sum(tt == 1), sum(tt == 0)),
                   ess = if (is.null(w)) c(NA, NA) else c(ess(w[tt == 1]), ess(w[tt == 0])))
  weighted <- !is.null(w)
  f2 <- function(x) fmt_num(x, digits)
  disp <- data.frame(Covariate = tab$variable, check.names = FALSE, stringsAsFactors = FALSE)
  disp[["Treated"]] <- f2(tab$mean_treated_un); disp[["Control"]] <- f2(tab$mean_control_un); disp[["SMD"]] <- f2(tab$smd_un)
  disp[["Variance ratio"]] <- f2(tab$vr_un)
  hdr <- c(" " = 1, "Before weighting" = 4)
  if (weighted) {
    disp[["Treated "]] <- f2(tab$mean_treated); disp[["Control "]] <- f2(tab$mean_control); disp[["SMD "]] <- f2(tab$smd)
    disp[["Variance ratio "]] <- f2(tab$vr)
    hdr <- c(hdr, "After weighting" = 4)
  }
  den <- switch(sd_denom, pooled = "the root of the average of the unweighted treated and control variances",
                treated = "the unweighted treated SD", control = "the unweighted control SD", all = "the SD of the whole unweighted sample")
  notes <- c(sprintf("Means (proportions for binary covariates). SMD: difference of means over %s%s.", den,
                     if (binary == "raw") "; for binary covariates the difference of proportions" else ""),
             sprintf("n treated %d, control %d%s.", nn$n[1], nn$n[2],
                     if (weighted) sprintf("; effective sample size after weighting: treated %.1f, control %.1f", nn$ess[1], nn$ess[2]) else ""),
             sprintf("%d of %d covariates with |SMD| of %g or more%s.", sum(!tab$balanced), nrow(tab), threshold, if (weighted) " after weighting" else ""))
  out <- new_pubtab(disp, header = hdr, notes = notes, title = title %||% sprintf("Covariate balance (%s)", est), data = tab, class = "reg_balance")
  attr(out, "n") <- nn; attr(out, "estimand") <- est; attr(out, "sd_denom") <- sd_denom; attr(out, "threshold") <- threshold
  attr(out, "weighted") <- weighted; attr(out, "binary") <- binary
  pubtab_finish(out, format, file, title)
}

# covariates, treatment (0/1), weights and estimand of a fit or of formula + data
bal_source <- function(fit, data, weights, estimand) {
  if (inherits(fit, "reg_ipw")) {
    pm <- fit$ipw$ps_model; d <- bal_ps_data(pm)
    return(list(data = d, treat = as.numeric(pm$y), weights = fit$ipw$weights, estimand = fit$ipw$estimand,
                covariates = all.vars(stats::formula(pm)[[3]])))
  }
  if (inherits(fit, "reg_aipw")) {
    if (is.null(fit$ps_model)) stop("reg_balance(): this reg_aipw() result has no propensity model (refit it)")
    pm <- fit$ps_model; d <- bal_ps_data(pm); tt <- as.numeric(pm$y)
    return(list(data = d, treat = tt, weights = ps_weights(tt, fit$ps, fit$estimand), estimand = fit$estimand,
                covariates = all.vars(stats::formula(pm)[[3]])))
  }
  if (!inherits(fit, "formula") || length(fit) != 3) stop("reg_balance(): fit is a reg_ipw() or reg_aipw() fit, or a formula treatment ~ covariates")
  if (is.null(data)) stop("reg_balance(): give the data of the formula")
  d <- as.data.frame(data); tv <- all.vars(fit[[2]])
  if (length(tv) != 1 || !tv %in% names(d)) stop("reg_balance(): the left side of the formula is the treatment variable of data")
  if (is.character(weights) && length(weights) == 1) {
    if (!weights %in% names(d)) stop("reg_balance(): weights '", weights, "' is not a column of data"); weights <- d[[weights]] }
  if (!is.null(weights) && (!is.numeric(weights) || length(weights) != nrow(d) || any(weights < 0, na.rm = TRUE)))
    stop("reg_balance(): weights are non-negative numbers, one per row of data")
  estimand <- match.arg(estimand %||% "ATE", c("ATE", "ATT", "ATC", "ATO"))
  tt <- bal_treat(d[[tv]], tv)
  ok <- !is.na(tt) & (if (is.null(weights)) TRUE else !is.na(weights))
  list(data = d[ok, , drop = FALSE], treat = tt[ok], weights = if (!is.null(weights)) weights[ok], estimand = estimand,
       covariates = setdiff(all.vars(fit[[3]]), tv))
}

# the rows of the propensity model's data (its model frame lacks raw variables of transformed terms)
bal_ps_data <- function(pm) {
  d <- pm$data; if (is.null(d) || !is.data.frame(d)) stop("reg_balance(): the propensity model's data are not available")
  rn <- rownames(stats::model.frame(pm)); d[match(rn, rownames(d)), , drop = FALSE]
}

bal_treat <- function(t, nm) {
  if (is.logical(t)) return(as.numeric(t))
  if (is.factor(t) || is.character(t)) { t <- factor(t); if (nlevels(t) != 2) stop("reg_balance(): the treatment '", nm, "' must have two levels")
    return(as.numeric(t == levels(t)[2])) }
  u <- sort(unique(t[!is.na(t)])); if (!identical(as.numeric(u), c(0, 1))) stop("reg_balance(): the treatment '", nm, "' is coded 0/1 (or a two-level factor or logical)")
  as.numeric(t)
}

# covariate columns: continuous as they are, two-valued numeric and logical as 0/1 indicators, factors one indicator
# per level (one for two levels), then powers and pairwise products
bal_matrix <- function(d, cv, poly, interactions) {
  cols <- list(); lab <- character(0); bin <- logical(0); src <- character(0)
  add <- function(x, l, b, s) { cols[[length(cols) + 1]] <<- as.numeric(x); lab <<- c(lab, l); bin <<- c(bin, b); src <<- c(src, s) }
  for (v in cv) {
    x <- d[[v]]
    if (is.character(x)) x <- factor(x)
    if (is.logical(x)) { add(x, v, TRUE, v); next }
    if (is.factor(x)) { x <- droplevels(x); lv <- levels(x)
      if (length(lv) < 2) next
      if (length(lv) == 2) add(x == lv[2], paste0(v, ": ", lv[2]), TRUE, v) else for (l in lv) add(x == l, paste0(v, ": ", l), TRUE, v)
      next }
    if (!is.numeric(x)) stop("reg_balance(): covariate '", v, "' is not numeric, logical, character or a factor")
    u <- unique(x)
    if (length(u) == 2) { if (all(u %in% c(0, 1))) add(x, v, TRUE, v) else add(x == max(u), paste0(v, ": ", max(u)), TRUE, v); next }
    add(x, v, FALSE, v)
  }
  base <- length(cols)
  if (poly > 1) for (j in which(!bin[seq_len(base)])) for (k in 2:poly) add(cols[[j]]^k, paste0(lab[j], "^", k), FALSE, src[j])
  if (interactions && base > 1) for (a in seq_len(base - 1)) for (b in (a + 1):base) {
    if (src[a] == src[b]) next
    add(cols[[a]] * cols[[b]], paste0(lab[a], " \u00d7 ", lab[b]), bin[a] && bin[b], paste(src[a], src[b]))
  }
  X <- do.call(cbind, cols)
  keep <- apply(X, 2, function(z) length(unique(z)) > 1)
  list(X = X[, keep, drop = FALSE], label = lab[keep], binary = bin[keep])
}

# weighted ECDF distance of two groups
ks_w <- function(x1, w1, x0, w0) {
  u <- sort(unique(c(x1, x0)))
  F1 <- cumsum(tapply(w1, factor(x1, levels = u), sum, default = 0)) / sum(w1)
  F0 <- cumsum(tapply(w0, factor(x0, levels = u), sum, default = 0)) / sum(w0)
  max(abs(F1 - F0))
}

bal_stats <- function(X, binary_col, tt, w, binary, sd_denom) {
  i1 <- tt == 1; i0 <- tt == 0
  if (sum(i1) < 2 || sum(i0) < 2) stop("reg_balance(): each group needs at least two observations")
  w1 <- if (is.null(w)) NULL else w[i1]; w0 <- if (is.null(w)) NULL else w[i0]
  if (!is.null(w) && (sum(w1) <= 0 || sum(w0) <= 0)) stop("reg_balance(): the weights of a group sum to zero")
  wm <- function(x, v) sum(v * x) / sum(v)
  res <- lapply(seq_len(ncol(X)), function(j) {
    x <- X[, j]; x1 <- x[i1]; x0 <- x[i0]; b <- binary_col[j]
    m1 <- mean(x1); m0 <- mean(x0)
    s <- if (b) {
      v1 <- m1 * (1 - m1); v0 <- m0 * (1 - m0); pa <- mean(x)
      switch(sd_denom, pooled = sqrt((v1 + v0) / 2), treated = sqrt(v1), control = sqrt(v0), all = sqrt(pa * (1 - pa)))
    } else switch(sd_denom, pooled = sqrt((stats::var(x1) + stats::var(x0)) / 2), treated = stats::sd(x1), control = stats::sd(x0),
                  all = stats::sd(x))
    std <- !(b && binary == "raw")
    smd <- function(a, c) if (!std) a - c else if (s > 0) (a - c) / s else NA_real_
    vr <- function(a, c) if (b || !is.finite(c) || c <= 0) NA_real_ else a / c
    out <- c(mean_treated_un = m1, mean_control_un = m0, smd_un = smd(m1, m0),
             vr_un = vr(stats::var(x1), stats::var(x0)), ks_un = ks_w(x1, rep(1, length(x1)), x0, rep(1, length(x0))))
    if (!is.null(w)) {
      a1 <- wm(x1, w1); a0 <- wm(x0, w0)
      out <- c(out, mean_treated = a1, mean_control = a0, smd = smd(a1, a0), vr = vr(wvar(x1, w1), wvar(x0, w0)), ks = ks_w(x1, w1, x0, w0))
    } else out <- c(out, mean_treated = NA, mean_control = NA, smd = NA, vr = NA, ks = NA)
    out
  })
  as.data.frame(do.call(rbind, res))
}

#' @param x a balance table from `reg_balance()`
#' @param stat for the love plot: "smd", "ks" (Kolmogorov-Smirnov) or "vr" (variance ratios, continuous covariates,
#'   on a log scale with guides at 0.5 and 2)
#' @param abs absolute SMDs (with the guide at `threshold`); FALSE shows the signed SMDs
#' @param order covariates sorted by the unweighted or weighted statistic, or as in the table ("none")
#' @param ... unused
#' @rdname reg_balance
#' @export
plot.reg_balance <- function(x, stat = c("smd", "ks", "vr"), abs = TRUE, order = c("unweighted", "weighted", "none"), ...) {
  stat <- match.arg(stat); order <- match.arg(order)
  r <- attr(x, "data"); thr <- attr(x, "threshold"); wtd <- isTRUE(attr(x, "weighted"))
  un <- r[[paste0(stat, "_un")]]; ad <- r[[stat]]
  if (stat == "smd" && abs) { un <- base::abs(un); ad <- base::abs(ad) }
  if (stat == "vr") { keep <- is.finite(un); r <- r[keep, , drop = FALSE]; un <- un[keep]; ad <- ad[keep] }
  if (!nrow(r)) stop("plot.reg_balance(): no covariate has this statistic (variance ratios are for continuous covariates)")
  ord <- switch(order, unweighted = order(un), weighted = if (wtd) order(ad) else order(un), none = rev(seq_along(un)))
  lv <- r$variable[ord]
  pd <- data.frame(variable = factor(r$variable, levels = lv), value = un, sample = "Unweighted", stringsAsFactors = FALSE)
  if (wtd) pd <- rbind(pd, data.frame(variable = factor(r$variable, levels = lv), value = ad, sample = "Weighted", stringsAsFactors = FALSE))
  pd$sample <- factor(pd$sample, levels = c("Unweighted", "Weighted"))
  xl <- switch(stat, smd = if (abs) "Absolute standardized mean difference" else "Standardized mean difference",
               ks = "Kolmogorov-Smirnov statistic", vr = "Variance ratio (treated / control)")
  g <- ggplot2::ggplot(pd, ggplot2::aes(.data$value, .data$variable, shape = .data$sample, colour = .data$sample))
  if (stat == "smd") {
    g <- g + ggplot2::geom_vline(xintercept = if (abs) c(0, thr) else c(-thr, 0, thr), linetype = if (abs) c("solid", "dashed") else c("dashed", "solid", "dashed"),
                                 colour = "grey55", linewidth = 0.4)
  } else if (stat == "vr") g <- g + ggplot2::geom_vline(xintercept = c(0.5, 1, 2), linetype = c("dashed", "solid", "dashed"), colour = "grey55", linewidth = 0.4) +
    ggplot2::scale_x_log10()
  else g <- g + ggplot2::geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4)
  g + ggplot2::geom_point(size = 2.4) +
    ggplot2::scale_shape_manual(values = c(Unweighted = 1, Weighted = 16), name = NULL) +
    ggplot2::scale_colour_manual(values = c(Unweighted = "grey45", Weighted = "#1f5a99"), name = NULL) +
    ggplot2::labs(x = xl, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_line(colour = "grey92"), legend.position = "top")
}

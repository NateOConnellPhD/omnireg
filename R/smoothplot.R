# ---------------------------------------------------------------------------------------------
# Smooth terms on a grid: partial effects with intervals, derivatives, and their plots.
# A smooth's partial effect is its own contribution to the linear predictor (null-space columns
# included), centred by the identifiability constraint, with the joint (Bayesian) covariance of
# its coefficients (mgcv's Vp; Vc with unconditional = TRUE where the fit provides it).
# ---------------------------------------------------------------------------------------------

# design of smooth `lab` for new data, columns in the order of the fit's coefficient names
smooth_design <- function(fit, lab, nd, part = "cond") {
  cm <- smooth_coef_map(fit, lab, part)
  X <- smooth_rep_design(cm$s1, nd) %*% cm$P; colnames(X) <- cm$nm; X
}

# the same design on the fitting data (stored columns)
smooth_design_fit <- function(fit, lab) {
  si <- smooth_index(fit)[[lab]]
  cbind(fit$X[, si$fixnames, drop = FALSE], do.call(cbind, lapply(si$terms, function(i) fit$re_Xt[[i]])))
}

smooth_cov <- function(fit, unconditional = FALSE, part = "cond") {
  bsc <- beta_smooth_cov(fit, part)
  if (unconditional && part == "cond") {
    Vc <- tryCatch(smooth_vc(fit), error = function(e) NULL)
    if (is.null(Vc)) warning("no smoothing-parameter-corrected covariance for this fit; using the conditional one")
    else bsc$V <- Vc
  }
  bsc
}

# evaluation grid for one smooth: its variables over their ranges, by-variable at its level (or 1)
smooth_grid <- function(fit, s1, n, n2, too_far) {
  sm <- s1$sm; d <- fit$frame$data; vars <- sm$term
  if (length(vars) > 2 || inherits(sm, c("random.effect", "fs.interaction", "mrf.smooth"))) return(NULL)
  if (any(!vapply(vars, function(v) is.numeric(d[[v]]), NA))) return(NULL)
  rows <- if (sm$by != "NA" && !is.null(sm$by.level)) which(d[[sm$by]] == sm$by.level) else seq_len(nrow(d))
  if (length(vars) == 1) {
    r <- range(d[[vars]][rows]); g <- data.frame(seq(r[1], r[2], length.out = n)); names(g) <- vars
  } else {
    r1 <- range(d[[vars[1]]][rows]); r2 <- range(d[[vars[2]]][rows])
    g1 <- seq(r1[1], r1[2], length.out = n2); g2 <- seq(r2[1], r2[2], length.out = n2)
    g <- expand.grid(g1, g2); names(g) <- vars
    if (is.finite(too_far) && too_far > 0) {
      far <- sl_exclude_too_far(g[[1]], g[[2]], d[[vars[1]]][rows], d[[vars[2]]][rows], dist = too_far)
      g <- g[!far, , drop = FALSE]
    }
  }
  if (sm$by != "NA") g[[sm$by]] <- if (!is.null(sm$by.level)) factor(sm$by.level, levels = levels(factor(d[[sm$by]]))) else 1
  g
}

#' Smooth terms evaluated on a grid
#'
#' Partial effect of each smooth (its contribution to the linear predictor, centred by the
#' identifiability constraint) with pointwise intervals from the joint covariance of its
#' coefficients, null-space columns included.
#'
#' @param fit a model fitted by reg() with smooth terms
#' @param term smooth labels (as in \code{reg_smooths()}); default all one- and two-variable smooths
#' @param n grid points for one-variable smooths
#' @param n2 grid points per axis for two-variable smooths
#' @param level interval level
#' @param too_far for two-variable smooths, drop grid points farther than this from any observation
#'   (axes scaled to the unit square; 0 keeps every point)
#' @param unconditional use the covariance corrected for smoothing-parameter uncertainty (Wood, Pya
#'   and Saefken 2016) when the fit has it
#' @param part "cond" (model for the mean), "zi" (zero-inflation / hurdle model) or "disp" (dispersion
#'   model); the partial effects are on that part's linear-predictor scale
#' @return a data frame: smooth, the smooth's variables, by (level of a factor by-variable),
#'   estimate, std.error, conf.low, conf.high
#' @export
reg_smooth_estimates <- function(fit, term = NULL, n = 200, n2 = 60, level = 0.95, too_far = 0.1, unconditional = FALSE,
                                 part = c("cond", "zi", "disp")) {
  part <- match.arg(part)
  si <- smooth_index(fit, part); if (!length(si)) stop("the model has no smooth terms in this part")
  if (is.null(term)) term <- names(si)
  bad <- setdiff(term, names(si)); if (length(bad)) stop("not a smooth in the model: ", paste(bad, collapse = ", "))
  bsc <- smooth_cov(fit, unconditional, part); z <- stats::qnorm(1 - (1 - level) / 2)
  out <- lapply(term, function(lab) {
    s1 <- smooth_obj(fit, si[[lab]]$terms[1])
    g <- smooth_grid(fit, s1, n, n2, too_far); if (is.null(g)) return(NULL)
    Xs <- smooth_design(fit, lab, g, part); nm <- colnames(Xs)
    est <- drop(Xs %*% bsc$est[nm]); se <- sqrt(pmax(rowSums((Xs %*% bsc$V[nm, nm, drop = FALSE]) * Xs), 0))
    vars <- s1$sm$term
    data.frame(smooth = lab, g[vars], by = if (!is.null(s1$sm$by.level)) as.character(s1$sm$by.level) else NA_character_,
               estimate = est, std.error = se, conf.low = est - z * se, conf.high = est + z * se, check.names = FALSE, row.names = NULL)
  })
  out <- out[!vapply(out, is.null, NA)]
  if (!length(out)) stop("no smooth of one or two numeric variables to evaluate")
  res <- rbind_fill(out, c("smooth", "by", "estimate", "std.error", "conf.low", "conf.high"))
  attr(res, "level") <- level
  res
}

# stack data frames whose variable columns differ: every variable column, NA where a smooth lacks it
rbind_fill <- function(dl, fixed) {
  vars <- unique(unlist(lapply(dl, function(o) setdiff(names(o), fixed))))
  dl <- lapply(dl, function(o) { for (v in setdiff(vars, names(o))) o[[v]] <- NA_real_; o[c(fixed[1:2], vars, fixed[-(1:2)])] })
  res <- do.call(rbind, dl); rownames(res) <- NULL; res
}

#' Derivatives of one-variable smooths
#'
#' First or second derivatives of smooth partial effects by central finite differences of the
#' basis, with pointwise or simultaneous intervals. Simultaneous intervals use the quantile of the
#' maximum absolute standardized deviation over the grid, from draws of the coefficients' joint
#' normal distribution (Ruppert, Wand and Carroll 2003).
#'
#' @param fit a model fitted by reg() with smooth terms
#' @param term smooth labels; default every one-variable smooth
#' @param order 1 or 2
#' @param n grid points
#' @param level interval level
#' @param interval "pointwise" or "simultaneous"
#' @param nsim draws for simultaneous intervals
#' @param seed optional seed for those draws
#' @param unconditional use the smoothing-parameter-corrected covariance when available
#' @return a data frame: smooth, the variable, by, derivative, std.error, conf.low, conf.high
#' @export
reg_derivatives <- function(fit, term = NULL, order = 1, n = 200, level = 0.95, interval = c("pointwise", "simultaneous"),
                            nsim = 10000, seed = NULL, unconditional = FALSE) {
  interval <- match.arg(interval)
  if (!order %in% 1:2) stop("order must be 1 or 2")
  si <- smooth_index(fit); if (!length(si)) stop("the model has no smooth terms")
  one <- names(si)[vapply(names(si), function(lab) length(smooth_obj(fit, si[[lab]]$terms[1])$sm$term) == 1, NA)]
  if (is.null(term)) term <- one
  bad <- setdiff(term, one); if (length(bad)) stop("derivatives are for one-variable smooths: ", paste(bad, collapse = ", "))
  bsc <- smooth_cov(fit, unconditional)
  if (!is.null(seed)) { if (exists(".Random.seed", envir = globalenv())) { old <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", old, envir = globalenv())) }; set.seed(seed) }
  out <- lapply(term, function(lab) {
    s1 <- smooth_obj(fit, si[[lab]]$terms[1])
    g <- smooth_grid(fit, s1, n, n, 0); v <- s1$sm$term
    if (is.null(g) || !is.numeric(g[[v]])) return(NULL)
    h <- diff(range(g[[v]])) * if (order == 1) 1e-6 else 1e-4
    gp <- g; gm <- g; gp[[v]] <- g[[v]] + h; gm[[v]] <- g[[v]] - h
    Xd <- if (order == 1) (smooth_design(fit, lab, gp) - smooth_design(fit, lab, gm)) / (2 * h) else
      (smooth_design(fit, lab, gp) - 2 * smooth_design(fit, lab, g) + smooth_design(fit, lab, gm)) / h^2
    nm <- colnames(Xd); V <- bsc$V[nm, nm, drop = FALSE]
    est <- drop(Xd %*% bsc$est[nm]); se <- sqrt(pmax(rowSums((Xd %*% V) * Xd), 0))
    crit <- stats::qnorm(1 - (1 - level) / 2)
    if (interval == "simultaneous") {
      ev <- eigen((V + t(V)) / 2, symmetric = TRUE); R <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values))
      Z <- matrix(stats::rnorm(nsim * ncol(R)), ncol(R))
      dev <- abs((Xd %*% R) %*% Z) / pmax(se, 1e-300)
      crit <- stats::quantile(apply(dev, 2, max), level, names = FALSE)
    }
    data.frame(smooth = lab, g[v], by = if (!is.null(s1$sm$by.level)) as.character(s1$sm$by.level) else NA_character_,
               derivative = est, std.error = se, conf.low = est - crit * se, conf.high = est + crit * se, check.names = FALSE, row.names = NULL)
  })
  out <- out[!vapply(out, is.null, NA)]
  if (!length(out)) stop("no one-variable smooth to differentiate")
  res <- rbind_fill(out, c("smooth", "by", "derivative", "std.error", "conf.low", "conf.high"))
  attr(res, "level") <- level; attr(res, "interval") <- interval; attr(res, "order") <- order
  res
}

# one ggplot per smooth: line and band (one variable), filled contours (two variables)
smooth_plots <- function(fit, term = NULL, level = 0.95, residuals = FALSE, n = 200, n2 = 60, too_far = 0.1, unconditional = FALSE, rug = TRUE,
                         part = "cond") {
  si <- smooth_index(fit, part); if (!length(si)) stop("the model has no smooth terms in this part")
  if (is.null(term)) term <- names(si)
  edf <- tryCatch(smooth_edf(fit, part)$edf, error = function(e) NULL)
  d <- fit$frame$data
  wr <- if (residuals && part == "cond") tryCatch(resid_core(fit, "working"), error = function(e) NULL) else NULL
  plots <- list()
  for (lab in term) {
    es <- tryCatch(reg_smooth_estimates(fit, lab, n, n2, level, too_far, unconditional, part), error = function(e) NULL)
    if (is.null(es)) next
    s1 <- smooth_obj(fit, si[[lab]]$terms[1]); vars <- s1$sm$term
    ttl <- paste0(if (part != "cond") paste0(part, ": "), if (!is.null(edf)) sprintf("%s  (edf %.2f)", lab, edf[[lab]]) else lab)
    if (length(vars) == 1) {
      g <- ggplot2::ggplot(es, ggplot2::aes(x = .data[[vars]], y = .data$estimate)) +
        ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60")
      if (!is.null(wr)) {
        Xs <- smooth_design_fit(fit, lab); bsc <- beta_smooth_cov(fit)
        pr <- data.frame(x = d[[vars]], y = drop(Xs %*% bsc$est[colnames(Xs)]) + wr)
        if (!is.null(s1$sm$by.level)) pr <- pr[d[[s1$sm$by]] == s1$sm$by.level, , drop = FALSE]
        g <- g + ggplot2::geom_point(data = pr, ggplot2::aes(x = .data$x, y = .data$y), inherit.aes = FALSE, alpha = 0.25, size = 0.8)
      }
      g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), alpha = 0.2) +
        ggplot2::geom_line(linewidth = 0.8)
      if (rug) {
        rr <- if (!is.null(s1$sm$by.level)) d[d[[s1$sm$by]] == s1$sm$by.level, , drop = FALSE] else d
        if (nrow(rr) > 2000) rr <- rr[round(seq(1, nrow(rr), length.out = 2000)), , drop = FALSE]
        g <- g + ggplot2::geom_rug(data = rr, ggplot2::aes(x = .data[[vars]]), inherit.aes = FALSE, alpha = 0.3, sides = "b")
      }
      g <- g + ggplot2::labs(x = vars, y = sprintf("Partial effect (%g%% CI)", 100 * level), title = ttl) + reg_theme()
    } else {
      g <- ggplot2::ggplot(es, ggplot2::aes(x = .data[[vars[1]]], y = .data[[vars[2]]])) +
        ggplot2::geom_raster(ggplot2::aes(fill = .data$estimate), interpolate = TRUE) +
        ggplot2::geom_contour(ggplot2::aes(z = .data$estimate), colour = "grey20", linewidth = 0.3, bins = 10) +
        ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "grey97", high = "#B2182B", midpoint = 0, name = "Partial\neffect") +
        ggplot2::labs(x = vars[1], y = vars[2], title = ttl) + ggplot2::coord_cartesian(expand = FALSE) + reg_theme() +
        ggplot2::theme(legend.position = "right")
      if (rug) {
        rr <- if (!is.null(s1$sm$by.level)) d[d[[s1$sm$by]] == s1$sm$by.level, , drop = FALSE] else d
        if (nrow(rr) > 2000) rr <- rr[round(seq(1, nrow(rr), length.out = 2000)), , drop = FALSE]
        g <- g + ggplot2::geom_point(data = rr, ggplot2::aes(x = .data[[vars[1]]], y = .data[[vars[2]]]), inherit.aes = FALSE, size = 0.3, alpha = 0.3)
      }
    }
    plots[[lab]] <- g
  }
  if (!length(plots)) stop("no smooth of one or two numeric variables to plot")
  if (length(plots) == 1) return(plots[[1]])
  class(plots) <- "reg_plots"
  plots
}

# plot of derivatives
deriv_plot <- function(fit, term = NULL, order = 1, level = 0.95, interval = "pointwise", ...) {
  dv <- reg_derivatives(fit, term, order = order, level = level, interval = interval, ...)
  dl <- split(dv, factor(dv$smooth, unique(dv$smooth)))
  plots <- lapply(dl, function(o) { v <- smooth_obj(fit, smooth_index(fit)[[o$smooth[1]]]$terms[1])$sm$term
    ggplot2::ggplot(o, ggplot2::aes(x = .data[[v]], y = .data$derivative)) + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), alpha = 0.2) + ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::labs(x = v, y = sprintf("%s derivative (%g%% %s CI)", if (order == 1) "First" else "Second", 100 * level, interval), title = o$smooth[1]) + reg_theme() })
  if (length(plots) == 1) return(plots[[1]])
  class(plots) <- "reg_plots"
  plots
}

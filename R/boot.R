# ---------------------------------------------------------------------------------------------
# The bootstrap of any model reg() fits, of any quantity computed from a fit (contrasts, marginal
# effects, predictions, AUC, R-squared, survival, mediation effects, ...), or of any analysis of a data
# frame. Resampling by rows (case), by clusters, from the fitted model (parametric), from the residuals,
# or by wild weights (also by cluster); percentile, BCa, basic and normal intervals and bootstrap p values.
# Replicates run in chunks of fixed size with their own seeds, in parallel under a future plan, so the
# results depend on the seed and not on the number of workers.
# ---------------------------------------------------------------------------------------------

# the stream of one chunk of replicates: the same generator in the session and in future's workers (which run
# L'Ecuyer-CMRG), so that results depend on the seed and not on where the chunk runs; the caller's generator kinds
# are restored afterwards
sim_seed <- function(seed, envir = parent.frame()) {
  old <- RNGkind()
  do.call(on.exit, list(substitute(do.call(RNGkind, as.list(OLD)), list(OLD = old)), add = TRUE), envir = envir)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
}

# fixed effects, thresholds, random-effect SDs and correlations, and the residual SD of a fit
boot_default_stat <- function(fit) {
  out <- fit$beta; if (is.null(out)) out <- stats::coef(fit)
  out <- stats::setNames(as.numeric(out), names(out))
  if (length(fit$thresholds)) out <- c(out, stats::setNames(as.numeric(fit$thresholds), paste0("threshold(", names(fit$thresholds) %||% seq_along(fit$thresholds), ")")))
  vc <- fit$varcor
  if (is.list(vc)) for (g in names(vc)) { S <- vc[[g]]; if (!is.matrix(S)) next
    sd <- sqrt(pmax(diag(S), 0)); names(sd) <- paste0("sd(", g, ": ", colnames(S), ")"); out <- c(out, sd)
    if (nrow(S) > 1) { R <- S / outer(pmax(sd, 1e-300), pmax(sd, 1e-300)); nm <- outer(colnames(S), colnames(S), function(a, b) paste(b, a, sep = ","))
      cr <- R[lower.tri(R)]; names(cr) <- paste0("cor(", g, ": ", nm[lower.tri(nm)], ")"); out <- c(out, cr) } }
  if (isTRUE(fit$family$code == 0) && !identical(fit$type, "gee") && isTRUE(is.finite(fit$sigma))) out <- c(out, sigma = fit$sigma)
  out
}

# the rows a fit was estimated from (its model frame's rows of the original data)
boot_data_of <- function(fit) {
  if (!is.null(fit$frame$data_orig)) return(fit$frame$data_orig[fit$frame$rows, , drop = FALSE])
  if (!is.null(fit$call$data)) return(as.data.frame(eval(fit$call$data, fit$frame$env %||% globalenv())))
  stop("reg_boot(): cannot find the data the model was fitted to")
}

# grouping variables of a fit's random-effects terms (and the GEE id)
boot_group_vars <- function(fit) {
  v <- unique(unlist(lapply(fit$re, function(r) if (!is.null(r$group) && r$kind %in% c("term")) all.vars(str2lang(r$group)))))
  if (identical(fit$type, "gee") && is.name(fit$call$id)) v <- unique(c(as.character(fit$call$id), v))
  v
}
# is variable a nested in b (every level of a within one level of b)?
boot_nested_in <- function(a, b) { if (identical(as.character(a), as.character(b))) return(TRUE); all(tapply(as.character(b), as.character(a), function(z) length(unique(z))) == 1L) }

# the cluster variable: the one given, else the GEE id, else the random-effects grouping variable in which the others
# are nested (the one with the fewest levels when none is)
boot_cluster <- function(fit, d, cluster) {
  if (!is.null(cluster)) { if (!cluster %in% names(d)) stop("reg_boot(): cluster '", cluster, "' is not a column of the data"); return(cluster) }
  gv <- intersect(boot_group_vars(fit), names(d)); if (!length(gv)) return(NULL)
  if (identical(fit$type, "gee") && is.name(fit$call$id)) return(as.character(fit$call$id))
  top <- gv[vapply(gv, function(v) all(vapply(gv, function(w) boot_nested_in(d[[w]], d[[v]]), NA)), NA)]
  if (length(top)) return(top[which.min(vapply(top, function(v) length(unique(d[[v]])), 0))])
  gv[which.min(vapply(gv, function(v) length(unique(d[[v]])), 0))]
}

# resampled data: whole clusters, each copy of a cluster (and of the grouping variables nested in it) relabeled so
# that it enters the refit as a cluster of its own; crossed grouping variables keep their labels
boot_take_clusters <- function(d, rowlist, sel, relabel) {
  idx <- unlist(rowlist[sel], use.names = FALSE); cp <- rep(seq_along(sel), lengths(rowlist[sel]))
  nd <- d[idx, , drop = FALSE]
  for (v in relabel) { lab <- paste0(as.character(nd[[v]]), "#", cp); nd[[v]] <- if (is.factor(d[[v]])) factor(lab, levels = unique(lab)) else lab }
  rownames(nd) <- NULL; nd
}

boot_weights <- function(k, kind) switch(kind,
  rademacher = sample(c(-1, 1), k, TRUE),
  mammen = { s5 <- sqrt(5); ifelse(stats::runif(k) < (s5 + 1) / (2 * s5), -(s5 - 1) / 2, (s5 + 1) / 2) },
  webb = sample(c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5)), k, TRUE))

# count the warnings of a refit (not shown), keep its value; failures give NULL
boot_try <- function(expr, env) {
  tryCatch(withCallingHandlers(expr, warning = function(c) { env$warned <- TRUE; invokeRestart("muffleWarning") }), error = function(e) NULL)
}

#' Bootstrap any model, any quantity computed from it, or any analysis
#'
#' Resamples, refits and recomputes, giving bootstrap standard errors, bias, confidence intervals and p values for
#' any statistic. `x` is a model fitted by [reg()] (any family or model type: linear, generalized, mixed, ordinal,
#' multinomial, GEE, Cox and other survival models, quantile, robust, ...), whose call is refitted to each bootstrap
#' sample; or a data frame, with `statistic` the whole analysis from the data to the numbers of interest.
#'
#' The statistic is any function of the refitted model returning a numeric vector (named, ideally): estimated
#' marginal means or contrasts from [effects.regfit()], marginal effects, predictions at given covariate values, the AUC,
#' R-squared, an ICC, survival or RMST at a time point, mediation effects, a ratio of two coefficients, and so on.
#' A function of two arguments gets the refit and the resampled data. The default is the fixed effects, the
#' thresholds of ordinal models, the random-effect standard deviations and correlations, and the residual SD.
#'
#' Resampling (`type`):
#' * `"case"`: rows with replacement (Efron 1979). The default for models without random effects or clusters.
#' * `"cluster"`: whole clusters with replacement (Davison and Hinkley 1997, section 3.8; Field and Welsh 2007), each
#'   copy of a cluster, and of grouping variables nested in it, relabeled so that it is a cluster of its own in the
#'   refit. The default for mixed models (the cluster is the grouping variable in which the others are nested; crossed
#'   grouping variables keep their labels) and GEE (the id); `cluster` names another.
#' * `"parametric"`: responses simulated from the fitted model (new random effects each time), refitted with the same
#'   design (as lme4's bootMer). Mixed models with the default statistic refit through the engine directly.
#' * `"residual"`: linear models; fitted values plus resampled leverage-adjusted, centered residuals (Davison and
#'   Hinkley 1997, algorithm 6.3).
#' * `"wild"`: linear models; fitted values plus residuals times random weights (Rademacher, Mammen or Webb), with the
#'   residuals scaled by 1 / sqrt(1 - h) (Davidson and Flachaire 2008); with `cluster`, one weight per cluster and the
#'   raw residuals (the wild cluster bootstrap of Cameron, Gelbach and Miller 2008), for few or unequal clusters.
#'
#' Intervals (`ci`): `"percentile"`; `"bca"` (bias-corrected and accelerated, Efron 1987, with the acceleration from
#' the jackknife over the resampling units, grouped into 300 blocks when there are more); `"basic"`; `"normal"`
#' (bias-corrected, with the bootstrap SE). The p value of each term is the two-sided symmetric bootstrap p value for
#' the null value `null`, from the bootstrap distribution centered at the estimate (Davison and Hinkley 1997, section
#' 4.4): one plus the number of replicates with |t* - t| >= |t - null|, over B + 1.
#'
#' Replicates run in chunks with their own seeds, in parallel under the current future::plan() when future.apply is
#' installed; the results depend on `seed`, not on the number of workers. Refits that fail are dropped and counted;
#' refits with warnings are counted. Variables used in the model's call (weights, offsets) must be columns of the
#' data, so that they are resampled with it.
#' @param fit a model fitted by reg(), or a data frame
#' @param B number of bootstrap replicates
#' @param seed random seed
#' @param level confidence level
#' @param FUN optional function of list(beta, sigma, varcor) of each refit (fast with the parametric bootstrap of
#'   mixed models); use `statistic` for anything else
#' @param type resampling: "case", "cluster", "parametric", "residual" or "wild" (default: "cluster" for mixed models
#'   and GEE, "case" otherwise)
#' @param statistic function of the refit (or of the refit and its data; of the data when `fit` is a data frame)
#'   returning a numeric vector
#' @param ci interval type: "percentile", "bca", "basic" or "normal"
#' @param cluster name of the cluster variable for "cluster" and "wild" resampling
#' @param weights wild bootstrap weights: "rademacher", "mammen" or "webb"
#' @param null null value(s) for the p values (one per statistic, or one for all)
#' @param parallel use future.apply under the current plan when it is installed
#' @return an object of class "reg_boot": `ci` (term, estimate, boot.se, bias, conf.low, conf.high, p.value),
#'   `replicates` (B x statistics; failed refits are NA rows), `estimate`, and the settings
#' @examples
#' set.seed(1)
#' d <- data.frame(g = factor(rep(1:20, each = 6)), trt = rep(c("a", "b"), 60), x = rnorm(120))
#' d$y <- rnorm(20)[d$g] + 0.5 * (d$trt == "b") + d$x + rnorm(120)
#' f <- reg(y ~ trt + x + (1 | g), d)
#' reg_boot(f, B = 200, seed = 1)                          # clusters resampled
#' # any quantity: the contrast of the two arms
#' reg_boot(f, B = 200, seed = 1, ci = "bca",
#'          statistic = function(m) effects(m, ~ trt, adjust = "none")$contrasts$estimate)
#' # any analysis of the data
#' reg_boot(d, B = 200, seed = 1, cluster = "g",
#'          statistic = function(dd) diff(tapply(dd$y, dd$trt, median)))
#' @export
reg_boot <- function(fit, B = 500, seed = NULL, level = 0.95, FUN = NULL, type = NULL, statistic = NULL,
                     ci = c("percentile", "bca", "basic", "normal"), cluster = NULL, weights = c("rademacher", "mammen", "webb"),
                     null = 0, parallel = TRUE) {
  ci <- match.arg(ci); wkind <- match.arg(weights)
  obj <- fit
  data_mode <- is.data.frame(obj) && !inherits(obj, "regfit")
  if (data_mode && is.null(statistic)) stop("reg_boot(): with a data frame, give statistic = a function of the data")
  if (!data_mode && identical(obj$type, "bayes")) stop("reg_boot(): Bayesian fits have posterior draws; bootstrap the likelihood fit instead")
  fit <- if (data_mode) NULL else obj
  d <- if (data_mode) as.data.frame(obj) else boot_data_of(fit)
  if (is.null(type)) type <- if (!is.null(cluster) || (!data_mode && length(boot_group_vars(fit)))) "cluster" else "case"
  type <- match.arg(type, c("case", "cluster", "parametric", "residual", "wild"))
  if (data_mode && type %in% c("parametric", "residual", "wild")) stop("reg_boot(): '", type, "' resampling needs a fitted model")
  is_lm <- !data_mode && identical(fit$type, "lm") && isTRUE(fit$family$code == 0)
  if (type %in% c("residual", "wild") && !is_lm) stop("reg_boot(): '", type, "' resampling is for linear models without random effects")
  if (type == "residual" && !is.null(fit$weights) && length(unique(fit$weights)) > 1) stop("reg_boot(): residual resampling needs an unweighted linear model; use type = \"wild\" or \"case\"")
  if (type == "parametric" && fit$type %in% c("gee", "cox", "rq", "lqmm")) stop("reg_boot(): no parametric bootstrap for this model type (it has no fully specified likelihood to simulate from); use type = \"case\" or \"cluster\"")
  if (!is.null(seed)) set.seed(seed)
  # the cluster: resampled by "cluster", weighted by "wild" when given, and the jackknife unit of the BCa acceleration
  cl_var <- if (data_mode) cluster else if (type == "cluster" || (type == "parametric" && (!is.null(cluster) || length(boot_group_vars(fit))))) boot_cluster(fit, d, cluster)
            else if (type == "wild" && !is.null(cluster)) boot_cluster(fit, d, cluster) else NULL
  if (type == "cluster" && is.null(cl_var)) stop("reg_boot(): cluster resampling needs cluster = the name of the cluster variable")
  nargs_stat <- if (is.function(statistic)) length(formals(statistic)) else 0L
  stat_of <- function(f, dd) {
    if (data_mode) return(statistic(dd))
    if (!is.null(statistic)) return(if (nargs_stat >= 2) statistic(f, dd) else statistic(f))
    if (!is.null(FUN)) return(FUN(list(beta = f$beta, sigma = f$sigma, varcor = f$varcor)))
    boot_default_stat(f)
  }
  refit_on <- function(dd) if (data_mode) NULL else stats::update(fit, data = dd)
  t0 <- stat_of(fit, d); if (!is.numeric(t0) || !length(t0)) stop("reg_boot(): the statistic must return a numeric vector")
  nm <- names(t0); if (is.null(nm) || anyNA(nm) || any(!nzchar(nm))) nm <- paste0("t", seq_along(t0))
  # pieces for each resampling scheme
  rowlist <- NULL; relabel <- character(0)
  if (!is.null(cl_var)) {
    cv <- d[[cl_var]]; rowlist <- split(seq_len(nrow(d)), factor(as.character(cv), levels = unique(as.character(cv))))
    relabel <- cl_var
    if (!data_mode && type == "cluster") { gv <- setdiff(intersect(boot_group_vars(fit), names(d)), cl_var)
      relabel <- c(relabel, gv[vapply(gv, function(v) boot_nested_in(d[[v]], cv), NA)]) }
  }
  if (type %in% c("residual", "wild")) {
    yv <- as.numeric(fit$y); mu <- as.numeric(fit$fitted); r <- yv - mu
    w <- if (is.null(fit$weights)) rep(1, length(yv)) else fit$weights
    Q <- qr.Q(qr(fit$X * sqrt(w))); h <- pmin(rowSums(Q^2), 1 - 1e-8)
    radj <- r / sqrt(1 - h); radj_c <- radj - mean(radj)
    clid <- if (!is.null(cl_var)) match(as.character(d[[cl_var]]), unique(as.character(d[[cl_var]]))) else NULL
  }
  fast_par <- type == "parametric" && is.null(statistic) && fit$type %in% c("lmm", "glmm") && !is.null(fit$eng)
  if (type == "parametric" && !fast_par && !refit_fast_ok(fit)) { lhs <- power_lhs(fit, d)
    sim_formula <- fit$formula; sim_formula[[2]] <- if (lhs$kind == "cbind") call("cbind", as.name(".ysim"), str2lang(".mtrials - .ysim")) else as.name(".ysim")
    if (lhs$kind == "cbind") d$.mtrials <- fit$trials }
  par_summ <- function(rf) {
    vc <- list()
    for (i in seq_along(fit$re)) { r <- fit$re[[i]]; kk <- ncol(fit$re_Xt[[i]]); nt <- kk * (kk + 1) / 2
      th <- rf$theta[fit$map$toff[i] + seq_len(nt)]
      if (r$kind == "term") { Tm <- matrix(0, kk, kk); Tm[lower.tri(Tm, diag = TRUE)] <- th; S <- rf$sigma^2 * tcrossprod(Tm)
        dimnames(S) <- dimnames(fit$varcor[[r$group]]); vc[[r$group]] <- S } }
    if (!is.null(FUN)) return(FUN(list(beta = rf$beta, sigma = rf$sigma, varcor = vc)))
    boot_default_stat(list(beta = rf$beta, thresholds = NULL, varcor = vc, sigma = rf$sigma, family = fit$family, type = fit$type))
  }
  one <- function(env) {               # one replicate in the current random stream
    switch(type,
      case = { dd <- d[sample.int(nrow(d), nrow(d), TRUE), , drop = FALSE]; rownames(dd) <- NULL
        f <- boot_try(refit_on(dd), env); if (is.null(f) && !data_mode) NULL else boot_try(stat_of(f, dd), env) },
      cluster = { sel <- sample.int(length(rowlist), length(rowlist), TRUE); dd <- boot_take_clusters(d, rowlist, sel, relabel)
        f <- boot_try(refit_on(dd), env); if (is.null(f) && !data_mode) NULL else boot_try(stat_of(f, dd), env) },
      residual = { ys <- mu + sample(radj_c, length(mu), TRUE); f <- boot_try(refit_fast(fit, ys), env); if (is.null(f)) NULL else boot_try(stat_of(f, d), env) },
      wild = { v <- if (is.null(clid)) boot_weights(length(mu), wkind) else boot_weights(max(clid), wkind)[clid]
        ys <- mu + (if (is.null(clid)) radj else r) * v; f <- boot_try(refit_fast(fit, ys), env); if (is.null(f)) NULL else boot_try(stat_of(f, d), env) },
      parametric = {
        ys <- stats::simulate(fit, 1)[[1]]
        if (fast_par) { rf <- boot_try(refit_y(fit, ys, ptr = env$ptr), env); if (is.null(rf)) NULL else par_summ(rf) }
        else if (refit_fast_ok(fit)) { f <- boot_try(refit_fast(fit, ys), env); if (is.null(f)) NULL else boot_try(stat_of(f, d), env) }
        else { dd <- d; dd$.ysim <- if (is.matrix(ys)) ys[, 1] else ys; f <- boot_try(stats::update(fit, formula = sim_formula, data = dd), env)
          if (is.null(f)) NULL else boot_try(stat_of(f, dd), env) } })
  }
  csize <- max(1L, min(25L, ceiling(B / 8)))
  chunks <- split(seq_len(B), ceiling(seq_len(B) / csize))
  seeds <- sample.int(.Machine$integer.max, length(chunks))
  run_chunk <- function(ci_) {
    sim_seed(seeds[ci_]); env <- new.env(); env$nwarn <- 0L
    env$ptr <- if (fast_par && is.null(fit$rs)) engine_new(fit$eng) else NULL
    vals <- lapply(chunks[[ci_]], function(i) { env$warned <- FALSE; v <- one(env); env$nwarn <- env$nwarn + env$warned
      if (is.null(v) || length(v) != length(t0) || !is.numeric(v)) NULL else as.numeric(v) })
    list(vals = vals, nwarn = env$nwarn)
  }
  use_future <- parallel && length(chunks) > 1 && requireNamespace("future.apply", quietly = TRUE) && future::nbrOfWorkers() > 1
  res <- if (use_future) future.apply::future_lapply(seq_along(chunks), run_chunk, future.seed = TRUE, future.packages = "omnireg")
         else lapply(seq_along(chunks), run_chunk)
  vals <- unlist(lapply(res, `[[`, "vals"), recursive = FALSE); nwarn <- sum(vapply(res, `[[`, 0L, "nwarn"))
  ok <- !vapply(vals, is.null, NA)
  Rmat <- matrix(NA_real_, B, length(t0), dimnames = list(NULL, nm))
  if (any(ok)) Rmat[ok, ] <- do.call(rbind, vals[ok])
  units <- if (!is.null(rowlist)) length(rowlist) else nrow(d)
  out <- structure(list(estimate = stats::setNames(as.numeric(t0), nm), replicates = Rmat, n_ok = sum(ok), B = B, n_warn = nwarn,
                        level = level, type = type, ci_type = ci, cluster = cl_var, units = units, null = null, weights = if (type == "wild") wkind,
                        jack = NULL),
                   class = "reg_boot")
  if (ci == "bca") {
    jk <- boot_jackknife(fit, d, data_mode, rowlist, stat_of, refit_on, length(t0), seed)
    out$jack <- jk
  }
  out$ci <- boot_ci_table(out, ci, level)
  out
}

# jackknife values of the statistic over the resampling units (rows, or clusters), grouped into 300 blocks when
# there are more units; their spread gives the BCa acceleration
boot_jackknife <- function(fit, d, data_mode, rowlist, stat_of, refit_on, p, seed) {
  units <- if (!is.null(rowlist)) rowlist else as.list(seq_len(nrow(d)))
  m <- length(units)
  if (m > 300) { if (!is.null(seed)) set.seed(seed + 1L); grp <- sample(rep_len(seq_len(300), m)); units <- lapply(split(units, grp), unlist, use.names = FALSE) }
  env <- new.env()
  vals <- lapply(units, function(rows) { dd <- d[-rows, , drop = FALSE]; rownames(dd) <- NULL
    f <- boot_try(refit_on(dd), env); if (is.null(f) && !data_mode) return(rep(NA_real_, p)); v <- boot_try(stat_of(f, dd), env)
    if (is.null(v) || length(v) != p) rep(NA_real_, p) else as.numeric(v) })
  J <- do.call(rbind, vals); list(values = J, grouped = m > 300, units = m)
}

boot_ci_table <- function(b, ci, level) {
  B <- b$replicates; t0 <- b$estimate; a <- (1 - level) / 2; z <- stats::qnorm(1 - a)
  # quantiles at (B + 1) p (type 6), the convention of Davison and Hinkley (1997, section 5.2)
  q <- function(v, p) stats::quantile(v, p, na.rm = TRUE, names = FALSE, type = 6)
  nullv <- rep_len(b$null, length(t0))
  rows <- lapply(seq_along(t0), function(j) {
    v <- B[, j]; v <- v[is.finite(v)]; th <- t0[j]
    se <- if (length(v) > 1) stats::sd(v) else NA_real_; bias <- if (length(v)) mean(v) - th else NA_real_
    lim <- if (length(v) < 2) c(NA, NA) else switch(ci,
      percentile = c(q(v, a), q(v, 1 - a)),
      basic = c(2 * th - q(v, 1 - a), 2 * th - q(v, a)),
      normal = c(th - bias - z * se, th - bias + z * se),
      bca = { z0 <- stats::qnorm((sum(v < th) + 0.5 * sum(v == th)) / length(v))
        L <- if (is.null(b$jack)) NULL else { jj <- b$jack$values[, j]; jj <- jj[is.finite(jj)]; mean(jj) - jj }
        acc <- if (length(L) > 2 && sum(L^2) > 0) sum(L^3) / (6 * sum(L^2)^1.5) else 0
        al <- stats::pnorm(z0 + (z0 + c(-z, z)) / (1 - acc * (z0 + c(-z, z))))
        if (!all(is.finite(al))) c(NA, NA) else c(q(v, al[1]), q(v, al[2])) })
    pv <- if (length(v)) (1 + sum(abs(v - th) >= abs(th - nullv[j]))) / (length(v) + 1) else NA_real_
    data.frame(term = names(t0)[j], estimate = th, boot.se = se, bias = bias, conf.low = lim[1], conf.high = lim[2], p.value = pv)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

#' @export
print.reg_boot <- function(x, digits = 4, ...) {
  lab <- switch(x$type, case = "rows resampled", cluster = sprintf("%d clusters of %s resampled", x$units, x$cluster),
                parametric = "responses simulated from the fit", residual = "residuals resampled",
                wild = sprintf("wild, %s weights%s", x$weights, if (is.null(x$cluster)) "" else sprintf(" by %s", x$cluster)))
  cat(sprintf("Bootstrap (%s): %d of %d refits succeeded%s; %g%% %s intervals\n", lab, x$n_ok, x$B,
              if (x$n_warn) sprintf(" (%d with warnings)", x$n_warn) else "", 100 * x$level, x$ci_type))
  if (identical(x$ci_type, "bca") && isTRUE(x$jack$grouped)) cat(sprintf("BCa acceleration from the jackknife over %d units in 300 blocks\n", x$jack$units))
  y <- x$ci; for (v in c("estimate", "boot.se", "bias", "conf.low", "conf.high")) y[[v]] <- signif(y[[v]], digits)
  y$p.value <- fmt_pval(y$p.value, 3)
  print(y, row.names = FALSE)
  invisible(x)
}

#' Intervals of a bootstrap
#'
#' @param object a reg_boot object
#' @param parm statistics (names or positions)
#' @param level confidence level
#' @param type interval type; "bca" needs the jackknife, so a bootstrap run with ci = "bca"
#' @param ... unused
#' @export
confint.reg_boot <- function(object, parm, level = object$level, type = object$ci_type, ...) {
  type <- match.arg(type, c("percentile", "bca", "basic", "normal"))
  if (type == "bca" && is.null(object$jack)) stop("BCa intervals need the jackknife: run reg_boot(..., ci = \"bca\")")
  tab <- boot_ci_table(object, type, level)
  out <- cbind(tab$conf.low, tab$conf.high); rownames(out) <- tab$term
  colnames(out) <- sprintf("%.1f %%", 100 * c((1 - level) / 2, 1 - (1 - level) / 2))
  if (!missing(parm)) out <- out[parm, , drop = FALSE]
  out
}

#' @export
plot.reg_boot <- function(x, parm = NULL, ...) {
  B <- x$replicates; if (!is.null(parm)) B <- B[, parm, drop = FALSE]
  d <- data.frame(term = factor(rep(colnames(B), each = nrow(B)), levels = colnames(B)), value = as.vector(B))
  d <- d[is.finite(d$value), ]
  ct <- x$ci[x$ci$term %in% colnames(B), ]; ct$term <- factor(ct$term, levels = colnames(B))
  ggplot2::ggplot(d, ggplot2::aes(.data$value)) +
    ggplot2::geom_histogram(bins = 40, fill = "#4C72B0", colour = "white", linewidth = 0.2) +
    ggplot2::geom_vline(data = ct, ggplot2::aes(xintercept = .data$estimate), colour = "#1F3A5F", linewidth = 0.7) +
    ggplot2::geom_vline(data = ct, ggplot2::aes(xintercept = .data$conf.low), linetype = "dashed", colour = "#C44E52") +
    ggplot2::geom_vline(data = ct, ggplot2::aes(xintercept = .data$conf.high), linetype = "dashed", colour = "#C44E52") +
    ggplot2::facet_wrap(~ term, scales = "free") +
    ggplot2::labs(x = "Bootstrap replicate", y = "Count", title = sprintf("Bootstrap distributions (%d replicates)", x$n_ok),
                  subtitle = sprintf("Solid: estimate; dashed: %g%% %s interval", 100 * x$level, x$ci_type)) + reg_theme()
}

# tidy() of a bootstrap: its interval table
tidy.reg_boot <- function(x, ...) x$ci

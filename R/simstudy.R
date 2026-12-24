# ---------------------------------------------------------------------------------------------
# Simulation studies, simulation power and sample size. One engine runs a data generator and an analysis over a
# grid of conditions and replicates, in chunks of fixed size with their own seeds (in parallel under a future plan;
# results depend on the seed, not on the workers). On it: reg_simstudy() (bias, empirical and model SEs, MSE,
# coverage, rejection rates with Monte Carlo SEs, Morris, White and Crowther 2019), reg_power_sim() (power over any
# grid of design parameters, at any alpha) and reg_sample_size() (the sample size, cluster count, cluster size or
# effect that gives a target power, by adaptive simulation).
# ---------------------------------------------------------------------------------------------

sim_grid <- function(g) {
  if (is.null(g)) return(data.frame(row.names = 1L))
  if (is.data.frame(g)) { rownames(g) <- NULL; return(g) }
  if (!is.list(g) || is.null(names(g)) || any(!nzchar(names(g)))) stop("conditions/grid: a data frame or a named list of values")
  expand.grid(g, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
}

# rows of estimates from what an analysis returns: a fit, a named list of fits, a data frame or a named vector; the
# columns method, term, estimate, std.error, conf.low, conf.high, p.value (NA where the analysis gives none)
sim_cols <- c("estimate", "std.error", "conf.low", "conf.high", "p.value")
sim_extract <- function(out, level) {
  std <- function(x, m) {
    k <- length(x$estimate)
    r <- list(method = rep(m, k), term = if (is.null(x$term)) (if (k == 1) "estimate" else paste0("t", seq_len(k))) else as.character(x$term))
    for (v in sim_cols) r[[v]] <- if (is.null(x[[v]])) rep(NA_real_, k) else as.numeric(x[[v]])
    r
  }
  one <- function(o, m) {
    if (is.data.frame(o)) { if (!"estimate" %in% names(o)) stop("the analysis's data frame needs an estimate column")
      return(std(o, if (!is.null(o$method)) as.character(o$method) else m)) }
    if (inherits(o, "regfit")) return(std(coef_table(o, level = level), m))
    if (is.numeric(o) && !is.matrix(o)) return(std(list(term = names(o), estimate = unname(o)), m))
    b <- tryCatch(stats::coef(o), error = function(e) NULL); V <- tryCatch(stats::vcov(o), error = function(e) NULL)
    if (is.null(b)) stop("cannot extract estimates from the analysis's result of class ", class(o)[1])
    se <- if (is.null(V)) NA_real_ else sqrt(pmax(diag(as.matrix(V)), 0)); z <- stats::qnorm(1 - (1 - level) / 2)
    std(list(term = names(b), estimate = b, std.error = se, conf.low = b - z * se, conf.high = b + z * se, p.value = 2 * stats::pnorm(-abs(b / se))), m)
  }
  multi <- is.list(out) && !is.data.frame(out) && !inherits(out, c("regfit", "lm", "glm")) && !is.null(names(out)) && length(out) &&
    all(vapply(out, function(o) inherits(o, "regfit") || is.data.frame(o) || is.numeric(o) || !is.null(tryCatch(stats::coef(o), error = function(e) NULL)), NA))
  r <- if (multi) { rs <- Map(one, out, names(out)); lapply(stats::setNames(names(rs[[1]]), names(rs[[1]])), function(v) unlist(lapply(rs, `[[`, v), use.names = FALSE)) }
       else one(out, "")
  sim_df(r)
}

# the engine: for each condition and chunk of replicates, generate(p) then analyze(data, p, state) -> rows; the
# state environment lives for one chunk (refits reuse it)
sim_engine <- function(grid, nsim, generate, analyze, seed, parallel, packages = NULL, csize = 25L) {
  if (!is.null(seed)) set.seed(seed)
  nchunk <- ceiling(nsim / csize)
  tasks <- expand.grid(cond = seq_len(nrow(grid)), chunk = seq_len(nchunk))
  seeds <- sample.int(.Machine$integer.max, nrow(tasks))
  run <- function(k) {
    sim_seed(seeds[k]); i <- tasks$cond[k]; c0 <- tasks$chunk[k]
    reps <- ((c0 - 1) * csize + 1):min(nsim, c0 * csize)
    p <- as.list(grid[i, , drop = FALSE]); state <- new.env()
    na_row <- function(r, tt, msg, warned) list(method = NA_character_, term = NA_character_, estimate = NA_real_, std.error = NA_real_,
                                                conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_, .cond = i, .rep = r, .time = tt,
                                                .warning = warned, .error = msg)
    rows <- lapply(reps, function(r) {
      warned <- FALSE; msg <- NA_character_
      t0 <- proc.time()[[3]]
      res <- tryCatch(withCallingHandlers({ dat <- generate(p); analyze(dat, p, state) },
                                          warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") }),
                      error = function(e) { msg <<- conditionMessage(e); NULL })
      tt <- proc.time()[[3]] - t0
      if (is.null(res) || !length(res$estimate)) return(sim_df(na_row(r, tt, if (is.na(msg)) "the analysis returned no estimates" else msg, warned)))
      k <- length(res$estimate)
      res <- unclass(res)[c("method", "term", "estimate", "std.error", "conf.low", "conf.high", "p.value")]
      res$method <- as.character(res$method); res$term <- as.character(res$term)
      for (v in c("estimate", "std.error", "conf.low", "conf.high", "p.value")) res[[v]] <- as.numeric(res[[v]])
      res$.cond <- rep(i, k); res$.rep <- rep(r, k); res$.time <- rep(tt, k); res$.warning <- rep(warned, k); res$.error <- rep(NA_character_, k)
      sim_df(res)
    })
    rbind_fast(rows)
  }
  use_future <- parallel && nrow(tasks) > 1 && requireNamespace("future.apply", quietly = TRUE) && future::nbrOfWorkers() > 1
  out <- if (use_future) future.apply::future_lapply(seq_len(nrow(tasks)), run, future.seed = TRUE, future.packages = unique(c("omnireg", packages)))
         else lapply(seq_len(nrow(tasks)), run)
  res <- rbind_fast(out)
  o <- order(res$.cond, res$.rep)
  if (is.unsorted(o)) res <- sim_df(lapply(unclass(res), `[`, o))
  res
}

#' Simulation study
#'
#' Runs a simulation study: for each condition of `conditions` and each of `nsim` replicates, `generate` draws a
#' data set and `analyze` estimates; `summary()` gives the performance of every estimator (bias, empirical and model
#' SEs, MSE, coverage, rejection rate) with Monte Carlo SEs, and `plot()` draws any of them against the conditions.
#'
#' `generate(p)` gets the condition as a list (`p$n`, `p$icc`, ...) and returns a data set; [reg_design()] and
#' [reg_simdata()] build one from a model. `analyze(data, p)` returns a fit from [reg()] (its fixed effects are taken,
#' with model SEs, intervals and p values), a named list of fits or results (the names label the methods compared),
#' a data frame with columns `estimate` and optionally `term`, `std.error`, `conf.low`, `conf.high`, `p.value`,
#' `method`, or a named numeric vector of estimates. Replicates whose analysis fails are kept as failures (with the
#' error message); those with warnings are flagged.
#'
#' `truth` gives the true values by term: a named vector, or a function of the condition returning one. Replicates
#' run in chunks with their own seeds (in parallel under the current future::plan() when future.apply is
#' installed), so the results depend on `seed` only.
#' @section Lifecycle:
#' Experimental: new in the development version; validated against exact results (the power of the t test, parameter recovery), and the interface may change.
#' @param generate function of the condition (a list) returning a data set
#' @param analyze function of the data set and the condition returning estimates (see Details)
#' @param conditions data frame of conditions, or a named list of values crossed into one (NULL: one condition)
#' @param nsim replicates per condition
#' @param truth true values: a named vector by term, or a function of the condition
#' @param level confidence level of the intervals extracted from fits
#' @param seed random seed
#' @param parallel run in parallel under the current future plan
#' @param packages packages the generator and analysis need in parallel workers
#' @return an object of class "reg_simstudy": `results` (one row per replicate, method and term), `conditions`, and
#'   the settings
#' @references Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods.
#'   Statistics in Medicine 38, 2074-2102.
#' @examples
#' gen <- function(p) {
#'   d <- reg_design(clusters = p$k, cluster_size = 10, arms = 2, allocation = "cluster")
#'   reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, 0.3), icc = p$icc)
#' }
#' ana <- function(d, p) list(mixed = reg(y ~ arm + (1 | cluster), d), naive = reg(y ~ arm, d))
#' s <- reg_simstudy(gen, ana, conditions = list(k = c(10, 30), icc = c(0.02, 0.1)), nsim = 50,
#'                   truth = c(armtreatment = 0.3), seed = 1)
#' summary(s)
#' plot(s, "coverage", x_var = "k", colour = "method", facet = "icc")
#' @export
reg_simstudy <- function(generate, analyze, conditions = NULL, nsim = 1000, truth = NULL, level = 0.95, seed = NULL, parallel = TRUE, packages = NULL) {
  grid <- sim_grid(conditions)
  na <- length(formals(analyze))
  ana <- function(dat, p, state) sim_extract(if (na >= 2) analyze(dat, p) else analyze(dat), level)
  t0 <- proc.time()[[3]]
  res <- sim_engine(grid, nsim, generate, ana, seed, parallel, packages)
  res$truth <- sim_truth(truth, grid, res)
  structure(list(results = res, conditions = grid, nsim = nsim, level = level, seed = seed, elapsed = proc.time()[[3]] - t0), class = "reg_simstudy")
}

sim_truth <- function(truth, grid, res) {
  if (is.null(truth)) return(rep(NA_real_, nrow(res)))
  tv <- lapply(seq_len(nrow(grid)), function(i) if (is.function(truth)) truth(as.list(grid[i, , drop = FALSE])) else truth)
  vapply(seq_len(nrow(res)), function(j) { t <- tv[[res$.cond[j]]]; tm <- res$term[j]; if (is.na(tm) || is.null(names(t)) || !tm %in% names(t)) NA_real_ else unname(t[[tm]]) }, 0)
}

# performance of one estimator in one condition (Morris, White and Crowther 2019, table 6)
sim_perf <- function(r, alpha, level) {
  ok <- is.finite(r$estimate); e <- r$estimate[ok]; n <- length(e); th <- r$truth[ok][1]
  se <- r$std.error[ok]; lo <- r$conf.low[ok]; hi <- r$conf.high[ok]; pv <- r$p.value[ok]
  z <- stats::qnorm(1 - (1 - level) / 2)
  if (all(!is.finite(lo)) && any(is.finite(se))) { lo <- e - z * se; hi <- e + z * se }
  if (all(!is.finite(pv)) && any(is.finite(se))) pv <- 2 * stats::pnorm(-abs(e / se))
  m <- if (n) mean(e) else NA_real_; es <- if (n > 1) stats::sd(e) else NA_real_
  out <- list(n_ok = n, failed = sum(!is.na(r$.error)) + sum(is.na(r$estimate) & is.na(r$.error)), warned = sum(r$.warning, na.rm = TRUE),
              mean = m, bias = m - th, bias_mcse = es / sqrt(n), rel_bias = if (isTRUE(th != 0)) 100 * (m - th) / th else NA_real_,
              emp_se = es, emp_se_mcse = es / sqrt(2 * (n - 1)))
  mse <- mean((e - th)^2); out$mse <- mse; out$mse_mcse <- sqrt(sum(((e - th)^2 - mse)^2) / (n * (n - 1)))
  s2 <- se[is.finite(se)]^2
  if (length(s2) > 1) { ms <- sqrt(mean(s2)); vs <- stats::var(s2)
    out$mod_se <- ms; out$mod_se_mcse <- sqrt(vs / (4 * length(s2) * ms^2))
    out$rel_se_error <- 100 * (ms / es - 1); out$rel_se_error_mcse <- 100 * (ms / es) * sqrt(vs / (4 * length(s2) * ms^4) + 1 / (2 * (n - 1)))
  } else out[c("mod_se", "mod_se_mcse", "rel_se_error", "rel_se_error_mcse")] <- NA_real_
  ci_ok <- is.finite(lo) & is.finite(hi)
  if (any(ci_ok)) { cv <- mean(lo[ci_ok] <= th & th <= hi[ci_ok]); out$coverage <- cv; out$coverage_mcse <- sqrt(cv * (1 - cv) / sum(ci_ok))
    bc <- mean(lo[ci_ok] <= m & m <= hi[ci_ok]); out$be_coverage <- bc; out$be_coverage_mcse <- sqrt(bc * (1 - bc) / sum(ci_ok)) }
  else out[c("coverage", "coverage_mcse", "be_coverage", "be_coverage_mcse")] <- NA_real_
  if (any(is.finite(pv))) { rj <- mean(pv[is.finite(pv)] <= alpha); out$rejection <- rj; out$rejection_mcse <- sqrt(rj * (1 - rj) / sum(is.finite(pv))) }
  else out[c("rejection", "rejection_mcse")] <- NA_real_
  out$time <- mean(r$.time, na.rm = TRUE)
  out
}

#' @rdname reg_simstudy
#' @param object,x a reg_simstudy object
#' @param alpha significance level of the rejection rates
#' @param ... unused
#' @return `summary()`: one row per condition, method and term, with `n_ok` (analyses that gave the estimate), `failed`,
#'   `warned`, `mean`, `bias`, `rel_bias` (percent of the true value), `emp_se` (SD of the estimates), `mod_se` (root mean
#'   of the squared model SEs), `rel_se_error` (percent error of the model SE), `mse`, `coverage`, `be_coverage`
#'   (bias-eliminated coverage, the intervals' coverage of the mean estimate), `rejection` (share of p <= alpha) and
#'   `time` (seconds per replicate), each measure with its Monte Carlo SE (`*_mcse`) as given by Morris et al. (2019)
#' @export
summary.reg_simstudy <- function(object, alpha = 0.05, ...) {
  r <- object$results; g <- object$conditions
  keys <- unique(r[!is.na(r$term), c(".cond", "method", "term")])
  fail <- r[is.na(r$term), , drop = FALSE]
  rows <- lapply(seq_len(nrow(keys)), function(k) {
    sel <- r$.cond == keys$.cond[k] & r$method %in% keys$method[k] & r$term %in% keys$term[k]
    rr <- r[sel, , drop = FALSE]; fr <- fail[fail$.cond == keys$.cond[k], , drop = FALSE]
    rr <- rbind(rr, fr)
    pf <- sim_perf(rr, alpha, object$level)
    cbind(g[keys$.cond[k], , drop = FALSE], data.frame(method = keys$method[k], term = keys$term[k], truth = rr$truth[1], as.data.frame(pf)))
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  if (all(out$method == "")) out$method <- NULL
  structure(out, class = c("reg_simsummary", "data.frame"), alpha = alpha, level = object$level, nsim = object$nsim)
}

#' @export
print.reg_simsummary <- function(x, digits = 3, ...) {
  cat(sprintf("Simulation performance: %d replicates per condition; rejection at alpha = %g; %g%% intervals; MCSE = Monte Carlo SE\n",
              attr(x, "nsim"), attr(x, "alpha"), 100 * attr(x, "level")))
  y <- as.data.frame(unclass(x)); attributes(y)[c("alpha", "level", "nsim")] <- NULL
  keep <- c(setdiff(names(y), c("n_ok", "failed", "warned", "mean", "bias", "bias_mcse", "rel_bias", "emp_se", "emp_se_mcse", "mse", "mse_mcse", "mod_se", "mod_se_mcse",
                                "rel_se_error", "rel_se_error_mcse", "coverage", "coverage_mcse", "be_coverage", "be_coverage_mcse", "rejection", "rejection_mcse", "time")),
            "n_ok", "bias", "bias_mcse", "emp_se", "mod_se", "rel_se_error", "coverage", "coverage_mcse", "rejection", "rejection_mcse")
  y <- y[, intersect(keep, names(y)), drop = FALSE]
  num <- vapply(y, is.double, NA); y[num] <- lapply(y[num], signif, digits)
  print(y, row.names = FALSE)
  if (any(x$failed > 0)) cat(sprintf("Failed analyses: %d in all\n", sum(x$failed)))
  invisible(x)
}

#' @export
print.reg_simstudy <- function(x, ...) {
  r <- x$results
  cat(sprintf("Simulation study: %d condition%s x %d replicates; %d analyses failed, %d with warnings; %.1f s\n\n", nrow(x$conditions),
              if (nrow(x$conditions) == 1) "" else "s", x$nsim, length(unique(paste(r$.cond, r$.rep)[!is.na(r$.error)])),
              length(unique(paste(r$.cond, r$.rep)[r$.warning])), x$elapsed))
  print(summary(x))
  invisible(x)
}

sim_measure_label <- c(bias = "Bias", rel_bias = "Relative bias (%)", emp_se = "Empirical SE", mod_se = "Model SE", rel_se_error = "Relative error of the model SE (%)",
                       mse = "MSE", coverage = "Coverage", be_coverage = "Bias-eliminated coverage", rejection = "Rejection rate", time = "Seconds per analysis")

# x, colour and facet variables of a plot: the given ones, else the conditions that vary
sim_plot_vars <- function(d, vars, x, colour, facet) {
  vary <- vars[vapply(vars, function(v) length(unique(d[[v]])) > 1, NA)]
  if (is.null(x)) x <- if (length(vary)) vary[1] else NULL
  rest <- setdiff(vary, x)
  if (is.null(colour) && length(rest)) colour <- rest[1]
  if (is.null(facet) && length(setdiff(rest, colour))) facet <- setdiff(rest, colour)[1]
  list(x = x, colour = colour, facet = facet)
}

#' @rdname reg_simstudy
#' @param measure for `plot()`: "bias", "rel_bias", "emp_se", "mod_se", "rel_se_error", "mse", "coverage",
#'   "be_coverage", "rejection" or "time"
#' @param x_var,colour,facet for `plot()`: the condition (or "method", "term") along the x axis, by colour and by panel;
#'   by default the conditions that vary, in their order
#' @export
plot.reg_simstudy <- function(x, measure = "bias", x_var = NULL, colour = NULL, facet = NULL, alpha = 0.05, ...) {
  s <- as.data.frame(unclass(summary(x, alpha = alpha)))
  if (!measure %in% names(s)) stop("measure must be one of: ", paste(names(sim_measure_label), collapse = ", "))
  if (!"method" %in% names(s)) s$method <- ""
  s <- s[is.finite(s[[measure]]), , drop = FALSE]
  if (!nrow(s)) stop("no estimator has a value of ", measure, if (measure %in% c("bias", "rel_bias", "mse", "coverage", "be_coverage")) " (give truth = the true values)" else "")
  vars <- c(names(x$conditions), "method", "term")
  pv <- sim_plot_vars(s, vars, x_var, colour, facet)
  if (is.null(pv$x)) { s$.one <- ""; pv$x <- ".one" }
  mc <- paste0(measure, "_mcse"); s$.lo <- if (mc %in% names(s)) s[[measure]] - 1.96 * s[[mc]] else NA; s$.hi <- if (mc %in% names(s)) s[[measure]] + 1.96 * s[[mc]] else NA
  s$.x <- if (is.numeric(s[[pv$x]])) s[[pv$x]] else factor(s[[pv$x]], levels = unique(s[[pv$x]]))
  s$.col <- if (is.null(pv$colour)) "" else factor(s[[pv$colour]], levels = unique(s[[pv$colour]]))
  pos <- if (is.numeric(s$.x)) "identity" else ggplot2::position_dodge(width = 0.4)
  g <- ggplot2::ggplot(s, ggplot2::aes(.data$.x, .data[[measure]], colour = .data$.col, group = .data$.col)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$.lo, ymax = .data$.hi), width = 0, position = pos, na.rm = TRUE) +
    ggplot2::geom_point(position = pos) + (if (is.numeric(s$.x)) ggplot2::geom_line())
  ref <- switch(measure, bias = 0, rel_bias = 0, rel_se_error = 0, coverage = x$level, be_coverage = x$level, rejection = alpha, NULL)
  if (!is.null(ref)) g <- g + ggplot2::geom_hline(yintercept = ref, linetype = "dashed", colour = "grey50")
  if (!is.null(pv$facet)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", pv$facet)), labeller = ggplot2::label_both, scales = "free_y")
  else if (length(unique(s$term)) > 1 && !identical(pv$colour, "term") && !identical(pv$x, "term")) g <- g + ggplot2::facet_wrap(~ term, scales = "free_y")
  g + ggplot2::labs(x = if (pv$x == ".one") NULL else pv$x, y = sim_measure_label[[measure]] %||% measure, colour = pv$colour,
                    subtitle = "Error bars: 95% Monte Carlo intervals") + reg_theme() + (if (is.null(pv$colour)) ggplot2::theme(legend.position = "none"))
}

# ---- power -------------------------------------------------------------------------------------

# p values (and estimates) of the tests of one fit: terms by anova (type III), coefficients by the Wald test of summary()
sim_tests <- function(fit, test, level) {
  if (is.function(test)) { p <- test(fit); if (is.null(names(p))) names(p) <- if (length(p) == 1) "test" else paste0("test", seq_along(p))
    return(df_fast(method = "", term = names(p), estimate = NA_real_, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_, p.value = as.numeric(p))) }
  terms0 <- attr(fit$frame$terms, "term.labels"); s <- NULL; a <- NULL
  rows <- lapply(test, function(tt) {
    if (tt %in% names(fit$beta)) { if (is.null(s)) s <<- coef_table(fit, level = level); k <- match(tt, s$term)
      list(method = "", term = tt, estimate = s$estimate[k], std.error = s$std.error[k], conf.low = s$conf.low[k], conf.high = s$conf.high[k], p.value = s$p.value[k]) }
    else if (tt %in% terms0) { if (is.null(a)) a <<- anova(fit, type = "III"); list(method = "", term = tt, estimate = NA_real_, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                                                                   p.value = a$p.value[match(tt, a$term)]) }
    else stop("test: '", tt, "' is neither a term nor a coefficient of the model (coefficients: ", paste(names(fit$beta), collapse = ", "), ")")
  })
  sim_df(lapply(stats::setNames(names(rows[[1]]), names(rows[[1]])), function(v) unlist(lapply(rows, `[[`, v), use.names = FALSE)))
}

sim_fit_fun <- function(model, dots) {
  if (is.function(model)) { nf <- length(formals(model)); return(function(d, p) if (nf >= 2) model(d, p) else model(d)) }
  if (!inherits(model, "formula")) stop("model: a formula (fitted by reg() with the other arguments) or a function of the data")
  function(d, p) do.call(reg, c(list(formula = model, data = d), dots))
}

#' Power by simulation over a grid of design parameters
#'
#' For each combination of the parameters in `grid` (numbers of subjects or clusters, cluster sizes, ICCs, effect
#' sizes, dropout, ...), simulates `nsim` data sets from `dgm`, fits `model` to each and tests; the power of each
#' test is the share of replicates with p <= alpha, with a Clopper-Pearson interval for its Monte Carlo error, at
#' every alpha in `alpha` (from the same replicates). A grid point with no effect gives the type I error. With
#' several tests, the power to reject all of them (co-primary endpoints) and any of them is added. `plot()` draws
#' power against any parameter (power by sample size, by ICC, by effect, by alpha), and `summary()` adds bias and
#' coverage of tested coefficients when `truth` is given.
#'
#' `dgm(p)` returns a simulated data set for the parameters `p` (a list: `p$n`, `p$icc`, ...); [reg_design()] and
#' [reg_simdata()] build one, or write your own. `model` is a formula fitted by [reg()] with the arguments in `...`,
#' or a function of the data (and `p`) returning a fit. When replicates share their design (only the response is
#' drawn anew), refits reuse the first replicate's model frame and design.
#' @section Lifecycle:
#' Experimental: new in the development version; validated against exact results (the power of the t test, parameter recovery), and the interface may change.
#' @param dgm function of the parameters returning a data set
#' @param model formula (fitted by reg() with `...`) or function of the data returning a fit
#' @param test terms (tested by Type III ANOVA), coefficients (Wald tests), or a function of a fit returning named p
#'   values; default the model's last term
#' @param grid data frame or named list of parameter values
#' @param nsim replicates per grid point
#' @param alpha significance level(s)
#' @param truth true values of tested coefficients (a named vector or a function of the parameters), for bias and coverage
#' @param seed random seed
#' @param parallel run in parallel under the current future plan
#' @param packages packages the generator needs in parallel workers
#' @param ... arguments to reg() when `model` is a formula
#' @return an object of class "reg_power_sim" (and "reg_simstudy"): `power` (grid point, test, alpha, power,
#'   conf.low, conf.high, n_ok, failed), `results` and the settings
#' @examples
#' dgm <- function(p) {
#'   d <- reg_design(clusters = p$k, cluster_size = p$m, arms = 2, allocation = "cluster")
#'   reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, p$delta), icc = p$icc)
#' }
#' pw <- reg_power_sim(dgm, y ~ arm + (1 | cluster), test = "armtreatment",
#'                     grid = list(k = c(10, 20, 30), m = 10, icc = c(0.02, 0.1), delta = 0.4),
#'                     nsim = 100, seed = 1)
#' pw
#' plot(pw)                      # power by number of clusters, one curve per ICC
#' @export
reg_power_sim <- function(dgm, model, test = NULL, grid = NULL, nsim = 500, alpha = 0.05, truth = NULL, seed = NULL, parallel = TRUE, packages = NULL, ...) {
  dots <- list(...); grid <- sim_grid(grid); level <- 0.95
  fitf <- sim_fit_fun(model, dots); is_formula <- inherits(model, "formula")
  if (is.null(test) && is_formula) { tl <- attr(stats::terms(stats::as.formula(call("~", nobars_rhs(model)))), "term.labels"); test <- tl[length(tl)] }
  if (is.null(test)) stop("reg_power_sim(): give test = the term(s) or coefficient(s) to test, or a function of the fit")
  ana <- function(dat, p, state) {
    # the chunk's first fit is the base: later data sets that differ only in the response and the variables of the
    # fixed effects alone are refitted on its design (refit_data), the others fitted from scratch
    f <- if (is_formula && !is.null(state$fit0)) refit_data(state$fit0, dat) else NULL
    if (is.null(f)) { f <- fitf(dat, p); if (is_formula && is.null(state$fit0) && refit_fast_ok(f)) state$fit0 <- f }
    sim_tests(f, test, level)
  }
  t0 <- proc.time()[[3]]
  res <- sim_engine(grid, nsim, dgm, ana, seed, parallel, packages)
  res$truth <- sim_truth(truth, grid, res)
  out <- structure(list(results = res, conditions = grid, nsim = nsim, level = level, alpha = alpha, seed = seed, test = test,
                        elapsed = proc.time()[[3]] - t0), class = c("reg_power_sim", "reg_simstudy"))
  out$power <- power_table(out, alpha)
  out
}

# the fixed part of a model formula's right side
nobars_rhs <- function(f) {
  tl <- Filter(function(t) !is_re_term(t$expr), rhs_terms(f[[3]]))
  if (!length(tl)) return(1)
  Reduce(function(a, b) call(if (b$sign > 0) "+" else "-", a, b$expr), tl[-1], tl[[1]]$expr)
}

power_table <- function(x, alpha) {
  r <- x$results; g <- x$conditions; tests <- unique(r$term[!is.na(r$term)])
  rows <- list()
  for (i in seq_len(nrow(g))) {
    ri <- r[r$.cond == i, , drop = FALSE]; nrep <- length(unique(ri$.rep))
    P <- vapply(tests, function(tt) { v <- rep(NA_real_, x$nsim); k <- ri$term %in% tt; v[ri$.rep[k]] <- ri$p.value[k]; v }, numeric(x$nsim))
    if (!is.matrix(P)) P <- matrix(P, ncol = length(tests), dimnames = list(NULL, tests))
    for (a in alpha) {
      rej <- P <= a
      cols <- c(stats::setNames(lapply(tests, function(tt) rej[, tt]), tests),
                if (length(tests) > 1) list(`all tests` = apply(rej, 1, function(z) if (anyNA(z)) NA else all(z)),
                                            `any test` = apply(rej, 1, function(z) if (anyNA(z)) NA else any(z))))
      for (tt in names(cols)) { z <- cols[[tt]]; m <- sum(!is.na(z)); k <- sum(z, na.rm = TRUE)
        ci <- if (m) stats::binom.test(k, m)$conf.int else c(NA, NA)
        rows[[length(rows) + 1]] <- cbind(g[i, , drop = FALSE], data.frame(test = tt, alpha = a, power = if (m) k / m else NA_real_, conf.low = ci[1], conf.high = ci[2],
                                                                         n_ok = m, failed = x$nsim - m)) }
    }
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

#' @export
print.reg_power_sim <- function(x, digits = 3, ...) {
  r <- x$results
  cat(sprintf("Simulation power: %d grid point%s x %d replicates (%.1f s); 95%% Clopper-Pearson intervals\n", nrow(x$conditions),
              if (nrow(x$conditions) == 1) "" else "s", x$nsim, x$elapsed))
  nf <- length(unique(paste(r$.cond, r$.rep)[!is.na(r$.error)])); nw <- length(unique(paste(r$.cond, r$.rep)[r$.warning]))
  if (nf || nw) cat(sprintf("%d fits failed and %d gave warnings (convergence); they are counted as failures or kept, respectively\n", nf, nw))
  y <- x$power; for (v in c("power", "conf.low", "conf.high")) y[[v]] <- round(y[[v]], digits)
  if (length(unique(y$alpha)) == 1) y$alpha <- NULL
  if (length(unique(y$test)) == 1) y$test <- NULL
  print(y, row.names = FALSE)
  if (nf) { e <- utils::head(unique(r$.error[!is.na(r$.error)]), 3); cat("First errors:", paste(e, collapse = " | "), "\n") }
  invisible(x)
}

#' @rdname reg_power_sim
#' @param x a reg_power_sim object
#' @param x_var,colour,facet for `plot()`: the grid parameter (or "test", or "alpha" for power by alpha) along the x
#'   axis, by colour and by panel; by default the parameters that vary, in their order. `alpha` picks the level
#'   plotted and `test` the tests
#' @param target power drawn as a reference line
#' @export
plot.reg_power_sim <- function(x, x_var = NULL, colour = NULL, facet = NULL, alpha = x$alpha[1], target = 0.8, test = NULL, ...) {
  d <- x$power
  if (!identical(x_var, "alpha")) d <- d[d$alpha == alpha, , drop = FALSE]
  if (!is.null(test)) d <- d[d$test %in% test, , drop = FALSE]
  vars <- c(names(x$conditions), "test", if (identical(x_var, "alpha")) "alpha")
  pv <- sim_plot_vars(d, vars, x_var, colour, facet)
  if (is.null(pv$x)) { d$.one <- ""; pv$x <- ".one" }
  d$.x <- if (is.numeric(d[[pv$x]])) d[[pv$x]] else factor(d[[pv$x]], levels = unique(d[[pv$x]]))
  d$.col <- if (is.null(pv$colour)) "" else factor(d[[pv$colour]], levels = unique(d[[pv$colour]]))
  num <- is.numeric(d$.x)
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$.x, .data$power, colour = .data$.col, fill = .data$.col, group = .data$.col)) +
    (if (num) ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), alpha = 0.15, colour = NA)
     else ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), width = 0.15, position = ggplot2::position_dodge(0.3))) +
    (if (num) ggplot2::geom_line()) + ggplot2::geom_point(position = if (num) "identity" else ggplot2::position_dodge(0.3)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2))
  if (!is.null(target)) g <- g + ggplot2::geom_hline(yintercept = target, linetype = "dashed", colour = "grey50")
  if (!is.null(pv$facet)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", pv$facet)), labeller = ggplot2::label_both)
  g + ggplot2::labs(x = if (pv$x == ".one") NULL else pv$x, y = "Power", colour = pv$colour, fill = pv$colour,
                    subtitle = sprintf("%d replicates per point; bands: 95%% Monte Carlo intervals%s", x$nsim, if (!identical(x_var, "alpha")) sprintf("; alpha = %g", alpha) else "")) +
    reg_theme() + (if (is.null(pv$colour)) ggplot2::theme(legend.position = "none"))
}

# ---- sample size -------------------------------------------------------------------------------

#' Sample size (or detectable effect) for a target power, by adaptive simulation
#'
#' Finds the value of the parameter `solve_for` (the number of subjects or clusters, the cluster size, the number of
#' visits, or the effect size) at which the power of `test` reaches `target`, by simulation: power is first
#' simulated at a few values spread over `range`, a probit curve of power against the parameter (on the square-root
#' scale for counts, linear for effects) is fitted to the rejections, and further simulations go where the curve
#' crosses the target, until the solution is known to within `precision` (relative half-width of its 95% interval)
#' or the budget `nsim` is spent. The answer (rounded up for counts) is then checked by a final simulation at that
#' value. `plot()` shows the simulated points, the fitted curve and the solution; `plot(x, "sample_size")` the
#' value needed for each target power.
#' @section Lifecycle:
#' Experimental: new in the development version; validated against exact results (the power of the t test, parameter recovery), and the interface may change.
#' @param dgm,model,test,packages,... as reg_power_sim()
#' @param solve_for the parameter of `dgm` to solve for
#' @param range search interval of `solve_for`
#' @param target target power
#' @param alpha significance level
#' @param fixed named list of the other parameters of `dgm`
#' @param nsim total simulation budget
#' @param precision stop when the 95% interval of the solution is within this relative half-width
#' @param integer round the solution up to a whole number (counts)
#' @param combine with several tests: power to reject "all" of them (co-primary endpoints) or "any"
#' @param seed random seed
#' @param parallel run in parallel under the current future plan
#' @return an object of class "reg_sample_size": the solution, its interval, the simulated points, the fitted
#'   curve and the check
#' @examples
#' dgm <- function(p) { d <- reg_design(n = p$n, arms = 2); reg_simdata(d, y ~ arm, coef = c(0, 0.5)) }
#' ss <- reg_sample_size(dgm, y ~ arm, test = "armtreatment", solve_for = "n", range = c(20, 300),
#'                       nsim = 1500, seed = 1)
#' ss                            # about 128 (two-sample t test, d = 0.5, power 0.80)
#' plot(ss)
#' @export
reg_sample_size <- function(dgm, model, test = NULL, solve_for = "n", range, target = 0.8, alpha = 0.05, fixed = list(), nsim = 3000,
                            precision = 0.05, integer = NULL, combine = c("all", "any"), seed = NULL, parallel = TRUE, packages = NULL, ...) {
  combine <- match.arg(combine)
  if (length(range) != 2 || !all(is.finite(range)) || range[1] >= range[2]) stop("range: the lower and upper value of ", solve_for)
  if (is.null(integer)) integer <- all(range == round(range)) && range[1] >= 1
  tr <- if (integer && range[1] > 0) list(f = sqrt, inv = function(z) z^2, name = "sqrt") else list(f = identity, inv = identity, name = "identity")
  if (!is.null(seed)) set.seed(seed)
  pts <- data.frame(x = numeric(0), k = numeric(0), m = numeric(0))
  spent <- 0; dots <- list(...)
  sim_at <- function(xs, ns) {
    xs <- if (integer) unique(ceiling(xs)) else unique(xs)
    grid <- do.call(rbind, lapply(xs, function(v) { g <- as.data.frame(fixed, stringsAsFactors = FALSE); if (!nrow(g)) g <- data.frame(row.names = 1L); g[[solve_for]] <- v; g }))
    pw <- do.call(reg_power_sim, c(list(dgm = dgm, model = model, test = test, grid = grid, nsim = ns, alpha = alpha, seed = sample.int(.Machine$integer.max, 1),
                                        parallel = parallel, packages = packages), dots))
    tab <- pw$power; tt <- unique(tab$test); pick <- if (length(tt) > 1) paste(combine, "tests") else tt
    tab <- tab[tab$test == pick, , drop = FALSE]
    spent <<- spent + ns * length(xs)
    data.frame(x = tab[[solve_for]], k = round(tab$power * tab$n_ok), m = tab$n_ok)
  }
  add <- function(new) { for (j in seq_len(nrow(new))) { i <- match(new$x[j], pts$x)
    if (is.na(i)) pts <<- rbind(pts, new[j, ]) else { pts$k[i] <<- pts$k[i] + new$k[j]; pts$m[i] <<- pts$m[i] + new$m[j] } } }
  curve_fit <- function() {
    dd <- pts[pts$m > 0, ]; dd$h <- tr$f(dd$x)
    f <- suppressWarnings(stats::glm(cbind(k, m - k) ~ h, family = stats::binomial("probit"), data = dd))
    b <- stats::coef(f); V <- stats::vcov(f)
    list(b = b, V = V, ok = all(is.finite(b)) && b[2] > 0)
  }
  solve_h <- function(cf, q = target) (stats::qnorm(q) - cf$b[1]) / cf$b[2]
  ci_h <- function(cf) {                       # the parameter where the 95% band of the curve crosses the target
    hs <- seq(tr$f(range[1]), tr$f(range[2]) * 1.5, length.out = 2000)
    se <- sqrt(pmax(cf$V[1, 1] + hs^2 * cf$V[2, 2] + 2 * hs * cf$V[1, 2], 0)); lp <- cf$b[1] + cf$b[2] * hs; z <- stats::qnorm(target)
    lo <- hs[which(lp + 1.96 * se >= z)[1]]; hi <- hs[which(lp - 1.96 * se >= z)[1]]
    c(lo, hi)
  }
  # stage 1: spread over the range
  n1 <- max(40L, round(0.3 * nsim / 6))
  add(sim_at(tr$inv(seq(tr$f(range[1]), tr$f(range[2]), length.out = 6)), n1))
  status <- "solved"; cf <- curve_fit(); stage <- 1
  repeat {
    if (!cf$ok) { status <- "power does not increase with the parameter over the range"; break }
    pw_lo <- stats::pnorm(cf$b[1] + cf$b[2] * tr$f(range[1])); pw_hi <- stats::pnorm(cf$b[1] + cf$b[2] * tr$f(range[2]))
    if (pw_hi < target && max(pts$k / pts$m) < target) { status <- "the target power is not reached within the range: widen it"; break }
    if (pw_lo > target && min(pts$k / pts$m) > target) { status <- "the target power is already exceeded at the lower end of the range"; break }
    hstar <- solve_h(cf); ch <- ci_h(cf); xs <- tr$inv(hstar)
    rel <- if (all(is.finite(ch))) (tr$inv(ch[2]) - tr$inv(ch[1])) / (2 * xs) else Inf
    if (rel <= precision || spent >= 0.8 * nsim) break
    stage <- stage + 1
    ns <- max(40L, round(min(0.2 * nsim, 0.8 * nsim - spent) / 3))
    step <- max(0.02 * abs(hstar), if (all(is.finite(ch))) diff(ch) / 4 else 0.1 * abs(hstar), if (integer) 0.5 / max(1, 2 * sqrt(xs)) else 0)
    cand <- tr$inv(hstar + c(-1, 0, 1) * step)
    cand <- pmin(pmax(cand, range[1]), range[2] * 1.5)
    add(sim_at(cand, ns)); cf <- curve_fit()
    if (stage > 12) break
  }
  sol <- est <- NA_real_; ci <- c(NA_real_, NA_real_); check <- NULL
  if (status == "solved") {
    est <- tr$inv(solve_h(cf)); ch <- ci_h(cf); ci <- tr$inv(ch)
    sol <- if (integer) ceiling(est - 1e-9) else est
    nv <- max(100L, nsim - spent)
    v <- sim_at(sol, nv); bt <- stats::binom.test(v$k[1], v$m[1])
    check <- data.frame(value = sol, power = v$k[1] / v$m[1], conf.low = bt$conf.int[1], conf.high = bt$conf.int[2], nsim = v$m[1])
    add(v)
  }
  pts <- pts[order(pts$x), ]; pts$power <- pts$k / pts$m
  ci2 <- t(vapply(seq_len(nrow(pts)), function(i) if (pts$m[i]) stats::binom.test(pts$k[i], pts$m[i])$conf.int else c(NA, NA), c(0, 0)))
  pts$conf.low <- ci2[, 1]; pts$conf.high <- ci2[, 2]
  structure(list(solution = sol, estimate = est, ci = ci, status = status, solve_for = solve_for, target = target, alpha = alpha, points = pts,
                 curve = if (cf$ok) list(b = cf$b, V = cf$V, transform = tr$name) else NULL, check = check, nsim_used = spent, range = range,
                 integer = integer, test = test), class = "reg_sample_size")
}

#' @export
print.reg_sample_size <- function(x, ...) {
  cat(sprintf("Simulation sample size: %s for power %g at alpha = %g (%d simulations)\n", x$solve_for, x$target, x$alpha, x$nsim_used))
  if (x$status != "solved") { cat("Not solved:", x$status, "\n") }
  else {
    cat(sprintf("  %s = %s (fitted curve crosses the target at %.4g; 95%% interval %.4g to %.4g)\n", x$solve_for, format(x$solution), x$estimate, x$ci[1], x$ci[2]))
    cat(sprintf("  check at %s = %s: power %.3f (95%% CI %.3f to %.3f, %d replicates)\n", x$solve_for, format(x$check$value), x$check$power, x$check$conf.low,
                x$check$conf.high, x$check$nsim))
  }
  y <- x$points; y$power <- round(y$power, 3); y$conf.low <- round(y$conf.low, 3); y$conf.high <- round(y$conf.high, 3); names(y)[1] <- x$solve_for
  names(y)[names(y) == "m"] <- "nsim"; y$k <- NULL
  cat("Simulated points:\n"); print(y, row.names = FALSE)
  invisible(x)
}

#' @rdname reg_sample_size
#' @param x a reg_sample_size object
#' @param type for `plot()`: "power" (simulated power against the parameter, the fitted curve and the solution) or
#'   "sample_size" (the value needed for each target power, from the fitted curve)
#' @export
plot.reg_sample_size <- function(x, type = c("power", "sample_size"), ...) {
  type <- match.arg(type)
  if (is.null(x$curve)) stop("no fitted power curve: ", x$status)
  tr <- if (x$curve$transform == "sqrt") list(f = sqrt, inv = function(z) z^2) else list(f = identity, inv = identity)
  b <- x$curve$b; V <- x$curve$V
  if (type == "power") {
    xs <- seq(min(x$points$x, x$range[1]), max(x$points$x, x$range[2]), length.out = 300); h <- tr$f(xs)
    se <- sqrt(pmax(V[1, 1] + h^2 * V[2, 2] + 2 * h * V[1, 2], 0)); lp <- b[1] + b[2] * h
    cd <- data.frame(x = xs, power = stats::pnorm(lp), lo = stats::pnorm(lp - 1.96 * se), hi = stats::pnorm(lp + 1.96 * se))
    g <- ggplot2::ggplot(cd, ggplot2::aes(.data$x, .data$power)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "#4C72B0", alpha = 0.18) + ggplot2::geom_line(colour = "#1F3A5F") +
      ggplot2::geom_pointrange(data = x$points, ggplot2::aes(.data$x, .data$power, ymin = .data$conf.low, ymax = .data$conf.high), colour = "grey30", size = 0.3) +
      ggplot2::geom_hline(yintercept = x$target, linetype = "dashed", colour = "grey50") + ggplot2::scale_y_continuous(limits = c(0, 1))
    if (is.finite(x$solution)) g <- g + ggplot2::geom_vline(xintercept = x$solution, colour = "#C44E52") +
      ggplot2::annotate("label", x = x$solution, y = 0.1, label = paste(x$solve_for, "=", format(x$solution)), size = 3.2)
    return(g + ggplot2::labs(x = x$solve_for, y = "Power", subtitle = sprintf("Points: simulated power (95%% CI); curve: probit fit with 95%% band; alpha = %g", x$alpha)) + reg_theme())
  }
  pw <- seq(0.5, 0.97, by = 0.01); z <- stats::qnorm(pw)
  hh <- (z - b[1]) / b[2]
  gr <- cbind(-1 / b[2], -(z - b[1]) / b[2]^2); se <- sqrt(pmax(rowSums((gr %*% V) * gr), 0))
  cd <- data.frame(power = pw, x = tr$inv(hh), lo = tr$inv(pmax(hh - 1.96 * se, 0)), hi = tr$inv(hh + 1.96 * se))
  if (isTRUE(x$integer)) { cd$x <- ceiling(cd$x); cd$lo <- ceiling(cd$lo); cd$hi <- ceiling(cd$hi) }
  ggplot2::ggplot(cd, ggplot2::aes(.data$power, .data$x)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "#4C72B0", alpha = 0.18) + ggplot2::geom_step(colour = "#1F3A5F") +
    ggplot2::geom_vline(xintercept = x$target, linetype = "dashed", colour = "grey50") +
    ggplot2::labs(x = "Target power", y = x$solve_for, subtitle = sprintf("From the fitted power curve, with 95%% band; alpha = %g", x$alpha)) + reg_theme()
}

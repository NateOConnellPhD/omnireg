# ---------------------------------------------------------------------------------------------
# Simulation-based power (as simr): simulate responses from a fitted (or modified) model, refit, test, and
# count rejections; optionally with more clusters or rows, for a power curve. Simulations run through
# future.apply when it is installed (in parallel under the user's future::plan()).
# ---------------------------------------------------------------------------------------------

# data with the levels of `along` (or the rows) extended to n: the original units first, then resampled
# units with new labels (simr's extend); fewer than the original keeps the first n
power_extend <- function(d, along, n) {
  if (is.null(along)) {
    N <- nrow(d); idx <- if (n <= N) seq_len(n) else c(seq_len(N), sample.int(N, n - N, replace = TRUE))
    out <- d[idx, , drop = FALSE]; rownames(out) <- NULL; return(out)
  }
  g <- d[[along]]; lv <- unique(as.character(g)); L <- length(lv)
  pick <- if (n <= L) lv[seq_len(n)] else c(lv, sample(lv, n - L, replace = TRUE))
  parts <- lapply(seq_along(pick), function(k) { p <- d[as.character(g) == pick[k], , drop = FALSE]
    p[[along]] <- if (k <= L) as.character(p[[along]]) else paste0(pick[k], ".x", k); p })
  out <- do.call(rbind, parts); rownames(out) <- NULL
  if (is.factor(g)) out[[along]] <- factor(out[[along]], levels = unique(out[[along]]))
  out
}

# the response variables of the formula's left side that a simulated response replaces
power_lhs <- function(fit, d) {
  lhs <- fit$formula[[2]]
  if (is.name(lhs)) return(list(kind = "name", v = as.character(lhs)))
  if (is.call(lhs) && identical(lhs[[1]], as.name("cbind")) && length(lhs) == 3 && is.name(lhs[[2]]))
    return(list(kind = "cbind", v = as.character(lhs[[2]]), other = deparse(lhs[[3]])))
  if (identical(fit$family$family, "gaussian")) return(list(kind = "transformed"))
  stop("reg_power(): the response must be a variable name or cbind(successes, failures)")
}

#' Power by simulation
#'
#' Simulates responses from the fitted model (with fixed effects changed by `coef`), refits the model to
#' each, and returns the share of fits in which `test` rejects at `alpha`, with a Clopper-Pearson interval
#' for the Monte Carlo error. With `along` and `n`, the number of levels of the grouping factor `along`
#' (or of rows, when `along` is NULL) is first set to each value of `n` by resampling whole units, giving a
#' power curve. Random effects and dispersion parameters stay at their fitted values. Simulations run in
#' parallel through future.apply under the current future::plan() when that package is installed.
#' @param fit a fitted model (reg())
#' @param test a model term (tested by anova(type)), a coefficient name (Wald test of summary()), or a
#'   function of a refitted model returning a p-value; default the last term of the model
#' @param nsim number of simulations per sample size
#' @param coef named values that replace fixed-effect coefficients
#' @param along grouping factor to extend (NULL: rows)
#' @param n numbers of levels of `along` (or of rows)
#' @param alpha significance level
#' @param type ANOVA type for term tests
#' @param ddf df rule for the tests (default the model's)
#' @param seed random seed
#' @param parallel use future.apply when installed
#' @export
reg_power <- function(fit, test = NULL, nsim = 200, coef = NULL, along = NULL, n = NULL, alpha = 0.05, type = "III", ddf = NULL, seed = NULL, parallel = TRUE) {
  if (fit$type %in% c("gee", "cox", "categorical", "clm", "rq", "lqmm", "bayes")) stop("reg_power(): not available for this model type")
  if (!is.null(seed)) set.seed(seed)
  d0 <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]
  if (!is.null(coef)) { bad <- setdiff(names(coef), names(fit$beta)); if (length(bad)) stop("not coefficients of the model: ", paste(bad, collapse = ", ")) }
  terms0 <- attr(fit$frame$terms, "term.labels")
  if (is.null(test)) test <- terms0[length(terms0)]
  tfun <- if (is.function(test)) test else if (test %in% terms0) function(f) { a <- anova(f, type = type, ddf = ddf); a$p.value[match(test, a$term)] }
          else if (test %in% names(fit$beta)) function(f) { s <- summary(f, ddf = ddf)$fixed; s$p.value[match(test, s$term)] }
          else stop("test: not a term or coefficient of the model: ", test)
  fast <- refit_fast_ok(fit)
  if (!fast) { lhs <- power_lhs(fit, d0)
    sim_formula <- fit$formula; sim_formula[[2]] <- if (lhs$kind == "cbind") call("cbind", as.name(".ysim"), str2lang(paste0(".mtrials - .ysim"))) else as.name(".ysim") }
  pars <- c("beta", "sigma", "varcor", "family_params", "disp_coef", "zi", "dispersion", "theta", "psi", "smooth_coef", "rs_par")
  ns <- if (is.null(n)) list(NULL) else as.list(n)
  use_future <- parallel && requireNamespace("future.apply", quietly = TRUE)
  rows <- lapply(ns, function(nn) {
    d <- if (is.null(nn)) d0 else power_extend(d0, along, nn)
    base <- if (is.null(nn)) fit else stats::update(fit, data = d)
    simfit <- base
    for (p in pars) simfit[p] <- list(fit[[p]])
    if (!is.null(coef)) simfit$beta[names(coef)] <- coef
    simfit$ld_obs <- NULL
    simfit$eta_fixed <- drop(base$X %*% simfit$beta) + (if (is.null(base$offset)) 0 else base$offset)
    if (fast && !is.function(test) && test %in% terms0 && type == "III") invisible(type3_L(base))   # cached, shared by the refits
    if (!fast && lhs$kind == "cbind") d$.mtrials <- base$trials
    # responses are simulated in chunks inside the workers (n x chunk in memory), each chunk from its own seed;
    # refits reuse the base fit's model frame and design (refit_fast)
    nch <- max(1L, ceiling(nsim / 25))    # chunks of fixed size: the results depend on the seed, not on the workers
    chunks <- split(seq_len(nsim), rep(seq_len(nch), length.out = nsim))
    seeds <- sample.int(.Machine$integer.max, length(chunks))
    run_chunk <- function(ci) {
      sim_seed(seeds[ci]); sims <- stats::simulate(simfit, length(chunks[[ci]]))
      vapply(seq_along(sims), function(j) tryCatch({
        f2 <- if (fast) refit_fast(base, sims[[j]]) else { dd <- d; dd$.ysim <- sims[[j]]; stats::update(fit, formula = sim_formula, data = dd) }
        as.numeric(tfun(f2)) }, error = function(e) NA_real_), 0)
    }
    p <- if (use_future) unlist(future.apply::future_lapply(seq_along(chunks), run_chunk, future.seed = TRUE, future.packages = "omnireg"))
         else unlist(lapply(seq_along(chunks), run_chunk))
    good <- is.finite(p); k <- sum(p[good] < alpha); m <- sum(good)
    ci <- if (m) stats::binom.test(k, m)$conf.int else c(NA, NA)
    data.frame(n = if (is.null(nn)) if (is.null(along)) nrow(d0) else length(unique(d0[[along]])) else nn,
               power = if (m) k / m else NA, conf.low = ci[1], conf.high = ci[2], nsim = m, failed = nsim - m)
  })
  out <- do.call(rbind, rows)
  structure(out, class = c("reg_power", "data.frame"), test = if (is.function(test)) "user function" else test, alpha = alpha,
            along = if (is.null(along)) "rows" else along, coef = coef)
}

#' @export
print.reg_power <- function(x, digits = 3, ...) {
  cat(sprintf("Simulation power for %s (alpha = %g; n = number of %s; 95%% Clopper-Pearson CI)\n", attr(x, "test"), attr(x, "alpha"), attr(x, "along")))
  if (!is.null(attr(x, "coef"))) cat("Coefficients set to:", paste(names(attr(x, "coef")), signif(attr(x, "coef"), 4), sep = " = ", collapse = ", "), "\n")
  y <- as.data.frame(unclass(x)); y$power <- round(y$power, digits); y$conf.low <- round(y$conf.low, digits); y$conf.high <- round(y$conf.high, digits)
  print(y, row.names = FALSE); invisible(x)
}

#' @export
plot.reg_power <- function(x, ...) {
  d <- as.data.frame(unclass(x))
  ggplot2::ggplot(d, ggplot2::aes(.data$n, .data$power)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), fill = "#4C72B0", alpha = 0.2) +
    ggplot2::geom_line(colour = "#1F3A5F") + ggplot2::geom_point(colour = "#1F3A5F") +
    ggplot2::geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey50") +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = paste("Number of", attr(x, "along")), y = "Power", title = paste("Power for", attr(x, "test"))) + ggplot2::theme_bw()
}

# Simulation-study benchmark: many small mixed models, as in a power analysis or a methods study. Each replicate
# draws one data set from a cluster-randomized trial with known parameters and fits it with omnireg, lme4 (lmerTest
# for the linear model, for its Satterthwaite tests) and glmmTMB, so every package sees the same data. For each
# package and condition: seconds per fit (the fit and its fixed-effects table with p values; one thread), the share
# of fits that failed, gave a convergence warning or ended on the boundary (cluster variance 0), and the bias,
# empirical SE, coverage of the 95% interval and rejection rate of the treatment effect, with Monte Carlo SEs. The
# rejection rate is the type I error where the effect is 0 and the power otherwise.
# Run from the package root:  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript tools/benchmarks/bench_simulation.R [nsim]
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1" || Sys.getenv("OMP_NUM_THREADS") != "1")
  stop("run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 so that every package uses one thread")
suppressMessages({ library(omnireg); library(lme4); library(lmerTest); library(glmmTMB) })
options(omnireg.threads = 1L, width = 200)
args <- commandArgs(TRUE); nsim <- if (length(args)) as.integer(args[1]) else 200L

# one fit: estimate, SE, interval and p value of the treatment effect, time (the fit and its coefficient table), and
# how the fit ended
run_fit <- function(expr_fun, extract) {
  warned <- FALSE; val <- NULL
  # gcFirst = FALSE: a full garbage collection before each of thousands of small fits would dominate the run
  t <- system.time(val <- tryCatch(withCallingHandlers(extract(expr_fun()), warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") },
                                                       message = function(m) invokeRestart("muffleMessage")),
                                   error = function(e) NULL), gcFirst = FALSE)[["elapsed"]]
  if (is.null(val)) return(c(est = NA, se = NA, lo = NA, hi = NA, p = NA, boundary = NA, sec = t, failed = 1, warned = as.numeric(warned)))
  c(val, sec = t, failed = 0, warned = as.numeric(warned))
}
ex_omni <- function(f) { s <- summary(f)$fixed; k <- match("armtreatment", s$term)
  c(est = s$estimate[k], se = s$std.error[k], lo = s$conf.low[k], hi = s$conf.high[k], p = s$p.value[k], boundary = as.numeric(f$varcor$cluster[1, 1] < 1e-8)) }
ex_lmer <- function(f) { s <- coef(summary(f)); k <- "armtreatment"; df <- if ("df" %in% colnames(s)) s[k, "df"] else Inf
  q <- if (is.finite(df)) qt(0.975, df) else qnorm(0.975); pc <- grep("^Pr", colnames(s))
  c(est = s[k, 1], se = s[k, 2], lo = s[k, 1] - q * s[k, 2], hi = s[k, 1] + q * s[k, 2], p = s[k, pc], boundary = as.numeric(isSingular(f))) }
ex_tmb <- function(f) { s <- summary(f)$coefficients$cond; k <- "armtreatment"
  c(est = s[k, 1], se = s[k, 2], lo = s[k, 1] - qnorm(0.975) * s[k, 2], hi = s[k, 1] + qnorm(0.975) * s[k, 2], p = s[k, 4],
    boundary = as.numeric(attr(VarCorr(f)$cond$cluster, "stddev")[1] < 1e-4)) }

conds <- rbind(
  expand.grid(family = "gaussian", k = c(10, 30), m = 10, icc = c(0.05, 0.2), effect = c(0, 0.3), stringsAsFactors = FALSE),
  expand.grid(family = "binomial", k = c(10, 30), m = 20, icc = 0.1, effect = c(0, log(1.5)), stringsAsFactors = FALSE))
out <- list()
for (ci in seq_len(nrow(conds))) {
  p <- conds[ci, ]; set.seed(1000 + ci)
  R <- lapply(seq_len(nsim), function(r) {
    d <- reg_design(clusters = p$k, cluster_size = p$m, arms = 2, allocation = "cluster")
    if (p$family == "gaussian") {
      d <- reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, p$effect), icc = p$icc)
      list(omnireg = run_fit(function() reg(y ~ arm + (1 | cluster), d), ex_omni),
           lme4 = run_fit(function() lmerTest::lmer(y ~ arm + (1 | cluster), d), ex_lmer),
           glmmTMB = run_fit(function() glmmTMB(y ~ arm + (1 | cluster), d, REML = TRUE, control = glmmTMBControl(parallel = 1)), ex_tmb))
    } else {
      d <- reg_simdata(d, y ~ arm + (1 | cluster), coef = c(-1, p$effect), icc = p$icc, family = "binomial")
      list(omnireg = run_fit(function() reg(y ~ arm + (1 | cluster), d, family = binomial()), ex_omni),
           lme4 = run_fit(function() glmer(y ~ arm + (1 | cluster), d, family = binomial), ex_lmer),
           glmmTMB = run_fit(function() glmmTMB(y ~ arm + (1 | cluster), d, family = binomial, control = glmmTMBControl(parallel = 1)), ex_tmb))
    }
  })
  for (pkg in c("omnireg", "lme4", "glmmTMB")) {
    M <- do.call(rbind, lapply(R, `[[`, pkg)); ok <- M[, "failed"] == 0 & is.finite(M[, "est"])
    e <- M[ok, "est"]; nn <- length(e); cov <- mean(M[ok, "lo"] <= p$effect & p$effect <= M[ok, "hi"]); rej <- mean(M[ok, "p"] < 0.05)
    out[[length(out) + 1]] <- data.frame(family = p$family, clusters = p$k, size = p$m, icc = p$icc, effect = round(p$effect, 3), package = pkg,
      ms_per_fit = round(1000 * mean(M[, "sec"]), 1), failed = mean(M[, "failed"]), warned = mean(M[, "warned"]), boundary = mean(M[ok, "boundary"]),
      bias = signif(mean(e) - p$effect, 2), bias_mcse = signif(sd(e) / sqrt(nn), 2), emp_se = signif(sd(e), 3),
      coverage = round(cov, 3), coverage_mcse = round(sqrt(cov * (1 - cov) / nn), 3), rejection = round(rej, 3), rejection_mcse = round(sqrt(rej * (1 - rej) / nn), 3))
  }
}
res <- do.call(rbind, out)
cat(sprintf("Simulation benchmark: %d replicates per condition, one thread (R %s; omnireg %s, lme4 %s, lmerTest %s, glmmTMB %s)\n", nsim, getRversion(),
            utils::packageVersion("omnireg"), utils::packageVersion("lme4"), utils::packageVersion("lmerTest"), utils::packageVersion("glmmTMB")))
cat("Linear models: REML, Satterthwaite intervals and tests (omnireg, lmerTest), z for glmmTMB. Binomial: Laplace, z tests.\n\n")
print(knitr::kable(res, format = "pipe", row.names = FALSE))
tot <- aggregate(ms_per_fit ~ package, res, mean)
cat("\nMean milliseconds per fit over the conditions:", paste(sprintf("%s %.1f", tot$package, tot$ms_per_fit), collapse = "; "), "\n")

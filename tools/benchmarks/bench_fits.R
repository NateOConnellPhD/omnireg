# Timing of single fits against lme4, lmerTest and glmmTMB under the same conditions for every package:
#   * one thread everywhere: run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 (the script stops otherwise);
#     omnireg.threads = 1; glmmTMB(control = glmmTMBControl(parallel = 1))
#   * the same data (generated once per scenario from a fixed seed) and the same model
#   * the same requested output: the fit and its fixed-effects table with p values (Satterthwaite df for linear
#     mixed models: lmerTest's summary; z tests for GLMMs), so no package skips work that another does
#   * each package at its own default convergence criteria, with the log-likelihood reached printed beside the time,
#     so a faster fit that stopped short would show a lower log-likelihood
#   * the median of `reps` runs after one warm-up run
# Run from the package root:  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript tools/benchmarks/bench_fits.R [scale] [reps]
#   scale multiplies the default sizes (1 = the quick sizes below; 100 gives the 1e6-row tables of the README)
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1" || Sys.getenv("OMP_NUM_THREADS") != "1")
  stop("run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 so that every package uses one thread")
suppressMessages({ library(omnireg); library(lme4); library(lmerTest); library(glmmTMB) })
options(omnireg.threads = 1L, width = 200)
args <- commandArgs(TRUE)
scale <- if (length(args) >= 1) as.numeric(args[1]) else 1
reps <- if (length(args) >= 2) as.integer(args[2]) else 3L

med_time <- function(f) { f(); t <- vapply(seq_len(reps), function(i) system.time(f())[["elapsed"]], 0); stats::median(t) }
one <- function(label, n, runs) {
  rows <- lapply(names(runs), function(pkg) {
    val <- NULL
    t <- tryCatch(med_time(function() val <<- runs[[pkg]]()), error = function(e) NA_real_)
    data.frame(scenario = label, n = n, package = pkg, seconds = t, logLik = if (is.null(val)) NA_real_ else val)
  })
  out <- do.call(rbind, rows)
  out$logLik_vs_best <- out$logLik - max(out$logLik, na.rm = TRUE)
  out$speedup_of_omnireg <- out$seconds / out$seconds[out$package == "omnireg"]
  out
}

set.seed(20261223)
gen <- function(n, G, H = NULL) {
  g <- sample.int(G, n, TRUE); x <- rnorm(n); u <- rnorm(G, 0, 0.7); s <- rnorm(G, 0, 0.3)
  d <- data.frame(x, g = factor(g), y = 1 + 0.5 * x + u[g] + s[g] * x + rnorm(n))
  if (!is.null(H)) { h <- sample.int(H, n, TRUE); d$h <- factor(h); d$y <- d$y + rnorm(H, 0, 0.5)[h] }
  eta <- -0.5 + 0.5 * x + u[g]; d$yb <- rbinom(n, 1, plogis(eta)); d$yc <- rpois(n, exp(0.2 + 0.3 * x + 0.5 * u[g]))
  d
}
n1 <- round(10000 * scale)
d1 <- gen(n1, max(20, round(n1 / 20)))
d3 <- gen(n1, max(20, round(n1 / 50)), H = max(10, round(n1 / 200)))
res <- list(
  one("L1 (1 | g), REML", n1, list(
    omnireg = function() { f <- reg(y ~ x + (1 | g), d1); summary(f)$fixed; as.numeric(logLik(f)) },
    lmerTest = function() { f <- lmerTest::lmer(y ~ x + (1 | g), d1); coef(summary(f)); as.numeric(logLik(f)) },
    glmmTMB = function() { f <- glmmTMB(y ~ x + (1 | g), d1, REML = TRUE, control = glmmTMBControl(parallel = 1)); summary(f)$coefficients; as.numeric(logLik(f)) })),
  one("L2 (1 + x | g), REML", n1, list(
    omnireg = function() { f <- reg(y ~ x + (1 + x | g), d1); summary(f)$fixed; as.numeric(logLik(f)) },
    lmerTest = function() { f <- lmerTest::lmer(y ~ x + (1 + x | g), d1); coef(summary(f)); as.numeric(logLik(f)) },
    glmmTMB = function() { f <- glmmTMB(y ~ x + (1 + x | g), d1, REML = TRUE, control = glmmTMBControl(parallel = 1)); summary(f)$coefficients; as.numeric(logLik(f)) })),
  one("L3 crossed (1 | g) + (1 | h), REML", n1, list(
    omnireg = function() { f <- reg(y ~ x + (1 | g) + (1 | h), d3); summary(f)$fixed; as.numeric(logLik(f)) },
    lmerTest = function() { f <- lmerTest::lmer(y ~ x + (1 | g) + (1 | h), d3); coef(summary(f)); as.numeric(logLik(f)) },
    glmmTMB = function() { f <- glmmTMB(y ~ x + (1 | g) + (1 | h), d3, REML = TRUE, control = glmmTMBControl(parallel = 1)); summary(f)$coefficients; as.numeric(logLik(f)) })),
  one("G1 binomial (1 | g), Laplace", n1, list(
    omnireg = function() { f <- reg(yb ~ x + (1 | g), d1, family = binomial()); summary(f)$fixed; as.numeric(logLik(f)) },
    glmer = function() { f <- glmer(yb ~ x + (1 | g), d1, family = binomial); coef(summary(f)); as.numeric(logLik(f)) },
    glmmTMB = function() { f <- glmmTMB(yb ~ x + (1 | g), d1, family = binomial, control = glmmTMBControl(parallel = 1)); summary(f)$coefficients; as.numeric(logLik(f)) })),
  one("G3 Poisson crossed, Laplace", n1, list(
    omnireg = function() { f <- reg(yc ~ x + (1 | g) + (1 | h), d3, family = poisson()); summary(f)$fixed; as.numeric(logLik(f)) },
    glmer = function() { f <- glmer(yc ~ x + (1 | g) + (1 | h), d3, family = poisson); coef(summary(f)); as.numeric(logLik(f)) },
    glmmTMB = function() { f <- glmmTMB(yc ~ x + (1 | g) + (1 | h), d3, family = poisson, control = glmmTMBControl(parallel = 1)); summary(f)$coefficients; as.numeric(logLik(f)) }))
)
res <- do.call(rbind, res)
cat(sprintf("Single fits, one thread, median of %d runs (R %s; omnireg %s, lme4 %s, lmerTest %s, glmmTMB %s)\n\n", reps, getRversion(),
            utils::packageVersion("omnireg"), utils::packageVersion("lme4"), utils::packageVersion("lmerTest"), utils::packageVersion("glmmTMB")))
res$seconds <- signif(res$seconds, 3); res$logLik_vs_best <- signif(res$logLik_vs_best, 3); res$speedup_of_omnireg <- round(res$speedup_of_omnireg, 1)
print(knitr::kable(res[, c("scenario", "n", "package", "seconds", "speedup_of_omnireg", "logLik_vs_best")], format = "pipe", row.names = FALSE))

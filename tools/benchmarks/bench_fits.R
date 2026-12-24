# Single fits against lme4 (lmerTest) and glmmTMB: the scenarios, data generators and seed of the speed tables in
# the package README, under the same conditions for every package:
#   * one thread everywhere: run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 (the script stops otherwise);
#     options(omnireg.threads = 1); glmmTMB(control = glmmTMBControl(parallel = 1))
#   * the same data and the same model
#   * two outputs timed: the fit alone (lmer, glmer, glmmTMB, reg), and the fit with its fixed-effects table and p
#     values (Satterthwaite df for the linear models: lmerTest's lmer() and summary(); summary() of glmer and
#     glmmTMB; reg() and summary())
#   * each package at its own default convergence criteria, with the criterion reached printed beside the times
#     (dcrit: omnireg's REML criterion or -2 log-likelihood minus the reference's; negative means omnireg's optimum
#     is better)
#   * the median of repeated runs (5 below 1 s, 3 below 30 s, 1 above)
# Run from the package root:
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript tools/benchmarks/bench_fits.R [sizes]
# sizes: "quick" (10,000 rows; the default) or "full" (the README's sizes: 1,000,000 rows for L1-L3 and L5, 64,000
# for L4, 100,000 for G1-G3); further arguments name the scenarios to run (default all). Each package fits a small
# model first, untimed, so that no timing includes a package's first-call setup (omnireg's BLAS probe, lme4's and
# glmmTMB's first compilation of their objective). OMNIREG_LIB=<library> puts a development build of omnireg first
# on the library path.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1" || Sys.getenv("OMP_NUM_THREADS") != "1")
  stop("run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 so that every package uses one thread")
suppressMessages({ library(omnireg); library(lme4); library(lmerTest); library(glmmTMB) })
options(omnireg.threads = 1L, width = 200)
args <- commandArgs(TRUE); full <- length(args) && args[1] == "full"
only <- if (length(args) > 1) args[-1] else NULL
seed <- 20261215L

gen <- function(scen, n) {
  set.seed(seed); rn <- function(k, s = 1) rnorm(k, 0, s)
  if (scen %in% c("L1", "L2", "G1", "G2")) {
    m <- max(10L, round(n / 20)); n <- m * 20L
    g <- factor(rep(seq_len(m), each = 20L)); x1 <- rn(n); x2 <- rbinom(n, 1, 0.5)
    B <- matrix(rn(2 * m), m) %*% chol(matrix(c(1, .3, .3, .5), 2))
    eta <- 0.5 * x1 - 0.3 * x2 + B[g, 1] + if (scen %in% c("L2", "G2")) B[g, 2] * x1 else 0
    y <- if (scen %in% c("G1", "G2")) rbinom(n, 1, plogis(-0.5 + eta)) else 1 + eta + rn(n)
    return(data.frame(y, x1, x2, g))
  }
  if (scen %in% c("L3", "G3")) {
    ns <- max(10L, round(n / 20)); ni <- max(20L, round(sqrt(n)))
    subj <- factor(sample.int(ns, n, TRUE)); item <- factor(sample.int(ni, n, TRUE)); x1 <- rn(n)
    if (scen == "G3") { eta <- 0.5 * x1 + rn(nlevels(subj))[subj] + rn(nlevels(item), 0.7)[item]; return(data.frame(y = rpois(n, exp(0.5 + eta)), x1, subj, item)) }
    return(data.frame(y = 1 + 0.5 * x1 + rn(nlevels(subj))[subj] + rn(nlevels(item), 0.7)[item] + rn(n), x1, subj, item))
  }
  if (scen == "L4") {
    ni <- 32L; ns <- max(8L, round(n / ni)); n <- ns * ni
    subj <- factor(rep(seq_len(ns), each = ni)); item <- factor(rep(seq_len(ni), ns))
    cond <- (as.integer(subj) + as.integer(item)) %% 4L
    a <- ifelse(cond %in% 0:1, -0.5, 0.5); b <- ifelse(cond %in% c(0L, 2L), -0.5, 0.5); Xr <- cbind(1, a, b, a * b)
    Bs <- matrix(rn(4 * ns), ns) %*% chol(0.3 + diag(0.7, 4)); Bi <- matrix(rn(4 * ni), ni) %*% chol(0.2 + diag(0.3, 4))
    return(data.frame(y = drop(Xr %*% c(1, .3, -.2, .1)) + rowSums(Xr * Bs[subj, ]) + rowSums(Xr * Bi[item, ]) + rn(n), a, b, subj, item))
  }
  if (scen == "L5") {
    ncls <- max(10L, round(n / 20)); n <- ncls * 20L
    class <- factor(rep(seq_len(ncls), each = 20L)); school <- factor((as.integer(class) - 1L) %/% 10L + 1L); x1 <- rn(n)
    return(data.frame(y = 1 + 0.5 * x1 + rn(nlevels(school))[school] + rn(ncls, 0.7)[class] + rn(n), x1, school, class))
  }
}
forms <- list(L1 = y ~ x1 + x2 + (1 | g), L2 = y ~ x1 + x2 + (1 + x1 | g), L3 = y ~ x1 + (1 | subj) + (1 | item),
              L4 = y ~ a * b + (1 + a * b | subj) + (1 + a * b | item), L5 = y ~ x1 + (1 | school/class),
              G1 = y ~ x1 + x2 + (1 | g), G2 = y ~ x1 + x2 + (1 + x1 | g), G3 = y ~ x1 + (1 | subj) + (1 | item))
labels <- c(L1 = "L1 (1 | g)", L2 = "L2 (1 + x | g)", L3 = "L3 crossed (1 | subj) + (1 | item)", L4 = "L4 maximal (1 + a*b | subj) + (1 + a*b | item)",
            L5 = "L5 nested (1 | school/class)", G1 = "G1 binomial (1 | g)", G2 = "G2 binomial (1 + x | g)", G3 = "G3 Poisson crossed")
size <- if (full) c(L1 = 1e6, L2 = 1e6, L3 = 1e6, L4 = 6.4e4, L5 = 1e6, G1 = 1e5, G2 = 1e5, G3 = 1e5) else c(L1 = 1e4, L2 = 1e4, L3 = 1e4, L4 = 1.6e4, L5 = 1e4, G1 = 1e4, G2 = 1e4, G3 = 1e4)

timed <- function(f) {
  run <- function() { gc(FALSE); t0 <- proc.time()[["elapsed"]]; v <- suppressMessages(suppressWarnings(f())); list(v = v, t = proc.time()[["elapsed"]] - t0) }
  a <- run(); k <- if (a$t < 1) 5L else if (a$t < 30) 3L else 1L
  tt <- c(a$t, if (k > 1) vapply(seq_len(k - 1), function(i) run()$t, 0))
  list(v = a$v, t = stats::median(tt))
}
crit <- function(f) { if (inherits(f, "merMod")) { if (isREML(f)) REMLcrit(f) else -2 * as.numeric(logLik(f)) } else if (inherits(f, "glmmTMB")) -2 * as.numeric(logLik(f)) else f$deviance }

local({
  set.seed(1); d0 <- data.frame(y = rnorm(200), x1 = rnorm(200), g = factor(rep(1:20, 10))); d0$yb <- rbinom(200, 1, 0.5)
  suppressMessages(suppressWarnings({
    reg(y ~ x1 + (1 | g), d0); reg(yb ~ x1 + (1 | g), d0, family = binomial()); summary(reg(y ~ x1 + (1 | g), d0))
    lme4::lmer(y ~ x1 + (1 | g), d0); coef(summary(lmerTest::lmer(y ~ x1 + (1 | g), d0))); glmer(yb ~ x1 + (1 | g), d0, family = binomial)
    invisible(glmmTMB(yb ~ x1 + (1 | g), d0, family = binomial, control = glmmTMBControl(parallel = 1)))
  }))
  invisible(NULL)
})
rows <- list()
for (sc in if (is.null(only)) names(forms) else intersect(names(forms), only)) {
  d <- gen(sc, size[[sc]]); fo <- forms[[sc]]; glmm <- substr(sc, 1, 1) == "G"
  fam <- if (sc %in% c("G1", "G2")) binomial() else if (sc == "G3") poisson() else gaussian()
  fam_tmb <- if (sc %in% c("G1", "G2")) binomial else if (sc == "G3") poisson else gaussian
  om_fit <- timed(function() reg(fo, d, family = fam))
  om_tab <- timed(function() { f <- reg(fo, d, family = fam); summary(f)$fixed; f })
  ref <- if (!glmm) list(name = "lme4", fit = timed(function() lme4::lmer(fo, d)), tab = timed(function() { f <- lmerTest::lmer(fo, d); coef(summary(f)); f }))
         else list(name = "glmer", fit = timed(function() glmer(fo, d, family = fam)), tab = timed(function() { f <- glmer(fo, d, family = fam); coef(summary(f)); f }))
  tmb <- if (glmm) list(fit = timed(function() glmmTMB(fo, d, family = fam_tmb, control = glmmTMBControl(parallel = 1))),
                        tab = timed(function() { f <- glmmTMB(fo, d, family = fam_tmb, control = glmmTMBControl(parallel = 1)); summary(f); f })) else NULL
  r <- data.frame(scenario = labels[[sc]], n = nrow(d), reference = ref$name,
                  ref_fit_s = signif(ref$fit$t, 3), omnireg_fit_s = signif(om_fit$t, 3), speedup_fit = round(ref$fit$t / om_fit$t, 1),
                  ref_table_s = signif(ref$tab$t, 3), omnireg_table_s = signif(om_tab$t, 3), speedup_table = round(ref$tab$t / om_tab$t, 1),
                  dcrit = signif(crit(om_fit$v) - crit(ref$fit$v), 3),
                  glmmTMB_fit_s = if (glmm) signif(tmb$fit$t, 3) else NA, speedup_fit_glmmTMB = if (glmm) round(tmb$fit$t / om_fit$t, 1) else NA,
                  glmmTMB_table_s = if (glmm) signif(tmb$tab$t, 3) else NA, speedup_table_glmmTMB = if (glmm) round(tmb$tab$t / om_tab$t, 1) else NA,
                  dcrit_glmmTMB = if (glmm) signif(crit(om_fit$v) - crit(tmb$fit$v), 3) else NA)
  message(sprintf("%s done", sc)); rows[[length(rows) + 1]] <- r
  rm(d, om_fit, om_tab, ref, tmb); invisible(gc())
}
res <- do.call(rbind, rows)
cat(sprintf("Single fits, one thread, median of repeated runs (R %s; omnireg %s, lme4 %s, lmerTest %s, glmmTMB %s; %s)\n", getRversion(),
            utils::packageVersion("omnireg"), utils::packageVersion("lme4"), utils::packageVersion("lmerTest"), utils::packageVersion("glmmTMB"),
            utils::sessionInfo()$running))
cat("Linear models: REML; table = fit + coefficient table with Satterthwaite p values (lmerTest for lme4). GLMMs: Laplace, z tests.\n\n")
lm_cols <- c("scenario", "n", "reference", "ref_fit_s", "omnireg_fit_s", "speedup_fit", "ref_table_s", "omnireg_table_s", "speedup_table", "dcrit")
print(knitr::kable(res[substr(res$scenario, 1, 1) == "L", lm_cols], format = "pipe", row.names = FALSE))
cat("\n")
print(knitr::kable(res[substr(res$scenario, 1, 1) == "G", c(lm_cols, "glmmTMB_fit_s", "speedup_fit_glmmTMB", "glmmTMB_table_s", "speedup_table_glmmTMB", "dcrit_glmmTMB")],
                   format = "pipe", row.names = FALSE))

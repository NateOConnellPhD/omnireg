# Optimizer checks: many random starting values reach the same maximum; the estimates do not depend on the number of
# threads (sums over observations are formed in row order whatever the thread count).
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths())); suppressMessages({ library(omnireg); library(lme4) })
options(width = 200); out <- list()
add <- function(check, disc, tol) out[[length(out) + 1]] <<- data.frame(check, discrepancy = signif(disc, 3), tol, pass = isTRUE(disc <= tol), row.names = NULL)
starts <- function(label, expr_fit, nstart = 15, sd = 1) {
  f0 <- expr_fit(NULL); np <- f0$map$npsi; ll0 <- as.numeric(logLik(f0)); set.seed(1)
  lls <- vapply(seq_len(nstart), function(i) {
    ps <- f0$opt_par[seq_len(np)] + rnorm(np, 0, sd); ps <- pmin(pmax(ps, f0$map$lower + 1e-3), f0$map$upper - 1e-3)
    as.numeric(logLik(suppressWarnings(expr_fit(list(psi = ps))))) }, 0)
  add(sprintf("%s: %d random starts, max logLik shortfall from the default start", label, nstart), max(ll0 - lls), 1e-7)
  add(sprintf("%s: no start beats the default start", label), max(0, max(lls) - ll0), 1e-7)
}
data(sleepstudy); gt <- grouseticks; cb <- cbpp
starts("LMM (Days | Subject)", function(s) reg(Reaction ~ Days + (Days | Subject), sleepstudy, start = s))
starts("binomial GLMM (1 | herd)", function(s) reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial(), start = s))
starts("Poisson GLMM, two terms", function(s) reg(TICKS ~ YEAR + scale(HEIGHT) + (1 | BROOD) + (1 | LOCATION), gt, family = poisson(), start = s))
starts("NB GLMM", function(s) reg(TICKS ~ YEAR + (1 | BROOD), gt, family = nbinom2(), start = s))
if (requireNamespace("ordinal", quietly = TRUE)) { data(wine, package = "ordinal")
  starts("ordinal mixed (1 | judge)", function(s) reg(rating ~ temp + contact + (1 | judge), wine, family = cumulative(), start = s)) }
# thread counts: 1 vs 2 on data above the parallel threshold (20,000 rows)
set.seed(2); G <- 400; n <- 60000; g <- sample(G, n, TRUE); x <- rnorm(n); u <- rnorm(G)
d <- data.frame(x, g = factor(g), y = 1 + x + u[g] + rnorm(n), yb = rbinom(n, 1, plogis(-0.5 + x + u[g])), yc = rpois(n, exp(0.2 + 0.3 * x + 0.5 * u[g])))
for (m in list(list("LMM", y ~ x + (1 + x | g), gaussian()), list("binomial GLMM", yb ~ x + (1 | g), binomial()), list("Poisson GLMM", yc ~ x + (1 | g), poisson()))) {
  options(omnireg.threads = 1); a <- reg(m[[2]], d, family = m[[3]]); options(omnireg.threads = 2); b <- reg(m[[2]], d, family = m[[3]])
  add(sprintf("%s, n = 60,000: 1 vs 2 threads, max |difference| in beta, theta, logLik", m[[1]]),
      max(abs(c(a$beta - b$beta, a$opt_par - b$opt_par, as.numeric(logLik(a) - logLik(b))))), 1e-12)
}
res <- do.call(rbind, out); print(res, row.names = FALSE); cat("\nfailed:", sum(!res$pass), "of", nrow(res), "\n")

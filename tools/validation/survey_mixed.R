# Survey-weighted mixed models (multilevel pseudo-likelihood) against WeMix (benchmark only): estimates, pseudo-log-
# likelihood and design-based SEs for a random-intercept and a random-slope LMM and a logistic GLMM (adaptive quadrature).
# WeMix does not rescale the unit weights, so the comparison uses scale = "none". Its SEs differ in the 4th digit:
# omnireg's sandwich equals the one built from the closed-form pseudo-likelihood by numerical differentiation to 8
# digits (tests/testthat/test-survey-mixed.R), WeMix's own approximation does not.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
suppressMessages({ library(omnireg); library(WeMix) }); options(width = 200)
out <- list(); add <- function(check, disc, tol) out[[length(out) + 1]] <<- data.frame(check, discrepancy = signif(disc, 3), tol, pass = isTRUE(disc <= tol))
sim <- function(seed, slope = FALSE) { set.seed(seed); G <- 60; nj <- sample(5:15, G, TRUE); g <- rep(seq_len(G), nj); n <- length(g)
  d <- data.frame(g = factor(g), x = rnorm(n)); u <- rnorm(G, 0, 0.8); u1 <- if (slope) rnorm(G, 0, 0.4) else 0
  d$y <- 1 + (0.5 + if (slope) u1[g] else 0) * d$x + u[g] + rnorm(n); d$yb <- rbinom(n, 1, plogis(-0.2 + 0.7 * d$x + u[g]))
  d$w2 <- runif(G, 1, 4)[g]; d$w1 <- runif(n, 0.5, 3); d }
for (case in list(list("random intercept LMM", y ~ x + (1 | g), FALSE, gaussian()), list("random slope LMM", y ~ x + (1 + x | g), TRUE, gaussian()),
                  list("logistic GLMM, 13 nodes", yb ~ x + (1 | g), FALSE, binomial()))) {
  d <- sim(10, case[[3]]); glmm <- case[[4]]$family == "binomial"
  t0 <- Sys.time(); a <- reg(case[[2]], d, family = case[[4]], nAGQ = if (glmm) 13 else 1, design = svy_design(weights = ~ w2 + w1, scale = "none")); t1 <- Sys.time()
  m <- if (glmm) mix(case[[2]], data = d, family = binomial(link = "logit"), nQuad = 13, weights = c("w1", "w2"), cWeights = TRUE)
       else mix(case[[2]], data = d, weights = c("w1", "w2"), cWeights = TRUE); t2 <- Sys.time()
  add(paste0(case[[1]], ": pseudo-logLik omnireg - WeMix"), abs(as.numeric(a$logLik) - m$lnl), 1e-6)
  add(paste0(case[[1]], ": max |beta difference|"), max(abs(a$beta - m$coef)), 1e-6)
  add(paste0(case[[1]], ": SE relative difference (WeMix's approximation)"), max(abs(sqrt(diag(a$vcov)) - m$SE) / m$SE), 5e-3)
  cat(sprintf("%s: omnireg %.2f s, WeMix %.2f s\n", case[[1]], as.numeric(t1 - t0, units = "secs"), as.numeric(t2 - t1, units = "secs")))
}
res <- do.call(rbind, out); print(res, row.names = FALSE); cat("\nfailed:", sum(!res$pass), "of", nrow(res), "\n")

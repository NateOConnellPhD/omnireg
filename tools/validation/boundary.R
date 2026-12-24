# Variance components at the boundary: fits must converge to the optimum (cross-checked with lme4's deviance), be
# flagged when singular, and stop with a clear message when the model is not identifiable.
source(file.path("tools", "validation", "harness.R"))
rows <- list()
# a case passes when omnireg's optimum is at least as good as lme4's by both packages' objectives
add <- function(name, r, extra = "") { v <- verdict(r)
  rows[[length(rows) + 1]] <<- data.frame(case = name, omni_dev = r$omni_dev_at_omni, lme4_dev_at_lme4 = r$ref_dev_at_ref,
    omni_minus_lme4_by_lme4 = r$ref_dev_at_omni - r$ref_dev_at_ref, grad_SE = signif(r$grad_SE, 2), singular_omni = extra,
    pass = isTRUE(v$omni_better_own && v$omni_better_ref), row.names = NULL) }
both <- function(name, form, d, fam = NULL) {
  if (is.null(fam)) { fo <- reg(form, d); fl <- suppressMessages(suppressWarnings(lmer(form, d))); r <- cross_lmm(name, fo, fl) }
  else { fo <- reg(form, d, family = fam); fl <- suppressMessages(suppressWarnings(glmer(form, d, family = fam))); r <- cross_glmm(name, fo, fl, form, d, fam) }
  add(name, r, sprintf("omnireg %s / lme4 %s", isTRUE(reg_singular(fo)), isSingular(fl)))
}
set.seed(21); G <- 25; g <- rep(1:G, each = 6); x <- rnorm(150)
both("true RE variance 0 (LMM)", y ~ x + (1 | g), data.frame(y = 1 + x + rnorm(150), x, g = factor(g)))
both("true RE variance 0 (binomial)", y ~ x + (1 | g), data.frame(y = rbinom(150, 1, plogis(x)), x, g = factor(g)), binomial())
g3 <- rep(1:3, each = 30); x3 <- rnorm(90)
both("3 groups (LMM)", y ~ x + (1 | g), data.frame(y = x3 + rnorm(3)[g3] + rnorm(90), x = x3, g = factor(g3)))
g2 <- rep(1:2, each = 40); x2 <- rnorm(80)
both("2 groups (LMM)", y ~ x + (1 | g), data.frame(y = x2 + c(-1, 1)[g2] + rnorm(80), x = x2, g = factor(g2)))
both("3 groups (Poisson)", y ~ x + (1 | g), data.frame(y = rpois(90, exp(0.5 + 0.3 * x3 + rnorm(3, 0, 0.5)[g3])), x = x3, g = factor(g3)), poisson())
xg <- rnorm(G)[g]   # slope variable constant within groups
both("slope variable constant within groups", y ~ xg + (1 + xg | g), data.frame(y = 1 + xg + rnorm(G)[g] + rnorm(150), xg, g = factor(g)))
both("RE SD 100, residual SD 0.01", y ~ x + (1 | g), data.frame(y = 1 + x + rnorm(G, 0, 100)[g] + rnorm(150, 0, 0.01), x, g = factor(g)))
both("observation-level RE (Poisson overdispersion)", y ~ x + (1 | obs), data.frame(y = rnbinom(150, mu = exp(1 + 0.5 * x), size = 2), x, obs = factor(1:150)), poisson())
res <- do.call(rbind, rows); options(width = 220); print(res, row.names = FALSE)
nfail <- sum(!res$pass); nchk <- nrow(res)
cat("\nNot identifiable (expect a clear error, or a singular fit with the variance at zero):\n")
try1 <- function(lbl, expr) {
  r <- tryCatch({ f <- force(expr); if (isTRUE(reg_singular(f))) "fitted, singular" else "fitted (no error)" }, error = function(e) paste("error:", conditionMessage(e)))
  cat(sprintf("  %-55s %s\n", lbl, r)); nchk <<- nchk + 1; if (!grepl("^error|singular", r)) nfail <<- nfail + 1
}
try1("LMM, every group a single observation", reg(y ~ x + (1 | obs), data.frame(y = rnorm(150), x, obs = factor(1:150))))
dc <- data.frame(y = 1 + rnorm(G)[g] + rnorm(150), gf = factor(g), g = factor(g))
try1("group factor as fixed effect plus (1 | g)", reg(y ~ gf + (1 | g), dc))
cat("\nfailed:", nfail, "of", nchk, "\n")

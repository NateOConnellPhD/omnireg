test_that("average predictions, comparisons and slopes match marginaleffects", {
  skip_if_not_installed("marginaleffects")
  # simulated data without separation (in mtcars, vs is 0 for every 8-cylinder car, so the fit drifts
  # with each algorithm's stopping rule and the standard errors are not defined)
  set.seed(42); n <- 300
  d <- data.frame(wt = rnorm(n, 3, 0.8), hp = rnorm(n, 150, 50), cyl = factor(sample(c(4, 6, 8), n, TRUE)))
  d$vs <- rbinom(n, 1, plogis(1 - 0.8 * (d$wt - 3) - 0.01 * (d$hp - 150) + c(0, -0.5, -1)[as.integer(d$cyl)]))
  g <- glm(vs ~ wt + hp + cyl, d, family = binomial); f <- reg(vs ~ wt + hp + cyl, d, family = binomial())
  a <- reg_avg_predictions(f); b <- marginaleffects::avg_predictions(g)
  expect_equal(a$estimate, b$estimate, tolerance = 1e-7); expect_equal(a$std.error, b$std.error, tolerance = 1e-5)
  a <- reg_avg_comparisons(f, variables = "cyl"); b <- marginaleffects::avg_comparisons(g, variables = "cyl")
  expect_equal(a$estimate, b$estimate, tolerance = 1e-7); expect_equal(a$std.error, b$std.error, tolerance = 1e-5)
  a <- reg_avg_comparisons(f, variables = "cyl", comparison = "ratio"); b <- marginaleffects::avg_comparisons(g, variables = "cyl", comparison = "ratioavg")
  expect_equal(a$estimate, b$estimate, tolerance = 1e-7); expect_equal(a$std.error, b$std.error, tolerance = 1e-4)
  a <- reg_avg_slopes(f, variables = "wt", by = "cyl"); b <- marginaleffects::avg_slopes(g, variables = "wt", by = "cyl")
  expect_equal(a$estimate, b$estimate, tolerance = 1e-6); expect_equal(a$std.error, b$std.error, tolerance = 1e-4)
})

test_that("delta method matches car::deltaMethod", {
  skip_if_not_installed("car")
  m <- lm(mpg ~ wt + hp + qsec, mtcars); f <- reg(mpg ~ wt + hp + qsec, mtcars)
  a <- reg_hypothesis(f, "wt / hp"); b <- car::deltaMethod(m, "wt / hp")
  expect_equal(a$estimate, b$Estimate, tolerance = 1e-9); expect_equal(a$std.error, b$SE, tolerance = 1e-6)
  expect_equal(reg_hypothesis(f, function(b) b[2] * b[3])$estimate, unname(coef(m)[2] * coef(m)[3]), tolerance = 1e-9)
})

test_that("TOST matches marginaleffects::hypotheses equivalence", {
  skip_if_not_installed("marginaleffects")
  g <- glm(am ~ wt + hp, mtcars, family = binomial); f <- reg(am ~ wt + hp, mtcars, family = binomial())
  e1 <- reg_equivalence(f, c(-0.05, 0.05)); e2 <- marginaleffects::hypotheses(g, equivalence = c(-0.05, 0.05))
  expect_equal(e1$p.equivalence, as.numeric(e2$p.value.equiv), tolerance = 1e-5)
})

test_that("Johnson-Neyman bounds solve the significance boundary", {
  set.seed(1); d <- data.frame(x = rnorm(200), m = runif(200, -2, 3)); d$y <- 0.2 * d$x + 0.3 * d$x * d$m + rnorm(200)
  f <- reg(y ~ x * m, d); j <- reg_jn(f, "x", "m")
  V <- vcov(f); b <- f$beta; tcrit <- qt(0.975, f$nobs - 4)
  fz <- function(mm) (b["x"] + b["x:m"] * mm) / sqrt(V["x", "x"] + 2 * mm * V["x", "x:m"] + mm^2 * V["x:m", "x:m"]) - tcrit
  expect_equal(j$bounds[2], uniroot(fz, c(-1, 1), tol = 1e-12)$root, tolerance = 1e-7)
  expect_s3_class(plot(j), "ggplot")
})

test_that("multiple imputation pooling matches mice::pool", {
  skip_if_not_installed("mice")
  imp <- mice::mice(mice::nhanes2, m = 5, seed = 1, printFlag = FALSE)
  r <- reg_mi(chl ~ age + bmi + hyp, imp); g <- summary(mice::pool(with(imp, lm(chl ~ age + bmi + hyp))))
  expect_equal(r$pooled$estimate, g$estimate, tolerance = 1e-10); expect_equal(r$pooled$std.error, g$std.error, tolerance = 1e-10)
  expect_equal(r$pooled$df, g$df, tolerance = 1e-10); expect_equal(r$pooled$p.value, g$p.value, tolerance = 1e-10)
  set.seed(2); d <- data.frame(x = rnorm(150), z = rnorm(150)); d$y <- rbinom(150, 1, plogis(0.3 + 0.8 * d$x - 0.5 * d$z)); d$x[sample(150, 40)] <- NA
  imp2 <- mice::mice(d, m = 8, seed = 3, printFlag = FALSE)
  r2 <- reg_mi(y ~ x + z, imp2, family = binomial()); g2 <- summary(mice::pool(with(imp2, glm(y ~ x + z, family = binomial))))
  expect_equal(r2$pooled$estimate, g2$estimate, tolerance = 1e-7); expect_equal(r2$pooled$std.error, g2$std.error, tolerance = 1e-5)
  e <- reg_mi_effects(r, ~ age); expect_equal(nrow(e$means), 3)
})

test_that("effect sizes match effectsize and emmeans", {
  skip_if_not_installed("effectsize"); skip_if_not_installed("car"); skip_if_not_installed("emmeans")
  d <- mtcars; d$cyl <- factor(d$cyl); d$am <- factor(d$am)
  op <- options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(op))
  m <- lm(mpg ~ wt + cyl * am, d); f <- reg(mpg ~ wt + cyl * am, d)
  a <- reg_eta2(f); A3 <- car::Anova(m, type = 3)
  e <- suppressMessages(effectsize::eta_squared(A3, partial = TRUE, alternative = "greater")); o <- suppressMessages(effectsize::omega_squared(A3, partial = TRUE))
  k <- match(e$Parameter, a$term)
  expect_equal(a$eta2_partial[k], e$Eta2_partial, tolerance = 1e-10); expect_equal(a$CI_low[k], e$CI_low, tolerance = 1e-5)
  expect_equal(a$omega2_partial[k], pmax(o$Omega2_partial, 0), tolerance = 1e-10)
  options(op)
  m2 <- lm(mpg ~ wt * hp + cyl, d); f2 <- reg(mpg ~ wt * hp + cyl, d)
  for (meth in c("refit", "basic")) { a <- reg_std_coef(f2, meth); b <- effectsize::standardize_parameters(m2, method = meth)
    expect_equal(a$std_coef[match(b$Parameter, a$term)], b$Std_Coefficient, tolerance = 1e-8) }
  expect_equal(reg_std_coef(f2, "posthoc")$std_coef[6], reg_std_coef(f2, "refit")$std_coef[6], tolerance = 1e-8)
  es <- summary(emmeans::eff_size(emmeans::emmeans(m2, ~ cyl), sigma = sigma(m2), edf = Inf))
  cd <- reg_cohens_d(f2, ~ cyl, sigma = "residual", adjust = "none")
  expect_equal(cd$d, es$effect.size, tolerance = 1e-8); expect_equal(cd$std.error, es$SE, tolerance = 1e-8)
})

test_that("simulation power agrees with analytic power", {
  set.seed(1); d <- data.frame(g = factor(rep(c("a", "b"), each = 20))); d$y <- rnorm(40) + 0.5 * (d$g == "b")
  f <- reg(y ~ g, d)
  pw <- reg_power(f, "g", nsim = 1500, coef = c(gb = 0.6), seed = 1, parallel = FALSE)
  an <- power.t.test(n = 20, delta = 0.6, sd = f$sigma)$power
  expect_true(abs(pw$power - an) < 4 * sqrt(an * (1 - an) / 1500))
  pw2 <- reg_power(reg(Reaction ~ Days + (1 | Subject), lme4::sleepstudy), "Days", nsim = 20, coef = c(Days = 3), along = "Subject", n = c(4, 8), seed = 2, parallel = FALSE)
  expect_equal(nrow(pw2), 2); expect_equal(pw2$failed, c(0, 0))
})

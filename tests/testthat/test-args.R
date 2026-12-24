test_that("arguments a kind of model cannot use are errors; defaults and computational settings pass", {
  set.seed(8); n <- 200
  d <- data.frame(x = rnorm(n), g = factor(rep(1:20, each = 10)), t = rexp(n), s = rbinom(n, 1, 0.8))
  d$y <- 1 + d$x + rnorm(20)[d$g] + rnorm(n); d$k <- rpois(n, exp(0.3 * d$x))
  expect_error(reg(survival::Surv(t, s) ~ x, d, REML = FALSE), "Cox models: `REML` has no effect")
  expect_error(reg(k ~ x, d, family = poisson(), id = g, correlation = nlme::corAR1()), "GEE: `correlation` has no effect")
  expect_error(reg(y ~ x, d, prior = reg_prior(), chains = 2), "`prior`, `chains` have no effect.*method = .bayes.")
  expect_error(reg(y ~ x, d, tune = "cv"), "`tune` has no effect")
  expect_error(reg(y ~ x, d, corstr = "ar1"), "`corstr` has no effect")
  expect_error(reg(y ~ x, d, penalty = lasso(), ziformula = ~ 1), "penalized fits: `ziformula` has no effect")
  expect_error(reg(y ~ x, d, family = quantile_family(0.5), cov = list()), "quantile regression: `cov` has no effect")
  # the same arguments at their defaults, and how the fit is computed, are accepted
  f0 <- reg(y ~ x + (1 | g), d)
  f1 <- reg(y ~ x + (1 | g), d, corstr = "independence", tune = NULL, ziformula = ~ 0, chains = 4, penalty = "none",
            method = "likelihood", control = list(), factorization = "auto", start = NULL)
  expect_equal(f1$beta, f0$beta)
  expect_silent(reg(k ~ x, d, family = poisson(), id = g, corstr = "exchangeable", REML = NULL))
})

test_that("piecewise-exponential fits expand per-subject weights and offsets", {
  skip_if_not_installed("survival")
  set.seed(4); n <- 300; d <- data.frame(x = rnorm(n), w = runif(n, 0.5, 2), o = rnorm(n, 0, 0.3))
  d$t <- rexp(n, exp(-1 + 0.5 * d$x + d$o)); d$s <- rbinom(n, 1, 0.8)
  f <- reg(survival::Surv(t, s) ~ x, d, family = pw_exp(cuts = c(0.5, 1.5)), weights = w, offset = o)
  sp <- survival::survSplit(d, cut = c(0.5, 1.5), end = "t", event = "s", start = "t0", episode = "k")
  g <- glm(s ~ 0 + factor(k) + x + offset(log(t - t0) + o), poisson, sp, weights = w)
  expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-8)
  expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = 1e-10)
})

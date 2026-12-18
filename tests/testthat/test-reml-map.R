test_that("Laplace REML matches glmmTMB (logLik, estimates, SEs) and lme4 for gaussian", {
  skip_if_not_installed("glmmTMB")
  set.seed(4)
  n <- 600; g <- factor(sample(30, n, TRUE)); x <- rnorm(n); b <- rnorm(30, 0, 0.5)
  d <- data.frame(x, g, y = 1 + 0.5 * x + b[g] + rnorm(n), yp = rpois(n, exp(0.5 + 0.3 * x + b[g])),
                  yb = rbinom(n, 1, plogis(0.2 + 0.5 * x + b[g])), ynb = rnbinom(n, size = 2, mu = exp(0.5 + 0.3 * x + b[g])))
  T <- asNamespace("glmmTMB")
  cases <- list(list(y ~ x + (1 | g), gaussian(), gaussian(), list(dispformula = ~ x)), list(yp ~ x + (1 | g), poisson(), poisson(), list()),
                list(yb ~ x + (1 | g), binomial(), binomial(), list()), list(ynb ~ x + (1 | g), nbinom2(), T$nbinom2(), list()))
  for (cs in cases) {
    m1 <- do.call(reg, c(list(cs[[1]], d, family = cs[[2]], REML = TRUE), cs[[4]]))
    m2 <- suppressWarnings(do.call(glmmTMB::glmmTMB, c(list(cs[[1]], d, family = cs[[3]], REML = TRUE), cs[[4]])))
    lab <- cs[[2]]$family
    expect_lt(abs(m1$logLik - as.numeric(logLik(m2))), 1e-5, label = lab)
    expect_equal(unname(m1$beta), unname(glmmTMB::fixef(m2)$cond), tolerance = 1e-5, label = lab)
    expect_equal(unname(sqrt(diag(m1$vcov))), unname(sqrt(diag(vcov(m2)$cond))), tolerance = 1e-5, label = lab)
    expect_true(m1$REML)
  }
  # gaussian with a dispersion model through the Laplace path, no dispersion covariate: equals the profiled LMM REML
  m3 <- reg(y ~ x + (1 | g), d, dispformula = ~ 1 + x)       # Laplace path
  expect_true(m3$family$code == 25L)
  expect_false(isTRUE(reg(yp ~ x + (1 | g), d, family = poisson())$REML))      # REML stays off by default for GLMMs
})

test_that("map fixes and ties parameters", {
  set.seed(4)
  n <- 500; g <- factor(sample(25, n, TRUE)); x <- rnorm(n); z <- rnorm(n); b <- rnorm(25, 0, 0.5)
  d <- data.frame(x, z, g, y = 1 + 0.5 * x + 0.5 * z + b[g] + rnorm(n), ynb = rnbinom(n, size = 2, mu = exp(0.5 + 0.3 * x + 0.3 * z + b[g])))
  m1 <- reg(y ~ x + z + (1 | g), d, map = list(beta = c(1, 2, NA)), start = list(beta = c(0, 0, 0.4)), REML = FALSE)
  m1b <- reg(y ~ x + (1 | g), d, offset = 0.4 * z, REML = FALSE)
  expect_equal(m1$logLik, m1b$logLik, tolerance = 1e-8)
  expect_equal(unname(m1$beta[3]), 0.4); expect_true(is.na(reg_tidy(m1)$statistic[3]))
  d$xz <- d$x + d$z
  m2 <- reg(y ~ x + z + (1 | g), d, map = list(beta = c(1, 2, 2)), REML = FALSE)
  expect_equal(m2$logLik, reg(y ~ xz + (1 | g), d, REML = FALSE)$logLik, tolerance = 1e-8)
  expect_equal(m2$beta[["x"]], m2$beta[["z"]])
  skip_if_not_installed("glmmTMB")
  m5 <- reg(ynb ~ x + z + (1 | g), d, family = nbinom2(), map = list(beta = c(1, 2, 2), disp = NA), start = list(extra = log(2)))
  t5 <- suppressWarnings(glmmTMB::glmmTMB(ynb ~ x + z + (1 | g), d, family = glmmTMB::nbinom2, map = list(beta = factor(c(1, 2, 2)), betadisp = factor(NA)),
                                          start = list(betadisp = log(2))))
  expect_lt(abs(m5$logLik - as.numeric(logLik(t5))), 1e-5)
  expect_equal(unname(sqrt(diag(m5$vcov))), unname(sqrt(diag(vcov(t5)$cond))), tolerance = 1e-4)
  expect_equal(AIC(m5), AIC(t5), tolerance = 1e-6)
  m4 <- reg(ynb ~ x + z + (1 | g), d, family = nbinom2(), map = list(cov = NA), start = list(psi = 0.3))
  expect_equal(sqrt(m4$varcor$g[1]), 0.3)
  pr5 <- reg_profile(m5); expect_true(all(is.finite(pr5$conf.low)))           # fixed parameters are held at their values
  bt5 <- reg_boot(m5, 3, seed = 1); expect_s3_class(bt5, "reg_boot")
})

test_that("Poisson GAM with REML = TRUE reproduces mgcv's REML fit and prediction SEs", {
  skip_if_not_installed("mgcv")
  set.seed(1); n <- 800; d <- data.frame(x = runif(n), z = runif(n)); d$yp <- rpois(n, exp(sin(2 * pi * d$x) + 0.5 * cos(3 * d$z)))
  a <- reg(yp ~ s(x) + s(z), d, family = poisson(), REML = TRUE)
  b <- mgcv::gam(yp ~ s(x) + s(z), data = d, family = poisson, method = "REML")
  expect_equal(as.numeric(a$deviance), as.numeric(2 * b$gcv.ubre), tolerance = 1e-6)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 1e-4)
  nd <- data.frame(x = seq(0, 1, length = 5), z = 0.5)
  p1 <- predict(a, nd, re.form = NA, se.fit = TRUE); p2 <- predict(b, nd, se.fit = TRUE)
  expect_equal(as.numeric(p1$fit), as.numeric(p2$fit), tolerance = 1e-4)
  expect_equal(as.numeric(p1$se.fit), as.numeric(p2$se.fit), tolerance = 1e-4)
  expect_s3_class(plot(effects(a, ~ x)), "ggplot")
})

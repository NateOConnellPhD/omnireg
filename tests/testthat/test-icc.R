# ICC confidence intervals (reg_icc): profile likelihood against brute-force profiles of lme4's and glmmTMB's
# criteria, the F interval against psych::ICC, and the parametric bootstrap

q95 <- stats::qchisq(0.95, 1)
icc_roots <- function(Df, est, D0) {
  f <- function(r) Df(r) - D0 - q95
  c(if (f(1e-10) > 0) stats::uniroot(f, c(1e-10, est), tol = 1e-12)$root else 0, stats::uniroot(f, c(est, 0.999999), tol = 1e-12)$root)
}

test_that("linear mixed models: the REML and ML profiles of the ICC equal brute-force profiles of lme4's criterion", {
  skip_if_not_installed("lme4")
  set.seed(11); k <- 30; d <- data.frame(g = factor(rep(1:k, times = sample(3:9, k, TRUE))))
  d$x <- rnorm(nrow(d)); d$y <- 1 + 0.5 * d$x + rnorm(k, sd = 0.6)[d$g] + rnorm(nrow(d))
  for (REML in c(TRUE, FALSE)) {
    a <- reg_icc(reg(y ~ x + (1 | g), d, REML = REML))
    dv <- lme4::lmer(y ~ x + (1 | g), d, REML = REML, devFunOnly = TRUE)
    th <- stats::optimize(dv, c(0, 5), tol = 1e-12)$minimum
    ci <- icc_roots(function(r) dv(sqrt(r / (1 - r))), th^2 / (1 + th^2), dv(th))
    expect_equal(a$icc, th^2 / (1 + th^2), tolerance = 1e-4)
    expect_equal(c(a$conf.low, a$conf.high), ci, tolerance = 1e-6)
    expect_identical(a$method, "profile")
  }
  set.seed(12); n <- 500; d2 <- data.frame(g = factor(sample(1:25, n, TRUE)), h = factor(sample(1:15, n, TRUE)), x = rnorm(n))
  d2$y <- d2$x + rnorm(25, sd = 0.7)[d2$g] + rnorm(15, sd = 0.4)[d2$h] + rnorm(n)
  a2 <- reg_icc(reg(y ~ x + (1 | g) + (1 | h), d2))
  dv2 <- lme4::lmer(y ~ x + (1 | g) + (1 | h), d2, REML = TRUE, devFunOnly = TRUE)
  o <- stats::optim(c(0.5, 0.5), dv2, method = "L-BFGS-B", lower = 0)
  for (j in 1:2) {
    Df <- function(r) stats::optimize(function(t2) { tt <- numeric(2); tt[-j] <- t2; tt[j] <- sqrt(r * (1 + t2^2) / (1 - r)); dv2(tt) }, c(0, 5), tol = 1e-10)$objective
    expect_equal(c(a2$conf.low[j], a2$conf.high[j]), icc_roots(Df, o$par[j]^2 / (1 + sum(o$par^2)), o$value), tolerance = 1e-6)
  }
  expect_equal(a2$icc, unname(reg_r2(reg(y ~ x + (1 | g) + (1 | h), d2))$ICC), tolerance = 1e-12)
})

test_that("binomial GLMM: the Laplace profile of the latent-scale ICC equals a brute-force profile of glmmTMB's objective", {
  skip_if_not_installed("glmmTMB"); suppressWarnings(loadNamespace("glmmTMB"))
  set.seed(13); k <- 40; d <- data.frame(g = factor(rep(1:k, each = 12)), x = rnorm(480))
  d$y <- rbinom(480, 1, plogis(-0.3 + 0.6 * d$x + rnorm(k, sd = 0.9)[d$g]))
  a <- reg_icc(reg(y ~ x + (1 | g), d, family = binomial()))
  t3 <- suppressWarnings(glmmTMB::glmmTMB(y ~ x + (1 | g), d, family = binomial)); ob <- t3$obj
  o <- stats::optim(t3$fit$par, function(p) ob$fn(p), method = "BFGS", control = list(reltol = 1e-15))
  c0 <- pi^2 / 3; est <- unname(exp(2 * o$par[3]) / (exp(2 * o$par[3]) + c0))
  Df <- function(r) 2 * stats::optim(o$par[1:2], function(b) ob$fn(c(b, 0.5 * log(r * c0 / (1 - r)))), method = "BFGS", control = list(reltol = 1e-15))$value
  expect_equal(a$icc, est, tolerance = 1e-5)
  expect_equal(c(a$conf.low, a$conf.high), icc_roots(Df, est, 2 * o$value), tolerance = 1e-6)
})

test_that("F interval equals psych::ICC's ICC(1); unequal sizes use Searle's n0", {
  skip_if_not_installed("psych")
  set.seed(14); k <- 20; m <- 6; d <- data.frame(g = factor(rep(1:k, each = m))); d$y <- rnorm(k, sd = 0.8)[d$g] + rnorm(k * m)
  a <- reg_icc(reg(y ~ 1 + (1 | g), d), method = "F")
  ps <- psych::ICC(matrix(d$y, k, m, byrow = TRUE), lmer = FALSE)$results
  expect_equal(c(a$icc, a$conf.low, a$conf.high), unname(unlist(ps[1, c("ICC", "lower bound", "upper bound")])), tolerance = 1e-10)
  expect_match(attr(a, "note"), "exact")
  du <- d[-c(1:3, 20:21), ]; au <- reg_icc(reg(y ~ 1 + (1 | g), du), method = "F")
  ni <- table(du$g); N <- sum(ni); expect_match(attr(au, "note"), sprintf("%.3f", (N - sum(ni^2) / N) / (k - 1)))
  expect_error(reg_icc(reg(y ~ x + (1 | g), transform(d, x = rnorm(nrow(d)))), method = "F"), "one-way")
})

test_that("bootstrap intervals, the automatic choice and errors", {
  set.seed(31); k <- 25; d <- data.frame(g = factor(rep(1:k, each = 6)), x = rnorm(150)); u <- rnorm(k, sd = 0.7)
  d$y <- 1 + (0.5 + rnorm(k, sd = 0.3)[d$g]) * d$x + u[d$g] + rnorm(150)
  fs <- reg(y ~ x + (x | g), d)
  b <- reg_icc(fs, B = 100, seed = 1)
  expect_identical(b$method, "boot"); expect_equal(b$icc, unname(reg_r2(fs)$ICC))
  expect_true(b$conf.low < b$icc && b$icc < b$conf.high)
  expect_equal(reg_icc(fs, B = 100, seed = 1), b)
  expect_error(reg_icc(fs, method = "profile"), "not a scalar random intercept")
  expect_error(reg_icc(reg(y ~ x, d)), "no random-effects")
  d$cnt <- rpois(150, exp(0.2 + 0.5 * u[d$g]))
  fp <- reg(cnt ~ x + (1 | g), d, family = poisson())
  expect_error(reg_icc(fp, method = "profile"), "depends on the mean")
  expect_identical(reg_icc(fp, B = 30, seed = 2)$method, "boot")
  d$o <- cut(d$y, c(-Inf, 0, 1, 2, Inf), ordered_result = TRUE)
  ao <- reg_icc(reg(o ~ x + (1 | g), d, family = cumulative()))
  expect_identical(ao$method, "profile"); expect_true(ao$conf.low < ao$icc && ao$icc < ao$conf.high)
})

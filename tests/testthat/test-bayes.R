fd_grad_check <- function(f0, pr, h = 1e-6) {
  lay <- omnireg:::bayes_layout(f0, pr); x <- omnireg:::bayes_init(f0, lay, TRUE)
  if (lay$offV >= 0) x[lay$offV + seq_len(lay$q)] <- stats::rnorm(lay$q, 0, .5)
  pt <- omnireg:::engine_new(f0$eng); l <- omnireg:::bayes_logp(pt, lay, x)
  gn <- vapply(seq_along(x), function(j) { a <- b <- x; a[j] <- a[j] + h; b[j] <- b[j] - h
    (omnireg:::bayes_logp(pt, lay, a)$lp - omnireg:::bayes_logp(pt, lay, b)$lp) / (2 * h) }, 0)
  max(abs(l$grad - gn) / (1 + abs(gn)))
}

test_that("log-posterior gradients match finite differences for every model path", {
  set.seed(3); n <- 300
  d <- data.frame(g = factor(sample(12, n, TRUE)), x = rnorm(n), z = rnorm(n))
  d$y <- d$x + rnorm(12)[d$g] * (1 + 0.5 * d$z) + rnorm(n)
  d$yo <- cut(d$x + rnorm(12)[d$g] + rlogis(n), c(-Inf, -1, 0.5, Inf))
  d$yc <- rnbinom(n, mu = exp(0.5 + 0.3 * d$x + rnorm(12, 0, .4)[d$g]), size = 2) * rbinom(n, 1, 0.8)
  d$yb <- rbinom(n, 1, plogis(d$x + rnorm(12)[d$g]))
  expect_lt(fd_grad_check(reg(y ~ x + (1 + z | g), d), reg_prior()), 1e-5)                                         # collapsed
  expect_lt(fd_grad_check(reg(y ~ x + (1 + z | g), d), reg_prior(b = list(x = "normal(1, 0.5)"), cor = "lkj(2)")), 1e-5)
  expect_lt(fd_grad_check(reg(y ~ x + (1 + z | g), d), reg_prior(b = "student_t(3, 0, 5)", sd = "half_t(3, 2)")), 1e-5)  # beta sampled
  expect_lt(fd_grad_check(reg(yb ~ x + (1 | g), d, family = binomial()), reg_prior(b = "normal(0, 5)")), 1e-5)
  expect_lt(fd_grad_check(reg(yo ~ x + (1 | g), d, family = cumulative()), reg_prior()), 1e-5)
  expect_lt(fd_grad_check(reg(yc ~ x + (1 | g), d, family = nbinom2(), ziformula = ~ 1), reg_prior(extra = "normal(0, 3)")), 1e-5)
  expect_lt(fd_grad_check(reg(y ~ x + diag(1 + z | g), d), reg_prior()), 1e-5)
})

test_that("Bayesian LMM posterior centres on the REML fit and the sampler diagnostics are clean", {
  data(sleepstudy, package = "lme4")
  fb <- reg(Reaction ~ Days + (Days | Subject), sleepstudy, method = "bayes", chains = 2, iter = 1000, seed = 7)
  f0 <- reg(Reaction ~ Days + (Days | Subject), sleepstudy)
  expect_equal(unname(fb$beta), unname(f0$beta), tolerance = 0.02)
  expect_true(all(fb$bayes$diagnostics[, "rhat"] < 1.02))
  expect_equal(fb$bayes$divergences, 0)
  tab <- summary(fb)$posterior; expect_true(all(c("Days", "sigma", "sd(Subject: Days)") %in% tab$term))
  e <- effects(fb, ~ 1); expect_s3_class(e, "reg_effects")
  expect_equal(dim(reg_draws(fb)), c(1000, 6))
  expect_s3_class(plot(fb, type = "trace"), "ggplot")
})

test_that("conjugate normal linear model: posterior mean and SD of beta are exact", {
  set.seed(1); n <- 200; d <- data.frame(x = rnorm(n)); d$y <- 1 + 2 * d$x + rnorm(n)
  fb <- reg(y ~ x, d, method = "bayes", chains = 2, iter = 2000, seed = 2)
  # flat priors on beta, flat on sigma: beta | y is multivariate t with n - p - 1 df around the LS estimate
  ls <- lm(y ~ x, d); s2 <- sum(resid(ls)^2) / (n - 2 - 1); V <- s2 * summary(ls)$cov.unscaled * (n - 3) / (n - 5)
  expect_equal(unname(fb$beta), unname(coef(ls)), tolerance = 0.01)
  expect_equal(unname(sqrt(diag(fb$vcov))), unname(sqrt(diag(V))), tolerance = 0.05)
})

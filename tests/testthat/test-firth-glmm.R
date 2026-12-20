test_that("Firth's penalty with random effects: finite under separation, logistf at zero variance", {
  set.seed(4); G <- 20; d <- data.frame(g = factor(rep(1:G, each = 8)), x = rnorm(160), z = rbinom(160, 1, 0.3))
  d$y <- rbinom(160, 1, plogis(-1 + 0.8 * d$x + rnorm(G, 0, 0.8)[d$g])); d$y[d$z == 1] <- 1
  expect_warning(o0 <- reg(y ~ x + z + (1 | g), d, family = binomial()), "separated"); of <- reg(y ~ x + z + (1 | g), d, family = binomial(), penalty = "firth")
  expect_gt(abs(fixef(o0)[["z"]]), 15); expect_lt(abs(fixef(of)[["z"]]), 10)
  expect_true(all(is.finite(sqrt(diag(vcov(of))))))
  expect_match(omnireg:::model_title(of), "Firth")
  d2 <- d; d2$y <- rbinom(160, 1, plogis(-1 + 0.8 * d$x)); d2$y[d2$z == 1] <- 1
  a <- reg(y ~ x + z + (1 | g), d2, family = binomial(), penalty = "firth", map = list(theta = NA), start = list(psi = 0))
  b <- reg(y ~ x + z, d2, family = binomial(), penalty = "firth")
  expect_equal(unname(fixef(a)), unname(fixef(b)), tolerance = 1e-8)
  skip_if_not_installed("logistf")
  expect_equal(unname(fixef(a)), unname(coef(logistf::logistf(y ~ x + z, d2))), tolerance = 1e-5)
})

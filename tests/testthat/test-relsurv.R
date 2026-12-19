test_that("relative survival (expected hazards) in Royston-Parmar and generalized gamma models", {
  set.seed(3); n <- 800; x <- rnorm(n); age <- runif(n, 50, 80)
  hstar <- 0.0001 * exp(0.08 * (age - 50))
  te <- rweibull(n, 1.2, 2000 * exp(-0.4 * x)); tp <- rexp(n, hstar); cc <- runif(n, 500, 4000)
  t <- pmin(te, tp, cc); d <- as.numeric(t < cc); dat <- data.frame(t, d, x, bh = hstar, zero = 0)
  f0 <- reg(Surv(t, d) ~ x, dat, family = flexsurv_rp(k = 2)); fz <- reg(Surv(t, d) ~ x, dat, family = flexsurv_rp(k = 2, bhazard = ~ zero))
  expect_equal(fz$logLik, f0$logLik, tolerance = 1e-8); expect_equal(unname(fz$beta), unname(f0$beta), tolerance = 1e-6)
  f <- reg(Surv(t, d) ~ x, dat, family = flexsurv_rp(k = 2, bhazard = ~ bh))
  # the log-likelihood by hand at the estimate
  r <- f$rp; u <- drop(omnireg:::rp_basis(log(t), r$knots) %*% r$gamma) + x * f$beta
  sp <- drop(omnireg:::rp_basis(log(t), r$knots, deriv = TRUE) %*% r$gamma); lam <- exp(u) * sp / t
  expect_equal(f$logLik, sum(-exp(u)) + sum(log(hstar[d == 1] + lam[d == 1])), tolerance = 1e-10)
  expect_output(print(f), "relative survival")
  skip_if_not_installed("flexsurv")
  g <- flexsurv::flexsurvspline(survival::Surv(t, d) ~ x, data = dat, k = 2, bhazard = bh)
  expect_gt(f$logLik, as.numeric(stats::logLik(g)) - 1e-6)
  fg <- reg(Surv(t, d) ~ x, dat, family = psurv("gengamma", bhazard = ~ bh))
  gg <- flexsurv::flexsurvreg(survival::Surv(t, d) ~ x, data = dat, dist = "gengamma", bhazard = bh)
  expect_equal(fg$logLik, as.numeric(stats::logLik(gg)), tolerance = 1e-7)
})

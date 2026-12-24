test_that("quantile regression matches quantreg (coefficients, objective, iid / nid / ker SEs, weights)", {
  skip_if_not_installed("quantreg")
  data(engel, package = "quantreg", envir = environment())
  for (tau in c(0.1, 0.5, 0.9)) {
    f <- reg(foodexp ~ income, engel, family = quantile_family(tau)); g <- quantreg::rq(foodexp ~ income, tau = tau, data = engel)
    expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-10)
    expect_equal(f$rq$objective, g$rho, tolerance = 1e-10)
    for (v in c("nid", "iid", "ker")) expect_equal(summary(f, vcov = v)$fixed$std.error, unname(summary(g, se = v)$coefficients[, 2]), tolerance = 1e-8)
  }
  w <- seq(0.5, 2, length.out = nrow(engel))
  f <- reg(foodexp ~ income, engel, family = quantile_family(0.5), weights = w); g <- quantreg::rq(foodexp ~ income, data = engel, weights = w)
  expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-10)
  expect_equal(summary(f)$fixed$std.error, unname(summary(g, se = "nid")$coefficients[, 2]), tolerance = 1e-8)
  set.seed(1); n <- 3000; x <- matrix(rnorm(n * 5), n); dd <- data.frame(y = drop(x %*% (1:5)) + rt(n, 3), x)
  expect_equal(unname(reg(y ~ ., dd, family = quantile_family(0.3))$beta), unname(coef(quantreg::rq(y ~ ., tau = 0.3, data = dd))), tolerance = 1e-9)
})

test_that("y ~ . expands to the remaining columns", {
  set.seed(1); dd <- data.frame(y = rnorm(40), a = rnorm(40), b = rnorm(40), g = factor(rep(1:4, 10)))
  expect_equal(unname(reg(y ~ ., dd[, 1:3])$beta), unname(coef(lm(y ~ ., dd[, 1:3]))), tolerance = 1e-10)
  expect_equal(names(reg(y ~ . + (1 | g), dd)$beta), c("(Intercept)", "a", "b"))
})

test_that("robust M-estimation matches MASS::rlm", {
  skip_if_not_installed("MASS")
  for (ps in c("huber", "bisquare", "hampel")) {
    pf <- switch(ps, huber = MASS::psi.huber, bisquare = MASS::psi.bisquare, hampel = MASS::psi.hampel)
    m <- MASS::rlm(stack.loss ~ ., stackloss, psi = pf, acc = 1e-12, maxit = 500); f <- reg(stack.loss ~ ., stackloss, family = robust("M", ps))
    expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-8); expect_equal(f$sigma, m$s, tolerance = 1e-8)
    expect_equal(unname(sqrt(diag(f$vcov))), unname(summary(m)$coefficients[, 2]), tolerance = 1e-8)
  }
})

test_that("robust MM-estimation matches robustbase::lmrob", {
  skip_if_not_installed("robustbase")
  data(starsCYG, package = "robustbase", envir = environment())
  set.seed(1); m <- robustbase::lmrob(log.light ~ log.Te, starsCYG); f <- reg(log.light ~ log.Te, starsCYG, family = robust(seed = 2))
  expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-6); expect_equal(f$sigma, m$scale, tolerance = 1e-6)
  expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(m)))), tolerance = 1e-5)
  set.seed(3); n <- 2000; X <- matrix(rnorm(n * 3), n); y <- drop(X %*% c(1, -1, 0.5)) + rnorm(n); y[1:200] <- y[1:200] + 15; d <- data.frame(y, X)
  m <- robustbase::lmrob(y ~ ., d); f <- reg(y ~ ., d, family = robust(seed = 1))
  expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-6); expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(m)))), tolerance = 1e-6)
})

test_that("robust GLMs match robustbase::glmrob (Mqle)", {
  skip_if_not_installed("robustbase")
  data(carrots, package = "robustbase", envir = environment()); data(epilepsy, package = "robustbase", envir = environment())
  ctl <- robustbase::glmrobMqle.control(acc = 1e-12, maxit = 200)
  m <- robustbase::glmrob(cbind(success, total - success) ~ logdose + block, family = binomial, data = carrots, method = "Mqle", control = ctl)
  f <- reg(cbind(success, total - success) ~ logdose + block, carrots, family = robust(family = binomial()))
  expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-9); expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(m)))), tolerance = 1e-9)
  m <- robustbase::glmrob(Ysum ~ Age10 + Base4 * Trt, family = poisson, data = epilepsy, method = "Mqle", control = ctl)
  f <- reg(Ysum ~ Age10 + Base4 * Trt, epilepsy, family = robust(family = poisson()))
  expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-9); expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(m)))), tolerance = 1e-9)
})

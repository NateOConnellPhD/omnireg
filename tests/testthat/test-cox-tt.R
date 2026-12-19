# Time-transformed covariates in Cox models: coxph's tt()

test_that("tt() terms match survival's coxph", {
  lung <- survival::lung; lung$status <- lung$status - 1
  f1 <- function(x, t, ...) x * log(t + 20)
  a <- reg(Surv(time, status) ~ ph.ecog + tt(age), lung, family = cox(tt = f1))
  b <- survival::coxph(survival::Surv(time, status) ~ ph.ecog + tt(age), lung, tt = f1)
  expect_equal(a$beta, coef(b), tolerance = 1e-9)
  expect_equal(a$vcov, vcov(b), tolerance = 1e-9)
  expect_equal(a$logLik, b$loglik[2], tolerance = 1e-10)
  expect_output(print(a), "tt\\(age\\)")
  # two tt() terms with their own transforms, strata, Breslow ties
  f2 <- list(function(x, t, ...) x * log(t + 20), function(x, t, ...) x * (t > 300))
  a2 <- reg(Surv(time, status) ~ tt(age) + tt(wt.loss) + strata(sex), lung, family = cox(tt = f2, ties = "breslow"))
  b2 <- survival::coxph(survival::Surv(time, status) ~ tt(age) + tt(wt.loss) + survival::strata(sex), lung, tt = f2, ties = "breslow")
  expect_equal(unname(a2$beta), unname(coef(b2)), tolerance = 1e-9)
  expect_equal(a2$logLik, b2$loglik[2], tolerance = 1e-10)
  expect_error(reg(Surv(time, status) ~ tt(age), lung, family = cox()), "time transform")
})

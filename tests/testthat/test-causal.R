test_that("IPW with M-estimation SEs matches WeightIt::glm_weightit", {
  skip_if_not_installed("WeightIt"); skip_if_not_installed("cobalt")
  data("lalonde", package = "cobalt", envir = environment())
  for (est in c("ATE", "ATT", "ATO")) {
    W <- WeightIt::weightit(treat ~ age + educ + race + married + nodegree + re74 + re75, data = lalonde, method = "glm", estimand = est)
    g <- WeightIt::glm_weightit(re78 ~ treat, data = lalonde, weightit = W)
    f <- reg_ipw(re78 ~ treat, treat ~ age + educ + race + married + nodegree + re74 + re75, lalonde, estimand = est)
    expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-9)
    expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(g)))), tolerance = 1e-6)
  }
})

test_that("AIPW influence-function SEs agree with Monte Carlo variability; E-values", {
  set.seed(2); n <- 1500
  r <- replicate(60, { d <- data.frame(x1 = rnorm(n), x2 = rnorm(n)); d$t <- rbinom(n, 1, plogis(0.3 * d$x1 - 0.4 * d$x2))
    d$y <- 1 + 2 * d$t + d$x1 + 0.5 * d$x2 + rnorm(n); e <- reg_aipw(y ~ x1 + x2, t ~ x1 + x2, d)$effects; c(e$estimate[1], e$std.error[1]) })
  expect_equal(mean(r[1, ]), 2, tolerance = 0.02); expect_equal(sd(r[1, ]), mean(r[2, ]), tolerance = 0.25)
  e <- reg_evalue(3.9, 1.8, 8.7, "RR")
  expect_equal(unname(e[["point"]]), 3.9 + sqrt(3.9 * 2.9), tolerance = 1e-12); expect_equal(unname(e[["ci"]]), 1.8 + sqrt(1.8 * 0.8), tolerance = 1e-12)
  expect_equal(unname(reg_evalue(0.5, 0.3, 0.8, "OR", rare = TRUE)[["point"]]), 2 + sqrt(2), tolerance = 1e-12)
})

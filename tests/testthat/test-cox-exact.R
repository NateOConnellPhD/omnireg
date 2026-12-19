# Exact partial likelihood for tied event times: coxph's ties = "exact" and the conditional-logistic form

test_that("exact ties match survival's coxph(ties = 'exact')", {
  set.seed(1); n <- 300; x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.5); s <- rbinom(n, 1, 0.5)
  d <- data.frame(t = sample(1:10, n, TRUE), st = rbinom(n, 1, 0.8), x1 = x1, x2 = x2, s = s)
  for (form in c("Surv(t, st) ~ x1 + x2", "Surv(t, st) ~ x1 + x2 + strata(s)")) {
    f <- reg(stats::as.formula(form), d, family = cox(ties = "exact"))
    m <- survival::coxph(stats::as.formula(gsub("Surv", "survival::Surv", gsub("strata", "survival::strata", form))), d, ties = "exact")
    expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-10)
    expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(m)))), tolerance = 1e-10)
    expect_equal(f$logLik, m$loglik[2], tolerance = 1e-12)
    expect_equal(f$cox$loglik_null, m$loglik[1], tolerance = 1e-12)
    expect_equal(unname(residuals(f, "martingale")), unname(residuals(m, "martingale")), tolerance = 1e-10)
  }
  expect_error(residuals(f, "score"), "not available")
  expect_error(reg(Surv(t, st) ~ x1, d, family = cox(ties = "exact"), weights = rep(2, n)), "weights")
})

test_that("delayed entry: each event time's risk set as a matched set (exact conditional likelihood)", {
  set.seed(2); n <- 300; d <- data.frame(t = sample(1:10, n, TRUE), st = rbinom(n, 1, 0.8), x1 = rnorm(n), x2 = rbinom(n, 1, 0.5))
  d$e <- pmax(0, d$t - sample(1:4, n, TRUE))
  f <- reg(Surv(e, t, st) ~ x1 + x2, d, family = cox(ties = "exact"))
  times <- sort(unique(d$t[d$st == 1]))
  rs <- do.call(rbind, lapply(times, function(tt) { r <- d[d$e < tt & d$t >= tt, ]; r$case <- as.integer(r$t == tt & r$st == 1); r$set <- tt; r }))
  m <- reg(case ~ x1 + x2 + strata(set), rs, family = clogistic("exact"))
  expect_equal(unname(f$beta), unname(m$beta), tolerance = 1e-10)
  expect_equal(f$logLik, m$logLik, tolerance = 1e-12)
})

test_that("large risk sets: the incremental sweep equals the per-time recursion", {
  set.seed(3); n <- 5000; x <- cbind(rnorm(n), rbinom(n, 1, 0.3)); t <- sample(1:30, n, TRUE); st <- rbinom(n, 1, 0.7)
  eta <- drop(x %*% c(0.3, -0.2)); ns <- asNamespace("omnireg")
  a <- ns$cox_exact_cpp(rep(-Inf, n), t, as.integer(st), rep(0L, n), eta, x)
  # one extra subject entering after the first event time forces the per-time recursion; its weight is negligible
  b <- ns$cox_exact_cpp(c(rep(-Inf, n), 5), c(t, 6), c(as.integer(st), 0L), rep(0L, n + 1), c(eta, -800), rbind(x, 0))
  expect_equal(a$loglik, b$loglik, tolerance = 1e-12)
  expect_equal(a$gradient, b$gradient, tolerance = 1e-10)
  expect_equal(a$hessian, b$hessian, tolerance = 1e-10)
  # risk sets of thousands with hundreds of ties stay finite (coxph overflows here)
  f <- reg(Surv(t, st) ~ x, data.frame(t = t, st = st, x = x[, 1]), family = cox(ties = "exact"))
  expect_true(is.finite(f$logLik) && all(is.finite(f$vcov)))
})

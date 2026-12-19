skip_if_not_installed("survival")

test_that("log-rank and G-rho tests match survival::survdiff", {
  d <- survival::lung; d$status <- d$status - 1; d$age_g <- cut(d$age, c(0, 55, 65, 100))
  for (rho in c(0, 1, 0.5)) {
    a <- reg_logrank(Surv(time, status) ~ sex, d, rho = rho)
    b <- survival::survdiff(survival::Surv(time, status) ~ sex, d, rho = rho)
    expect_equal(a$statistic, b$chisq, tolerance = 1e-10)
    expect_equal(a$table$observed, as.numeric(b$obs), tolerance = 1e-10)
    expect_equal(a$table$expected, as.numeric(b$exp), tolerance = 1e-10)
  }
  a <- reg_logrank(Surv(time, status) ~ age_g + strata(ph.ecog), d)
  b <- survival::survdiff(survival::Surv(time, status) ~ age_g + strata(ph.ecog), d)
  expect_equal(a$statistic, b$chisq, tolerance = 1e-10)
  expect_equal(a$df, 2)
  expect_output(print(a), "Log-rank test")
})

test_that("delayed entry: splitting follow-up leaves the test unchanged; weights act as replication", {
  d <- survival::lung; d$status <- d$status - 1; d <- d[!is.na(d$time), ]
  cut <- 200
  e0 <- d[d$time <= cut, ]; e0$start <- 0; e0$stop <- e0$time; e0$st <- e0$status
  e1 <- d[d$time > cut, ]; e1$start <- 0; e1$stop <- cut; e1$st <- 0
  e2 <- d[d$time > cut, ]; e2$start <- cut; e2$stop <- e2$time; e2$st <- e2$status
  a1 <- reg_logrank(Surv(start, stop, st) ~ sex, rbind(e0, e1, e2))
  a0 <- reg_logrank(Surv(time, status) ~ sex, d)
  expect_equal(a1$statistic, a0$statistic, tolerance = 1e-12)
  dd <- d[c(seq_len(nrow(d)), 1:40), ]
  aw <- reg_logrank(Surv(time, status) ~ sex, d, weights = c(rep(2, 40), rep(1, nrow(d) - 40)))
  ar <- reg_logrank(Surv(time, status) ~ sex, dd)
  expect_equal(aw$table$observed, ar$table$observed)
  expect_equal(aw$table$expected, ar$table$expected, tolerance = 1e-12)
  tr <- reg_logrank(Surv(time, status) ~ ph.ecog, d, trend = TRUE)
  expect_equal(tr$df, 1)
})

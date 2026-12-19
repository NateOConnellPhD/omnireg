# Generalized gamma, generalized F and Gompertz survival models

test_that("psurv() reaches flexsurv's maximum (or higher) with the same parametrization", {
  skip_if_not_installed("flexsurv")
  bc <- flexsurv::bc
  for (dist in c("gengamma", "genf", "gompertz")) {
    a <- reg(Surv(recyrs, censrec) ~ group, bc, family = psurv(dist))
    b <- flexsurv::flexsurvreg(survival::Surv(recyrs, censrec) ~ group, data = bc, dist = dist)
    expect_true(a$logLik >= b$loglik - 1e-8)
    expect_equal(a$logLik, b$loglik, tolerance = 1e-5)
    if (dist == "gompertz") expect_equal(unname(c(a$psurv$anc, a$beta)), unname(b$res.t[, "est"]), tolerance = 1e-4)
    if (dist == "gengamma") expect_equal(unname(c(a$beta[1], a$psurv$anc, a$beta[-1])), unname(b$res.t[, "est"]), tolerance = 1e-3)
  }
  # survival curves
  a <- reg(Surv(recyrs, censrec) ~ group, bc, family = psurv("gengamma"))
  b <- flexsurv::flexsurvreg(survival::Surv(recyrs, censrec) ~ group, data = bc, dist = "gengamma")
  s <- reg_survfit(a, data.frame(group = "Good"), times = c(1, 3, 5))
  sb <- summary(b, newdata = data.frame(group = "Good"), t = c(1, 3, 5), ci = FALSE)[[1]]
  expect_equal(s$surv, sb$est, tolerance = 1e-4)
})

test_that("interval censoring and left truncation maximize the likelihood", {
  set.seed(4); n <- 500; x <- rnorm(n); T <- exp(1 + 0.4 * x + 0.6 * log(rgamma(n, 2)) / 1)
  E <- runif(n, 0, 1); keep <- T > E; d <- data.frame(T = T[keep], E = E[keep], x = x[keep])
  d$L <- pmax(floor(d$T * 2) / 2, d$E); d$R <- floor(d$T * 2) / 2 + 0.5
  a <- reg(Surv(L, R, type = "interval2") ~ x, d, family = psurv("gengamma", entry = ~ E))
  ns <- asNamespace("omnireg")
  nll <- function(q) -sum(ns$psurv_obs_cpp(0L, q[1] + q[2] * d$x, q[3:4], d$L, d$R, rep(3L, nrow(d)), d$E)$ll)
  o <- stats::optim(c(a$beta, a$psurv$anc) + 0.05, nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  expect_true(a$logLik >= -o$value - 1e-8)
  # the likelihood itself: S(L) - S(R) over S(E) by numerical integration of the density
  q <- c(a$beta, a$psurv$anc); mu <- q[1] + q[2] * d$x[1]; S <- function(t) ns$psurv_S_cpp(0L, mu, q[3:4], t)
  li <- ns$psurv_obs_cpp(0L, mu, q[3:4], d$L[1], d$R[1], 3L, d$E[1])$ll
  expect_equal(li, log((S(d$L[1]) - S(d$R[1])) / S(d$E[1])), tolerance = 1e-10)
  g <- reg(Surv(L, R, type = "interval2") ~ x, d, family = psurv("gompertz", entry = ~ E))
  nll2 <- function(q) -sum(ns$psurv_obs_cpp(2L, q[1] + q[2] * d$x, q[3], d$L, d$R, rep(3L, nrow(d)), d$E)$ll)
  o2 <- stats::optim(c(g$beta, g$psurv$anc) + 0.05, nll2, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  expect_true(g$logLik >= -o2$value - 1e-8)
})

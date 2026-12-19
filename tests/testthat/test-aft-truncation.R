# Left truncation (delayed entry) in accelerated failure time models

test_that("counting-process data give the truncated likelihood, as flexsurv", {
  skip_if_not_installed("flexsurv")
  set.seed(1); n <- 800; x <- rnorm(n); T <- rweibull(n, 1.4, exp(1 + 0.5 * x)); E <- runif(n, 0, 3); keep <- T > E
  d <- data.frame(T = T[keep], E = E[keep], x = x[keep]); C <- runif(nrow(d), 0, 10)
  d$t <- pmin(d$T, d$E + C); d$s <- as.integer(d$T <= d$E + C)
  for (dist in c("weibull", "lognormal", "loglogistic", "exponential")) {
    a <- reg(Surv(E, t, s) ~ x, d, family = aft(dist))
    b <- flexsurv::flexsurvreg(survival::Surv(E, t, s) ~ x, data = d,
                               dist = switch(dist, weibull = "weibull", lognormal = "lnorm", loglogistic = "llogis", exponential = "exp"))
    expect_true(a$logLik >= b$loglik - 1e-8)
    expect_equal(a$logLik, b$loglik, tolerance = 1e-8)
  }
})

test_that("entry = with interval censoring maximizes the conditional likelihood", {
  set.seed(2); n <- 600; x <- rnorm(n); T <- rweibull(n, 1.4, exp(1 + 0.5 * x)); E <- runif(n, 0, 2); keep <- T > E
  d <- data.frame(T = T[keep], E = E[keep], x = x[keep]); d$s <- rbinom(nrow(d), 1, 0.8)
  d$L <- pmax(floor(d$T), d$E); d$R <- ifelse(d$s == 1, floor(d$T) + 1, Inf)
  a <- reg(Surv(L, R, type = "interval2") ~ x, d, family = aft("weibull", entry = ~ E))
  nll <- function(p) { mu <- p[1] + p[2] * d$x; sg <- exp(p[3]); S <- function(t) ifelse(is.finite(t), exp(-exp((log(t) - mu) / sg)), 0)
    -sum(log(S(d$L) - S(d$R)) - log(S(d$E))) }
  o <- stats::optim(c(0, 0, 0), nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  expect_true(a$logLik >= -o$value - 1e-8)
  expect_equal(unname(a$beta), o$par[1:2], tolerance = 1e-5)
  expect_error(reg(Surv(E, T, s) ~ x, d, family = aft("weibull", entry = ~ E)), "either")
})

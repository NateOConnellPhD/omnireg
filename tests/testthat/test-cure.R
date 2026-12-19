test_that("mixture and promotion-time cure models maximize the likelihood, with exact information", {
  set.seed(5); n <- 400; x <- rnorm(n); z <- rbinom(n, 1, 0.5)
  cured <- runif(n) < stats::plogis(-0.5 + z); tu <- exp(1 + 0.4 * x + 0.5 * log(-log(runif(n)))); t <- ifelse(cured, Inf, tu)
  e <- runif(n, 0, 1); cc <- e + runif(n, 0, 14); keep <- t > e
  d <- data.frame(e, tm = pmin(t, cc), st = as.numeric(t <= cc), x, z)[keep, ]
  Z <- stats::model.matrix(~ z, d); X <- stats::model.matrix(~ x, d)
  Sw <- list(weibull = function(w) exp(-exp(w)), lognormal = function(w) stats::pnorm(-w), loglogistic = function(w) stats::plogis(-w))
  fw <- list(weibull = function(w) exp(w - exp(w)), lognormal = function(w) stats::dnorm(w), loglogistic = function(w) stats::dlogis(w))
  nll <- function(par, dist, type) {
    a <- drop(Z %*% par[1:2]); b <- drop(X %*% par[3:4]); s <- par[5]; S <- function(tt) { Su <- Sw[[dist]]((log(tt) - b) / exp(s))
      if (type == "mixture") stats::plogis(a) + (1 - stats::plogis(a)) * Su else exp(-exp(a) * (1 - Su)) }
    fu <- fw[[dist]]((log(d$tm) - b) / exp(s)) / (exp(s) * d$tm)
    fp <- if (type == "mixture") (1 - stats::plogis(a)) * fu else exp(a) * fu * S(d$tm)
    -sum(ifelse(d$st == 1, log(fp), log(S(d$tm))) - log(S(d$e))) }
  for (type in c("mixture", "nonmixture")) for (dist in c("weibull", "lognormal", "loglogistic")) {
    f <- reg(Surv(e, tm, st) ~ x, d, family = cure_reg(dist, type, cure = ~ z))
    expect_equal(f$logLik, -nll(f$cure$par, dist, type), tolerance = 1e-10)
    g <- sapply(1:5, function(j) { h <- 1e-4; a <- f$cure$par; a[j] <- a[j] + h; b <- f$cure$par; b[j] <- b[j] - h; (nll(a, dist, type) - nll(b, dist, type)) / (2 * h) })
    expect_lt(max(abs(g)), 1e-5 * nrow(d))
    Hn <- stats::optimHess(f$cure$par, nll, dist = dist, type = type)
    expect_equal(unname(solve(Hn)), unname(f$cure$vcov_all), tolerance = 1e-4)
  }
  f <- reg(Surv(tm, st) ~ x, d, family = cure_reg("weibull", cure = ~ z))
  expect_output(print(summary(f)), "Cure model")
  p <- predict(f, data.frame(x = 0, z = 0:1)); expect_equal(unname(p), stats::plogis(sum(f$cure$gamma * c(1, 0))) * c(1, 0) + stats::plogis(sum(f$cure$gamma)) * c(0, 1))
  sf <- reg_survfit(f, data.frame(x = 0, z = 1), times = c(1, 30))
  expect_equal(sf$surv[2], unname(p[2]), tolerance = 1e-6)
  fe <- reg(Surv(tm, st) ~ x, d, family = cure_reg("exponential", "nonmixture", cure = ~ z)); expect_equal(length(fe$cure$par), 4)
})

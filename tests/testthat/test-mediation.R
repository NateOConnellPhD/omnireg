test_that("linear mediation equals VanderWeele closed forms and Sobel", {
  set.seed(10); n <- 800
  d <- data.frame(x = rnorm(n)); d$t <- rbinom(n, 1, 0.5)
  d$m <- 0.5 + 0.8 * d$t + 0.4 * d$x + rnorm(n); d$y <- 1 + 0.5 * d$t + 0.7 * d$m + 0.4 * d$t * d$m + 0.3 * d$x + rnorm(n)
  fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m + x, d); r <- reg_mediate(fm, fy, "t")
  b <- coef(lm(m ~ t + x, d)); th <- coef(lm(y ~ t * m + x, d)); Em0 <- mean(b[1] + b[3] * d$x)
  expect_equal(unname(r$estimates["nde_c"]), unname(th["t"] + th["t:m"] * Em0), tolerance = 1e-10)
  expect_equal(unname(r$estimates["nie_t"]), unname(th["m"] * b["t"] + th["t:m"] * b["t"]), tolerance = 1e-10)
  r2 <- reg_mediate(fm, reg(y ~ t + m + x, d), "t", population = FALSE)
  l1 <- lm(m ~ t + x, d); l2 <- lm(y ~ t + m + x, d)
  sob <- sqrt(coef(l1)["t"]^2 * vcov(l2)["m", "m"] + coef(l2)["m"]^2 * vcov(l1)["t", "t"])
  expect_equal(r2$effects$std.error[1], unname(sob), tolerance = 1e-8)
})

test_that("nonlinear mediation formula matches direct integration; delta SE matches draws", {
  set.seed(11); n <- 600
  d <- data.frame(x = rnorm(n)); d$t <- rbinom(n, 1, 0.5)
  d$m <- 0.2 + 0.9 * d$t + 0.5 * d$x + rnorm(n, sd = 1.3); d$y <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.6 * d$m + 0.3 * d$t * d$m))
  fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m, d, family = binomial); r <- reg_mediate(fm, fy, "t")
  b <- fm$beta; s <- fm$sigma; g <- fy$beta
  th <- function(t, tp) mean(vapply(seq_len(n), function(i) integrate(function(m) plogis(g[1] + g[2] * t + g[3] * m + g[4] * t * m) *
    dnorm(m, b[1] + b[2] * tp + b[3] * d$x[i], s), -Inf, Inf, rel.tol = 1e-12)$value, 0))
  expect_equal(unname(r$potential), c(th(1, 1), th(1, 0), th(0, 1), th(0, 0)), tolerance = 1e-9)
  rs <- reg_mediate(fm, fy, "t", ci = "sims", sims = 3000, seed = 1)
  expect_equal(rs$effects$std.error[1:5], r$effects$std.error[1:5], tolerance = 0.08)
  # binary mediator: exact sum; count mediator: pmf sum
  d$mb <- rbinom(n, 1, plogis(-0.3 + d$t)); d$yb <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.9 * d$mb))
  f1 <- reg(mb ~ t, d, family = binomial); f2 <- reg(yb ~ t + mb + x, d, family = binomial); r2 <- reg_mediate(f1, f2, "t")
  p <- function(tp) plogis(f1$beta[1] + f1$beta[2] * tp); q <- function(t, m) plogis(f2$beta[1] + f2$beta[2] * t + f2$beta[3] * m + f2$beta[4] * d$x)
  expect_equal(unname(r2$potential[2]), mean((1 - p(0)) * q(1, 0) + p(0) * q(1, 1)), tolerance = 1e-12)
  d$mc <- rpois(n, exp(0.3 + 0.5 * d$t)); f3 <- reg(mc ~ t, d, family = poisson); f4 <- reg(yb ~ t + mc, d, family = binomial)
  r3 <- reg_mediate(f3, f4, "t"); lam <- exp(sum(f3$beta)); k <- 0:100
  expect_equal(unname(r3$potential[1]), sum(dpois(k, lam) * plogis(f4$beta[1] + f4$beta[2] + f4$beta[3] * k)), tolerance = 1e-12)
})

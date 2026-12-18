test_that("GLMM gradients match finite differences for every family and link (sparse and block)", {
  set.seed(1); n <- 500; g <- sample(25, n, TRUE); h <- sample(10, n, TRUE); x <- rnorm(n)
  X <- cbind(1, x); eta <- 0.3 + 0.5 * x + rnorm(25, 0, .5)[g] + rnorm(10, 0, .4)[h]
  cd <- list(g - 1L, h - 1L); Xt <- list(cbind(1, x), matrix(1, n, 1)); nl <- c(25L, 10L)
  fd <- function(ptr, par) vapply(seq_along(par), function(j) { hh <- 1e-5 * max(1, abs(par[j])); a <- b <- par
    a[j] <- a[j] + hh; b[j] <- b[j] - hh; (omnireg:::engine_dev(ptr, a) - omnireg:::engine_dev(ptr, b)) / (2 * hh) }, 0)
  lat <- eta + rlogis(n)
  cases <- list(list(y = rbinom(n, 1, plogis(eta)), fam = 1L, link = 1L, nx = 0L, X = X, xp = numeric(0)),
                list(y = rbinom(n, 1, plogis(eta)), fam = 1L, link = 2L, nx = 0L, X = X, xp = numeric(0)),
                list(y = rnbinom(n, mu = exp(eta), size = 2), fam = 3L, link = 0L, nx = 1L, X = X, xp = log(1.5)),
                list(y = rgamma(n, 3, rate = 3 / exp(eta)), fam = 4L, link = 0L, nx = 1L, X = X, xp = log(2)),
                list(y = rbeta(n, plogis(eta) * 10, (1 - plogis(eta)) * 10), fam = 5L, link = 0L, nx = 1L, X = X, xp = log(8)),
                list(y = as.numeric(cut(lat, c(-Inf, -.5, .5, 1.5, Inf))), fam = 6L, link = 0L, nx = 3L, X = matrix(x), xp = c(-.4, 0, -.1)),
                list(y = as.numeric(cut(lat, c(-Inf, -.5, .5, 1.5, Inf))), fam = 6L, link = 1L, nx = 3L, X = matrix(x), xp = c(-.4, 0, -.1)))
  for (cs in cases) for (mode in 1:2) {
    ptr <- omnireg:::engine_setup(cs$X, as.numeric(cs$y), cd, Xt, nl, cs$fam, FALSE, mode, link = cs$link, nx = cs$nx)
    par <- c(0.6, 0.2, 0.4, 0.5, rep(0.1, ncol(cs$X)), cs$xp)
    ga <- omnireg:::engine_grad(ptr, par); gn <- fd(ptr, par)
    expect_lt(max(abs(ga - gn)) / max(1, max(abs(gn))), 1e-5)
  }
})

test_that("family fits match glmmTMB, ordinal, glm.nb, betareg", {
  skip_if_not_installed("glmmTMB")
  set.seed(11); n <- 1200; d <- data.frame(g = factor(sample(40, n, TRUE)), x = rnorm(n)); bg <- rnorm(40, 0, .5)
  d$mu <- exp(0.5 + 0.4 * d$x + bg[d$g]); d$ynb <- rnbinom(n, mu = d$mu, size = 1.7); d$yg <- rgamma(n, 2.5, rate = 2.5 / d$mu)
  pb <- plogis(-0.2 + 0.5 * d$x + bg[d$g]); d$yb <- rbeta(n, pb * 12, (1 - pb) * 12)
  ll <- function(m) as.numeric(logLik(m))
  expect_equal(reg(ynb ~ x + (1 | g), d, family = nbinom2)$logLik, ll(glmmTMB::glmmTMB(ynb ~ x + (1 | g), d, family = glmmTMB::nbinom2)), tolerance = 1e-6)
  expect_equal(reg(yg ~ x + (1 | g), d, family = Gamma("log"))$logLik, ll(glmmTMB::glmmTMB(yg ~ x + (1 | g), d, family = Gamma("log"))), tolerance = 1e-6)
  expect_equal(reg(yb ~ x + (1 | g), d, family = beta_family())$logLik, ll(glmmTMB::glmmTMB(yb ~ x + (1 | g), d, family = glmmTMB::beta_family())), tolerance = 1e-6)
  data(cbpp, package = "lme4")
  for (lk in c("probit", "cloglog"))
    expect_equal(reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial(lk))$logLik,
                 ll(glmmTMB::glmmTMB(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial(lk))), tolerance = 1e-6)
  expect_equal(reg(ynb ~ x, d, family = nbinom2)$logLik, ll(MASS::glm.nb(ynb ~ x, d)), tolerance = 1e-8)
  skip_if_not_installed("betareg")
  expect_equal(reg(yb ~ x, d, family = beta_family())$logLik, ll(betareg::betareg(yb ~ x, d)), tolerance = 1e-8)
})

test_that("ordinal cumulative and continuation-ratio fits match clm / clmm / expanded glmer", {
  skip_if_not_installed("ordinal"); skip_if_not_installed("lme4")
  data(wine, package = "ordinal")
  o <- reg(rating ~ temp + contact + (1 | judge), wine, family = cumulative(), nAGQ = 10)
  c1 <- ordinal::clmm(rating ~ temp + contact + (1 | judge), data = wine, nAGQ = 10)
  expect_equal(o$logLik, as.numeric(logLik(c1)), tolerance = 1e-7)
  expect_equal(unname(c(o$thresholds, o$beta)), unname(coef(c1)), tolerance = 1e-4)
  expect_equal(reg(rating ~ temp + contact, wine, family = cumulative("probit"))$logLik,
               as.numeric(logLik(ordinal::clm(rating ~ temp + contact, data = wine, link = "probit"))), tolerance = 1e-8)
  cr <- reg(rating ~ temp + contact + (1 | judge), wine, family = cratio())
  yy <- as.integer(wine$rating); id <- rep(seq_along(yy), pmin(yy, 4)); j <- sequence(pmin(yy, 4))
  ex <- data.frame(z = as.numeric(yy[id] == j), j = factor(j), temp = wine$temp[id], contact = wine$contact[id], judge = wine$judge[id])
  g4 <- lme4::glmer(z ~ 0 + j + temp + contact + (1 | judge), ex, family = binomial)
  expect_gt(cr$logLik - as.numeric(logLik(g4)), -1e-6)
  # continuation ratios as binary steps: thresholds are the step intercepts, effects change sign
  expect_equal(glmer_dev_at(z ~ 0 + j + temp + contact + (1 | judge), ex, binomial, unname(c(cr$theta, cr$thresholds, -cr$beta))),
               -2 * cr$logLik, tolerance = 1e-9)
  expect_equal(unname(cr$beta), -unname(lme4::fixef(g4)[5:6]), tolerance = 1e-3)
})

test_that("Firth penalty matches brglm2; AGQ matches exact integration", {
  set.seed(5); n <- 60; dd <- data.frame(x = rnorm(n), z = rbinom(n, 1, .5))
  dd$y <- rbinom(n, 1, plogis(-1 + 2 * dd$x + dd$z)); dd$y[dd$x > 1.2] <- 1
  fF <- reg(y ~ x + z, dd, family = binomial, penalty = "firth")
  skip_if_not_installed("brglm2")
  b2 <- glm(y ~ x + z, dd, family = binomial, method = brglm2::brglmFit, type = "AS_mean")
  expect_equal(unname(fF$beta), unname(coef(b2)), tolerance = 1e-6)
  expect_equal(unname(sqrt(diag(fF$vcov))), unname(sqrt(diag(vcov(b2)))), tolerance = 1e-6)
  data(cbpp, package = "lme4")
  g7 <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial, nAGQ = 12)
  sd <- sqrt(g7$varcor$herd[1, 1]); eta0 <- drop(g7$X %*% g7$beta); ll <- 0
  for (h in levels(cbpp$herd)) { i <- which(cbpp$herd == h)
    f <- function(u) sapply(u, function(uu) exp(sum(dbinom(cbpp$incidence[i], cbpp$size[i], plogis(eta0[i] + uu), log = TRUE))) * dnorm(uu, 0, sd))
    ll <- ll + log(integrate(f, -Inf, Inf, rel.tol = 1e-12)$value) }
  expect_equal(g7$logLik, ll, tolerance = 1e-7)
})

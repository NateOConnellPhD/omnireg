test_that("zero-inflated and dispersion-model gradients match finite differences", {
  set.seed(1); n <- 400; g <- sample(20, n, TRUE); x <- rnorm(n); z <- rnorm(n)
  X <- cbind(1, x); eta <- 0.3 + 0.5 * x + rnorm(20, 0, .5)[g]
  cd <- list(g - 1L); Xt <- list(cbind(1, x)); nl <- 20L; Xz <- cbind(1, z)
  fd <- function(ptr, par) vapply(seq_along(par), function(j) { h <- 1e-5 * max(1, abs(par[j])); a <- b <- par
    a[j] <- a[j] + h; b[j] <- b[j] - h; (omnireg:::engine_dev(ptr, a) - omnireg:::engine_dev(ptr, b)) / (2 * h) }, 0)
  zi <- rbinom(n, 1, plogis(-1 + .5 * z)); yn <- ifelse(zi == 1, 0, rnbinom(n, mu = exp(eta), size = 2))
  yg <- rgamma(n, 3, rate = 3 / exp(eta)); yb <- rbeta(n, plogis(eta) * 8, (1 - plogis(eta)) * 8)
  cases <- list(list(y = ifelse(zi == 1, 0, rpois(n, exp(eta))), f = 2L, Xz = Xz, Xd = NULL, xp = c(-1, .4)),
                list(y = yn, f = 3L, Xz = Xz, Xd = Xz, xp = c(-1, .4, .5, .2)),
                list(y = yg, f = 4L, Xz = NULL, Xd = Xz, xp = c(1, .2)), list(y = yb, f = 5L, Xz = NULL, Xd = Xz, xp = c(2, .2)))
  for (cs in cases) for (mode in 1:2) {
    ptr <- omnireg:::engine_setup(X, as.numeric(cs$y), cd, Xt, nl, cs$f, FALSE, mode, nx = length(cs$xp), Xz = cs$Xz, Xd = cs$Xd)
    par <- c(0.6, 0.2, 0.4, 0.3, 0.1, cs$xp); ga <- omnireg:::engine_grad(ptr, par); gn <- fd(ptr, par)
    expect_lt(max(abs(ga - gn)) / max(1, max(abs(gn))), 1e-5)
  }
})

test_that("zero-inflation and dispersion models match glmmTMB", {
  skip_if_not_installed("glmmTMB")
  set.seed(7); n <- 1500; d <- data.frame(g = factor(sample(40, n, TRUE)), x = rnorm(n), z = rnorm(n))
  eta <- 0.6 + 0.4 * d$x + rnorm(40, 0, 0.5)[d$g]; zi <- rbinom(n, 1, plogis(-1 + 0.7 * d$z))
  d$yp <- ifelse(zi == 1, 0, rpois(n, exp(eta))); d$yn <- ifelse(zi == 1, 0, rnbinom(n, mu = exp(eta), size = exp(0.3 + 0.4 * d$z)))
  d$yg <- rgamma(n, shape = exp(1 + 0.5 * d$z), rate = exp(1 + 0.5 * d$z) / exp(eta))
  ll <- function(m) as.numeric(logLik(m))
  a <- reg(yp ~ x + (1 | g), d, family = poisson, ziformula = ~ z)
  b <- glmmTMB::glmmTMB(yp ~ x + (1 | g), d, family = poisson, ziformula = ~ z)
  expect_equal(a$logLik, ll(b), tolerance = 1e-7); expect_equal(unname(a$zi), unname(glmmTMB::fixef(b)$zi), tolerance = 1e-4)
  expect_equal(unname(sqrt(diag(a$vcov_zi))), unname(sqrt(diag(vcov(b)$zi))), tolerance = 1e-3)
  expect_equal(predict(a, d[1:5, ], type = "response"), unname(predict(b, d[1:5, ], type = "response")), tolerance = 1e-4)
  a <- reg(yn ~ x + (1 | g), d, family = nbinom2, ziformula = ~ z, dispformula = ~ z)
  b <- glmmTMB::glmmTMB(yn ~ x + (1 | g), d, family = glmmTMB::nbinom2, ziformula = ~ z, dispformula = ~ z)
  expect_equal(a$logLik, ll(b), tolerance = 1e-7); expect_equal(unname(a$disp_coef), unname(glmmTMB::fixef(b)$disp), tolerance = 1e-4)
  expect_equal(reg(yg ~ x + (1 | g), d, family = Gamma("log"), dispformula = ~ z)$logLik,
               ll(glmmTMB::glmmTMB(yg ~ x + (1 | g), d, family = Gamma("log"), dispformula = ~ z)), tolerance = 1e-7)
  s <- simulate(a, 2, seed = 1); expect_equal(dim(s), c(n, 2L)); expect_length(residuals(a, "pearson"), n)
})

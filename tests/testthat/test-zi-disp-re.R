zd_data <- function(n = 800, seed = 7) {
  set.seed(seed)
  g <- factor(sample(30, n, TRUE)); h <- factor(sample(20, n, TRUE)); x <- rnorm(n)
  b <- rnorm(30, 0, 0.5); bz <- rnorm(30, 0, 0.8); bd <- rnorm(20, 0, 0.4)
  mu <- exp(0.8 + 0.4 * x + b[g]); pz <- plogis(-0.8 + bz[g])
  data.frame(x, g, h,
    yzi = { y <- rpois(n, mu); y[runif(n) < pz] <- 0; y },
    ynbd = rnbinom(n, size = exp(0.7 + bd[h]), mu = mu),
    ygd = rnorm(n, 1 + 0.5 * x + b[g], exp(-0.3 + bd[h])),
    yhu = { y <- rnbinom(n, size = 2, mu = mu); while (any(y == 0)) { i <- y == 0; y[i] <- rnbinom(sum(i), size = 2, mu = mu[i]) }
            y[runif(n) < pz] <- 0; y })
}

test_that("random effects in ziformula and dispformula match glmmTMB", {
  skip_if_not_installed("glmmTMB")
  d <- zd_data()
  T <- asNamespace("glmmTMB")
  cases <- list(
    list(yzi ~ x + (1 | g), poisson(), poisson(), list(ziformula = ~ 1 + (1 | g))),
    list(ynbd ~ x + (1 | g), nbinom2(), T$nbinom2(), list(dispformula = ~ 1 + (1 | h))),
    list(ygd ~ x + (1 | g), gaussian(), gaussian(), list(dispformula = ~ 1 + (1 | h))),
    list(ygd ~ x + (1 | g), gaussian(), gaussian(), list(dispformula = ~ x)),
    list(yhu ~ x + (1 | g), truncated_nbinom2(), T$truncated_nbinom2(), list(ziformula = ~ x + (1 | g))),
    list(yzi ~ x, poisson(), poisson(), list(ziformula = ~ (1 | g))))
  for (cs in cases) {
    m1 <- do.call(reg, c(list(cs[[1]], d, family = cs[[2]], REML = FALSE), cs[[4]]))
    m2 <- suppressWarnings(do.call(glmmTMB::glmmTMB, c(list(cs[[1]], d, family = cs[[3]]), cs[[4]])))
    lab <- paste(deparse(cs[[1]]), names(cs[[4]]))
    expect_lt(abs(m1$logLik - as.numeric(logLik(m2))), 1e-4, label = lab)
    expect_equal(unname(m1$beta), unname(glmmTMB::fixef(m2)$cond), tolerance = 1e-3, label = lab)
  }
  m1 <- reg(yzi ~ x + (1 | g), d, family = poisson(), ziformula = ~ 1 + (1 | g))
  m2 <- glmmTMB::glmmTMB(yzi ~ x + (1 | g), d, family = poisson(), ziformula = ~ 1 + (1 | g))
  expect_equal(sqrt(m1$varcor[["zi:g"]][1]), sqrt(glmmTMB::VarCorr(m2)$zi$g[1]), tolerance = 1e-3)
  expect_equal(unname(predict(m1, type = "response")), unname(predict(m2, type = "response")), tolerance = 1e-4)
  expect_equal(unname(predict(m1, d[1:5, ], type = "zprob")), unname(predict(m2, d[1:5, ], type = "zprob")), tolerance = 1e-4)
  expect_equal(unname(ranef(m1)[["zi:g"]][, 1]), unname(ranef(m2)$zi$g[, 1]), tolerance = 1e-3)
})

test_that("multi-predictor gradients match finite differences", {
  d <- zd_data(400, 3)
  cases <- list(list(yzi ~ x + (1 | g), poisson(), ~ x + (1 | g), ~ 1), list(yzi ~ x + (1 | g), nbinom2(), ~ 1 + (1 | g), ~ x + (1 | h)),
                list(ygd ~ x + (1 | g), gaussian(), ~ 0, ~ 1 + (1 | h)), list(yzi ~ x + (x | g), nbinom1(), ~ (1 | h), ~ (1 | g)),
                list(ygd ~ x + (1 | g), t_family(), ~ 0, ~ (1 | h)), list(yhu ~ x, truncated_nbinom2(), ~ (1 | g), ~ 1))
  for (cs in cases) {
    e <- omnireg:::fit_model(cs[[1]], d, cs[[2]], FALSE, NULL, NULL, NULL, NULL, "none", 1L, NULL, list(), "auto", NULL, quote(reg()),
                             environment(), devFunOnly = TRUE, ziformula = cs[[3]], dispformula = cs[[4]])
    par <- e$par0; nth <- length(e$theta0); par[seq_len(nth)] <- par[seq_len(nth)] * 0.8 + 0.2; par[-seq_len(nth)] <- par[-seq_len(nth)] + 0.05
    D <- function(i, hh) { a <- bb <- par; a[i] <- a[i] + hh; bb[i] <- bb[i] - hh
      (omnireg:::engine_dev(e$ptr, a) - omnireg:::engine_dev(e$ptr, bb)) / (2 * hh) }
    gn <- vapply(seq_along(par), function(i) (4 * D(i, 1e-3) - D(i, 2e-3)) / 3, 0)
    expect_lt(max(abs(omnireg:::engine_grad(e$ptr, par) - gn) / pmax(1, abs(gn))), 2e-6, label = cs[[2]]$family)
  }
})

test_that("simulate and summary handle zero/dispersion random effects", {
  d <- zd_data(600, 5)
  m <- reg(yzi ~ x + (1 | g), d, family = poisson(), ziformula = ~ 1 + (1 | g))
  s <- simulate(m, 100, seed = 1)
  expect_lt(abs(mean(as.matrix(s) == 0) - mean(d$yzi == 0)), 0.03)
  rt <- omnireg:::re_table(m); expect_true("zi:g" %in% rt$group)
  bz <- suppressWarnings(reg(yzi ~ x + (1 | g), d, family = poisson(), ziformula = ~ (1 | g), method = "bayes", chains = 1, iter = 60, seed = 1))
  expect_true("sd(zi:g: (Intercept))" %in% dimnames(bz$bayes$draws)[[3]])
})

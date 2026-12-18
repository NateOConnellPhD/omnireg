test_that("REML and ML fits match lme4 (nested, slopes, crossed, 3-level)", {
  skip_if_not_installed("lme4")
  set.seed(1)
  n <- 2000; g <- factor(sample(100, n, TRUE)); h <- factor(sample(40, n, TRUE)); x <- rnorm(n)
  d <- data.frame(y = 1 + 0.5 * x + rnorm(100)[g] + rnorm(100, 0, 0.5)[g] * x + rnorm(40, 0, 0.7)[h] + rnorm(n), x, g, h,
                  s = factor((as.integer(g) - 1) %/% 10))
  forms <- list(y ~ x + (1 | g), y ~ x + (1 + x | g), y ~ x + (1 | g) + (1 | h), y ~ x + (1 + x | g) + (1 | h), y ~ x + (1 | s/g),
                y ~ x + (1 + x || g))
  for (f in forms) for (reml in c(TRUE, FALSE)) {
    m4 <- suppressMessages(lme4::lmer(f, d, REML = reml))
    mm <- reg(f, d, REML = reml)
    crit4 <- if (reml) lme4::REMLcrit(m4) else deviance(m4)
    expect_lt(mm$deviance - crit4, 1e-5)                                   # never meaningfully worse than lme4
    # the same objective: lme4's at our estimates, ours at lme4's (`||`: lme4 omits the zero covariance)
    th4 <- unname(lme4::getME(m4, "theta")); thm <- unname(mm$theta); dg <- length(th4) < length(thm)
    df4 <- suppressMessages(lme4::lmer(f, d, REML = reml, devFunOnly = TRUE))
    expect_equal(df4(if (dg) thm[c(1, 3)] else thm), mm$deviance, tolerance = 1e-10)
    expect_equal(omnireg:::engine_dev(devfun(f, d, REML = reml)$ptr, if (dg) c(th4[1], 0, th4[2]) else th4), crit4, tolerance = 1e-10)
    expect_equal(unname(mm$beta), unname(lme4::fixef(m4)), tolerance = 1e-4)
    expect_equal(mm$sigma, sigma(m4), tolerance = 1e-4)
  }
})

test_that("analytic gradient matches numerical derivatives in sparse and block modes", {
  set.seed(2)
  n <- 800; g <- factor(sample(60, n, TRUE)); h <- factor(sample(25, n, TRUE)); x <- rnorm(n)
  d <- data.frame(y = x + rnorm(60)[g] + rnorm(25)[h] + rnorm(n), x, g, h)
  for (meth in c("sparse", "block")) for (reml in c(TRUE, FALSE)) {
    e <- devfun(y ~ x + (1 + x | g) + (1 | h), d, REML = reml, factorization = meth)
    th <- e$theta0 * 0.7 + 0.05
    h0 <- 1e-6; gn <- vapply(seq_along(th), function(i) { a <- b <- th; a[i] <- a[i] + h0; b[i] <- b[i] - h0
      (omnireg:::engine_dev(e$ptr, a) - omnireg:::engine_dev(e$ptr, b)) / (2 * h0) }, 0)
    expect_equal(omnireg:::engine_grad(e$ptr, th), gn, tolerance = 1e-5)
  }
})

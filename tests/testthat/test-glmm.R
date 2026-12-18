test_that("GLMM analytic gradient matches numerical derivatives (binomial, Poisson; sparse and block)", {
  set.seed(4)
  n <- 1500; g <- factor(sample(60, n, TRUE)); h <- factor(sample(25, n, TRUE)); x <- rnorm(n)
  b <- rnorm(60); bh <- rnorm(25, 0, 0.6)
  d <- data.frame(yb = rbinom(n, 1, plogis(-0.3 + 0.5 * x + b[g] + bh[h])), yp = rpois(n, exp(0.2 + 0.4 * x + 0.7 * b[g] + bh[h])), x, g, h)
  cases <- list(list(yb ~ x + (1 + x | g), binomial()), list(yp ~ x + (1 | g) + (1 | h), poisson()), list(yb ~ x + (1 | g) + (1 | h), binomial()))
  for (cs in cases) for (meth in c("sparse", "block")) {
    e <- devfun(cs[[1]], d, family = cs[[2]], REML = FALSE, factorization = meth)
    par <- e$par0; nth <- length(e$theta0); par[seq_len(nth)] <- par[seq_len(nth)] * 0.8 + 0.1
    h0 <- 1e-3; gn <- vapply(seq_along(par), function(i) { a <- bb <- par; a[i] <- a[i] + h0; bb[i] <- bb[i] - h0
      (omnireg:::engine_dev(e$ptr, a) - omnireg:::engine_dev(e$ptr, bb)) / (2 * h0) }, 0)
    expect_equal(omnireg:::engine_grad(e$ptr, par), gn, tolerance = 1e-5)
  }
})

test_that("GLMM fits reach at least glmer's Laplace log-likelihood with matching estimates", {
  skip_if_not_installed("lme4")
  set.seed(5)
  n <- 2000; g <- factor(sample(100, n, TRUE)); x <- rnorm(n); b <- rnorm(100)
  d <- data.frame(yb = rbinom(n, 1, plogis(-0.5 + 0.5 * x + b[g])), yp = rpois(n, exp(0.3 + 0.4 * x + 0.6 * b[g])), x, g,
                  s = rbinom(n, 5, plogis(0.2 + 0.3 * x + b[g])))
  d$f <- 5 - d$s
  cases <- list(list(yb ~ x + (1 | g), binomial()), list(yp ~ x + (1 + x | g), poisson()), list(cbind(s, f) ~ x + (1 | g), binomial()))
  for (cs in cases) {
    g4 <- suppressMessages(suppressWarnings(lme4::glmer(cs[[1]], d, family = cs[[2]])))
    mm <- reg(cs[[1]], d, family = cs[[2]])
    expect_gt(mm$logLik - as.numeric(logLik(g4)), -1e-6)
    expect_equal(unname(mm$beta), unname(lme4::fixef(g4)), tolerance = 5e-3)
    # the same Laplace deviance at the same parameters, both ways
    p4 <- unname(c(lme4::getME(g4, "theta"), lme4::fixef(g4)))
    expect_equal(glmer_dev_at(cs[[1]], d, cs[[2]], unname(c(mm$theta, mm$beta))), -2 * mm$logLik, tolerance = 1e-9)
    expect_equal(omnireg:::engine_dev(devfun(cs[[1]], d, family = cs[[2]], REML = FALSE)$ptr, p4), glmer_dev_at(cs[[1]], d, cs[[2]], p4), tolerance = 1e-9)
  }
})

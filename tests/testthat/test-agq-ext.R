test_that("adaptive quadrature for several random effects on one grouping factor (GLMMadaptive)", {
  skip_if_not_installed("GLMMadaptive")
  set.seed(8); G <- 60; ni <- 6; d <- data.frame(g = factor(rep(1:G, each = ni)), x = rnorm(G * ni))
  b0 <- rnorm(G, 0, 1); b1 <- rnorm(G, 0, 0.6)
  d$y <- rbinom(G * ni, 1, plogis(-0.3 + 0.8 * d$x + b0[d$g] + b1[d$g] * d$x))
  o <- reg(y ~ x + (1 + x | g), d, family = binomial(), nAGQ = 11)
  m <- GLMMadaptive::mixed_model(y ~ x, random = ~ x | g, data = d, family = binomial(), nAGQ = 11,
                                 control = list(iter_EM = 0, tol3 = 1e-10, tol1 = 1e-6))
  expect_equal(as.numeric(logLik(o)), as.numeric(logLik(m)), tolerance = 1e-6)
  expect_equal(unname(fixef(o)), unname(GLMMadaptive::fixef(m)), tolerance = 2e-3)
  Tm <- t(chol(m$D)); ptr <- omnireg:::engine_ptr(o)
  expect_equal(-omnireg:::agq_dev(ptr, c(Tm[lower.tri(Tm, diag = TRUE)], GLMMadaptive::fixef(m)), 11, 2, TRUE) / 2, as.numeric(logLik(m)), tolerance = 1e-7)
})

test_that("adaptive quadrature with random effects in the zero-inflation part: Laplace at one node, brute force at many", {
  set.seed(8); G <- 40; ni <- 6; d <- data.frame(g = factor(rep(1:G, each = ni)), x = rnorm(G * ni))
  d$cnt <- rpois(G * ni, exp(0.2 + 0.4 * d$x + rnorm(G, 0, 0.6)[d$g]))
  d$zc <- ifelse(runif(G * ni) < plogis(-0.5 + rnorm(G, 0, 0.8)[d$g]), 0, d$cnt)
  o <- reg(zc ~ x + (1 | g), d, family = poisson(), ziformula = ~ 1 + (1 | g), nAGQ = 7)
  ptr <- omnireg:::engine_ptr(o); ep <- o$epar; ep[1:2] <- c(0.6, 0.5)
  expect_equal(omnireg:::agq_dev(ptr, ep, 1, 2, TRUE), omnireg:::engine_dev(ptr, ep), tolerance = 1e-10)
  be <- unname(fixef(o)); ga <- unname(o$zi); gr <- seq(-8, 8, length = 301); hw <- diff(gr)[1]; ll <- 0
  for (gg in levels(d$g)) { i <- which(d$g == gg)
    L <- outer(gr, gr, function(u1, u2) { v <- 0; for (j in i) { mu <- exp(be[1] + be[2] * d$x[j] + 0.6 * u1); pz <- plogis(ga + 0.5 * u2)
      v <- v + if (d$zc[j] == 0) log(pz + (1 - pz) * exp(-mu)) else log(1 - pz) + dpois(d$zc[j], mu, log = TRUE) }; v })
    ll <- ll + log(sum(exp(L) * outer(dnorm(gr), dnorm(gr)) * hw^2)) }
  expect_equal(-omnireg:::agq_dev(ptr, ep, 15, 2, TRUE) / 2, ll, tolerance = 1e-7)
})

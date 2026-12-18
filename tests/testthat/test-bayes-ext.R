test_that("Bayesian fits: any covariance structure (generic path == native path), te() smooths, map, cratio", {
  set.seed(3); G <- 20; d <- data.frame(g = factor(rep(1:G, each = 6)), x = rnorm(120), w = rnorm(120))
  d$y <- 1 + 0.5 * d$x + 0.2 * d$w + rnorm(G, 0, 0.8)[d$g] + rnorm(G, 0, 0.4)[d$g] * d$x + rnorm(120, 0, 0.6)
  op <- options(omnireg.bayes_generic = FALSE); a <- reg(y ~ x + diag(1 + x | g), d, method = "bayes", seed = 1, iter = 1200)
  options(omnireg.bayes_generic = TRUE); b <- reg(y ~ x + diag(1 + x | g), d, method = "bayes", seed = 1, iter = 1200); options(op)
  ma <- apply(a$bayes$draws, 3, mean); mb <- apply(b$bayes$draws, 3, mean)
  expect_equal(unname(ma), unname(mb), tolerance = 0.03)
  # te(x) with one margin is s(x, bs = "cr"): the same posterior for the curve
  set.seed(4); n <- 300; e <- data.frame(x = runif(n), z = runif(n)); e$y <- sin(2 * pi * e$x) + 0.5 * e$z + rnorm(n, 0, 0.4)
  nd <- data.frame(x = seq(0.05, 0.95, length = 5), z = 0.5)
  t1 <- reg(y ~ te(x, k = 6) + z, e, method = "bayes", seed = 1, iter = 1200); c1 <- reg(y ~ s(x, bs = "cr", k = 6) + z, e, method = "bayes", seed = 1, iter = 1200)
  expect_equal(predict(t1, newdata = nd), predict(c1, newdata = nd), tolerance = 0.01)
  # map: a fixed coefficient equals the offset model, draw for draw
  m1 <- reg(y ~ x + w + (1 | g), d, map = list(beta = c(1, 2, NA)), start = list(beta = c(0, 0, 0.2)), method = "bayes", seed = 1, iter = 800)
  m2 <- reg(y ~ x + (1 | g), d, offset = 0.2 * w, method = "bayes", seed = 1, iter = 800)
  expect_equal(unname(m1$beta[1:2]), unname(m2$beta), tolerance = 1e-10)
  d$o <- cut(d$y + rnorm(120, 0, 0.3), c(-Inf, 0, 1, 2, Inf), ordered_result = TRUE)
  cr <- reg(o ~ x + (1 | g), d, family = cratio(), method = "bayes", seed = 2, iter = 800)
  expect_length(cr$thresholds, 3); expect_true(all(is.finite(cr$beta)))
})

test_that("Bayesian fits with random effects in the zero-inflation model: exact gradient, sensible posterior", {
  set.seed(8); G <- 30; ni <- 10; d <- data.frame(g = factor(rep(1:G, each = ni)), x = rnorm(G * ni))
  d$cnt <- rpois(G * ni, exp(0.8 + 0.4 * d$x + rnorm(G, 0, 0.5)[d$g]))
  d$zc <- ifelse(runif(G * ni) < plogis(-0.3 + rnorm(G, 0, 0.8)[d$g]), 0, d$cnt)
  f0 <- reg(zc ~ x + (1 | g), d, family = poisson(), ziformula = ~ 1 + (1 | g))
  lay <- omnireg:::bayes_layout(f0, reg_prior()); ptr <- omnireg:::engine_new(f0$eng); set.seed(1); x0 <- omnireg:::bayes_init(f0, lay, jitter = TRUE)
  r <- omnireg:::bayes_logp(ptr, lay, x0)
  gn <- vapply(seq_along(x0), function(j) { h <- 1e-6 * max(1, abs(x0[j])); a <- b <- x0; a[j] <- a[j] + h; b[j] <- b[j] - h
    (omnireg:::bayes_logp(ptr, lay, a)$lp - omnireg:::bayes_logp(ptr, lay, b)$lp) / (2 * h) }, 0)
  expect_lt(max(abs(gn - r$grad)), 1e-5)
  b <- reg(zc ~ x + (1 | g), d, family = poisson(), ziformula = ~ 1 + (1 | g), method = "bayes", seed = 1, iter = 800, chains = 2,
           prior = reg_prior(extra = "normal(0, 2.5)"))
  expect_equal(unname(b$beta), unname(f0$beta), tolerance = 0.1)
  expect_true(all(b$bayes$diagnostics[, "rhat"] < 1.05))
})

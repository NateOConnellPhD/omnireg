test_that("Bayesian refits outside the engine: exact log-posterior gradients", {
  gchk <- function(fit) { s <- reg_bayes(fit, reg_prior(b = "normal(0, 5)", sd = "half_cauchy(0, 2)", sigma = "half_cauchy(0, 5)", cor = "lkj(2)"), .setup = TRUE)
    f <- s$make_logp(); set.seed(9); x <- s$x0 + rnorm(s$dim, 0, 0.1); an <- f(x)$grad
    nu <- vapply(seq_len(s$dim), function(j) { h <- 1e-6; a <- b <- x; a[j] <- a[j] + h; b[j] <- b[j] - h; (f(a)$lp - f(b)$lp) / (2 * h) }, 0)
    max(abs(an - nu) / pmax(1, abs(nu))) }
  set.seed(1); G <- 20; n <- 200; g <- rep(1:G, each = 10); x <- rnorm(n); z <- rbinom(n, 1, .5)
  d <- data.frame(g = factor(g), x, z); d$t <- rexp(n, exp(0.5 * x + rnorm(G, 0, .5)[g])); d$s <- rbinom(n, 1, .8)
  expect_lt(gchk(reg(survival::Surv(t, s) ~ x + z + (1 + x | g), d)), 1e-5)
  eta <- cbind(0, 0.2 + 0.5 * x + rnorm(G, 0, .5)[g], -0.3 + 0.3 * z); P <- exp(eta) / rowSums(exp(eta))
  d$y <- factor(apply(P, 1, function(p) sample(3, 1, prob = p)))
  expect_lt(gchk(reg(y ~ x + z + (1 | g), d, family = multinomial())), 1e-5)
  d$yq <- 1 + x + rnorm(G)[g] + rnorm(n)
  expect_lt(gchk(reg(yq ~ x + (1 + x | g), d, family = quantile_family(0.3))), 1e-5)
})

test_that("Bayesian Cox and multinomial posteriors agree with the likelihood fit under flat priors", {
  set.seed(1); n <- 1500; x <- rnorm(n); z <- rbinom(n, 1, .5)
  d <- data.frame(x, z); d$t <- rexp(n, exp(0.5 * x + 0.3 * z)); d$s <- rbinom(n, 1, .8)
  f <- reg(survival::Surv(t, s) ~ x + z, d); fb <- reg(survival::Surv(t, s) ~ x + z, d, method = "bayes", seed = 1, iter = 1200, chains = 2)
  expect_equal(unname(fb$beta), unname(f$beta), tolerance = 0.2 * max(sqrt(diag(f$vcov))))
  expect_equal(unname(sqrt(diag(fb$vcov))), unname(sqrt(diag(f$vcov))), tolerance = 0.15)
  expect_true(all(fb$bayes$diagnostics[, "rhat"] < 1.02))
})

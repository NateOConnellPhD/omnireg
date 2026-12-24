test_that("quantile mixed model: exact random-intercept likelihood and MLE", {
  set.seed(1); G <- 30; ni <- 5; n <- G * ni; g <- rep(1:G, each = ni); x <- rnorm(n); tau <- 0.25
  y <- 1 + 2 * x + rnorm(G, 0, 1.2)[g] + rnorm(n) * 1.5; d <- data.frame(y, x, g = factor(g))
  f <- reg(y ~ x + (1 | g), d, family = quantile_family(tau))
  rho <- function(e) e * (tau - (e < 0))
  llg <- function(i, b, s, psi) { r <- y[g == i] - b[1] - b[2] * x[g == i]
    lf <- function(v) sum(-rho(r - v) / s) + dnorm(v, 0, psi, log = TRUE); pts <- c(-Inf, sort(r), Inf); M <- max(vapply(r, lf, 0))
    log(sum(vapply(seq_len(length(pts) - 1), function(k) integrate(function(uu) exp(vapply(uu, lf, 0) - M), pts[k], pts[k + 1], rel.tol = 1e-12)$value, 0))) +
      M + length(r) * log(tau * (1 - tau) / s) }
  bf <- function(pp) -sum(vapply(1:G, llg, 0, b = pp[1:2], s = exp(pp[3]), psi = exp(pp[4])))
  expect_equal(f$logLik, -bf(f$lqmm$par), tolerance = 1e-9)
  o <- optim(f$lqmm$par + 0.05, bf, control = list(reltol = 1e-13, maxit = 4000))
  expect_lt(max(abs(o$par - f$lqmm$par)), 1e-4); expect_gte(f$logLik, -o$value - 1e-8)
  s <- summary(f); expect_true(all(is.finite(s$fixed$std.error)))
})

test_that("quantile mixed model with a random slope: quadrature converges, gradient exact", {
  ns <- asNamespace("omnireg")
  set.seed(3); G <- 40; ni <- 6; n <- G * ni; g <- rep(1:G, each = ni); tm <- rep(0:(ni - 1), G) / ni
  y <- 1 + 1.5 * tm + rnorm(G)[g] + rnorm(G, 0, 0.6)[g] * tm + rnorm(n) * 0.8; d <- data.frame(y, tm, g = factor(g))
  f9 <- reg(y ~ tm + (1 + tm | g), d, family = quantile_family(0.5)); f25 <- reg(y ~ tm + (1 + tm | g), d, family = quantile_family(0.5, nK = 25))
  expect_lt(max(abs(f9$beta - f25$beta)), 0.05 * min(sqrt(diag(f9$vcov))))
  dd <- list(X = cbind(1, tm), y = y, Z = cbind(1, tm), grp = g - 1L, gstart = as.integer(c(0, cumsum(tabulate(g)))), tau = 0.5, p = 2, q = 2,
             V = matrix(ns$gh_normal(9)$z), w = ns$gh_normal(9)$w, nth = 1, first = 1L, C = matrix(0.1, G, 1), S = matrix(0.5, G, 1))
  par <- f9$lqmm$par + 0.03; an <- ns$lqmm_eval(par, dd)$grad
  nu <- vapply(seq_along(par), function(j) { h <- 1e-6; a <- par; b <- par; a[j] <- a[j] + h; b[j] <- b[j] - h; (ns$lqmm_eval(a, dd)$ll - ns$lqmm_eval(b, dd)$ll) / (2 * h) }, 0)
  expect_lt(max(abs(an - nu) / pmax(1, abs(nu))), 1e-6)
})

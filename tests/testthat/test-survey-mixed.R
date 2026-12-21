# Survey-weighted two-level mixed models by pseudo-likelihood: the pseudo-log-likelihood against its definition
# (closed form for gaussian, numerical integration for binomial), integer weights against duplicated clusters and
# rows, and the design-based sandwich against one built here by central differences.

sim_svy <- function(seed) {
  set.seed(seed); G <- 40; nj <- sample(5:12, G, TRUE); g <- rep(seq_len(G), nj); n <- length(g)
  d <- data.frame(g = factor(g), x = rnorm(n)); u <- rnorm(G, 0, 0.8)
  d$y <- 1 + 0.5 * d$x + u[g] + rnorm(n); d$yb <- rbinom(n, 1, plogis(-0.2 + 0.7 * d$x + u[g]))
  d$w2 <- runif(G, 1, 4)[g]; d$w1 <- runif(n, 0.5, 3); d
}

test_that("gaussian: closed-form pseudo-likelihood, its maximum, and the design sandwich", {
  d <- sim_svy(1); g <- as.integer(d$g); G <- max(g)
  a <- reg(y ~ x + (1 | g), d, design = svy_design(weights = ~ w2 + w1, scale = "none"))
  lj <- function(th, j) { i <- which(g == j); w <- d$w1[i]; r <- d$y[i] - th[1] - th[2] * d$x[i]; t2 <- exp(2 * th[3]); s2 <- exp(2 * th[4])
    M <- 1 + t2 * sum(w) / s2; cc <- sqrt(t2) * sum(w * r) / s2
    -0.5 * sum(w) * log(2 * pi * s2) - 0.5 * log(M) - 0.5 * (sum(w * r^2) / s2 - cc^2 / M) }
  W2 <- tapply(d$w2, g, `[`, 1); th <- c(a$beta, log(sqrt(a$varcor$g[1, 1])), log(a$sigma))
  tot <- function(t) sum(vapply(seq_len(G), function(j) W2[j] * lj(t, j), 0))
  expect_equal(as.numeric(a$logLik), tot(th), tolerance = 1e-10)
  h <- 1e-4; E <- diag(h, 4)
  gr <- function(t) vapply(1:4, function(r) (tot(t + E[, r]) - tot(t - E[, r])) / (2 * h), 0)
  expect_lt(max(abs(gr(th))), 1e-5)
  H <- vapply(1:4, function(r) (gr(th + E[, r]) - gr(th - E[, r])) / (2 * h), numeric(4))
  S <- t(vapply(seq_len(G), function(j) W2[j] * vapply(1:4, function(r) (lj(th + E[, r], j) - lj(th - E[, r], j)) / (2 * h), 0), numeric(4)))
  V <- solve(H) %*% (G / (G - 1) * crossprod(sweep(S, 2, colMeans(S)))) %*% solve(H)
  expect_equal(unname(sqrt(diag(a$vcov))), unname(sqrt(diag(V))[1:2]), tolerance = 1e-5)
})

test_that("integer weights equal duplicated clusters and rows", {
  d <- sim_svy(2); set.seed(3); G <- nlevels(d$g); d$k2 <- sample(1:3, G, TRUE)[d$g]; d$k1 <- sample(1:2, nrow(d), TRUE)
  b <- reg(y ~ x + (1 | g), d, design = svy_design(weights = ~ k2 + k1, scale = "none"))
  dd <- d[rep(seq_len(nrow(d)), d$k1), ]
  ex <- do.call(rbind, lapply(unique(dd$g), function(j) { s <- dd[dd$g == j, ]
    do.call(rbind, lapply(seq_len(s$k2[1]), function(r) transform(s, g = paste(j, r)))) }))
  e <- reg(y ~ x + (1 | g), transform(ex, g = factor(g)), REML = FALSE)
  expect_equal(unname(b$beta), unname(e$beta), tolerance = 1e-8)
  expect_equal(b$varcor$g[1], e$varcor$g[1], tolerance = 1e-6)
  expect_equal(as.numeric(b$logLik), as.numeric(logLik(e)), tolerance = 1e-9)
})

test_that("binomial: adaptive quadrature equals the integral, scaling as documented", {
  d <- sim_svy(3); g <- as.integer(d$g); G <- max(g)
  a <- reg(yb ~ x + (1 | g), d, family = binomial(), nAGQ = 15, design = svy_design(weights = ~ w2 + w1))
  aa <- d$w1 * ave(rep(1, nrow(d)), g, FUN = sum) / ave(d$w1, g, FUN = sum)        # "size" scaling
  b <- a$beta; tau <- sqrt(a$varcor$g[1]); s <- 0
  for (j in seq_len(G)) { i <- which(g == j)
    f <- function(v) vapply(v, function(z) exp(sum(aa[i] * dbinom(d$yb[i], 1, plogis(b[1] + b[2] * d$x[i] + tau * z), log = TRUE))), 0) * dnorm(v)
    s <- s + d$w2[i[1]] * log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-10)$value) }
  expect_equal(as.numeric(a$logLik), s, tolerance = 1e-8)
  expect_error(reg(yb ~ x + (1 | g), d, family = binomial(), design = svy_design(weights = ~ w2)), "cluster_weight")
})

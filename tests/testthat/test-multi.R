test_that("random slopes with residual correlation: likelihood equals the dense multivariate normal", {
  set.seed(2); G <- 40; ni <- 4; n <- G * ni; id <- rep(1:G, each = ni); time <- rep(0:3, G)
  b <- cbind(rnorm(G), rnorm(G, 0, 0.6))
  d <- data.frame(g = factor(id), time, y = 1 + .5 * time + b[id, 1] + b[id, 2] * time + as.numeric(arima.sim(list(ar = .5), n)))
  f <- reg(y ~ time + (time | g), d, correlation = nlme::corAR1(form = ~ time | g), REML = FALSE)
  D <- as.matrix(f$varcor[[1]]); s2 <- f$sigma^2; rho <- f$rs_par[[1]]
  ll <- sum(vapply(split(seq_len(n), d$g), function(ix) { Z <- cbind(1, d$time[ix]); V <- Z %*% D %*% t(Z) + s2 * rho^abs(outer(d$time[ix], d$time[ix], "-"))
    r <- d$y[ix] - drop(Z %*% f$beta); -0.5 * (length(ix) * log(2 * pi) + determinant(V)$modulus + sum(r * solve(V, r))) }, 0))
  expect_equal(f$logLik, ll, tolerance = 1e-8)
})

test_that("multi-response LMM matches nlme (correlated random effects and residuals across outcomes)", {
  skip_if_not_installed("nlme")
  set.seed(2); G <- 50; ni <- 4; n <- G * ni; id <- rep(1:G, each = ni); time <- rep(0:3, G)
  b <- MASS::mvrnorm(G, c(0, 0), matrix(c(1, .5, .5, .8), 2)); e <- MASS::mvrnorm(n, c(0, 0), matrix(c(.5, .2, .2, .4), 2))
  d <- data.frame(id = factor(id), time, y1 = 1 + .5 * time + b[id, 1] + e[, 1], y2 = -1 + .2 * time + b[id, 2] + e[, 2])
  m <- reg_multi(list(y1 ~ time, y2 ~ time), d, ~ 1 | id, REML = FALSE)
  st <- rbind(data.frame(y = d$y1, out = "y1", row = 1:n, time, g = d$id), data.frame(y = d$y2, out = "y2", row = 1:n, time, g = d$id))
  st$out <- factor(st$out); st <- st[order(st$row, st$out), ]; st$rowf <- factor(st$row); st$oi <- as.integer(st$out)
  l <- nlme::lme(y ~ 0 + out + out:time, random = ~ 0 + out | g, correlation = nlme::corSymm(form = ~ oi | g/rowf), weights = nlme::varIdent(form = ~ 1 | out),
                 data = st, method = "ML", control = nlme::lmeControl(msMaxIter = 500, opt = "optim"))
  expect_equal(m$fit$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
  expect_equal(unname(sort(m$coefficients)), unname(sort(nlme::fixef(l))), tolerance = 1e-4)
})

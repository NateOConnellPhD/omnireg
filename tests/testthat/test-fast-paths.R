test_that("the block PNLS step equals the least-squares step of the stacked system", {
  set.seed(5)
  for (cfg in list(c(300, 20, 3, 1), c(500, 37, 4, 2), c(200, 50, 2, 3))) {
    n <- cfg[1]; G <- cfg[2]; p <- cfg[3]; q <- cfg[4]
    codes <- sample(0:(G - 1), n, TRUE); X <- matrix(rnorm(n * p), n); ZT <- matrix(rnorm(n * q), n); r <- rnorm(n); U <- matrix(rnorm(G * q), G)
    Zf <- matrix(0, n, G * q); Zf[cbind(rep(seq_len(n), q), as.vector(outer(codes * q, seq_len(q), "+")))] <- as.vector(ZT)
    Jm <- rbind(cbind(X, Zf), cbind(matrix(0, G * q, p), diag(G * q)))
    st0 <- qr.coef(qr(Jm), c(r, -as.vector(t(U))))
    expect_equal(omnireg:::pnls_step_cpp(X, ZT, codes, G, r, U), unname(st0), tolerance = 1e-10)
  }
  # rank-deficient fixed part: the same fitted values
  X <- matrix(rnorm(600), 300); X <- cbind(X, X[, 1]); codes <- sample(0:9, 300, TRUE); ZT <- matrix(rnorm(300), 300); r <- rnorm(300); U <- matrix(rnorm(10), 10)
  Zf <- matrix(0, 300, 10); Zf[cbind(1:300, codes + 1)] <- ZT; Jm <- rbind(cbind(X, Zf), cbind(matrix(0, 10, 3), diag(10)))
  st0 <- qr.coef(qr(Jm), c(r, -U)); st0[is.na(st0)] <- 0
  expect_equal(drop(Jm %*% omnireg:::pnls_step_cpp(X, ZT, codes, 10L, r, U)), drop(Jm %*% st0), tolerance = 1e-10)
})

test_that("models without random effects and with extra parameters use their exact Hessian", {
  skip_if_not_installed("ordinal"); skip_if_not_installed("glmmTMB")
  set.seed(21); n <- 2000; x <- rnorm(n); z <- rnorm(n); w <- runif(n, 0.5, 2); g <- factor(sample(3, n, TRUE))
  d <- data.frame(x, z, w, g, yo = cut(0.8 * x - 0.4 * z + rlogis(n), c(-Inf, -1.5, -0.3, 0.4, 1.6, Inf), ordered_result = TRUE),
                  yc = rnbinom(n, mu = exp(0.5 + 0.4 * x), size = 1.5))
  tt <- rweibull(n, 1.5, exp(0.5 + 0.3 * x)); cc <- rexp(n, 0.3); d$time <- pmin(tt, cc); d$status <- as.integer(tt <= cc)
  # standard errors from the exact observed information, against packages that use analytic Hessians
  f1 <- reg(yo ~ x + z, d, family = cumulative("probit"), weights = w)
  g1 <- ordinal::clm(yo ~ x + z, data = d, link = "probit", weights = w)
  expect_equal(unname(sqrt(diag(vcov(f1)))), unname(sqrt(diag(vcov(g1)))[c("x", "z")]), tolerance = 1e-7)
  f2 <- reg(Surv(time, status) ~ x + z, d, family = aft("weibull"))
  g2 <- survival::survreg(Surv(time, status) ~ x + z, d)
  expect_equal(unname(sqrt(diag(vcov(f2)))), unname(sqrt(diag(vcov(g2)))[1:3]), tolerance = 1e-7)
  f3 <- reg(yc ~ x, d, family = nbinom2(), dispformula = ~ g + z)
  g3 <- glmmTMB::glmmTMB(yc ~ x, d, family = glmmTMB::nbinom2(), dispformula = ~ g + z)
  expect_equal(unname(sqrt(diag(vcov(f3)))), unname(sqrt(diag(vcov(g3)$cond))), tolerance = 1e-5)
  expect_equal(as.numeric(logLik(f3)), as.numeric(logLik(g3)), tolerance = 1e-8)
})

test_that("Tweedie fits near p = 1 and p = 2 finish", {
  set.seed(7); x <- rnorm(150); d <- data.frame(x, y = rpois(150, exp(1 + 0.3 * x)) * 1.0)
  f <- suppressWarnings(reg(y ~ x, d, family = tweedie()))            # integer data: the power runs to 1
  expect_s3_class(f, "regfit"); expect_true(f$family_params$estimate < 1.01)
  set.seed(4); x <- rnorm(300); d <- data.frame(x, y = rgamma(300, 2, 2 / exp(0.5 + 0.4 * x)))
  f <- suppressWarnings(reg(y ~ x, d, family = tweedie()))            # positive data: the power runs to 2, the gamma limit
  g <- reg(y ~ x, d, family = Gamma("log"))
  expect_true(f$family_params$estimate > 1.99)
  expect_lt(abs(as.numeric(logLik(f)) - as.numeric(logLik(g))), 1e-2)
})

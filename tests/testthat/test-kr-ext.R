test_that("Kenward-Roger with residual structures: compound symmetry equals the random intercept (pbkrtest)", {
  skip_if_not_installed("pbkrtest"); skip_if_not_installed("lme4"); skip_if_not_installed("nlme")
  set.seed(5); G <- 15; d <- data.frame(g = factor(rep(1:G, times = sample(3:7, G, TRUE)))); n <- nrow(d)
  d$x <- rnorm(n); d$t <- ave(seq_len(n), d$g, FUN = seq_along); d$z <- rnorm(G)[d$g]
  d$y <- 1 + 0.5 * d$x + 0.3 * d$z + rnorm(G, 0, 0.7)[d$g] + rnorm(n, 0, 0.6)
  a <- reg(y ~ x + z, d, correlation = nlme::corCompSymm(form = ~ 1 | g)); b <- reg(y ~ x + z + (1 | g), d)
  sa <- summary(a, ddf = "kenward-roger")$fixed; sb <- summary(b, ddf = "kenward-roger")$fixed
  expect_equal(sa$std.error, sb$std.error, tolerance = 1e-6); expect_equal(sa$df, sb$df, tolerance = 1e-6)
  m <- lme4::lmer(y ~ x + z + (1 | g), d)
  expect_equal(sa$df, vapply(1:3, function(j) { L <- matrix(0, 1, 3); L[j] <- 1; pbkrtest::KRmodcomp(m, L)$stats$ddf }, 0), tolerance = 1e-5)
  expect_equal(unname(as.matrix(pbkrtest::vcovAdj(m))), unname(omnireg:::kr_pieces(a)$PhiA), tolerance = 1e-6)
  # the dense path reproduces the engine's KR on an ordinary LMM
  b2 <- reg(y ~ x + (1 + x | g), d); ke <- omnireg:::kr_pieces(b2)$PhiA; b2$cache$kr <- NULL
  expect_equal(unname(omnireg:::kr_dense(b2)$PhiA), unname(ke), tolerance = 1e-10)
  # AR(1) residuals with a random intercept: second-derivative terms for the correlation
  o <- reg(y ~ x + z + (1 | g), d, correlation = nlme::corAR1(form = ~ t | g))
  so <- summary(o, ddf = "kenward-roger")$fixed
  expect_true(all(is.finite(so$df)) && all(so$df > 5))
})

test_that("Kenward-Roger and cluster-robust covariances with map", {
  set.seed(5); G <- 15; d <- data.frame(g = factor(rep(1:G, times = sample(3:7, G, TRUE)))); n <- nrow(d)
  d$x <- rnorm(n); d$z <- rnorm(G)[d$g]; d$w <- rnorm(n)
  d$y <- 1 + 0.5 * d$x + 0.3 * d$z + 0.2 * d$w + rnorm(G, 0, 0.7)[d$g] + rnorm(n, 0, 0.6)
  a <- reg(y ~ x + z + w + (1 | g), d, map = list(beta = c(1, 2, 3, NA)), start = list(beta = c(0, 0, 0, 0.2)))
  b <- reg(y ~ x + z + (1 | g), d, offset = 0.2 * w)
  expect_equal(summary(a, ddf = "kenward-roger")$fixed$df[1:3], summary(b, ddf = "kenward-roger")$fixed$df, tolerance = 1e-8)
  for (ty in c("CR1", "CR2")) expect_equal(as.numeric(vcov(a, type = ty)[1:3, 1:3]), as.numeric(vcov(b, type = ty)), tolerance = 1e-10)
  a2 <- reg(y ~ x + z + w + (1 | g), d, map = list(beta = c(1, 2, 3, 2))); d$xw <- d$x + d$w; b2 <- reg(y ~ xw + z + (1 | g), d)
  expect_equal(summary(a2, ddf = "kenward-roger")$fixed$std.error[2], summary(b2, ddf = "kenward-roger")$fixed$std.error[2], tolerance = 1e-8)
  expect_equal(vcov(a2, type = "CR2")[2, 2], vcov(b2, type = "CR2")[2, 2], tolerance = 1e-8)
})

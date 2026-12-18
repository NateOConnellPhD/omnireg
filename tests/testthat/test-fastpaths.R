set.seed(21)
n <- 1500
d <- data.frame(g = factor(sample(30, n, TRUE)), h = factor(sample(12, n, TRUE)), x = rnorm(n), z = runif(n),
                a = factor(sample(3, n, TRUE)), b = factor(sample(4, n, TRUE)))
d$y <- 1 + d$x + rnorm(30)[d$g] + rnorm(30, 0, .4)[d$g] * d$x + rnorm(12, 0, .5)[d$h] + rnorm(n)
d$yo <- cut(d$y + rlogis(n), c(-Inf, 0, 2, 4, Inf))

test_that("analytic vcov Jacobian matches central differences", {
  f <- reg(y ~ x * a + (x | g) + (1 | h), d)
  ptr <- omnireg:::engine_ptr(f)
  vj <- omnireg:::engine_vcov_jac(ptr, f$epar)
  C <- function(th) { omnireg:::engine_dev(ptr, th); r <- omnireg:::engine_results(ptr); r$vcov / r$sigma^2 }
  for (j in seq_along(f$epar)) {
    h <- 1e-5; a <- b <- f$epar; a[j] <- a[j] + h; b[j] <- b[j] - h
    expect_equal(vj$dC[, , j], (C(a) - C(b)) / (2 * h), tolerance = 1e-5)
  }
  omnireg:::engine_dev(ptr, f$epar)
})

test_that("predictions on the fitting data equal predictions with newdata = the data", {
  f <- reg(y ~ x * a + s(z) + (x | g) + (1 | h), d)
  expect_equal(predict(f), predict(f, newdata = d), tolerance = 1e-10)
  expect_equal(predict(f, re.form = NA), predict(f, newdata = d, re.form = NA), tolerance = 1e-10)
  expect_equal(predict(f, se.fit = TRUE)$se.fit, predict(f, newdata = d, se.fit = TRUE)$se.fit, tolerance = 1e-10)
  fb <- reg(I(y > 1) ~ x + a + (1 | g), d, family = binomial())
  expect_equal(predict(fb, type = "response"), predict(fb, newdata = d, type = "response"), tolerance = 1e-10)
})

test_that("ordinal Type III tests equal Wald tests of a sum-coded refit", {
  f1 <- reg(yo ~ a + x * b + (1 | g), d, family = cumulative())
  op <- options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(op))
  f2 <- reg(yo ~ a + x * b + (1 | g), d, family = cumulative())
  w <- function(f, pat) { i <- grep(pat, names(f$beta)); b <- f$beta[i]; drop(t(b) %*% solve(vcov(f)[i, i], b)) }
  an <- anova(f1)
  expect_equal(an$Chisq[an$term == "b"], w(f2, "^b[0-9]$"), tolerance = 1e-3)
  expect_equal(an$Chisq[an$term == "x:b"], w(f2, "^x:b"), tolerance = 1e-3)
})

test_that("CR2 handles clusters larger than 3000 rows and too few clusters for a joint test", {
  set.seed(2); m <- 20000
  dd <- data.frame(cl = factor(rep(1:4, each = m / 4)), x = rnorm(m), a = factor(sample(5, m, TRUE)))
  dd$y <- dd$x + rnorm(4)[dd$cl] + rnorm(m)
  f <- reg(y ~ x + a + (1 | cl), dd)
  V <- vcov(f, type = "CR2", cluster = "cl")
  expect_true(all(is.finite(V)))
  an <- anova(f, vcov = "CR2", cluster = "cl")
  expect_true(is.na(an$F[an$term == "a"]))     # 4 df test with 4 clusters: robust covariance is singular for L
})

test_that("Kenward-Roger works for structured covariances (compound symmetry at a bound)", {
  f <- reg(y ~ x + a + cs(0 + a | g), d)
  s <- summary(f, ddf = "KR")
  expect_true(all(is.finite(s$fixed$df)))
})

test_that("bootstrap refits with a reused engine equal fresh refits", {
  f <- reg(I(y > 1) ~ x + (1 | g), d, family = binomial())
  ptr <- omnireg:::engine_new(f$eng); s <- simulate(f, 2, seed = 3)
  for (j in 1:2) {
    a <- omnireg:::refit_y(f, s[[j]], ptr = ptr); b <- omnireg:::refit_y(f, s[[j]])
    expect_equal(a$beta, b$beta, tolerance = 1e-10); expect_equal(a$theta, b$theta, tolerance = 1e-10)
  }
})

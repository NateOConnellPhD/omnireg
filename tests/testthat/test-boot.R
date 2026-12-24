# reg_boot(): resampling types, intervals against the boot package, reproducibility

test_that("case bootstrap intervals equal boot.ci on the same replicates", {
  set.seed(42); n <- 60; d <- data.frame(x = rnorm(n)); d$y <- 1 + 0.5 * d$x + rnorm(n)
  b <- reg_boot(reg(y ~ x, d), nsim = 399, seed = 3, ci = "bca", parallel = FALSE)
  expect_equal(b$type, "case")
  expect_equal(dim(b$replicates), c(399L, 3L))
  # boot::boot.ci(type = c("perc", "bca", "basic", "norm")) on these replicates (clean session, boot 1.3)
  ref <- c(0.2880872070, 0.6781283477, 0.3153810475, 0.6978087139, 0.3495601844, 0.7396013252, 0.3384323071, 0.7075583572)
  expect_equal(unname(confint(b, type = "percentile")[2, ]), ref[1:2], tolerance = 1e-8)
  expect_equal(unname(confint(b, type = "bca")[2, ]), ref[3:4], tolerance = 1e-4)
  expect_equal(unname(confint(b, type = "basic")[2, ]), ref[5:6], tolerance = 1e-8)
  expect_equal(unname(confint(b, type = "normal")[2, ]), ref[7:8], tolerance = 1e-8)
  expect_true(all(b$ci$p.value > 0 & b$ci$p.value <= 1))
})

test_that("mixed models resample clusters by default; seeds reproduce; confint(method = 'boot') agrees", {
  set.seed(1); d <- data.frame(g = factor(rep(1:15, each = 6)), x = rnorm(90))
  d$y <- 1 + 0.5 * d$x + rnorm(15)[d$g] + rnorm(90)
  f <- reg(y ~ x + (1 | g), d)
  b1 <- reg_boot(f, nsim = 60, seed = 7, parallel = FALSE)
  b2 <- reg_boot(f, nsim = 60, seed = 7, parallel = FALSE)
  expect_equal(b1$type, "cluster"); expect_identical(b1$replicates, b2$replicates)
  ci <- confint(f, method = "boot", nsim = 60, seed = 7)
  expect_equal(unname(ci[1:2, 1]), unname(confint(b1)[1:2, 1]), tolerance = 1e-10)
  # a statistic of the refit: the slope over the intercept
  r <- reg_boot(f, nsim = 40, seed = 2, statistic = function(m) c(ratio = unname(m$beta[2] / m$beta[1])), parallel = FALSE)
  expect_equal(colnames(r$replicates), "ratio")
})

test_that("parametric, residual and wild bootstraps run; residual needs a linear model", {
  set.seed(3); d <- data.frame(g = factor(rep(1:12, each = 5)), x = rnorm(60)); d$y <- 0.3 * d$x + rnorm(12)[d$g] + rnorm(60)
  l <- reg(y ~ x, d); f <- reg(y ~ x + (1 | g), d)
  expect_s3_class(reg_boot(f, 50, seed = 1, type = "parametric", parallel = FALSE), "reg_boot")
  expect_s3_class(reg_boot(l, 50, seed = 1, type = "residual", parallel = FALSE), "reg_boot")
  w <- reg_boot(l, 50, seed = 1, type = "wild", cluster = "g", weights = "webb", parallel = FALSE)
  expect_equal(w$type, "wild")
  expect_error(reg_boot(f, 20, type = "residual"), "linear")
})

test_that("data mode bootstraps any statistic of a data frame", {
  set.seed(4); d <- data.frame(g = rep(1:20, each = 3), y = rexp(60))
  b <- reg_boot(d, nsim = 80, seed = 1, cluster = "g", statistic = function(dd) c(med = median(dd$y)), parallel = FALSE)
  expect_equal(unname(b$estimate), median(d$y))
  expect_equal(b$units, 20)
})

test_that("replicates are the same with one or two workers", {
  skip_on_cran(); skip_if_not_installed("future.apply")
  set.seed(5); d <- data.frame(g = factor(rep(1:10, each = 5)), x = rnorm(50)); d$y <- d$x + rnorm(10)[d$g] + rnorm(50)
  f <- reg(y ~ x + (1 | g), d)
  old <- future::plan(future::multisession, workers = 2); on.exit(future::plan(old), add = TRUE)
  b2 <- reg_boot(f, 60, seed = 9)
  future::plan(future::sequential)
  b1 <- reg_boot(f, 60, seed = 9)
  expect_equal(b1$replicates, b2$replicates)
})

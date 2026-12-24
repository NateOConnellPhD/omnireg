# reg_design(), reg_simdata(), design refits, reg_power_sim(), reg_sample_size(), reg_simstudy()

test_that("designs: exact allocation, cluster-level arms, dropout, covariates", {
  set.seed(1)
  d <- reg_design(n = 101, arms = c("a", "b", "c"), ratio = c(2, 1, 1))
  expect_equal(as.vector(table(d$arm)), c(51L, 25L, 25L))
  dc <- reg_design(clusters = 12, cluster_size = function(k) 5 + seq_len(k), arms = 2, allocation = "cluster",
                   covariates = list(age = function(n) rnorm(n, 50, 5), older = function(d) d$age > 50))
  expect_equal(nrow(dc), sum(5 + 1:12))
  expect_true(all(tapply(as.integer(dc$arm), dc$cluster, function(a) length(unique(a))) == 1))
  expect_equal(as.vector(table(tapply(as.integer(dc$arm), dc$cluster, `[`, 1))), c(6L, 6L))
  expect_identical(dc$older, dc$age > 50)
  dl <- reg_design(n = 400, times = 0:3, dropout = 0.2)
  k <- table(dl$id); expect_true(all(k >= 1 & k <= 4))
  expect_true(all(tapply(dl$time, dl$id, function(t) identical(t, (0:3)[seq_along(t)]))))
})

test_that("reg_simdata recovers the parameters it simulates from", {
  set.seed(2)
  d <- reg_design(clusters = 150, cluster_size = 20, arms = 2, allocation = "cluster")
  d <- reg_simdata(d, y ~ arm + (1 | cluster), coef = c("(Intercept)" = 1, armtreatment = 0.5), icc = 0.2, sigma = 2)
  f <- reg(y ~ arm + (1 | cluster), d)
  tau2 <- f$varcor$cluster[1, 1]
  expect_equal(unname(f$beta), c(1, 0.5), tolerance = 0.25)
  expect_equal(tau2 / (tau2 + f$sigma^2), 0.2, tolerance = 0.25)
  dp <- reg_simdata(reg_design(n = 4000, covariates = list(x = rnorm)), k ~ x, coef = c(0.5, 0.3), family = "poisson")
  expect_equal(unname(reg(k ~ x, dp, family = poisson())$beta), c(0.5, 0.3), tolerance = 0.05)
  do <- reg_simdata(reg_design(n = 4000, covariates = list(x = rnorm)), o ~ x, coef = c(0, 0.8), family = "ordinal", thresholds = c(-1, 0.5))
  fo <- reg(o ~ x, do, family = cumulative())
  expect_equal(unname(c(fo$beta, fo$thresholds)), c(0.8, -1, 0.5), tolerance = 0.1)
  ds <- reg_simdata(reg_design(n = 3000, arms = 2), Surv(t, ev) ~ arm, coef = c(armtreatment = log(0.7)), family = "survival", followup = 8)
  expect_equal(unname(reg(Surv(t, ev) ~ arm, ds)$beta), log(0.7), tolerance = 0.15)
  expect_error(reg_simdata(d, y2 ~ arm, coef = c(a = 1)), "armtreatment")
})

test_that("the design builder equals model.matrix", {
  set.seed(3)
  dz <- data.frame(y = rnorm(80), a = factor(sample(c("p", "q", "r"), 80, TRUE)), b = factor(sample(1:2, 80, TRUE)), x = rnorm(80),
                   z = runif(80) > 0.5, o = factor(sample(1:4, 80, TRUE), ordered = TRUE))
  for (f in list(~ a * x, ~ a:b + x, ~ a * b * x, ~ z + o, ~ x:a, ~ a)) {
    tt <- terms(f); b <- omnireg:::mm_builder(tt, dz)
    expect_false(is.null(b))
    expect_equal(unname(b(dz)), unname(unclass(model.matrix(tt, dz))[, , drop = FALSE]), ignore_attr = TRUE)
  }
  expect_null(omnireg:::mm_builder(terms(~ poly(x, 2)), dz))
})

test_that("refits on a re-randomized design equal fits from scratch", {
  set.seed(4)
  gen <- function() reg_simdata(reg_design(clusters = 20, cluster_size = 8, arms = 2, allocation = "cluster",
                                           covariates = list(age = function(n) rnorm(n, 50, 10))),
                                y ~ arm + age + (1 | cluster), coef = c(0, 0.4, 0.01), icc = 0.1)
  d1 <- gen(); d2 <- gen()
  f1 <- reg(y ~ arm + age + (1 | cluster), d1)
  r <- omnireg:::refit_data(f1, d2); g <- reg(y ~ arm + age + (1 | cluster), d2)
  expect_false(is.null(r))
  expect_equal(summary(r)$fixed, summary(g)$fixed, tolerance = 1e-6)
  expect_equal(r$varcor, g$varcor, tolerance = 1e-5)
  # binomial
  b1 <- reg_simdata(d1, yb ~ arm + (1 | cluster), family = "binomial", coef = c(-0.5, 0.5), icc = 0.1)
  b2 <- reg_simdata(d2, yb ~ arm + (1 | cluster), family = "binomial", coef = c(-0.5, 0.5), icc = 0.1)
  fb <- reg(yb ~ arm + (1 | cluster), b1, family = binomial())
  expect_equal(summary(omnireg:::refit_data(fb, b2))$fixed, summary(reg(yb ~ arm + (1 | cluster), b2, family = binomial()))$fixed, tolerance = 1e-5)
  # other grouping: fitted from scratch by the caller
  d3 <- reg_simdata(reg_design(clusters = 20, cluster_size = 9, arms = 2, allocation = "cluster"), y ~ arm + (1 | cluster), coef = c(0, 0.4), icc = 0.1)
  expect_null(omnireg:::refit_data(reg(y ~ arm + (1 | cluster), d1), d3))
})

test_that("simulated power of a t test agrees with its exact power; null grid points give the type I error", {
  dgm <- function(p) reg_simdata(reg_design(n = p$n, arms = 2), y ~ arm, coef = c(0, p$delta))
  pw <- reg_power_sim(dgm, y ~ arm, test = "armtreatment", grid = list(n = 64, delta = c(0, 0.5)), nsim = 400,
                      alpha = c(0.01, 0.05), seed = 1, parallel = FALSE)
  expect_s3_class(pw, "reg_power_sim")
  p5 <- pw$power[pw$alpha == 0.05, ]
  exact <- power.t.test(n = 32, delta = 0.5)$power
  expect_true(p5$conf.low[p5$delta == 0.5] < exact && exact < p5$conf.high[p5$delta == 0.5])
  expect_true(p5$conf.low[p5$delta == 0] < 0.05 && 0.05 < p5$conf.high[p5$delta == 0])
  expect_true(all(pw$power$power[pw$power$alpha == 0.01] <= pw$power$power[pw$power$alpha == 0.05]))
  expect_s3_class(plot(pw), "ggplot")
  expect_s3_class(plot(pw, x_var = "alpha"), "ggplot")
  # a term test (Type III) and a test function
  pterm <- reg_power_sim(dgm, y ~ arm, test = "arm", grid = list(n = 40, delta = 0.5), nsim = 50, seed = 2, parallel = FALSE)
  expect_equal(unique(pterm$power$test), "arm")
  pf <- reg_power_sim(dgm, function(d) reg(y ~ arm, d), test = function(f) c(one_sided = pt(summary(f)$fixed$statistic[2], f$nobs - 2, lower.tail = FALSE)),
                      grid = list(n = 40, delta = 0.5), nsim = 50, seed = 2, parallel = FALSE)
  expect_equal(unique(pf$power$test), "one_sided")
})

test_that("power simulation of a cluster-randomized trial uses refits and matches fits from scratch", {
  dgm <- function(p) reg_simdata(reg_design(clusters = p$k, cluster_size = 6, arms = 2, allocation = "cluster"),
                                 y ~ arm + (1 | cluster), coef = c(0, 0.5), icc = 0.1)
  a <- reg_power_sim(dgm, y ~ arm + (1 | cluster), test = "armtreatment", grid = list(k = 12), nsim = 30, seed = 3, parallel = FALSE)
  b <- reg_power_sim(dgm, function(d) reg(y ~ arm + (1 | cluster), d), test = "armtreatment", grid = list(k = 12), nsim = 30, seed = 3, parallel = FALSE)
  expect_equal(a$results$p.value, b$results$p.value, tolerance = 1e-6)
})

test_that("reg_sample_size finds the sample size of a two-sample t test", {
  dgm <- function(p) reg_simdata(reg_design(n = p$n, arms = 2), y ~ arm, coef = c(0, 0.5))
  ss <- reg_sample_size(dgm, y ~ arm, test = "armtreatment", solve_for = "n", range = c(20, 300), nsim = 1500, precision = 0.08, seed = 1, parallel = FALSE)
  expect_equal(ss$status, "solved")
  expect_true(abs(ss$solution - 128) / 128 < 0.15)
  expect_true(ss$ci[1] < ss$solution && ss$solution <= ss$ci[2] + 1)
  expect_s3_class(plot(ss), "ggplot"); expect_s3_class(plot(ss, "sample_size"), "ggplot")
  bad <- reg_sample_size(dgm, y ~ arm, test = "armtreatment", solve_for = "n", range = c(10, 30), nsim = 300, seed = 1, parallel = FALSE)
  expect_match(bad$status, "not reached")
})

test_that("simulation studies report performance with Monte Carlo SEs and keep failures", {
  gen <- function(p) reg_simdata(reg_design(clusters = p$k, cluster_size = 8, arms = 2, allocation = "cluster"),
                                 y ~ arm + (1 | cluster), coef = c(0, 0.3), icc = 0.1)
  ana <- function(d, p) list(mixed = reg(y ~ arm + (1 | cluster), d), naive = reg(y ~ arm, d))
  s <- reg_simstudy(gen, ana, conditions = list(k = c(10, 20)), nsim = 60, truth = c(armtreatment = 0.3), seed = 1, parallel = FALSE)
  sm <- summary(s)
  expect_true(all(c("bias", "bias_mcse", "emp_se", "mod_se", "coverage", "coverage_mcse", "rejection") %in% names(sm)))
  arm <- sm[sm$term == "armtreatment", ]
  expect_equal(nrow(arm), 4)
  expect_true(all(abs(arm$bias) < 4 * arm$bias_mcse + 0.05))
  expect_s3_class(plot(s, "coverage", x_var = "k", colour = "method"), "ggplot")
  # an analysis that fails now and then
  bad <- reg_simstudy(function(p) data.frame(y = rnorm(5)), function(d) if (mean(d$y) > 0.5) stop("boom") else c(m = mean(d$y)),
                      nsim = 40, truth = c(m = 0), seed = 2, parallel = FALSE)
  expect_true(any(!is.na(bad$results$.error)))
  expect_equal(summary(bad)$failed, sum(!is.na(bad$results$.error)))
})

test_that("simulation results are the same with one or two workers", {
  skip_on_cran(); skip_if_not_installed("future.apply")
  dgm <- function(p) reg_simdata(reg_design(n = p$n, arms = 2), y ~ arm, coef = c(0, 0.4))
  old <- future::plan(future::multisession, workers = 2); on.exit(future::plan(old), add = TRUE)
  a <- reg_power_sim(dgm, y ~ arm, test = "armtreatment", grid = list(n = c(30, 60)), nsim = 60, seed = 4)
  future::plan(future::sequential)
  b <- reg_power_sim(dgm, y ~ arm, test = "armtreatment", grid = list(n = c(30, 60)), nsim = 60, seed = 4)
  expect_equal(a$power, b$power)
})

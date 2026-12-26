# Covariate balance (reg_balance) against cobalt's bal.tab, with weights from reg_ipw(), reg_aipw() and WeightIt

bal_dat <- function(n = 700, seed = 2) {
  set.seed(seed)
  d <- data.frame(age = rnorm(n, 60, 8), sex = factor(sample(c("F", "M"), n, TRUE)), bmi = rlnorm(n, 3.3, 0.15),
                  race = sample(c("A", "B", "C"), n, TRUE, prob = c(.5, .3, .2)), smoke = rbinom(n, 1, .3), stage = sample(1:2, n, TRUE))
  d$treat <- rbinom(n, 1, plogis(-0.5 + 0.05 * (d$age - 60) + 0.4 * (d$sex == "M") + 0.5 * d$smoke - 0.3 * (d$race == "C") + 0.05 * (d$bmi - 27)))
  d$y <- 1 + 0.5 * d$treat + 0.03 * d$age + rnorm(n)
  d
}
cb_names <- function(v) { v <- gsub(": ", "_", v); v <- gsub(" \u00d7 ", " * ", v); gsub("\\^2", "\u00b2", v) }

test_that("SMDs, variance ratios and KS statistics equal cobalt's for every estimand, binary scaling and squares", {
  skip_if_not_installed("cobalt")
  d <- bal_dat()
  for (est in c("ATE", "ATT", "ATC", "ATO")) for (bin in c("std", "raw")) {
    f <- reg_ipw(y ~ treat, treat ~ age + sex + bmi + race + smoke + stage, d, estimand = est)
    b <- attr(reg_balance(f, binary = bin, poly = 2), "data")
    cb <- cobalt::bal.tab(treat ~ age + sex + bmi + race + smoke + stage, data = d, weights = f$ipw$weights, estimand = est, binary = bin,
                          continuous = "std", s.d.denom = switch(est, ATT = "treated", ATC = "control", "pooled"), un = TRUE,
                          disp.v.ratio = TRUE, disp.ks = TRUE, poly = 2, quick = FALSE)$Balance
    m <- match(cb_names(b$variable), rownames(cb))
    expect_false(anyNA(m)); expect_equal(nrow(b), nrow(cb))
    expect_equal(b$smd_un, cb$Diff.Un[m], tolerance = 1e-12); expect_equal(b$smd, cb$Diff.Adj[m], tolerance = 1e-10)
    expect_equal(b$vr_un, cb$V.Ratio.Un[m], tolerance = 1e-12); expect_equal(b$vr, cb$V.Ratio.Adj[m], tolerance = 1e-12)
    expect_equal(b$ks_un, cb$KS.Un[m], tolerance = 1e-12); expect_equal(b$ks, cb$KS.Adj[m], tolerance = 1e-12)
    expect_equal(b$mean_treated, cb$M.1.Adj[m], tolerance = 1e-12); expect_equal(b$mean_control, cb$M.0.Adj[m], tolerance = 1e-12)
  }
})

test_that("interactions, sd_denom and weights from another package agree with cobalt", {
  skip_if_not_installed("cobalt"); skip_if_not_installed("WeightIt")
  d <- bal_dat(500, 4)
  W <- WeightIt::weightit(treat ~ age + sex + bmi + race, data = d, method = "glm", estimand = "ATT")
  for (den in c("pooled", "all", "control")) {
    b <- attr(reg_balance(treat ~ age + sex + bmi + race, d, weights = W$weights, estimand = "ATT", sd_denom = den, interactions = TRUE), "data")
    cb <- cobalt::bal.tab(treat ~ age + sex + bmi + race, data = d, weights = W$weights, estimand = "ATT", binary = "std", continuous = "std",
                          s.d.denom = den, un = TRUE, int = TRUE, quick = FALSE)$Balance
    m <- match(cb_names(b$variable), rownames(cb)); keep <- !is.na(m)
    expect_gt(sum(keep), 15)
    expect_equal(b$smd_un[keep], cb$Diff.Un[m[keep]], tolerance = 1e-12); expect_equal(b$smd[keep], cb$Diff.Adj[m[keep]], tolerance = 1e-12)
  }
  d$w <- W$weights
  expect_equal(attr(reg_balance(treat ~ age + sex, d, weights = "w", estimand = "ATT"), "data")$smd,
               attr(reg_balance(treat ~ age + sex, d, weights = W$weights, estimand = "ATT"), "data")$smd)
})

test_that("reg_aipw() fits, unweighted balance, effective sample sizes and errors", {
  d <- bal_dat(400, 5)
  a <- reg_aipw(y ~ age + sex + bmi, treat ~ age + sex + bmi, d, estimand = "ATT")
  f <- reg_ipw(y ~ treat, treat ~ age + sex + bmi, d, estimand = "ATT")
  expect_equal(attr(reg_balance(a), "data")$smd, attr(reg_balance(f), "data")$smd, tolerance = 1e-10)
  b0 <- reg_balance(treat ~ age + sex + bmi, d)
  t0 <- attr(b0, "data"); x <- d$age
  s <- sqrt((stats::var(x[d$treat == 1]) + stats::var(x[d$treat == 0])) / 2)
  expect_equal(t0$smd_un[t0$variable == "age"], (mean(x[d$treat == 1]) - mean(x[d$treat == 0])) / s, tolerance = 1e-14)
  expect_true(all(is.na(t0$smd)))
  nn <- attr(reg_balance(f), "n"); w <- f$ipw$weights
  expect_equal(nn$ess, c(sum(w[d$treat == 1])^2 / sum(w[d$treat == 1]^2), sum(w[d$treat == 0])^2 / sum(w[d$treat == 0]^2)))
  expect_equal(unname(nn$ess), unname(f$ipw$ess))
  expect_s3_class(plot(reg_balance(f)), "ggplot"); expect_s3_class(plot(reg_balance(f), "vr"), "ggplot")
  expect_s3_class(plot(b0, "ks", abs = FALSE), "ggplot")
  expect_s3_class(reg_balance(f, format = "data.frame"), "data.frame")
  expect_error(reg_balance(treat ~ age, d, weights = "nope"), "not a column")
  expect_error(reg_balance(race ~ age, d), "two levels")
  expect_error(reg_balance(f, covariates = ~ zz), "not in the data")
  expect_error(reg_balance(f, poly = 4), "poly")
  expect_equal(attr(reg_balance(f, covariates = ~ race + smoke), "data")$variable, c("race: A", "race: B", "race: C", "smoke"))
})

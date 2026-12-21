penC <- function() {   # Koller (2016, sec. 4.1): plate g scaled by 0.8 and plate k, sample F moved to the lowest value, 18
  data(Penicillin, package = "lme4", envir = environment()); P <- Penicillin
  g <- P$plate == "g"; P$diameter[g] <- 0.8 * P$diameter[g]; P$diameter[P$plate == "k" & P$sample == "F"] <- 18; P
}

test_that("robust mixed model reproduces Koller's (2016) contaminated Penicillin example", {
  skip_if_not_installed("lme4")
  P <- penC()
  # the classical fit of the paper (its compare() table): plate SD 1.409, sample SD 1.955, sigma 0.609, REML 377
  m <- lme4::lmer(diameter ~ (1 | plate) + (1 | sample), P)
  expect_equal(round(as.data.frame(lme4::VarCorr(m))$sdcor, 3), c(1.409, 1.955, 0.609))
  f <- reg(diameter ~ (1 | plate) + (1 | sample), P, family = robust())
  # robustness weights as printed: 20 residuals below 1 (min 0.280, max 0.997); plate g 0.227, plate m 0.870
  w <- f$robust$weights; lo <- w[w < 0.999]
  expect_equal(length(lo), 20L); expect_equal(min(lo), 0.280, tolerance = 2e-3); expect_equal(max(lo), 0.997, tolerance = 2e-3)
  expect_equal(f$robust$re_weights$plate["g", 1], 0.227, tolerance = 5e-3); expect_equal(f$robust$re_weights$plate["m", 1], 0.870, tolerance = 5e-3)
  # estimates: the intercept to 1e-4; variance components within 0.6% (the paper defers the linear approximation in
  # the scale equations to Koller 2013, which these equations derive from eq. 5)
  expect_equal(unname(f$beta), 22.9948, tolerance = 1e-4)
  expect_equal(c(f$varcor$plate[1], f$varcor$sample[1], f$sigma^2), c(0.9225, 4.5370, 0.3319), tolerance = 6e-3)
  f2 <- reg(diameter ~ (1 | plate) + (1 | sample), P, family = robust(scale_tuning = 2.28))
  expect_equal(c(sqrt(f2$varcor$plate[1]), sqrt(f2$varcor$sample[1]), f2$sigma), c(0.941, 1.974, 0.569), tolerance = 2e-3)
})

test_that("with psi the identity the robust equations are the REML equations", {
  skip_if_not_installed("lme4")
  d <- as.data.frame(lme4::sleepstudy)
  tight <- lme4::lmerControl(optimizer = "nloptwrap", optCtrl = list(xtol_rel = 1e-14, ftol_rel = 1e-16))
  r <- reg(Reaction ~ Days + (1 | Subject), d, family = robust(tuning = 1e6, scale_tuning = 1e6))
  l <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, control = tight); vl <- as.data.frame(lme4::VarCorr(l))$vcov
  expect_equal(c(r$varcor$Subject[1], r$sigma^2), vl, tolerance = 1e-7)
  expect_equal(unname(r$beta), unname(lme4::fixef(l)), tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(r$vcov))), unname(sqrt(diag(as.matrix(stats::vcov(l))))), tolerance = 1e-6)
  data(Penicillin, package = "lme4", envir = environment())
  r <- reg(diameter ~ (1 | plate) + (1 | sample), Penicillin, family = robust(tuning = 1e6, scale_tuning = 1e6))
  l <- reg(diameter ~ (1 | plate) + (1 | sample), Penicillin)
  expect_equal(c(r$varcor$plate[1], r$varcor$sample[1], r$sigma^2), c(l$varcor$plate[1], l$varcor$sample[1], l$sigma^2), tolerance = 1e-6)
  r <- reg(Reaction ~ Days + diag(1 + Days | Subject), d, family = robust(tuning = 1e6, scale_tuning = 1e6))
  l <- lme4::lmer(Reaction ~ Days + (Days || Subject), d, control = tight)
  expect_equal(unname(c(diag(r$varcor$Subject), r$sigma^2)), as.data.frame(lme4::VarCorr(l))$vcov, tolerance = 1e-6)
  set.seed(4); d$w <- runif(nrow(d), 0.5, 2)
  r <- reg(Reaction ~ Days + (1 | Subject), d, weights = w, family = robust(tuning = 1e6, scale_tuning = 1e6))
  l <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, weights = w, control = tight)
  expect_equal(c(r$varcor$Subject[1], r$sigma^2), as.data.frame(lme4::VarCorr(l))$vcov, tolerance = 1e-6)
})

test_that("robust mixed model: integration rule, block and sparse paths, robustness", {
  skip_if_not_installed("lme4")
  P <- penC()
  f <- reg(diameter ~ (1 | plate) + (1 | sample), P, family = robust())
  old <- options(omnireg.rlmm_nodes = c(24L, 24L)); on.exit(options(old))
  g <- reg(diameter ~ (1 | plate) + (1 | sample), P, family = robust())
  expect_equal(c(f$varcor$plate[1], f$varcor$sample[1], f$sigma), c(g$varcor$plate[1], g$varcor$sample[1], g$sigma), tolerance = 1e-8)
  options(old)
  d <- as.data.frame(lme4::sleepstudy); d$Reaction[c(5, 50, 100)] <- d$Reaction[c(5, 50, 100)] + 300
  a <- reg(Reaction ~ Days + diag(1 + Days | Subject), d, family = robust())
  options(omnireg.rlmm_schur = FALSE); b <- reg(Reaction ~ Days + diag(1 + Days | Subject), d, family = robust()); options(omnireg.rlmm_schur = NULL)
  expect_equal(a$beta, b$beta, tolerance = 1e-9); expect_equal(a$vcov, b$vcov, tolerance = 1e-8); expect_equal(a$sigma, b$sigma, tolerance = 1e-9)
  # three gross errors move REML far more than the robust fit
  d0 <- as.data.frame(lme4::sleepstudy)
  m0 <- reg(Reaction ~ Days + diag(1 + Days | Subject), d0); m1 <- reg(Reaction ~ Days + diag(1 + Days | Subject), d)
  a0 <- reg(Reaction ~ Days + diag(1 + Days | Subject), d0, family = robust())
  expect_lt(abs(a$sigma - a0$sigma), abs(m1$sigma - m0$sigma) / 5)
  expect_lt(max(abs(a$beta - a0$beta)), max(abs(m1$beta - m0$beta)) / 2)
  h <- reg(Reaction ~ Days + homdiag(1 + Days | Subject), d, family = robust())
  expect_equal(h$varcor$Subject[1, 1], h$varcor$Subject[2, 2])
  expect_output(print(summary(a)), "Robust linear mixed model")
  expect_true(is.na(logLik(a)))
})

test_that("robust mixed model: what it does not do says so", {
  skip_if_not_installed("lme4")
  d <- as.data.frame(lme4::sleepstudy)
  expect_error(reg(Reaction ~ Days + (1 + Days | Subject), d, family = robust()), "diagonal covariance")
  expect_error(reg(Reaction ~ Days + (1 | Subject), d, family = robust(method = "M")), "DAStau")
  expect_error(reg(Reaction ~ Days, d, family = robust(method = "DAStau")), "no random effects")
  expect_error(reg(Reaction ~ Days, d, family = robust(scale_tuning = 2)), "random effects")
  expect_error(reg(Reaction ~ Days + (1 | Subject), d, family = robust(scale_tuning = c(1, 2, 3))), "scale_tuning")
})

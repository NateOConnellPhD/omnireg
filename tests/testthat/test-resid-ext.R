test_that("MMRM residual structures match the mmrm package", {
  skip_if_not_installed("mmrm")
  data(fev_data, package = "mmrm", envir = environment())
  specs <- list(us = us(AVISIT | USUBJID), toep = toep(AVISIT | USUBJID), toeph = toeph(AVISIT | USUBJID), cs = cs(AVISIT | USUBJID),
                csh = csh(AVISIT | USUBJID), ar1 = ar1(AVISIT | USUBJID), ar1h = ar1h(AVISIT | USUBJID))
  for (st in names(specs)) {
    f <- reg(FEV1 ~ RACE + SEX + ARMCD * AVISIT, fev_data, correlation = specs[[st]])
    g <- mmrm::mmrm(stats::as.formula(sprintf("FEV1 ~ RACE + SEX + ARMCD * AVISIT + %s(AVISIT | USUBJID)", st)), fev_data)
    expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = 1e-8)              # REML criterion (ours is at least as high)
    sf <- summary(f)$fixed; sg <- summary(g)$coefficients
    expect_equal(sf$estimate, unname(sg[, "Estimate"]), tolerance = 1e-4)
    expect_equal(sf$df, unname(sg[, "df"]), tolerance = 5e-4)                    # Satterthwaite (default for these structures)
  }
  # Kenward-Roger with the observed information equals mmrm's linear Kenward-Roger
  f <- reg(FEV1 ~ RACE + SEX + ARMCD * AVISIT, fev_data, correlation = cs(AVISIT | USUBJID))
  g <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + cs(AVISIT | USUBJID), fev_data, method = "Kenward-Roger", vcov = "Kenward-Roger-Linear")
  sk <- summary(f, ddf = "KR-observed")$fixed; sg <- summary(g)$coefficients
  expect_equal(sk$df, unname(sg[, "df"]), tolerance = 1e-6)
  expect_equal(sk$std.error, unname(sg[, "Std. Error"]), tolerance = 1e-6)
})

test_that("nlme correlation and variance classes match gls / lme", {
  O <- as.data.frame(nlme::Orthodont); O$Subject <- factor(O$Subject, ordered = FALSE); O$t <- as.integer(factor(O$age))
  chk <- function(f, g, tol = 1e-6) { expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = tol); expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-4) }
  chk(reg(distance ~ age * Sex, O, correlation = nlme::corSymm(form = ~ t | Subject), weights = nlme::varIdent(form = ~ 1 | age)),
      nlme::gls(distance ~ age * Sex, O, correlation = nlme::corSymm(form = ~ t | Subject), weights = nlme::varIdent(form = ~ 1 | age)))
  chk(reg(distance ~ age * Sex, O, correlation = nlme::corARMA(p = 1, q = 1, form = ~ t | Subject)),
      nlme::gls(distance ~ age * Sex, O, correlation = nlme::corARMA(p = 1, q = 1, form = ~ t | Subject)))
  chk(reg(distance ~ age * Sex, O, weights = nlme::varComb(nlme::varIdent(form = ~ 1 | Sex), nlme::varPower(form = ~ age))),
      nlme::gls(distance ~ age * Sex, O, weights = nlme::varComb(nlme::varIdent(form = ~ 1 | Sex), nlme::varPower(form = ~ age))))
  f <- reg(distance ~ age * Sex + (1 | Subject), O, correlation = nlme::corSymm(form = ~ t | Subject))
  g <- nlme::lme(distance ~ age * Sex, O, random = ~ 1 | Subject, correlation = nlme::corSymm(form = ~ t | Subject))
  expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  set.seed(5); n <- 150; sp <- data.frame(x = runif(n, 0, 10), y = runif(n, 0, 10), z = rnorm(n))
  D <- as.matrix(dist(sp[, 1:2])); sp$resp <- 1 + 0.5 * sp$z + drop(t(chol(0.8 * exp(-D / 2) + 0.2 * diag(n))) %*% rnorm(n))
  for (cf in list(nlme::corExp, nlme::corGaus)) chk(reg(resp ~ z, sp, correlation = cf(form = ~ x + y, nugget = TRUE)),
                                                    nlme::gls(resp ~ z, sp, correlation = cf(form = ~ x + y, nugget = TRUE)))
  # the spherical correlation has a kink at the range, and gls's quasi-Newton search can stop at a lower
  # optimum (it does on macOS arm64 here): our likelihood equals gls's at our estimates, and is never lower
  f <- reg(resp ~ z, sp, correlation = nlme::corSpher(form = ~ x + y, nugget = TRUE))
  g0 <- nlme::gls(resp ~ z, sp, correlation = nlme::corSpher(value = c(exp(f$rs_par[1]), plogis(f$rs_par[2])), form = ~ x + y, nugget = TRUE, fixed = TRUE))
  expect_equal(f$logLik, as.numeric(logLik(g0)), tolerance = 1e-8)
  expect_equal(unname(f$beta), unname(coef(g0)), tolerance = 1e-8)
  expect_gte(f$logLik, as.numeric(logLik(nlme::gls(resp ~ z, sp, correlation = nlme::corSpher(form = ~ x + y, nugget = TRUE)))) - 1e-8)
  # the likelihood at our estimates equals gls's at the same values (rational quadratic, where we reach a higher optimum)
  f <- reg(resp ~ z, sp, correlation = nlme::corRatio(form = ~ x + y, nugget = TRUE))
  g0 <- nlme::gls(resp ~ z, sp, correlation = nlme::corRatio(value = c(exp(f$rs_par[1]), plogis(f$rs_par[2])), form = ~ x + y, nugget = TRUE, fixed = TRUE))
  expect_equal(f$logLik, as.numeric(logLik(g0)), tolerance = 1e-8)
  expect_gte(f$logLik, as.numeric(logLik(nlme::gls(resp ~ z, sp, correlation = nlme::corRatio(form = ~ x + y, nugget = TRUE)))) - 1e-8)
})

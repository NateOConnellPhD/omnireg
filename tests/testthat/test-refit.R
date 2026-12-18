test_that("fast refits to a new response equal full refits", {
  set.seed(1)
  f <- reg(Reaction ~ Days + (Days | Subject), lme4::sleepstudy); y <- simulate(f, 1)[[1]]
  a <- omnireg:::refit_fast(f, y); d <- lme4::sleepstudy; d$Reaction <- y; b <- reg(Reaction ~ Days + (Days | Subject), d)
  expect_equal(a$beta, b$beta, tolerance = 1e-8); expect_equal(a$logLik, b$logLik, tolerance = 1e-8)
  f <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), lme4::cbpp, family = binomial())
  y <- simulate(f, 1)[[1]]; a <- omnireg:::refit_fast(f, y); cb <- lme4::cbpp; cb$incidence <- y
  b <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial())
  expect_equal(a$logLik, b$logLik, tolerance = 1e-8); expect_equal(a$beta, b$beta, tolerance = 1e-5)
  f <- reg(mpg ~ wt + factor(cyl), mtcars, weights = qsec); y <- simulate(f, 1)[[1]]
  a <- omnireg:::refit_fast(f, y); d <- mtcars; d$mpg <- y
  expect_equal(anova(a)$F, anova(reg(mpg ~ wt + factor(cyl), d, weights = qsec))$F, tolerance = 1e-10)
})

test_that("simulation from residual correlation structures reproduces the correlation", {
  skip_if_not_installed("mmrm")
  fev <- mmrm::fev_data; fev <- fev[!is.na(fev$FEV1), ]
  fm <- reg(FEV1 ~ ARMCD * AVISIT, fev, correlation = us(AVISIT | USUBJID))
  set.seed(2); S <- as.matrix(simulate(fm, 300)) - fm$fitted
  vis <- levels(fev$AVISIT); id <- as.integer(fev$USUBJID)
  emp <- rowMeans(sapply(seq_len(300), function(k) { M <- sapply(vis, function(v) { x <- rep(NA, max(id)); i <- fev$AVISIT == v; x[id[i]] <- S[i, k]; x })
    cor(M, use = "pairwise")[lower.tri(diag(4))] }))
  expect_equal(emp, omnireg:::rs_cor_matrix(fm$rs, fm$rs_par)[lower.tri(diag(4))], tolerance = 0.05)
})

test_that("block Kenward-Roger equals the dense computation", {
  skip_if_not_installed("mmrm")
  data(fev_data, package = "mmrm", envir = environment())
  same <- function(f, mb = 2000) for (inf in c("expected", "observed")) {
    d <- omnireg:::kr_dense(f, max_block = 0, max_link = 0, info = inf); b <- omnireg:::kr_dense(f, info = inf, max_block = mb)
    expect_equal(b$PhiA, d$PhiA, tolerance = 1e-7); expect_equal(b$W, d$W, tolerance = 1e-6)
  }
  same(reg(FEV1 ~ RACE + SEX + ARMCD * AVISIT, fev_data, correlation = us(AVISIT | USUBJID)))
  same(reg(FEV1 ~ RACE + SEX + ARMCD * AVISIT, fev_data, correlation = toeph(AVISIT | USUBJID)))
  O <- as.data.frame(nlme::Orthodont); O$Subject <- factor(O$Subject, ordered = FALSE); O$t <- as.integer(factor(O$age))
  same(reg(distance ~ age * Sex + (1 + age | Subject), O, correlation = nlme::corAR1(form = ~ t | Subject)))
  # random-effect terms that join the residual clusters go through Woodbury
  set.seed(3); S <- 40; d <- data.frame(subj = factor(rep(seq_len(S), each = 4)), vis = factor(rep(1:4, S)))
  d$site <- factor(rep(sample(1:6, S, TRUE), each = 4)); d$item <- factor(sample(1:5, nrow(d), TRUE)); d$x <- rnorm(nrow(d))
  d$y <- 1 + 0.4 * d$x + rnorm(6, 0, 0.6)[d$site] + rnorm(6, 0, 0.3)[d$site] * d$x + rnorm(5, 0, 0.4)[d$item] + rnorm(nrow(d))
  same(reg(y ~ x + (1 + x | site), d, correlation = ar1(vis | subj)), mb = 10)
  same(reg(y ~ x + (1 | site) + (1 | subj), d, correlation = cs(vis | subj)), mb = 10)
  same(reg(y ~ x + (1 | site) + (1 | item), d), mb = 1)
})

test_that("Kenward-Roger and Satterthwaite with residual structures beyond 4,000 observations", {
  skip_if_not_installed("mmrm")
  set.seed(1); S <- 1500; Tn <- 4
  d <- data.frame(USUBJID = factor(rep(seq_len(S), each = Tn)), AVISIT = factor(rep(paste0("V", 1:Tn), S)),
                  ARMCD = factor(rep(sample(c("PBO", "TRT"), S, TRUE), each = Tn)), x = rnorm(S * Tn))
  e <- matrix(rnorm(S * Tn), S) %*% chol(0.5^abs(outer(1:Tn, 1:Tn, "-")))
  d$y <- 1 + 0.3 * d$x + 0.2 * as.integer(d$AVISIT) + 0.4 * (d$ARMCD == "TRT") + as.vector(t(e))
  d <- d[-sample(nrow(d), 300), ]
  # The second-derivative terms R_ij make the adjusted covariance depend on how a nonlinear structure is parameterized
  # (ours and SAS's AR(1) by rho, mmrm's by a transformed rho), and mmrm's linear variant drops them. The degrees of
  # freedom do not involve R_ij and agree for AR(1); the standard errors are compared under compound symmetry, which is
  # linear in its parameters, so R_ij = 0 and both programs compute the same quantity.
  f <- reg(y ~ x + ARMCD * AVISIT, d, correlation = ar1(AVISIT | USUBJID))
  g <- mmrm::mmrm(y ~ x + ARMCD * AVISIT + ar1(AVISIT | USUBJID), d, method = "Kenward-Roger", vcov = "Kenward-Roger-Linear")
  expect_equal(summary(f, ddf = "KR-observed")$fixed$df, unname(summary(g)$coefficients[, "df"]), tolerance = 1e-5)
  gs <- mmrm::mmrm(y ~ x + ARMCD * AVISIT + ar1(AVISIT | USUBJID), d)
  expect_equal(summary(f)$fixed$df, unname(summary(gs)$coefficients[, "df"]), tolerance = 1e-5)
  fc <- reg(y ~ x + ARMCD * AVISIT, d, correlation = cs(AVISIT | USUBJID))
  gc <- mmrm::mmrm(y ~ x + ARMCD * AVISIT + cs(AVISIT | USUBJID), d, method = "Kenward-Roger", vcov = "Kenward-Roger-Linear")
  sk <- summary(fc, ddf = "KR-observed")$fixed; sg <- summary(gc)$coefficients
  expect_equal(sk$df, unname(sg[, "df"]), tolerance = 1e-5); expect_equal(sk$std.error, unname(sg[, "Std. Error"]), tolerance = 1e-6)
})

test_that("Satterthwaite from the block information matches mmrm at a common optimum", {
  skip_if_not_installed("mmrm")
  data(fev_data, package = "mmrm", envir = environment())
  f <- reg(FEV1 ~ RACE + SEX + ARMCD * AVISIT, fev_data, correlation = cs(AVISIT | USUBJID))
  g <- mmrm::mmrm(FEV1 ~ RACE + SEX + ARMCD * AVISIT + cs(AVISIT | USUBJID), fev_data)
  expect_equal(summary(f)$fixed$df, unname(summary(g)$coefficients[, "df"]), tolerance = 1e-6)
})

test_that("Kenward-Roger for a mixed model with more random effects than the dense limit", {
  set.seed(2); S <- 1600; d <- data.frame(g = factor(rep(1:S, each = 4)), t = rep(0:3, S)); d$x <- rnorm(nrow(d))
  d$y <- 1 + 0.3 * d$x + 0.2 * d$t + rnorm(S)[d$g] + rnorm(S, 0, 0.3)[d$g] * d$t + rnorm(nrow(d))
  f <- reg(y ~ x + t + (1 + t | g), d)
  ke <- omnireg:::kr_pieces(f, max_q = 1e9, use_blocks = FALSE); f$cache <- new.env()
  expect_equal(omnireg:::kr_dense(f)$PhiA, ke$PhiA, tolerance = 1e-10)
  f$cache <- new.env(); expect_true(all(is.finite(summary(f, ddf = "KR")$fixed$df)))
})

test_that("prior weights in the block Kenward-Roger and Satterthwaite", {
  set.seed(3); d <- data.frame(g = factor(rep(1:40, each = 6)), x = rnorm(240), w = runif(240, 0.5, 2), t = rep(1:6, 40))
  d$y <- 1 + 0.4 * d$x + rnorm(40)[d$g] + rnorm(240) / sqrt(d$w)
  f <- reg(y ~ x + (1 | g), d, weights = w)
  ke <- omnireg:::kr_pieces(f, use_blocks = FALSE)$PhiA; f$cache <- new.env()
  expect_equal(omnireg:::kr_pieces(f)$PhiA, ke, tolerance = 1e-10)
  fr <- reg(y ~ x + (1 | g), d, weights = w, correlation = ar1(t | g))
  expect_equal(omnireg:::kr_dense(fr, info = "observed")$PhiA, omnireg:::kr_dense(fr, max_block = 0, max_link = 0, info = "observed")$PhiA, tolerance = 1e-8)
  L <- diag(2); fr$cache <- new.env(); fr$cache$vp <- omnireg:::lmm_vp(fr, blocks = FALSE); d1 <- omnireg:::satt_df(fr, L)
  fr$cache <- new.env(); d2 <- omnireg:::satt_df(fr, L)
  expect_equal(d2, d1, tolerance = 1e-5)
})

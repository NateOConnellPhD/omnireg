test_that("Satterthwaite and Kenward-Roger match lmerTest / pbkrtest; Type III is coding invariant", {
  skip_if_not_installed("lmerTest"); skip_if_not_installed("pbkrtest")
  set.seed(4); ns <- 24; d <- expand.grid(subj = factor(1:ns), cond = factor(c("a", "b", "c")), rep = 1:3)
  d$grp <- factor(ifelse(as.integer(d$subj) <= 12, "ctl", "trt")); d$x <- rnorm(nrow(d))
  d$y <- 1 + (d$cond == "b") * .5 + (d$grp == "trt") * .3 + 0.3 * d$x + rnorm(ns, 0, .7)[d$subj] + rnorm(nrow(d))
  d <- d[-sample(nrow(d), 20), ]
  f <- reg(y ~ cond * grp + x + (1 | subj) + (1 | subj:cond), d)
  r <- lmerTest::lmer(y ~ cond * grp + x + (1 | subj) + (1 | subj:cond), d)
  a1 <- anova(f); a2 <- anova(r)
  expect_lte(mm_crit <- f$deviance, lme4::REMLcrit(r) + 1e-6)   # estimates at least as good as lmer's; df then agree closely
  # the same REML criterion at the same parameters (lme4 orders the terms by their number of levels: subj:cond first)
  df4 <- lme4::lmer(y ~ cond * grp + x + (1 | subj) + (1 | subj:cond), d, devFunOnly = TRUE)
  expect_equal(df4(rev(unname(f$theta))), f$deviance, tolerance = 1e-10)
  expect_equal(omnireg:::engine_dev(devfun(y ~ cond * grp + x + (1 | subj) + (1 | subj:cond), d)$ptr, rev(unname(lme4::getME(r, "theta")))),
               lme4::REMLcrit(r), tolerance = 1e-10)
  expect_equal(a1$DenDF, unname(a2$DenDF), tolerance = 2e-3); expect_equal(a1$F, unname(a2$`F value`), tolerance = 1e-4)
  k1 <- anova(f, ddf = "KR"); k2 <- anova(r, ddf = "Kenward-Roger")
  expect_equal(k1$DenDF, unname(k2$DenDF), tolerance = 1e-4); expect_equal(k1$F, unname(k2$`F value`), tolerance = 1e-4)
  t1 <- summary(f)$fixed; t2 <- coef(summary(r))
  expect_equal(t1$df, unname(t2[, "df"]), tolerance = 2e-3); expect_equal(t1$std.error, unname(t2[, "Std. Error"]), tolerance = 1e-5)
  t3 <- summary(f, ddf = "KR")$fixed; t4 <- coef(summary(r, ddf = "Kenward-Roger"))
  expect_equal(t3$df, unname(t4[, "df"]), tolerance = 1e-4); expect_equal(t3$std.error, unname(t4[, "Std. Error"]), tolerance = 1e-5)
  op <- options(contrasts = c("contr.sum", "contr.poly")); f3 <- reg(y ~ cond * grp + x + (1 | subj) + (1 | subj:cond), d); options(op)
  expect_equal(anova(f3)$F, a1$F, tolerance = 1e-5)
  bw <- anova(f, ddf = "between-within"); expect_equal(bw$DenDF, c(44, 22, 123, 44))
})

test_that("cluster-robust covariance equals the dense formula", {
  data(sleepstudy, package = "lme4")
  f <- reg(Reaction ~ Days + (Days | Subject), sleepstudy)
  X <- f$X; n <- nrow(X); sub <- as.integer(sleepstudy$Subject)
  Z <- matrix(0, n, 36); for (i in 1:n) { Z[i, 2 * sub[i] - 1] <- 1; Z[i, 2 * sub[i]] <- sleepstudy$Days[i] }
  V <- Z %*% kronecker(diag(18), f$varcor$Subject) %*% t(Z) + f$sigma^2 * diag(n); Vi <- solve(V)
  e <- sleepstudy$Reaction - drop(X %*% f$beta); Phi <- solve(t(X) %*% Vi %*% X)
  S <- rowsum((Vi %*% X) * e, sub); Vr <- Phi %*% crossprod(S) %*% Phi
  expect_equal(c(vcov(f, "CR0")), c(Vr), tolerance = 1e-6)
  expect_equal(c(vcov(f, "CR1")), c(Vr * 18 / 17), tolerance = 1e-6)
})

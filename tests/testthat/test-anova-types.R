test_that("Type I / II tests match anova(), car::Anova and lmerTest; drop1 refits", {
  d <- mtcars; d$cyl <- factor(d$cyl); d$am <- factor(d$am); d$vs <- factor(d$vs)
  m <- lm(mpg ~ cyl * am + wt + vs, d); f <- reg(mpg ~ cyl * am + wt + vs, d)
  expect_equal(anova(f, type = "I")$F, anova(m)$`F value`[1:5], tolerance = 1e-8)
  skip_if_not_installed("car")
  expect_equal(anova(f, type = "II")$F, car::Anova(m, type = 2)$`F value`[1:5], tolerance = 1e-5)
  g <- glm(breaks ~ wool * tension, warpbreaks, family = poisson); fg <- reg(breaks ~ wool * tension, warpbreaks, family = poisson())
  expect_equal(anova(fg, type = "II")$Chisq, car::Anova(g, type = 2, test = "Wald")$Chisq, tolerance = 1e-5)
  skip_if_not_installed("lmerTest")
  ss <- lme4::sleepstudy; ss$g <- factor(ss$Days > 4); ss$h <- factor(rep(1:2, 90))
  lm1 <- lmerTest::lmer(Reaction ~ Days * g + h + (Days | Subject), ss); f1 <- reg(Reaction ~ Days * g + h + (Days | Subject), ss)
  for (ty in 1:3) { l <- anova(lm1, type = ty); o <- anova(f1, type = c("I", "II", "III")[ty])
    expect_equal(o$F, unname(l$`F value`), tolerance = 1e-4); expect_equal(o$DenDF, unname(l$DenDF), tolerance = 1e-4) }
  dr <- drop1(f)
  ref <- c(wt = 2 * (logLik(m) - logLik(lm(mpg ~ cyl * am + vs, d))), vs = 2 * (logLik(m) - logLik(lm(mpg ~ cyl * am + wt, d))),
           `cyl:am` = 2 * (logLik(m) - logLik(lm(mpg ~ cyl + am + wt + vs, d))))
  expect_equal(dr$term[-1], names(ref)); expect_equal(dr$LRT[-1], unname(ref), tolerance = 1e-8)
})

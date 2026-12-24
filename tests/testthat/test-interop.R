test_that("emmeans methods give lm's and glm's results and omnireg's own means for mixed models", {
  skip_if_not_installed("emmeans")
  d <- transform(mtcars, cyl = factor(cyl), am = factor(am))
  f1 <- reg(mpg ~ cyl * am + wt, d); m1 <- lm(mpg ~ cyl * am + wt, d)
  e1 <- summary(emmeans::emmeans(f1, ~ cyl | am)); r1 <- summary(emmeans::emmeans(m1, ~ cyl | am))
  expect_equal(e1$emmean, r1$emmean, tolerance = 1e-10)
  expect_equal(e1$SE, r1$SE, tolerance = 1e-10)
  expect_equal(e1$df, r1$df)
  p1 <- summary(emmeans::contrast(emmeans::emmeans(f1, ~ cyl), "pairwise"))
  q1 <- summary(emmeans::contrast(emmeans::emmeans(m1, ~ cyl), "pairwise"))
  expect_equal(p1$estimate, q1$estimate, tolerance = 1e-10)
  expect_equal(p1$p.value, q1$p.value, tolerance = 1e-8)

  set.seed(4); db <- data.frame(g = factor(sample(c("a", "b", "c"), 200, TRUE)), x = rnorm(200))
  db$yb <- rbinom(200, 1, plogis(-0.3 + 0.5 * (db$g == "b") + 0.8 * db$x))
  f2 <- reg(yb ~ g + x, db, family = binomial()); m2 <- glm(yb ~ g + x, db, family = binomial)
  e2 <- summary(emmeans::emmeans(f2, ~ g, type = "response")); r2 <- summary(emmeans::emmeans(m2, ~ g, type = "response"))
  expect_equal(e2$prob, r2$prob, tolerance = 1e-6)
  expect_equal(e2$SE, r2$SE, tolerance = 1e-5)

  # rank deficient: the same estimable and non-estimable means as lm
  d3 <- d; d3$cyl2 <- d3$cyl
  f3 <- suppressMessages(reg(mpg ~ cyl + cyl2 + wt, d3)); m3 <- lm(mpg ~ cyl + cyl2 + wt, d3)
  e3 <- summary(emmeans::emmeans(f3, ~ cyl)); r3 <- summary(emmeans::emmeans(m3, ~ cyl))
  expect_equal(e3$emmean, r3$emmean, tolerance = 1e-10)

  skip_if_not_installed("lme4")
  s <- lme4::sleepstudy; s$period <- factor(cut(s$Days, c(-1, 3, 6, 9)))
  f4 <- reg(Reaction ~ period + (1 | Subject), s)
  e4 <- summary(emmeans::emmeans(f4, ~ period)); o4 <- reg_means(f4, ~ period)
  expect_equal(e4$emmean, o4$estimate, tolerance = 1e-10)
  expect_equal(e4$SE, o4$std.error, tolerance = 1e-10)
  expect_equal(e4$df, o4$df, tolerance = 1e-8)
  e5 <- summary(emmeans::emmeans(f4, ~ period, ddf = "kenward-roger")); o5 <- reg_means(f4, ~ period, ddf = "kenward-roger")
  expect_equal(e5$df, o5$df, tolerance = 1e-8)
  expect_equal(e5$SE, o5$std.error, tolerance = 1e-8)

  fo <- reg(cyl ~ wt, transform(d, cyl = ordered(cyl)), family = cumulative())
  expect_error(emmeans::emmeans(fo, ~ 1), "ordinal")
})

test_that("marginaleffects methods give glm's results", {
  skip_if_not_installed("marginaleffects")
  set.seed(5); d <- data.frame(g = factor(sample(c("a", "b", "c"), 300, TRUE)), x = rnorm(300), z = rnorm(300))
  d$yb <- rbinom(300, 1, plogis(-0.2 + 0.6 * (d$g == "c") + 0.7 * d$x - 0.4 * d$z))
  f <- reg(yb ~ g + x + z, d, family = binomial()); m <- glm(yb ~ g + x + z, d, family = binomial)
  a <- marginaleffects::avg_slopes(f); b <- marginaleffects::avg_slopes(m)
  a <- a[order(a$term, a$contrast), ]; b <- b[order(b$term, b$contrast), ]
  expect_equal(a$estimate, b$estimate, tolerance = 1e-6)
  expect_equal(a$std.error, b$std.error, tolerance = 1e-4)
  p <- marginaleffects::predictions(f, newdata = d[1:5, ])
  expect_equal(p$estimate, unname(predict(f, d[1:5, ], type = "response")), tolerance = 1e-10)
})

test_that("emmeans methods give omnireg's own means for models with smooth terms", {
  skip_if_not_installed("emmeans")
  set.seed(6); d <- data.frame(x = runif(150), g = factor(sample(c("a", "b"), 150, TRUE)))
  d$y <- sin(2 * pi * d$x) + 0.5 * (d$g == "b") + rnorm(150, 0, 0.3)
  f <- reg(y ~ s(x) + g, d)
  e <- summary(emmeans::emmeans(f, ~ g)); o <- reg_means(f, ~ g)
  expect_equal(e$emmean, o$estimate, tolerance = 1e-8)
  expect_equal(e$SE, o$std.error, tolerance = 1e-8)
})

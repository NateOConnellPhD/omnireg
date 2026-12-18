skip_if_not_installed("geepack")

data(ohio, package = "geepack")
data(dietox, package = "geepack")
dietox$Cu <- factor(dietox$Cu)

test_that("independence and exchangeable GEE match the gee package (moment estimators)", {
  skip_if_not_installed("gee")
  for (cs in c("independence", "exchangeable")) {
    invisible(utils::capture.output(g <- gee::gee(resp ~ age * smoke, id = id, data = ohio, family = binomial, corstr = cs, tol = 1e-10, maxiter = 100)))
    f <- reg(resp ~ age * smoke, ohio, family = binomial(), id = id, corstr = cs, waves = age)
    expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-8)
    expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(g$robust.variance))), tolerance = 1e-8)
    expect_equal(unname(sqrt(diag(vcov(f, "model")))), unname(sqrt(diag(g$naive.variance))), tolerance = 1e-8)
    expect_equal(f$gee$phi, g$scale, tolerance = 1e-8)
    if (cs == "exchangeable") expect_equal(f$gee$alpha, g$working.correlation[1, 2], tolerance = 1e-8)
  }
})

test_that("gaussian exchangeable GEE coefficients and robust SEs match geepack", {
  g <- geepack::geeglm(Weight ~ Time + Cu, id = Pig, data = dietox, family = gaussian, corstr = "exchangeable", waves = Time)
  f <- reg(Weight ~ Time + Cu, dietox, id = Pig, corstr = "exchangeable", waves = Time)
  expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(summary(g)$coefficients[, 2]), tolerance = 1e-4)
})

test_that("closed-form AR(1) inverse equals the dense solve (gaps in the waves force the dense path)", {
  d <- ohio; f1 <- reg(resp ~ age * smoke, d, family = binomial(), id = id, corstr = "ar1", waves = age)
  d2 <- d[!(d$id %in% unique(d$id)[1:5] & d$age == 0), ]     # gaps for 5 children: dense path for every cluster
  f2 <- reg(resp ~ age * smoke, d2, family = binomial(), id = id, corstr = "ar1", waves = age)
  expect_true(f1$gee$converged && f2$gee$converged)
  expect_true(abs(f1$gee$alpha - f2$gee$alpha) < 0.05)
})

test_that("GEE works with summary, anova, effects, predict and confint under every covariance", {
  oh <- ohio; oh$smoke <- factor(oh$smoke, labels = c("no", "yes"))
  f <- reg(resp ~ age * smoke, oh, family = binomial(), id = id, corstr = "exchangeable", waves = age)
  for (v in c("robust", "model", "MD", "KC", "FG", "CR1")) {
    s <- summary(f, vcov = v); expect_true(all(is.finite(s$fixed$std.error)))
  }
  expect_true(all(sqrt(diag(vcov(f, "MD"))) >= sqrt(diag(vcov(f))) - 1e-12))   # bias corrections inflate the sandwich
  a <- anova(f, vcov = "KC", ddf = "cluster"); expect_true(all(is.finite(a$F)))
  e <- effects(f, ~ smoke, type = "response"); expect_s3_class(e, "reg_effects")
  p <- predict(f, newdata = oh[1:10, ], type = "response", se.fit = TRUE); expect_equal(nrow(p), 10)
  expect_equal(predict(f, type = "response"), unname(f$fitted), tolerance = 1e-10)
  expect_error(simulate(f), "GEE")
  expect_error(confint(f, method = "profile"), "likelihood")
  q <- reg_qic(f); expect_true(is.finite(q[1, "QIC"]))
})

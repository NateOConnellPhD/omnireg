test_that("structured random-effects covariances match glmmTMB / lme4 equivalents", {
  skip_if_not_installed("glmmTMB"); skip_if_not_installed("lme4")
  data(sleepstudy, package = "lme4"); sleepstudy$dayf <- factor(pmin(sleepstudy$Days, 3))
  for (st in c("cs", "ar1")) {
    f <- stats::as.formula(paste0("Reaction ~ Days + ", st, "(0 + dayf | Subject)"))
    expect_equal(reg(f, sleepstudy, REML = FALSE)$logLik, as.numeric(logLik(glmmTMB::glmmTMB(f, sleepstudy))), tolerance = 1e-7)
  }
  hc <- reg(Reaction ~ Days + homcs(0 + dayf | Subject), sleepstudy, REML = FALSE)
  eq <- lme4::lmer(Reaction ~ Days + (1 | Subject) + (1 | Subject:dayf), sleepstudy, REML = FALSE)
  expect_equal(hc$logLik, as.numeric(logLik(eq)), tolerance = 1e-7)
  dg <- reg(Reaction ~ Days + diag(Days | Subject), sleepstudy)
  expect_equal(dg$logLik, as.numeric(logLik(lme4::lmer(Reaction ~ Days + (Days || Subject), sleepstudy))), tolerance = 1e-7)
  us <- reg(Reaction ~ Days + (0 + dayf | Subject), sleepstudy, REML = FALSE)
  tp <- reg(Reaction ~ Days + toep(0 + dayf | Subject), sleepstudy, REML = FALSE)
  cs <- reg(Reaction ~ Days + cs(0 + dayf | Subject), sleepstudy, REML = FALSE)
  expect_true(cs$logLik <= tp$logLik + 1e-6 && tp$logLik <= us$logLik + 1e-6)
})

test_that("residual correlation and variance structures match nlme", {
  data(Orthodont, package = "nlme"); Or <- as.data.frame(Orthodont); Or$occ <- (Or$age - 6) / 2
  ll <- function(m) as.numeric(logLik(m))
  expect_equal(reg(distance ~ age + Sex + (1 | Subject), Or, correlation = nlme::corAR1(form = ~ occ | Subject))$logLik,
               ll(nlme::lme(distance ~ age + Sex, random = ~ 1 | Subject, data = Or, correlation = nlme::corAR1(form = ~ occ | Subject))), tolerance = 1e-7)
  expect_equal(reg(distance ~ age + Sex + (1 | Subject), Or, correlation = nlme::corCAR1(form = ~ age | Subject))$logLik,
               ll(nlme::lme(distance ~ age + Sex, random = ~ 1 | Subject, data = Or, correlation = nlme::corCAR1(form = ~ age | Subject))), tolerance = 1e-7)
  expect_equal(reg(distance ~ age + Sex + (1 | Subject), Or, weights = nlme::varIdent(form = ~ 1 | Sex))$logLik,
               ll(nlme::lme(distance ~ age + Sex, random = ~ 1 | Subject, data = Or, weights = nlme::varIdent(form = ~ 1 | Sex))), tolerance = 1e-7)
  expect_equal(reg(distance ~ age + Sex, Or, correlation = nlme::corCompSymm(form = ~ 1 | Subject))$logLik,
               ll(nlme::gls(distance ~ age + Sex, data = Or, correlation = nlme::corCompSymm(form = ~ 1 | Subject))), tolerance = 1e-7)
  expect_equal(reg(distance ~ age + Sex, Or, weights = nlme::varPower(form = ~ age))$logLik,
               ll(nlme::gls(distance ~ age + Sex, data = Or, weights = nlme::varPower(form = ~ age))), tolerance = 1e-7)
})

test_that("prior weights and offsets match lme4", {
  skip_if_not_installed("lme4")
  data(sleepstudy, package = "lme4"); set.seed(3); sleepstudy$w <- runif(nrow(sleepstudy), 0.5, 2)
  f <- reg(Reaction ~ Days + (Days | Subject), sleepstudy, weights = w)
  r <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy, weights = w)
  expect_equal(f$logLik, as.numeric(logLik(r)), tolerance = 1e-7)
  data(cbpp, package = "lme4")
  p <- reg(incidence ~ period + offset(log(size)) + (1 | herd), cbpp, family = poisson)
  q <- lme4::glmer(incidence ~ period + offset(log(size)) + (1 | herd), cbpp, family = poisson)
  expect_gt(p$logLik - as.numeric(logLik(q)), -1e-5)
  expect_equal(glmer_dev_at(incidence ~ period + offset(log(size)) + (1 | herd), cbpp, poisson, unname(c(p$theta, p$beta))), -2 * p$logLik, tolerance = 1e-9)
  cbpp$prop <- cbpp$incidence / cbpp$size
  b <- reg(prop ~ period + (1 | herd), cbpp, family = binomial, weights = size)
  bb <- lme4::glmer(prop ~ period + (1 | herd), cbpp, family = binomial, weights = size)
  expect_gt(b$logLik - as.numeric(logLik(bb)), -1e-5)
  expect_equal(glmer_dev_at(prop ~ period + (1 | herd), cbpp, binomial, unname(c(b$theta, b$beta)), weights = cbpp$size), -2 * b$logLik, tolerance = 1e-9)
})

test_that("omnireg's own residual structures equal nlme's objects, and fixed variance weights are applied", {
  skip_if_not_installed("nlme")
  set.seed(3); n <- 30; m <- 6
  d <- data.frame(id = rep(1:n, each = m), t = rep(1:m, n), x = rnorm(n * m), g = factor(sample(c("a", "b", "c"), n * m, TRUE)))
  d$lon <- runif(n * m); d$lat <- runif(n * m); d$v <- runif(n * m, 0.5, 3); d$tt <- d$t + runif(n * m, 0, 0.9)
  d$y <- 1 + 0.5 * d$x + rnorm(n)[d$id] + rnorm(n * m) * d$v^0.3
  same <- function(a, b) expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-12)
  same(reg(y ~ x, d, correlation = car1(tt | id)), reg(y ~ x, d, correlation = nlme::corCAR1(form = ~ tt | id)))
  same(reg(y ~ x, d, correlation = arma(t | id, p = 1, q = 1)), reg(y ~ x, d, correlation = nlme::corARMA(form = ~ t | id, p = 1, q = 1)))
  same(reg(y ~ x, d, correlation = symm(t | id)), reg(y ~ x, d, correlation = nlme::corSymm(form = ~ t | id)))
  same(reg(y ~ x, d, correlation = sp_exp(lon + lat | id, nugget = TRUE)), reg(y ~ x, d, correlation = nlme::corExp(form = ~ lon + lat | id, nugget = TRUE)))
  same(reg(y ~ x, d, correlation = sp_sph(lon + lat | id)), reg(y ~ x, d, correlation = nlme::corSpher(form = ~ lon + lat | id)))
  same(reg(y ~ x, d, weights = var_constpower(v)), reg(y ~ x, d, weights = nlme::varConstPower(form = ~ v)))
  same(reg(y ~ x + (1 | id), d, weights = var_comb(var_ident(g), var_power(v)), correlation = car1(tt | id)),
       reg(y ~ x + (1 | id), d, weights = nlme::varComb(nlme::varIdent(form = ~ 1 | g), nlme::varPower(form = ~ v)), correlation = nlme::corCAR1(form = ~ tt | id)))
  # fixed weights alone (no free variance parameter): equal to gls, and to lm with weights 1/v under ML
  f <- reg(y ~ x, d, weights = var_fixed(v), REML = FALSE)
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(stats::lm(y ~ x, d, weights = 1 / v))), tolerance = 1e-10)
  expect_equal(as.numeric(logLik(reg(y ~ x, d, weights = var_fixed(v)))),
               as.numeric(logLik(nlme::gls(y ~ x, d, weights = nlme::varFixed(~ v)))), tolerance = 1e-9)
})

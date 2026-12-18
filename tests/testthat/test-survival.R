test_that("Cox models match coxph (ties, strata, counting process, weights, residuals, zph, curves)", {
  skip_if_not_installed("survival")
  lung <- na.omit(survival::lung[, c("time", "status", "age", "sex", "ph.ecog", "inst")]); lung$status <- lung$status - 1
  lung$ecog <- factor(pmin(lung$ph.ecog, 2))
  set.seed(4); lung$w <- runif(nrow(lung), .5, 2); lung$t0 <- pmax(0, lung$time - runif(nrow(lung), 5, 200))
  for (ties in c("efron", "breslow")) {
    f <- reg(Surv(time, status) ~ age + sex + ecog + strata(inst > 10), lung, family = cox(ties), weights = w)
    g <- survival::coxph(Surv(time, status) ~ age + sex + ecog + strata(inst > 10), lung, ties = ties, weights = w)
    expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-7)
    expect_equal(f$logLik, g$loglik[2], tolerance = 1e-9)
    expect_equal(unname(f$cox$V$model), unname(g$naive.var), tolerance = 1e-7)
    expect_equal(unname(vcov(f)), unname(g$var), tolerance = 1e-7)          # non-integer weights: robust, as coxph
    for (ty in c("martingale", "deviance")) expect_equal(unname(residuals(f, ty)), unname(residuals(g, ty)), tolerance = 1e-8)
    for (ty in c("score", "schoenfeld", "dfbeta", "scaledsch")) expect_equal(c(residuals(f, ty)), c(as.matrix(residuals(g, ty))), tolerance = 1e-7)
    expect_equal(reg_zph(f)$table$chisq, unname(survival::cox.zph(g)$table[, "chisq"]), tolerance = 1e-8)
    expect_equal(unname(f$cox$concordance["C"]), unname(g$concordance["concordance"]), tolerance = 1e-10)
    fc <- reg(Surv(t0, time, status) ~ age + sex + ecog, lung, family = cox(ties))
    gc <- survival::coxph(Surv(t0, time, status) ~ age + sex + ecog, lung, ties = ties)
    expect_equal(unname(fc$beta), unname(coef(gc)), tolerance = 1e-7)
    expect_equal(unname(fc$cox$concordance["C"]), unname(gc$concordance["concordance"]), tolerance = 1e-10)
  }
  f0 <- reg(Surv(time, status) ~ age + sex + ecog, lung); g0 <- survival::coxph(Surv(time, status) ~ age + sex + ecog, lung)
  nd <- data.frame(age = c(60, 70), sex = c(1, 2), ecog = factor(c(0, 2), levels = 0:2))
  a <- reg_survfit(f0, nd, times = c(100, 300, 500)); b <- summary(survival::survfit(g0, newdata = nd), times = c(100, 300, 500))
  expect_equal(a$surv, as.vector(b$surv), tolerance = 1e-8)
  expect_equal(a$std.err, as.vector(b$std.err / b$surv), tolerance = 1e-6)
  expect_equal(unname(f0$cox$tests[c("LRT", "Wald", "score")]), unname(c(2 * diff(g0$loglik), g0$wald.test, g0$score)), tolerance = 1e-6)
  # cluster-robust
  f2 <- reg(Surv(time, status) ~ age + sex + cluster(inst), lung); g2 <- survival::coxph(Surv(time, status) ~ age + sex + cluster(inst), lung)
  expect_equal(unname(vcov(f2)), unname(g2$var), tolerance = 1e-8)
})

test_that("mixed Cox models match coxme", {
  skip_if_not_installed("coxme")
  data(eortc, package = "coxme", envir = environment())
  f <- reg(Surv(y, uncens) ~ trt + (1 | center), eortc)
  g <- coxme::coxme(Surv(y, uncens) ~ trt + (1 | center), eortc, control = coxme::coxme.control(sparse = c(1000, .02)))
  expect_equal(f$logLik, unname(g$loglik["Integrated"]), tolerance = 1e-6)
  expect_equal(unname(f$beta), unname(coxme::fixef(g)), tolerance = 1e-4)
  expect_equal(sqrt(f$varcor$center[1]), unname(sqrt(unlist(coxme::VarCorr(g)))), tolerance = 1e-3)
  f3 <- reg(Surv(y, uncens) ~ trt + (1 | center) + (1 | trt:center), eortc)
  g3 <- coxme::coxme(Surv(y, uncens) ~ trt + (1 | center/trt), eortc, control = coxme::coxme.control(sparse = c(1000, .02)))
  expect_equal(f3$logLik, unname(g3$loglik["Integrated"]), tolerance = 1e-5)
  # random slopes: our optimum is at least as good as coxme's
  f2 <- reg(Surv(y, uncens) ~ trt + (1 + trt | center), eortc)
  g2 <- coxme::coxme(Surv(y, uncens) ~ trt + (1 + trt | center), eortc, control = coxme::coxme.control(sparse = c(1000, .02)))
  expect_gte(f2$logLik, unname(g2$loglik["Integrated"]) - 1e-6)
})

test_that("AFT and Tobit models match survreg and AER::tobit; random effects match brute-force integration", {
  skip_if_not_installed("survival")
  lung <- na.omit(survival::lung[, c("time", "status", "age", "sex", "ph.ecog")]); lung$status <- lung$status - 1
  for (dist in c("weibull", "exponential", "lognormal", "loglogistic")) {
    f <- reg(Surv(time, status) ~ age + sex + ph.ecog, lung, family = aft(dist))
    g <- survival::survreg(Surv(time, status) ~ age + sex + ph.ecog, lung, dist = dist)
    expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-6)
    expect_equal(f$logLik, g$loglik[2], tolerance = 1e-8)
    if (dist != "exponential") expect_equal(unname(f$dispersion[1]), g$scale, tolerance = 1e-6)
  }
  set.seed(2); n <- 300; x <- rnorm(n); ystar <- 1 + 0.5 * x + rnorm(n)
  d <- data.frame(x, lo = floor(ystar)); d$hi <- d$lo + 1; d$lo[1:20] <- NA; d$hi[21:40] <- NA
  f <- reg(Surv(lo, hi, type = "interval2") ~ x, d, family = aft("gaussian"))
  g <- survival::survreg(Surv(lo, hi, type = "interval2") ~ x, d, dist = "gaussian")
  expect_equal(f$nobs, 300L); expect_equal(f$logLik, g$loglik[2], tolerance = 1e-8)
  skip_if_not_installed("AER")
  dt <- data.frame(y = pmax(ystar, 0.5), x)
  f <- reg(y ~ x, dt, family = tobit(left = 0.5)); g <- AER::tobit(y ~ x, left = 0.5, data = dt)
  expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-6); expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = 1e-8)
  # Weibull frailty: AGQ(25) equals the brute-force marginal likelihood
  set.seed(11); G <- 30; n <- 300
  d <- data.frame(g = factor(sample(G, n, TRUE)), x = rnorm(n)); u <- rnorm(G, 0, 0.5)
  tt <- exp(1 + 0.4 * d$x + u[d$g] + 0.7 * log(rexp(n))); c0 <- rexp(n, 0.1); d$time <- pmin(tt, c0); d$status <- as.integer(tt <= c0)
  f9 <- reg(Surv(time, status) ~ x + (1 | g), d, family = aft("weibull"), nAGQ = 25)
  b <- f9$beta; sg <- f9$dispersion[1]; su <- sqrt(f9$varcor$g[1]); ll <- 0
  for (gg in levels(d$g)) { i <- d$g == gg; e0 <- b[1] + b[2] * d$x[i]
    lf <- function(v) { z <- (log(d$time[i]) - e0 - v) / sg; sum(ifelse(d$status[i] == 1, z - exp(z) - log(sg) - log(d$time[i]), -exp(z))) }
    ll <- ll + log(stats::integrate(function(v) sapply(v, function(vv) exp(lf(vv) + dnorm(vv, 0, su, log = TRUE))), -6, 6, rel.tol = 1e-12)$value) }
  expect_equal(f9$logLik, ll, tolerance = 1e-7)
})

test_that("Fine-Gray models match coxph on survival::finegray() data", {
  skip_if_not_installed("survival")
  m <- survival::mgus2; m$etime <- with(m, ifelse(pstat == 0, futime, ptime))
  m$event <- factor(with(m, ifelse(pstat == 0, 2 * death, 1)), 0:2, labels = c("censor", "pcm", "death"))
  m <- na.omit(m[, c("etime", "event", "age", "sex", "mspike")])
  f <- reg(Surv(etime, event) ~ age + sex + mspike, m, family = fine_gray("pcm"))
  fg <- survival::finegray(Surv(etime, event) ~ ., data = m, etype = "pcm")
  g <- survival::coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + mspike, fg, weights = fgwt)
  expect_equal(unname(f$beta), unname(coef(g)), tolerance = 1e-8)
  skip_if_not_installed("cmprsk")
  cr <- cmprsk::crr(m$etime, as.integer(m$event) - 1, model.matrix(~ age + sex + mspike, m)[, -1], failcode = 1, cencode = 0)
  expect_equal(unname(f$beta), unname(cr$coef), tolerance = 2e-3)
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(cr$var))), tolerance = 1e-2)
})

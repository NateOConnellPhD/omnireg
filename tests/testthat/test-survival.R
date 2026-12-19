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
    expect_equal(unname(omnireg:::cox_conc(f)["C"]), unname(g$concordance["concordance"]), tolerance = 1e-10)
    fc <- reg(Surv(t0, time, status) ~ age + sex + ecog, lung, family = cox(ties))
    gc <- survival::coxph(Surv(t0, time, status) ~ age + sex + ecog, lung, ties = ties)
    expect_equal(unname(fc$beta), unname(coef(gc)), tolerance = 1e-7)
    expect_equal(unname(omnireg:::cox_conc(fc)["C"]), unname(gc$concordance["concordance"]), tolerance = 1e-10)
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
  # the same objective: an independent Laplace evaluation of the integrated partial likelihood at a given
  # covariance (joint mode of the penalized partial likelihood by Newton, derivatives from coxph at fixed
  # coefficients) reproduces both packages at their own estimates, so omnireg's higher optimum is a better optimum
  lap <- function(S) {
    cen <- factor(eortc$center); J <- nlevels(cen); Zi <- stats::model.matrix(~ 0 + cen)
    X <- cbind(eortc$trt, Zi, Zi * eortc$trt); k <- ncol(X)
    # the partial likelihood ignores a common shift of the intercepts, and the slopes sum to the treatment column:
    # reduced coordinates trt + s_J, i_j - i_J and s_j - s_J (j < J)
    A <- diag(k); A[1, 1 + 2 * J] <- 1; A[2:J, 1 + J] <- -1; A[(J + 2):(2 * J), 1 + 2 * J] <- -1
    A <- A[-c(1 + J, 1 + 2 * J), , drop = FALSE]; Xr <- X[, -c(1 + J, 1 + 2 * J)]
    P <- kronecker(solve(S), diag(J)); Pf <- matrix(0, k, k); Pf[-1, -1] <- P
    at <- function(th) survival::coxph(survival::Surv(eortc$y, eortc$uncens) ~ Xr, init = drop(A %*% th), ties = "efron",
                                       control = survival::coxph.control(iter.max = 0))
    th <- rep(0, k)
    for (it in 1:60) { m <- at(th); I <- crossprod(A, solve(m$var) %*% A)
      st <- solve(I + Pf, drop(crossprod(A, colSums(stats::residuals(m, "score")))) - drop(Pf %*% th)); th <- th + st
      if (max(abs(st)) < 1e-12) break }
    m <- at(th); I <- crossprod(A, solve(m$var) %*% A); b <- th[-1]
    m$loglik[2] - 0.5 * sum(b * (P %*% b)) - 0.5 * J * determinant(S)$modulus - 0.5 * determinant(I[-1, -1] + P)$modulus
  }
  W <- coxme::VarCorr(g2)$center; S2 <- diag(diag(W)); S2[1, 2] <- S2[2, 1] <- W[1, 2] * sqrt(W[1, 1] * W[2, 2])
  expect_equal(as.numeric(lap(f2$varcor$center)), f2$logLik, tolerance = 1e-10)
  expect_equal(as.numeric(lap(S2)), unname(g2$loglik["Integrated"]), tolerance = 1e-10)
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
  m$rid <- seq_len(nrow(m)); fgi <- survival::finegray(Surv(etime, event) ~ ., data = m, etype = "pcm", id = rid)
  gi <- survival::coxph(Surv(fgstart, fgstop, fgstatus) ~ age + sex + mspike + cluster(rid), fgi, weights = fgwt)
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(gi)))), tolerance = 1e-10)
  nd <- data.frame(age = c(60, 75), sex = c("F", "M"), mspike = 1.2)
  a <- reg_survfit(f, nd, times = c(50, 150, 300)); b <- summary(survival::survfit(gi, newdata = nd), times = c(50, 150, 300))
  expect_equal(a$surv, as.vector(b$surv), tolerance = 1e-12); expect_equal(a$std.err * a$surv, as.vector(b$std.err), tolerance = 1e-10)
  expect_equal(unname(reg_zph(f)$table[, "chisq"]), unname(survival::cox.zph(gi)$table[, "chisq"]), tolerance = 1e-8)
  # integer case weights are replicated rows (Breslow ties)
  set.seed(1); m$w <- sample(1:3, nrow(m), TRUE)
  fw <- reg(Surv(etime, event) ~ age + sex + mspike, m, family = fine_gray("pcm", ties = "breslow"), weights = w)
  fr <- reg(Surv(etime, event) ~ age + sex + mspike, m[rep(seq_len(nrow(m)), m$w), ], family = fine_gray("pcm", ties = "breslow"))
  expect_equal(unname(fw$beta), unname(fr$beta), tolerance = 1e-10)
  skip_if_not_installed("cmprsk")
  cr <- cmprsk::crr(m$etime, as.integer(m$event) - 1, model.matrix(~ age + sex + mspike, m)[, -1], failcode = 1, cencode = 0)
  expect_equal(unname(f$beta), unname(cr$coef), tolerance = 2e-3)
  expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(cr$var))), tolerance = 1e-2)
})

test_that("Fine-Gray with delayed entry: the null model's cumulative incidence is the Aalen-Johansen estimate", {
  skip_if_not_installed("survival")
  set.seed(11); n <- 1500; x <- rnorm(n)
  t1 <- rexp(n, 0.10 * exp(0.5 * x)); t2 <- rexp(n, 0.08); cc <- runif(n, 2, 30)
  tt <- pmin(t1, t2, cc); st <- ifelse(tt == cc, 0, ifelse(t1 < t2, 1, 2)); en <- runif(n, 0, 6)
  d <- data.frame(en, tt, st, x)[tt > en, ]; d$sid <- seq_len(nrow(d)); d$ev <- factor(d$st, 0:2, labels = c("cens", "a", "b"))
  f0 <- reg(Surv(en, tt, ev) ~ 1, d, family = fine_gray("a", ties = "breslow"))
  bh <- omnireg:::cox_basehaz(f0)
  aj <- summary(survival::survfit(survival::Surv(en, tt, ev) ~ 1, d, id = sid), times = bh$time)
  expect_equal(1 - cumprod(1 - bh$hazard), unname(aj$pstate[, which(aj$states == "a")]), tolerance = 1e-12)
  f1 <- reg(Surv(en, tt, ev) ~ x, d, family = fine_gray("a")); fi <- reg(Surv(tt, ev) ~ x, d, family = fine_gray("a"))
  expect_true(abs(f1$beta - fi$beta) > 1e-3)
})

test_that("shared gamma frailty Cox models match coxph's frailty(distribution = 'gamma')", {
  skip_if_not_installed("survival")
  set.seed(5); G <- 40; g <- rep(1:G, each = 6); z <- rgamma(G, 2, 2)[g]; x <- rnorm(240); x2 <- rbinom(240, 1, .4)
  t <- rexp(240, 0.1 * z * exp(0.5 * x - 0.3 * x2)); cc <- runif(240, 0, 20)
  d <- data.frame(time = round(pmin(t, cc), 1) + 0.1, status = as.numeric(t <= cc), x, x2, g)
  ctl <- suppressWarnings(survival::coxph.control(eps = 1e-12, toler.inf = 1e-13, iter.max = 500, outer.max = 500))
  for (ti in c("breslow", "efron")) {
    a <- suppressWarnings(survival::coxph(Surv(time, status) ~ x + x2 + frailty(g, distribution = "gamma", theta = 0.5, sparse = FALSE), d,
                                          ties = ti, control = ctl))
    b <- reg(Surv(time, status) ~ x + x2 + (1 | g), d, family = cox(ties = ti, frailty = "gamma", theta = 0.5))
    expect_equal(unname(b$beta), unname(coef(a))[1:2], tolerance = 1e-6)       # sparse = FALSE: the frailties follow
    expect_equal(unname(b$ranef[[1]][, 1]), unname(coef(a))[-(1:2)], tolerance = 1e-5)
    expect_equal(unname(sqrt(diag(vcov(b)))), unname(sqrt(diag(a$var)))[1:2], tolerance = 1e-6)
    # estimated variance: the integrated likelihood is at least coxph's (coxph's outer iterations stop earlier)
    a <- suppressWarnings(survival::coxph(Surv(time, status) ~ x + x2 + frailty(g, distribution = "gamma"), d, ties = ti, control = ctl))
    b <- reg(Surv(time, status) ~ x + x2 + (1 | g), d, family = cox(ties = ti, frailty = "gamma"))
    expect_gte(b$logLik, a$history[[1]]$c.loglik - 1e-8)
    expect_equal(b$logLik, a$history[[1]]$c.loglik, tolerance = 1e-5)
    expect_equal(b$cox$frailty$theta, a$history[[1]]$theta, tolerance = 2e-3)
  }
  # integer weights are replicated rows (Breslow ties); splitting the time axis changes nothing
  w <- rep_len(1:3, 240); dr <- d[rep(1:240, w), ]
  b1 <- reg(Surv(time, status) ~ x + x2 + (1 | g), d, family = cox(ties = "breslow", frailty = "gamma"), weights = w)
  b2 <- reg(Surv(time, status) ~ x + x2 + (1 | g), dr, family = cox(ties = "breslow", frailty = "gamma"))
  expect_equal(b1$beta, b2$beta, tolerance = 1e-7); expect_equal(b1$cox$frailty$theta, b2$cox$frailty$theta, tolerance = 1e-7)
  ds <- survival::survSplit(Surv(time, status) ~ ., d, cut = c(3, 8))
  b3 <- reg(Surv(tstart, time, status) ~ x + x2 + (1 | g), ds, family = cox(frailty = "gamma"))
  b0 <- reg(Surv(time, status) ~ x + x2 + (1 | g), d, family = cox(frailty = "gamma"))
  expect_equal(b3$beta, b0$beta, tolerance = 1e-7); expect_equal(b3$logLik, b0$logLik, tolerance = 1e-9)
  # strata
  a <- suppressWarnings(survival::coxph(Surv(time, status) ~ x + strata(x2) + frailty(g, distribution = "gamma", theta = 0.4, sparse = FALSE), d, control = ctl))
  b <- reg(Surv(time, status) ~ x + strata(x2) + (1 | g), d, family = cox(frailty = "gamma", theta = 0.4))
  expect_equal(unname(b$beta), unname(coef(a))[1], tolerance = 1e-6)
})

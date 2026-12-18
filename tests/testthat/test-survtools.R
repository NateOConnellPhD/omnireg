test_that("Kaplan-Meier and RMST match survival", {
  d <- survival::lung; d$sex <- factor(d$sex)
  r <- reg_rmst(survival::Surv(time, status) ~ sex, d, tau = 700)
  tb <- summary(survival::survfit(survival::Surv(time, status) ~ sex, d), rmean = 700)$table
  expect_equal(r$groups$rmst, unname(tb[, "rmean"]), tolerance = 1e-10)
  expect_equal(r$groups$se, unname(tb[, "se(rmean)"]), tolerance = 1e-10)
  Surv <- survival::Surv; hd <- survival::survSplit(Surv(time, status) ~ ., d, cut = c(200, 400), episode = "ep")
  k <- omnireg:::km_fast(hd$tstart, hd$time, hd$status); s <- summary(survival::survfit(survival::Surv(tstart, time, status) ~ 1, hd))
  expect_equal(k$surv, s$surv, tolerance = 1e-12); expect_equal(sqrt(k$varH) * k$surv, s$std.err, tolerance = 1e-12)
})

test_that("Cox g-computation: risks and SEs match riskRegression without ties and the exact influence function with ties", {
  set.seed(3); n <- 300; b <- data.frame(x = rnorm(n), trt = factor(sample(0:1, n, TRUE)))
  b$t <- rexp(n, exp(0.3 * b$x - 0.4 * (b$trt == 1))); b$s <- rbinom(n, 1, 0.8)
  f <- reg(survival::Surv(t, s) ~ trt + x, b); o <- reg_surv_ate(f, "trt", times = c(0.5, 1), tau = 1.5)
  if (requireNamespace("riskRegression", quietly = TRUE)) {
    m <- survival::coxph(survival::Surv(t, s) ~ trt + x, b, x = TRUE, y = TRUE)
    a <- as.data.frame(riskRegression::ate(m, treatment = "trt", times = c(0.5, 1), data = b, verbose = FALSE)$meanRisk)
    expect_equal(o$risk$risk, a$estimate, tolerance = 1e-10); expect_equal(o$risk$std.error, a$se, tolerance = 1e-6)
  }
  # RMST equals the integral of the averaged curve
  ev <- sort(unique(b$t[b$s == 1])); ev <- ev[ev < 1.5]
  p <- reg_surv_ate(f, "trt", times = ev)
  S0 <- p$risk$survival[p$risk$treatment == "0"]
  expect_equal(o$rmst$rmst[1], ev[1] + sum(diff(c(ev, 1.5)) * S0), tolerance = 1e-10)
  # with ties: the exact (numerical) influence function, Breslow and Efron
  b$t <- pmax(0.2, round(b$t / 0.2) * 0.2)
  for (ties in c("breslow", "efron")) {
    f <- reg(survival::Surv(t, s) ~ trt + x, b, family = cox(ties = ties)); o <- reg_surv_ate(f, "trt", times = 1)
    g <- function(w) { m <- survival::coxph(survival::Surv(t, s) ~ trt + x, b, weights = w, ties = ties)
      bh <- survival::basehaz(m, centered = FALSE); H <- stats::approx(bh$time, bh$hazard, xout = 1, method = "constant", rule = 2, f = 0)$y
      nd <- b; nd$trt <- factor(0, levels = 0:1); sum(w * exp(-H * exp(predict(m, nd, type = "lp", reference = "zero")))) / sum(w) }
    w0 <- rep(1, n); s0 <- g(w0)
    IFn <- vapply(1:n, function(j) { w <- w0; w[j] <- w[j] + 1e-6; (g(w) - s0) / 1e-6 }, 0)
    expect_equal(o$risk$std.error[1], sqrt(sum(IFn^2)), tolerance = 1e-5)
  }
})

test_that("cumulative incidence and Gray's test match cmprsk::cuminc", {
  skip_if_not_installed("cmprsk")
  set.seed(2); n <- 600
  d <- data.frame(g = factor(sample(c("A", "B", "C"), n, TRUE)), st = factor(sample(1:2, n, TRUE)))
  d$t <- round(rexp(n, 0.3 + 0.2 * (d$g == "B")), 1) + 0.1; d$status <- sample(0:2, n, TRUE, prob = c(0.3, 0.4, 0.3))
  cu <- cmprsk::cuminc(d$t, d$status, d$g, cencode = 0); r <- reg_cif(survival::Surv(t, status) ~ g, d)
  expect_equal(r$tests$statistic, unname(cu$Tests[, "stat"]), tolerance = 1e-10)
  for (nm in setdiff(names(cu), "Tests")) { cc <- cu[[nm]]; pr <- strsplit(nm, " ")[[1]]
    mine <- r$curves[r$curves$group == pr[1] & r$curves$cause == pr[2], ]
    idx <- vapply(mine$time, function(t) max(which(cc$time == t)), 0)
    expect_equal(mine$est, cc$est[idx], tolerance = 1e-12); expect_equal(mine$var, cc$var[idx], tolerance = 1e-12) }
  cu2 <- suppressWarnings(cmprsk::cuminc(d$t, d$status, d$g, strata = d$st, cencode = 0, rho = 1))
  r2 <- reg_cif(survival::Surv(t, status) ~ g, d, strata = "st", rho = 1)
  expect_equal(r2$tests$statistic, unname(cu2$Tests[, "stat"]), tolerance = 1e-10)
  expect_s3_class(plot(r), "ggplot")
})

test_that("conditional logistic regression matches survival::clogit (exact, efron, breslow)", {
  suppressPackageStartupMessages(library(survival))   # clogit() evaluates coxph() unqualified
  m1 <- survival::clogit(case ~ spontaneous + induced + strata(stratum), infert)
  f1 <- reg(case ~ spontaneous + induced + strata(stratum), infert, family = clogistic())
  expect_equal(unname(f1$beta), unname(coef(m1)), tolerance = 1e-9); expect_equal(f1$logLik, m1$loglik[2], tolerance = 1e-10)
  set.seed(1); d <- do.call(rbind, lapply(1:60, function(s) { m <- sample(4:9, 1); k <- sample(1:3, 1); x <- rnorm(m); z <- rbinom(m, 1, 0.5)
    case <- integer(m); case[sample(m, k, prob = exp(0.8 * x + 0.5 * z))] <- 1L; data.frame(set = s, x, z, case) }))
  for (meth in c("exact", "efron", "breslow")) {
    m2 <- survival::clogit(case ~ x + z + strata(set), d, method = meth); f2 <- reg(case ~ x + z + strata(set), d, family = clogistic(meth))
    expect_equal(unname(f2$beta), unname(coef(m2)), tolerance = 1e-9)
    expect_equal(unname(sqrt(diag(f2$vcov))), unname(sqrt(diag(vcov(m2)))), tolerance = 1e-9)
    expect_equal(f2$logLik, m2$loglik[2], tolerance = 1e-10)
    expect_equal(unname(f2$cox$tests["score"]), unname(summary(m2)$sctest[1]), tolerance = 1e-9)
  }
})

test_that("interval-censored proportional hazards matches icenReg::ic_sp", {
  skip_if_not_installed("icenReg")
  data(miceData, package = "icenReg", envir = environment())
  f <- reg(Surv(l, u, type = "interval2") ~ grp, miceData, family = ic_cox())
  m <- icenReg::ic_sp(Surv(l, u, type = "interval2") ~ grp, data = miceData, model = "ph", bs_samples = 0)
  expect_equal(unname(f$beta), unname(m$coefficients), tolerance = 1e-4); expect_true(f$logLik >= m$llk - 1e-8)
  set.seed(1); n <- 400; d <- data.frame(x1 = rnorm(n), x2 = factor(sample(letters[1:3], n, TRUE)))
  tt <- rexp(n, exp(0.5 * d$x1 - 0.4 * (d$x2 == "b"))); insp <- seq(0, 4, by = 0.25)
  d$L <- vapply(tt, function(t) max(insp[insp < t]), 0); d$R <- vapply(tt, function(t) { u <- insp[insp >= t]; if (length(u)) min(u) else Inf }, 0)
  f2 <- reg(Surv(L, R, type = "interval2") ~ x1 + x2, d, family = ic_cox())
  m2 <- icenReg::ic_sp(Surv(L, R, type = "interval2") ~ x1 + x2, data = d, model = "ph", bs_samples = 0)
  expect_equal(unname(f2$beta), unname(m2$coefficients), tolerance = 1e-6); expect_equal(f2$logLik, m2$llk, tolerance = 1e-8)
  expect_equal(f2$convergence, 0L)
})

test_that("flexible parametric and piecewise exponential models", {
  skip_if_not_installed("flexsurv")
  bc <- flexsurv::bc
  for (sc in c("hazard", "odds", "normal")) {
    m <- flexsurv::flexsurvspline(survival::Surv(recyrs, censrec) ~ group, data = bc, k = 1, scale = sc)
    f <- reg(survival::Surv(recyrs, censrec) ~ group, bc, family = flexsurv_rp(k = 1, scale = sc))
    expect_true(f$logLik >= m$loglik - 1e-8); expect_equal(f$logLik, m$loglik, tolerance = 1e-7)
    expect_equal(unname(c(f$rp$gamma, f$beta)), unname(m$coefficients), tolerance = 1e-3)
  }
  pe <- reg(survival::Surv(recyrs, censrec) ~ group, bc, family = pw_exp(c(1, 2, 4)))
  Surv <- survival::Surv
  sp <- survival::survSplit(Surv(recyrs, censrec) ~ group, bc, cut = c(1, 2, 4), episode = "iv"); sp$ex <- sp$recyrs - sp$tstart
  g <- glm(censrec ~ 0 + factor(iv) + group + offset(log(ex)), poisson, data = sp)
  expect_equal(unname(pe$beta), unname(coef(g)), tolerance = 1e-6)
  s <- reg_survfit(pe, data.frame(group = "Good"), times = 3)
  expect_equal(s$cumhaz, sum(exp(coef(g)[1:3]) * c(1, 1, 1)), tolerance = 1e-6)
})

test_that("time-dependent AUC and Brier score match riskRegression::Score", {
  skip_if_not_installed("riskRegression")
  d <- na.omit(survival::lung[, c("time", "status", "age", "sex", "ph.ecog")]); d$status <- d$status - 1
  f <- reg(survival::Surv(time, status) ~ age + sex + ph.ecog, d)
  a <- reg_td_accuracy(f, times = c(180, 365, 540))
  m <- survival::coxph(survival::Surv(time, status) ~ age + sex + ph.ecog, d, x = TRUE, y = TRUE)
  Surv <- survival::Surv
  sc <- riskRegression::Score(list(cox = m), formula = Surv(time, status) ~ 1, data = d, times = c(180, 365, 540),
                              metrics = c("auc", "brier"), cens.model = "km", null.model = TRUE, se.fit = FALSE)
  br <- as.data.frame(sc$Brier$score); au <- as.data.frame(sc$AUC$score)
  expect_equal(a$table$AUC, au$AUC, tolerance = 1e-8)
  expect_equal(a$table$Brier, br$Brier[br$model == "cox"], tolerance = 1e-6)
  expect_equal(a$table$Brier_null, br$Brier[br$model == "Null model"], tolerance = 1e-10)
  expect_s3_class(plot(a), "ggplot")
})

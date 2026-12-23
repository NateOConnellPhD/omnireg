test_that("meta-analysis and meta-regression equal metafor's rma()", {
  skip_if_not_installed("metafor")
  skip_if_not_installed("metadat")
  bcg <- get(utils::data("dat.bcg", package = "metadat", envir = environment()))
  dat <- as.data.frame(metafor::escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg))
  for (mods in list(~ 1, ~ ablat)) for (m in c("REML", "ML", "DL", "HE", "SJ", "EB", "HS", "FE")) for (ts in c("z", "knha")) {
    r <- suppressWarnings(metafor::rma(yi, vi, mods = mods, data = dat, method = m, test = ts, control = list(threshold = 1e-13, maxiter = 10000)))
    f <- reg(stats::update(mods, yi ~ .), dat, family = meta_reg(~ vi, method = m, test = ts))
    expect_equal(f$tau2, r$tau2, tolerance = 1e-8); expect_equal(unname(f$beta), unname(as.vector(coef(r))), tolerance = 1e-8)
    expect_equal(unname(sqrt(diag(vcov(f)))), unname(r$se), tolerance = 1e-8)
    expect_equal(f$QE, r$QE, tolerance = 1e-10); expect_equal(f$I2, r$I2, tolerance = 1e-7); expect_equal(f$H2, r$H2, tolerance = 1e-7)
    if (!is.na(f$QM)) expect_equal(f$QM, r$QM, tolerance = 1e-7)
    if (m %in% c("REML", "ML", "FE")) expect_equal(as.numeric(logLik(f)), as.numeric(logLik(r)), tolerance = 1e-9)
    if (m %in% c("REML", "ML")) expect_equal(f$se.tau2, r$se.tau2, tolerance = 1e-7)
  }
  # Paule-Mandel: the generalized Q equals its degrees of freedom
  f <- reg(yi ~ ablat, dat, family = meta_reg(~ vi, method = "PM")); w <- 1 / (dat$vi + f$tau2); X <- cbind(1, dat$ablat)
  b <- solve(crossprod(X * w, X), crossprod(X * w, dat$yi)); expect_equal(sum(w * (dat$yi - X %*% b)^2), 11, tolerance = 1e-10)
  r <- metafor::rma(yi, vi, data = dat, test = "knha"); f <- reg(yi ~ 1, dat, family = meta_reg(~ vi, test = "knha"))
  expect_equal(unname(as.matrix(confint(f))), unname(as.matrix(confint(r, control = list(tol = 1e-14))$random)), tolerance = 1e-6)
  e1 <- metafor::regtest(r); e2 <- reg_egger(f)
  expect_equal(e2$statistic, e1$zval, tolerance = 1e-6); expect_equal(e2$limit$estimate, unname(e1$est), tolerance = 1e-6)
  pr <- predict(f); expect_equal(pr$pi.lb, -0.7145323 - stats::qt(0.975, 12) * sqrt(pr$se^2 + f$tau2), tolerance = 1e-6)
  l2 <- reg_leave1out(f); expect_equal(nrow(l2), 13)
  expect_output(print(f), "Knapp-Hartung"); expect_s3_class(plot(f), "ggplot"); expect_s3_class(reg_funnel(f), "ggplot")
})

test_that("Mantel-Haenszel and Peto pooling equal metafor's rma.mh() and rma.peto()", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  dat <- get(utils::data("dat.bcg", package = "metadat", envir = environment()))
  dat2 <- dat; dat2$tpos[2] <- 0; dat2$cpos[5] <- 0
  for (dd in list(dat, dat2)) {
    for (ms in c("OR", "RR", "RD")) {
      r <- metafor::rma.mh(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dd, measure = ms)
      f <- reg(cbind(tpos, tneg, cpos, cneg) ~ 1, dd, family = meta_mh(ms))
      expect_equal(f$estimate, as.numeric(r$b), tolerance = 1e-12); expect_equal(f$se, r$se, tolerance = 1e-12)
      expect_equal(f$QE, r$QE, tolerance = 1e-12); expect_equal(f$I2, r$I2, tolerance = 1e-10)
      if (ms == "OR") { expect_equal(f$CMH, r$MH, tolerance = 1e-12); expect_equal(f$TA, r$TA, tolerance = 1e-10) }
    }
    r <- metafor::rma.peto(ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dd); f <- reg(cbind(tpos, tneg, cpos, cneg) ~ 1, dd, family = meta_mh("PETO"))
    expect_equal(f$estimate, as.numeric(r$b), tolerance = 1e-12); expect_equal(f$se, r$se, tolerance = 1e-12); expect_equal(f$QE, r$QE, tolerance = 1e-12)
  }
  expect_output(print(f), "Peto")
})

test_that("trim and fill equals metafor's trimfill()", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  h <- get(utils::data("dat.hackshaw1998", package = "metadat", envir = environment()))
  for (m in c("FE", "REML")) for (e in c("L0", "R0", "Q0")) {
    r <- metafor::rma(yi, vi, data = h, method = m, control = list(threshold = 1e-12)); t1 <- metafor::trimfill(r, estimator = e)
    t2 <- reg_trimfill(reg(yi ~ 1, h, family = meta_reg(~ vi, method = m)), estimator = e)
    expect_equal(t2$k0, t1$k0); expect_equal(t2$side, t1$side); expect_equal(t2$se.k0, t1$se.k0, tolerance = 1e-6)
    expect_equal(t2$fit$beta[[1]], as.numeric(t1$b), tolerance = 1e-7); expect_equal(t2$fit$tau2, t1$tau2, tolerance = 1e-6)
  }
  expect_output(print(t2), "Trim and fill")
})

test_that("multilevel meta-analysis equals metafor's rma.mv(); the Woodbury paths equal the dense one", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  d <- get(utils::data("dat.konstantopoulos2011", package = "metadat", envir = environment()))
  for (m in c("REML", "ML")) for (mods in list(~ 1, ~ year)) {
    r <- metafor::rma.mv(yi, vi, mods = mods, random = ~ 1 | district/school, data = d, method = m)
    f <- reg(stats::update(mods, yi ~ .), d, family = meta_reg(~ vi, method = m, random = ~ 1 | district/school))
    expect_equal(unname(f$sigma2), r$sigma2, tolerance = 1e-6); expect_equal(unname(f$beta), unname(as.vector(coef(r))), tolerance = 1e-6)
    expect_gt(f$logLik, as.numeric(stats::logLik(r)) - 1e-9); expect_equal(f$QE, r$QE, tolerance = 1e-10)
  }
  f <- reg(yi ~ 1, d, family = meta_reg(~ vi, random = list(~ 1 | district, ~ 1 | study)))
  r <- metafor::rma.mv(yi, vi, random = list(~ 1 | district, ~ 1 | study), data = d)
  expect_equal(unname(f$sigma2), r$sigma2, tolerance = 1e-6)
  V <- diag(d$vi); for (i in seq_len(nrow(d))) for (j in seq_len(nrow(d))) if (i != j && d$district[i] == d$district[j]) V[i, j] <- 0.5 * sqrt(d$vi[i] * d$vi[j])
  f <- reg(yi ~ 1, d, family = meta_reg(V = V, random = ~ 1 | district/school)); r <- metafor::rma.mv(yi, V, random = ~ 1 | district/school, data = d)
  expect_gt(f$logLik, as.numeric(stats::logLik(r)) - 1e-9); expect_equal(unname(f$sigma2), r$sigma2, tolerance = 1e-5)
  # Woodbury (diagonal V) against the dense path, values and gradients: two factorizations of the same matrix agree to
  # rounding, which differs by platform (Apple silicon's fused multiply-add, reference vs optimized BLAS) at about 1e-11
  levs <- omnireg:::meta_levels(~ 1 | district/school, d); X <- cbind(1, d$year)
  for (sg in list(c(0.05, 0.03), c(0, 0.02), c(0.1, 0))) {
    a <- omnireg:::meta_mv_eval(sg, d$yi, X, d$vi, NULL, levs, TRUE); b <- omnireg:::meta_mv_eval(sg, d$yi, X, d$vi, diag(d$vi), levs, TRUE)
    expect_equal(a$ll, b$ll, tolerance = 1e-10); expect_equal(a$grad, b$grad, tolerance = 1e-9); expect_equal(a$b, b$b, tolerance = 1e-9)
  }
  levs3 <- list(district = levs[[1]], school = levs[[2]], extra = factor(rep(1:8, length.out = nrow(d))))
  a <- omnireg:::meta_mv_eval(c(0.05, 0.03, 0.01), d$yi, X, d$vi, NULL, levs3, TRUE); b <- omnireg:::meta_mv_eval(c(0.05, 0.03, 0.01), d$yi, X, d$vi, diag(d$vi), levs3, TRUE)
  expect_equal(a$ll, b$ll, tolerance = 1e-10); expect_equal(a$grad, b$grad, tolerance = 1e-9)
  expect_output(print(f), "Multilevel")
})

test_that("structured random effects in multilevel meta-analysis equal metafor's rma.mv", {
  skip_if_not_installed("metafor"); skip_if_not_installed("metadat")
  dat <- metadat::dat.berkey1998
  V <- metafor::bldiag(lapply(split(dat[, c("v1i", "v2i")], dat$trial), as.matrix))
  for (st in c("UN", "CS", "HCS", "DIAG")) {
    m <- metafor::rma.mv(yi, V, mods = ~ outcome - 1, random = ~ outcome | trial, struct = st, data = dat)
    f <- reg(yi ~ outcome - 1, dat, family = meta_reg(V = V, random = ~ outcome | trial, struct = st))
    expect_equal(f$logLik, as.numeric(logLik(m)), tolerance = 1e-8); expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-6)
    expect_equal(unname(sqrt(diag(f$vcov))), unname(m$se), tolerance = 1e-5)
  }
  dl <- reshape(metadat::dat.ishak2007, direction = "long", idvar = "study", v.names = c("yi", "vi"), varying = list(c(2, 4, 6, 8), c(3, 5, 7, 9)))
  dl <- dl[!is.na(dl$yi), ]
  for (st in c("AR", "HAR", "CAR")) {
    m <- metafor::rma.mv(yi, vi, mods = ~ factor(time), random = ~ time | study, struct = st, data = dl)
    f <- reg(yi ~ factor(time), dl, family = meta_reg(~ vi, random = ~ time | study, struct = st))
    expect_gte(f$logLik, as.numeric(logLik(m)) - 1e-8); expect_equal(f$logLik, as.numeric(logLik(m)), tolerance = 1e-8)
    expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-5)
  }
  # spatial, random slopes and a known correlation matrix
  set.seed(1); k <- 60; dd <- data.frame(x = runif(k), y = runif(k), vi = runif(k, 0.01, 0.05), g = 1)
  dd$yi <- 0.3 + drop(t(chol(0.1 * exp(-as.matrix(dist(dd[, 1:2])) / 0.3))) %*% rnorm(k)) + rnorm(k, 0, sqrt(dd$vi))
  m <- metafor::rma.mv(yi, vi, random = ~ x + y | g, struct = "SPEXP", data = dd)
  f <- reg(yi ~ 1, dd, family = meta_reg(~ vi, random = ~ x + y | g, struct = "SPEXP"))
  expect_equal(f$logLik, as.numeric(logLik(m)), tolerance = 1e-8)
  set.seed(3); d <- do.call(rbind, lapply(1:30, function(s) { nd <- sample(2:5, 1); x <- sort(runif(nd, 0, 4))
    data.frame(study = s, dose = x, vi = runif(nd, 0.01, 0.06), yi = 0.2 + rnorm(1, 0, 0.3) + (0.15 + rnorm(1, 0, 0.15)) * x + rnorm(nd, 0, 0.1)) }))
  m <- metafor::rma.mv(yi, vi, mods = ~ dose, random = ~ dose | study, struct = "GEN", data = d)
  f <- reg(yi ~ dose, d, family = meta_reg(~ vi, random = ~ dose | study, struct = "GEN"))
  expect_equal(f$logLik, as.numeric(logLik(m)), tolerance = 1e-8)
  set.seed(2); ns <- 20; sp <- paste0("s", 1:ns); A <- matrix(runif(ns^2, 0, 0.3), ns); Rm <- cov2cor(crossprod(A) + diag(ns)); dimnames(Rm) <- list(sp, sp)
  dr <- data.frame(species = rep(sp, each = 3), vi = runif(3 * ns, 0.01, 0.1)); dr$id <- seq_len(nrow(dr)); dr$yi <- 0.2 + rnorm(nrow(dr), 0, 0.3)
  m <- metafor::rma.mv(yi, vi, random = list(~ 1 | species, ~ 1 | id), R = list(species = Rm), data = dr)
  f <- reg(yi ~ 1, dr, family = meta_reg(~ vi, random = list(~ 1 | species, ~ 1 | id), R = list(species = Rm)))
  expect_equal(f$logLik, as.numeric(logLik(m)), tolerance = 1e-8)
  # a fixed correlation of zero in CS is the ID structure
  dat <- metadat::dat.konstantopoulos2011
  f1 <- reg(yi ~ 1, dat, family = meta_reg(~ vi, random = ~ school | district, struct = "CS", fix = list(c(NA, 0))))
  f2 <- reg(yi ~ 1, dat, family = meta_reg(~ vi, random = ~ school | district, struct = "ID"))
  expect_equal(f1$logLik, f2$logLik, tolerance = 1e-10)
})

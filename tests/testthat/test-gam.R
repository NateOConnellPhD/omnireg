skip_if_not_installed("mgcv")

gam_data <- function(n = 1500, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = runif(n), z = runif(n), g = factor(sample(30, n, TRUE)))
  f <- sin(2 * pi * d$x) * cos(2 * pi * d$z) + 0.5 * d$x
  d$y <- f + rnorm(n, 0, 0.4); d$yp <- rpois(n, exp(f))
  d
}

test_that("te() and ti() smooths match mgcv REML (Gaussian and Poisson)", {
  d <- gam_data()
  a <- reg(y ~ te(x, z), d, REML = TRUE)
  b <- mgcv::gam(y ~ te(x, z), data = d, method = "REML")
  expect_equal(as.numeric(a$logLik), as.numeric(-b$gcv.ubre), tolerance = 1e-6)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 1e-6)

  a <- reg(yp ~ te(x, z), d, family = poisson(), REML = TRUE)
  b <- mgcv::gam(yp ~ te(x, z), data = d, family = poisson, method = "REML")
  expect_equal(as.numeric(a$deviance), as.numeric(2 * b$gcv.ubre), tolerance = 1e-7)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 1e-5)
  nd <- data.frame(x = c(0.1, 0.5, 0.9), z = c(0.2, 0.5, 0.7))
  pa <- predict(a, nd, re.form = NA, se.fit = TRUE); pb <- predict(b, nd, se.fit = TRUE)
  expect_equal(as.numeric(pa$fit), as.numeric(pb$fit), tolerance = 1e-5)
  expect_equal(as.numeric(pa$se.fit), as.numeric(pb$se.fit), tolerance = 1e-4)

  # ti(): a main effect penalized to its null space needs the boundary probe to reach mgcv's optimum
  a <- reg(yp ~ ti(x) + ti(z) + ti(x, z), d, family = poisson(), REML = TRUE)
  b <- mgcv::gam(yp ~ ti(x) + ti(z) + ti(x, z), data = d, family = poisson, method = "REML")
  expect_lte(as.numeric(a$deviance), as.numeric(2 * b$gcv.ubre) + 1e-4)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 1e-3)
  sp <- exp(-2 * unlist(a$psi[-1]))
  bf <- mgcv::gam(yp ~ ti(x) + ti(z) + ti(x, z), data = d, family = poisson, method = "REML", sp = sp)
  expect_equal(as.numeric(a$deviance), as.numeric(2 * bf$gcv.ubre), tolerance = 1e-8)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(bf)), tolerance = 1e-7)
})

test_that("tensor smooths combine with random effects", {
  d <- gam_data()
  a <- reg(yp ~ te(x, z, k = c(6, 6)) + (1 | g), d, family = poisson(), REML = TRUE)
  b <- mgcv::gam(yp ~ te(x, z, k = c(6, 6)) + s(g, bs = "re"), data = d, family = poisson, method = "REML")
  expect_lte(as.numeric(a$deviance), as.numeric(2 * b$gcv.ubre) + 1e-4)
  expect_equal(as.numeric(a$deviance), as.numeric(2 * mgcv_at(a, b)$gcv.ubre), tolerance = 1e-10)     # same criterion at our parameters
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 2e-3)
})

test_that("reg_smooths matches summary.gam: edf, Ref.df, statistic and p-value", {
  d <- gam_data(); d$w <- runif(nrow(d)); d$y <- d$y + 0.3 * d$w
  chk <- function(a, b, tol_stat = 1e-3) {
    ta <- reg_smooths(a); tb <- summary(b)$s.table
    expect_equal(ta$edf, unname(tb[, 1]), tolerance = 1e-4)
    expect_equal(ta$ref.df, unname(tb[, 2]), tolerance = 1e-4)
    # at a fractional reference rank Wood's test averages the tails of two statistics (ranks floor(r) and
    # floor(r) + 1); summary.gam prints one of them, and which one depends on its parametrization of thin plate
    # bases (eigenvector signs), so the statistic is compared for the other bases and the p-value for all
    tp <- startsWith(ta$term, "s(")
    expect_equal(ta$statistic[!tp], unname(tb[!tp, 3]), tolerance = tol_stat)
    expect_equal(ta$p.value, unname(tb[, 4]), tolerance = 1e-5)
  }
  # nested smooths (mgcv's side constraints): the REML optimum is flat in s(x), so compare the criterion and the te() test
  a <- reg(y ~ s(x) + te(x, z) + w, d, REML = TRUE); b <- mgcv::gam(y ~ s(x) + te(x, z) + w, data = d, method = "REML")
  expect_gte(as.numeric(a$logLik), -b$gcv.ubre - 1e-4)
  expect_equal(as.numeric(a$logLik), as.numeric(-mgcv_at(a, b)$gcv.ubre), tolerance = 1e-10)
  expect_equal(reg_smooths(a)$edf[2], unname(summary(b)$s.table[2, 1]), tolerance = 1e-3)
  chk(reg(y ~ s(x) + s(z) + ti(x, z), d, REML = TRUE), mgcv::gam(y ~ s(x) + s(z) + ti(x, z), data = d, method = "REML"))
  chk(reg(yp ~ s(x) + s(z), d, family = poisson(), REML = TRUE), mgcv::gam(yp ~ s(x) + s(z), data = d, family = poisson, method = "REML"))
  chk(reg(yp ~ te(x, z), d, family = poisson(), REML = TRUE), mgcv::gam(yp ~ te(x, z), data = d, family = poisson, method = "REML"))
  # an SD whose optimum lies far below 0.02 (relative to sigma) is found by the scaled boundary probes
  d2 <- d[1:600, ]
  a <- reg(y ~ s(x, bs = "cr") + s(z, k = 5), d2, REML = TRUE); b <- mgcv::gam(y ~ s(x, bs = "cr") + s(z, k = 5), data = d2, method = "REML")
  expect_gte(as.numeric(a$logLik), -b$gcv.ubre - 1e-4)
  expect_equal(as.numeric(a$logLik), as.numeric(-mgcv_at(a, b)$gcv.ubre), tolerance = 1e-10)
  expect_equal(reg_smooths(a)$edf, unname(summary(b)$s.table[, 1]), tolerance = 0.01)
  expect_output(print(summary(a)), "Smooth terms")
})

test_that("smooth partial effects, derivatives and plots", {
  set.seed(1); n <- 1500; d <- data.frame(x = runif(n), z = runif(n), f = factor(sample(c("a", "b"), n, TRUE)))
  d$y <- sin(2 * pi * d$x) + ifelse(d$f == "a", d$z^2, -d$z) + rnorm(n, 0, 0.4)
  a <- reg(y ~ s(x) + s(z, by = f) + f, d, REML = TRUE); b <- mgcv::gam(y ~ s(x) + s(z, by = f) + f, data = d, method = "REML")
  es <- reg_smooth_estimates(a, n = 40)
  expect_setequal(unique(es$smooth), c("s(x)", "s(z):fa", "s(z):fb"))
  for (lab in unique(es$smooth)) {
    e <- es[es$smooth == lab, ]; v <- if (lab == "s(x)") "x" else "z"
    nd <- data.frame(x = 0.5, z = 0.5, f = factor(if (is.na(e$by[1])) "a" else e$by[1], levels = c("a", "b")))[rep(1, nrow(e)), ]
    nd[[v]] <- e[[v]]
    pt <- predict(b, nd, type = "terms", se.fit = TRUE)
    expect_equal(e$estimate, unname(pt$fit[, lab]), tolerance = 1e-5)
    expect_equal(e$std.error, unname(pt$se.fit[, lab]), tolerance = 1e-5)
  }
  dv <- reg_derivatives(a, "s(x)", n = 40); h <- 1e-5
  nd <- data.frame(x = dv$x, z = 0.5, f = factor("a", levels = c("a", "b")))
  fd <- (predict(b, transform(nd, x = x + h), type = "terms")[, "s(x)"] - predict(b, transform(nd, x = x - h), type = "terms")[, "s(x)"]) / (2 * h)
  expect_equal(dv$derivative, unname(fd), tolerance = 1e-5)
  ds <- reg_derivatives(a, "s(x)", n = 60, interval = "simultaneous", seed = 2)
  expect_true(all((ds$conf.high - ds$derivative) / ds$std.error > stats::qnorm(0.975)))
  expect_s3_class(plot(a, type = "smooths", term = "s(x)", residuals = TRUE), "ggplot")
  expect_s3_class(plot(a, type = "smooths"), "reg_plots")
  expect_s3_class(plot(a, type = "derivatives", term = "s(x)"), "ggplot")
})

test_that("select = TRUE (null-space penalties) matches mgcv", {
  set.seed(3); n <- 1000; d <- data.frame(x = runif(n), z = runif(n), u = runif(n), v = runif(n))
  d$y <- sin(2 * pi * d$x) + 0.5 * d$z + rnorm(n, 0, 0.5); d$yp <- rpois(n, exp(0.5 * sin(2 * pi * d$x) + 0.3 * d$z))
  a <- reg(y ~ s(x) + s(z) + s(u) + s(v), d, REML = TRUE, select = TRUE)
  b <- mgcv::gam(y ~ s(x) + s(z) + s(u) + s(v), data = d, method = "REML", select = TRUE)
  expect_gte(as.numeric(a$logLik), -b$gcv.ubre - 1e-5)
  expect_equal(as.numeric(a$logLik), as.numeric(-mgcv_at(a, b)$gcv.ubre), tolerance = 1e-10)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 1e-4)
  ta <- reg_smooths(a); tb <- summary(b)$s.table
  expect_equal(ta$edf, unname(tb[, 1]), tolerance = 1e-3)
  expect_equal(ta$p.value[c(1, 4)], unname(tb[c(1, 4), 4]), tolerance = 1e-4)    # s(x), s(v): interior optima
  nd <- d[1:4, ]
  expect_equal(as.numeric(predict(a, nd, re.form = NA, se.fit = TRUE)$se.fit), as.numeric(predict(b, nd, se.fit = TRUE)$se.fit), tolerance = 1e-4)
  a <- reg(yp ~ s(x) + s(z) + s(u), d, family = poisson(), REML = TRUE, select = TRUE)
  b <- mgcv::gam(yp ~ s(x) + s(z) + s(u), data = d, family = poisson, method = "REML", select = TRUE)
  expect_lte(as.numeric(a$deviance), 2 * b$gcv.ubre + 1e-4)
  expect_equal(as.numeric(a$deviance), as.numeric(2 * mgcv_at(a, b)$gcv.ubre), tolerance = 1e-10)
  expect_equal(as.numeric(fitted(a)), as.numeric(fitted(b)), tolerance = 1e-3)
  r2 <- reg_r2(reg(y ~ s(x) + s(z), d, REML = TRUE, select = TRUE))
  expect_gt(r2$R2_marginal, 0.5)
})

test_that("smoothing-parameter-corrected covariance matches mgcv's Vc", {
  set.seed(1); n <- 800; d <- data.frame(x = runif(n), z = runif(n), w = runif(n))
  d$y <- sin(2 * pi * d$x) + 0.5 * d$z^2 + 0.3 * d$w + rnorm(n, 0, 0.5); d$yp <- rpois(n, exp(0.7 * sin(2 * pi * d$x) + 0.3 * d$z))
  nd <- d[1:6, ]
  for (cs in list(list(y ~ s(x) + s(z) + w, gaussian(), gaussian(), FALSE, 1e-5), list(yp ~ s(x) + s(z), poisson(), poisson, FALSE, 2e-4),
                  list(y ~ s(x) + s(z) + w, gaussian(), gaussian(), TRUE, 1e-5))) {
    a <- reg(cs[[1]], d, family = cs[[2]], REML = TRUE, select = cs[[4]])
    b <- mgcv::gam(cs[[1]], data = d, family = cs[[3]], method = "REML", select = cs[[4]])
    pa <- predict(a, nd, re.form = NA, se.fit = TRUE, unconditional = TRUE)
    pb <- predict(b, nd, se.fit = TRUE, unconditional = TRUE)
    # the second-order term of the correction (derivatives of the Cholesky factor of Vb) depends on the
    # coefficient parametrization, which for thin plate bases is not mgcv's (eigenvector signs are arbitrary)
    expect_equal(as.numeric(pa$se.fit), as.numeric(pb$se.fit), tolerance = max(cs[[5]], 3e-3))
  }
  V <- reg_vcov_smooth(a, unconditional = TRUE)
  expect_true(all(diag(V) >= diag(reg_vcov_smooth(a)) - 1e-12))
})

test_that("smooths in the zero-inflation and dispersion models match glmmTMB", {
  skip_if_not_installed("glmmTMB")
  set.seed(1); n <- 1000; d <- data.frame(x = runif(n), z = runif(n), g = factor(sample(20, n, TRUE)))
  pz <- plogis(-1 + 2 * sin(2 * pi * d$z)); d$y <- ifelse(runif(n) < pz, 0, rpois(n, exp(1 + 0.5 * d$x + rnorm(20)[d$g] * 0.3)))
  d$yn <- rnbinom(n, mu = exp(1 + 0.5 * d$x), size = exp(1 + 1.5 * cos(2 * pi * d$z)))
  nd <- d[1:6, ]
  a <- reg(y ~ x, d, family = poisson(), ziformula = ~ s(z))
  b <- suppressWarnings(glmmTMB::glmmTMB(y ~ x, ziformula = ~ s(z), data = d, family = poisson))
  expect_equal(as.numeric(a$logLik), as.numeric(logLik(b)), tolerance = 1e-6)
  expect_equal(as.numeric(predict(a, nd, type = "zprob")), as.numeric(predict(b, nd, type = "zprob")), tolerance = 1e-4)
  a <- reg(yn ~ x, d, family = nbinom2(), dispformula = ~ s(z))
  b <- suppressWarnings(glmmTMB::glmmTMB(yn ~ x, dispformula = ~ s(z), data = d, family = glmmTMB::nbinom2))
  expect_equal(as.numeric(a$logLik), as.numeric(logLik(b)), tolerance = 1e-6)
  expect_equal(as.numeric(predict(a, nd, type = "response")), as.numeric(predict(b, nd, type = "response")), tolerance = 1e-4)
  a <- reg(y ~ s(x) + (1 | g), d, family = poisson(), ziformula = ~ s(z), REML = TRUE)
  b <- suppressWarnings(glmmTMB::glmmTMB(y ~ s(x) + (1 | g), ziformula = ~ s(z), data = d, family = poisson, REML = TRUE))
  expect_equal(as.numeric(a$logLik), as.numeric(logLik(b)), tolerance = 1e-6)
  expect_equal(as.numeric(predict(a, nd, type = "response")), as.numeric(predict(b, nd, type = "response")), tolerance = 1e-4)
  st <- reg_smooths(a, "zi"); expect_equal(st$term, "s(z)"); expect_gt(st$edf, 2)
  expect_equal(dim(simulate(a, nsim = 2, seed = 1)), c(n, 2L))
  expect_output(print(summary(a)), "Smooth terms of this part")
  expect_s3_class(plot(a, type = "smooths", part = "zi"), "ggplot")
})

test_that("k-index and concurvity match mgcv; a hard nested model reaches mgcv's optimum", {
  set.seed(2); n <- 1500; d <- data.frame(x = runif(n), z = runif(n), w = runif(n)); d$x2 <- d$x + rnorm(n, 0, 0.1)
  d$y <- sin(4 * pi * d$x) + d$z^2 + rnorm(n, 0, 0.3)
  a <- reg(y ~ s(x, k = 5) + s(z) + te(x, w), d, REML = TRUE); b <- mgcv::gam(y ~ s(x, k = 5) + s(z) + te(x, w), data = d, method = "REML")
  expect_gt(as.numeric(a$logLik), -b$gcv.ubre - 0.01)
  # here (s(x) nested in te(x, w), one te penalty at its bound) the model is nearly singular: the te part left by
  # the heavy penalty nearly duplicates s(x), and the two criteria agree only to about 5e-5 (relative) at
  # omnireg's smoothing parameters, which depends on the thin plate parametrization; with a cubic regression s(x)
  # (same parametrization as mgcv) they agree to 1e-10
  expect_equal(as.numeric(a$logLik), as.numeric(-mgcv_at(a, b)$gcv.ubre), tolerance = 1e-4)
  ca <- reg_concurvity(a); cb <- mgcv::concurvity(b)
  # the REML optimum is flat in s(x) here, so the two fits differ slightly and the concurvity measures with them
  expect_equal(unname(ca[c("worst", "estimate"), ]), unname(cb[c("worst", "estimate"), ]), tolerance = 1e-3)
  pa <- reg_concurvity(a, full = FALSE); pb <- mgcv::concurvity(b, full = FALSE)
  expect_equal(unname(pa$worst), unname(pb$worst), tolerance = 1e-3)
  kc <- reg_kcheck(a, seed = 1)
  expect_equal(unname(kc[, "k'"]), c(4, 9, 23))
  set.seed(1); kb <- mgcv:::k.check(b)
  expect_equal(unname(kc[, "k-index"]), unname(kb[, "k-index"]), tolerance = 0.01)
})

test_that("discrete = TRUE gives the fit of the rounded covariates, with the same tools", {
  set.seed(3); n <- 20000; d <- data.frame(x = runif(n), z = runif(n), w = runif(n), g = factor(sample(100, n, TRUE)))
  f <- sin(2 * pi * d$x) * cos(2 * pi * d$z) + 0.5 * d$x
  d$y <- f + d$w^2 + rnorm(100)[d$g] * 0.3 + rnorm(n, 0, 0.5); d$yp <- rpois(n, exp(f + 0.3 * d$w + rnorm(100)[d$g] * 0.2))
  a0 <- reg(y ~ s(x) + s(w) + (1 | g), d, REML = TRUE); a1 <- reg(y ~ s(x) + s(w) + (1 | g), d, REML = TRUE, discrete = TRUE)
  expect_true(!is.null(a1$eng$ridx[[length(a1$eng$ridx)]]))
  expect_lt(max(abs(fitted(a1) - fitted(a0))), 0.01)
  # the discretized engine reproduces an undiscretized fit to the same rounded data
  dr <- d; for (v in c("x", "w")) { r <- range(d[[v]]); h <- diff(r) / 999; dr[[v]] <- r[1] + round((d[[v]] - r[1]) / h) * h }
  a2 <- reg(y ~ s(x) + s(w) + (1 | g), dr, REML = TRUE)
  # same fit; the REML criterion differs by a constant from the parametrization of the smooths' unpenalized columns,
  # the ML likelihood does not
  expect_lt(max(abs(fitted(a1) - fitted(a2))), 1e-7)
  expect_equal(reg_smooths(a1)$edf, reg_smooths(a2)$edf, tolerance = 1e-6)
  a1m <- reg(y ~ s(x) + s(w) + (1 | g), d, REML = FALSE, discrete = TRUE); a2m <- reg(y ~ s(x) + s(w) + (1 | g), dr, REML = FALSE)
  expect_equal(as.numeric(a1m$logLik), as.numeric(a2m$logLik), tolerance = 1e-8)
  b1 <- reg(yp ~ s(x) + s(w) + (1 | g), d, family = poisson(), REML = TRUE, discrete = TRUE)
  b2 <- reg(yp ~ s(x) + s(w) + (1 | g), dr, family = poisson(), REML = TRUE)
  expect_lt(max(abs(fitted(b1) - fitted(b2)) / fitted(b2)), 1e-5)
  expect_equal(reg_smooths(b1)$edf, reg_smooths(b2)$edf, tolerance = 1e-4)
  expect_equal(as.numeric(predict(b1, d[1:5, ], type = "response")), as.numeric(predict(b2, d[1:5, ], type = "response")), tolerance = 1e-4)
})

test_that("discrete = TRUE also bins smooths of the zero-inflation and dispersion models", {
  set.seed(9); n <- 12000; d <- data.frame(x = runif(n), w = runif(n))
  d$y <- ifelse(runif(n) < plogis(-1 + sin(2 * pi * d$w)), 0, rpois(n, exp(0.5 + sin(2 * pi * d$x))))
  d$yg <- rnorm(n, sin(2 * pi * d$x), exp(-0.5 + 0.8 * cos(2 * pi * d$w)))
  dr <- d; for (v in c("x", "w")) { r <- range(d[[v]]); h <- diff(r) / 999; dr[[v]] <- r[1] + round((d[[v]] - r[1]) / h) * h }
  a <- reg(y ~ s(x), d, family = poisson(), ziformula = ~ s(w), REML = TRUE, discrete = TRUE)
  b <- reg(y ~ s(x), dr, family = poisson(), ziformula = ~ s(w), REML = TRUE)
  expect_false(is.null(a$eng$ridx[[length(a$eng$ridx)]]))
  expect_lt(max(abs(fitted(a) - fitted(b))), 1e-4)
  a2 <- reg(yg ~ s(x), d, dispformula = ~ s(w), REML = TRUE, discrete = TRUE); b2 <- reg(yg ~ s(x), dr, dispformula = ~ s(w), REML = TRUE)
  expect_equal(reg_smooths(a2, part = "disp")$edf, reg_smooths(b2, part = "disp")$edf, tolerance = 1e-4)
})

test_that("corrected covariance for ML fits of any family and for structured random terms", {
  skip_if_not_installed("mgcv")
  set.seed(2); n <- 400; d <- data.frame(x = runif(n), w = runif(n), g = factor(sample(20, n, TRUE)), z = rnorm(n))
  d$y <- rpois(n, exp(sin(2 * pi * d$x) + cos(3 * d$w)))
  d$yg <- sin(2 * pi * d$x) + d$w + rnorm(20, 0, 0.4)[d$g] + rnorm(20, 0, 0.3)[d$g] * d$z + rnorm(n, 0, 0.5)
  nd <- data.frame(x = seq(0, 1, length = 7), w = seq(0.1, 0.9, length = 7))
  o <- reg(y ~ s(x) + s(w), d, family = poisson(), REML = FALSE); g <- mgcv::gam(y ~ s(x) + s(w), data = d, family = poisson(), method = "ML")
  # omnireg's ML maximizes the Laplace likelihood over the fixed effects (as glmer); mgcv takes them at the joint mode
  expect_equal(predict(o, newdata = nd, se.fit = TRUE, unconditional = TRUE)$se.fit,
               as.numeric(predict(g, newdata = nd, se.fit = TRUE, unconditional = TRUE)$se.fit), tolerance = 0.02)
  a <- reg(yg ~ s(x) + diag(1 + z | g), d); b <- reg(yg ~ s(x) + (1 | g) + (0 + z | g), d)
  expect_equal(reg_vcov_smooth(a, TRUE), reg_vcov_smooth(b, TRUE), tolerance = 1e-5)
  u <- reg(yg ~ s(x) + (1 + z | g), d)
  D <- reg_vcov_smooth(u, TRUE) - reg_vcov_smooth(u, FALSE)
  expect_gt(min(eigen(D, symmetric = TRUE)$values), -1e-8)
})

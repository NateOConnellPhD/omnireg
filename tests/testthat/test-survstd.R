set.seed(3); n <- 150; x <- rnorm(n); g <- factor(sample(c("a", "b"), n, TRUE))
t <- rweibull(n, 1.4, exp(1 + 0.3 * x + 0.4 * (g == "b"))); cc <- rexp(n, 0.12)
sd_dat <- data.frame(tm = pmin(t, cc), st = as.numeric(t <= cc), x, g)

std_brute <- function(fit, Sfun, eta_fun, times, tau) {
  sp <- omnireg:::surv_param_spec(fit)
  dd <- sp$rows(fit$frame$data_orig[fit$frame$rows, , drop = FALSE])
  sets <- lapply(c("a", "b"), function(a) { nd <- dd; nd$g <- factor(a, levels = c("a", "b")); nd })
  q <- omnireg:::surv_spec_quantities(sp, lapply(sets, sp$design), times, tau)
  bf <- function(psi) as.vector(sapply(sets, function(nd) { e <- eta_fun(psi, nd)
    c(rowMeans(sapply(e, function(ei) Sfun(psi, ei, times))),
      mean(vapply(e, function(ei) stats::integrate(function(u) Sfun(psi, ei, u), 0, tau, rel.tol = 1e-12, subdivisions = 1000)$value, 0))) }))
  Gn <- sapply(seq_along(sp$psi), function(j) { a <- b <- sp$psi; a[j] <- a[j] + 1e-5; b[j] <- b[j] - 1e-5; (bf(a) - bf(b)) / 2e-5 })
  list(theta = as.vector(sapply(q, `[[`, "theta")), brute = bf(sp$psi), J = rbind(t(q[[1]]$J), t(q[[2]]$J)), Jn = Gn)
}

test_that("standardized survival and RMST of parametric models equal brute-force integration, with exact gradients", {
  mm <- function(nd) stats::model.matrix(~ x + g, nd)
  f <- reg(Surv(tm, st) ~ x + g, sd_dat, family = aft("weibull"))
  r <- std_brute(f, function(ps, e, u) exp(-exp((log(u) - e) / exp(ps[4]))), function(ps, nd) drop(mm(nd) %*% ps[1:3]), c(1, 2.5), 4)
  expect_equal(r$theta, r$brute, tolerance = 1e-10); expect_equal(r$J, r$Jn, tolerance = 1e-7)
  f <- reg(Surv(tm, st) ~ x + g, sd_dat, family = aft("loglogistic"))
  r <- std_brute(f, function(ps, e, u) stats::plogis(-(log(u) - e) / exp(ps[4])), function(ps, nd) drop(mm(nd) %*% ps[1:3]), c(1, 2.5), 4)
  expect_equal(r$theta, r$brute, tolerance = 1e-10); expect_equal(r$J, r$Jn, tolerance = 1e-7)
  f <- reg(Surv(tm, st) ~ x + g, sd_dat, family = flexsurv_rp(k = 1, scale = "odds")); kn <- f$rp$knots
  r <- std_brute(f, function(ps, e, u) stats::plogis(-(drop(omnireg:::rp_basis(log(u), kn) %*% ps[1:3]) + e)),
                 function(ps, nd) drop(mm(nd)[, -1] %*% ps[4:5]), c(1, 2.5), 4)
  expect_equal(r$theta, r$brute, tolerance = 1e-10); expect_equal(r$J, r$Jn, tolerance = 1e-6)
  f <- reg(Surv(tm, st) ~ x + g, sd_dat, family = pw_exp(c(1.5, 3))); brk <- c(0, 1.5, 3, Inf)
  Sp <- function(ps, e, u) { E <- sapply(1:3, function(k) pmax(0, pmin(u, brk[k + 1]) - brk[k])); if (!is.matrix(E)) E <- matrix(E, ncol = 3)
    exp(-drop(E %*% exp(ps[1:3])) * exp(e)) }
  r <- std_brute(f, Sp, function(ps, nd) drop(mm(nd)[, -1] %*% ps[4:5]), c(1, 2.5), 4)
  expect_equal(r$theta, r$brute, tolerance = 1e-10); expect_equal(r$J, r$Jn, tolerance = 1e-7)
  for (ds in c("gengamma", "gompertz")) {
    f <- reg(Surv(tm, st) ~ x + g, sd_dat, family = psurv(ds)); dc <- f$psurv$dcode
    r <- std_brute(f, function(ps, e, u) omnireg:::psurv_S_cpp(dc, e, ps[-(1:3)], u), function(ps, nd) drop(mm(nd) %*% ps[1:3]), c(1, 2.5), 4)
    expect_equal(r$theta, r$brute, tolerance = 1e-10); expect_equal(r$J, r$Jn, tolerance = 1e-7)
  }
  a <- reg_surv_ate(f, "g", times = c(1, 2), tau = 4)
  expect_equal(nrow(a$rmst), 2); expect_equal(nrow(a$rmst_contrasts), 2); expect_output(print(a), "Gompertz")
  expect_equal(a$rmst_contrasts$estimate[1], diff(a$rmst$rmst))
})

test_that("AFT survival curves and profile RMST: survreg delta method, survfit's Cox restricted mean", {
  skip_if_not_installed("survival")
  nd <- data.frame(x = c(-1, 0.5), g = factor(c("a", "b"), levels = c("a", "b")))
  f <- reg(Surv(tm, st) ~ x + g, sd_dat, family = aft("weibull"))
  sr <- survival::survreg(survival::Surv(tm, st) ~ x + g, sd_dat, dist = "weibull")
  V <- stats::vcov(sr); X0 <- stats::model.matrix(~ x + g, nd); ps <- c(stats::coef(sr), log(sr$scale)); tt <- c(0.5, 2, 4)
  lh <- function(ps, i) (log(tt) - sum(X0[i, ] * ps[1:3])) / exp(ps[4])
  se <- unlist(lapply(1:2, function(i) { J <- sapply(1:4, function(j) { a <- b <- ps; a[j] <- a[j] + 1e-6; b[j] <- b[j] - 1e-6; (lh(a, i) - lh(b, i)) / 2e-6 })
    sqrt(rowSums((J %*% V) * J)) }))
  sf <- reg_survfit(f, nd, times = tt)
  expect_equal(sf$std.err, se, tolerance = 1e-7)
  expect_equal(sf$surv, as.vector(sapply(1:2, function(i) exp(-exp(lh(ps, i))))), tolerance = 1e-7)
  rmf <- function(ps, i) stats::integrate(function(u) exp(-exp((log(u) - sum(X0[i, ] * ps[1:3])) / exp(ps[4]))), 0, 4, rel.tol = 1e-13)$value
  rm <- reg_rmst(f, nd, tau = 4)
  expect_equal(rm$rmst, c(rmf(ps, 1), rmf(ps, 2)), tolerance = 1e-7)
  fc <- reg(Surv(tm, st) ~ x + g, sd_dat); cx <- survival::coxph(survival::Surv(tm, st) ~ x + g, sd_dat)
  tb <- summary(survival::survfit(cx, newdata = nd), rmean = 4)$table
  rc <- reg_rmst(fc, nd, tau = 4)
  expect_equal(rc$rmst, unname(tb[, "rmean"]), tolerance = 1e-9)
  expect_true(all(rc$std.error > 0))
})

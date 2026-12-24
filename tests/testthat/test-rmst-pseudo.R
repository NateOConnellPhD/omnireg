# RMST regression (Tian, Zhao and Wei 2014) and pseudo-observations (Andersen, Hansen and Klein 2004)

dat_rp <- function(n = 300, seed = 3) {
  set.seed(seed); x <- rnorm(n); g <- rbinom(n, 1, 0.5); T <- rexp(n, exp(0.3 * x - 0.5 * g)); C <- rexp(n, 0.3); C[sample(n, 20)] <- 0.7
  data.frame(time = round(pmin(T, C), 2), status = as.integer(T <= C), x = x, g = g)
}
km_at <- function(t, s, at) { f <- survival::survfit(survival::Surv(t, s) ~ 1); stats::stepfun(f$time, c(1, f$surv))(at) }
rm_km <- function(t, s, tau) { f <- survival::survfit(survival::Surv(t, s) ~ 1); tt <- c(0, f$time[f$time < tau], tau); ss <- c(1, f$surv[f$time < tau]); sum(diff(tt) * ss) }

test_that("jackknife pseudo-observations equal leave-one-out Kaplan-Meier refits", {
  d <- dat_rp(); n <- nrow(d); times <- c(0.5, 1, 2); tau <- 2.5
  pv <- asNamespace("omnireg")$km_pseudo(d$time, d$status, times, tau)
  bs <- t(vapply(1:n, function(i) n * km_at(d$time, d$status, times) - (n - 1) * km_at(d$time[-i], d$status[-i], times), numeric(3)))
  br <- vapply(1:n, function(i) n * rm_km(d$time, d$status, tau) - (n - 1) * rm_km(d$time[-i], d$status[-i], tau), 0)
  expect_equal(pv$surv, bs, tolerance = 1e-12)
  expect_equal(pv$rmst, br, tolerance = 1e-12)
  # the pseudo-observation means reproduce the Kaplan-Meier estimates
  expect_equal(colMeans(pv$surv), km_at(d$time, d$status, times), tolerance = 1e-12)
  p <- reg(Surv(time, status) ~ x + g, d, family = pseudo_obs("survival", times = times))
  expect_true(all(c("time=0.5", "time=1", "time=2", "x", "g") %in% names(p$beta)))
  p1 <- reg(Surv(time, status) ~ 1, d, family = pseudo_obs("rmst", tau = tau))
  expect_equal(unname(p1$beta), rm_km(d$time, d$status, tau), tolerance = 1e-12)
})

test_that("RMST regression: intercept-only is the Kaplan-Meier restricted mean; SEs agree with the bootstrap", {
  d <- dat_rp(); tau <- 2.5
  f0 <- reg(Surv(time, status) ~ 1, d, family = rmst(tau))
  expect_equal(unname(f0$beta), rm_km(d$time, d$status, tau), tolerance = 1e-12)
  r <- reg_rmst(Surv(time, status) ~ 1, d, tau = tau)
  expect_equal(sqrt(f0$vcov[1, 1]), r$groups$se[1], tolerance = 2e-3)          # the Kaplan-Meier restricted mean's SE
  f1 <- reg(Surv(time, status) ~ x + g, d, family = rmst(tau))
  # the estimating equation holds at the estimate
  ns <- asNamespace("omnireg"); a <- f1$rmst_reg$ipcw
  expect_equal(unname(drop(crossprod(f1$X, a * (pmin(d$time, tau) - f1$fitted)))), c(0, 0, 0), tolerance = 1e-8)
  set.seed(1); bb <- t(replicate(300, { i <- sample(nrow(d), nrow(d), TRUE); reg(Surv(time, status) ~ x + g, d[i, ], family = rmst(tau))$beta }))
  expect_equal(unname(sqrt(diag(f1$vcov))), unname(apply(bb, 2, sd)), tolerance = 0.15)
  f2 <- reg(Surv(time, status) ~ x + g, d, family = rmst(tau, "log"))
  expect_equal(unname(drop(crossprod(f2$X, f2$rmst_reg$ipcw * (pmin(d$time, tau) - exp(f2$eta))))), c(0, 0, 0), tolerance = 1e-8)
})

test_that("additive hazards (Lin and Ying) match timereg's aalen with const() terms", {
  skip_if_not_installed("timereg")
  data(sTRACE, package = "timereg", envir = environment())
  d <- sTRACE; d$ev <- as.integer(d$status == 9); const <- timereg::const
  a <- reg(Surv(time, ev) ~ age + sex + diabetes, d, family = addhaz())
  f <- timereg::aalen(survival::Surv(time, status == 9) ~ const(age) + const(sex) + const(diabetes), sTRACE, robust = 1, n.sim = 0)
  expect_equal(unname(a$beta), unname(f$gamma[, 1]), tolerance = 1e-10)
  expect_equal(unname(a$addhaz$V$robust), unname(f$robvar.gamma), tolerance = 1e-8)
  expect_equal(unname(a$addhaz$V$model), unname(f$var.gamma), tolerance = 1e-8)
  # splitting follow-up into counting-process pieces changes nothing (time-fixed covariates)
  cuts <- c(1, 3, 5)
  sp <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) { b <- c(0, cuts[cuts < d$time[i]], d$time[i])
    data.frame(start = b[-length(b)], stop = b[-1], ev = c(rep(0L, length(b) - 2), d$ev[i]), age = d$age[i], sex = d$sex[i], diabetes = d$diabetes[i]) }))
  a2 <- reg(Surv(start, stop, ev) ~ age + sex + diabetes, sp, family = addhaz("model"))
  expect_equal(a2$beta, a$beta, tolerance = 1e-10)
  expect_equal(a2$vcov, a$addhaz$V$model, tolerance = 1e-10)
})

test_that("cumulative incidence and time-lost pseudo-observations equal leave-one-out Aalen-Johansen refits", {
  aj <- function(tm, st, cause, times, tau) { u <- sort(unique(tm[st > 0])); S <- 1; C <- 0; cif <- numeric(length(u))
    for (k in seq_along(u)) { Y <- sum(tm >= u[k]); d <- sum(tm == u[k] & st > 0); c <- sum(tm == u[k] & st == cause); C <- C + S * c / Y; S <- S * (1 - d / Y); cif[k] <- C }
    f <- stats::stepfun(u, c(0, cif)); c(f(times), integrate(function(t) f(t), 0, tau, subdivisions = 5000, rel.tol = 1e-12)$value) }
  set.seed(2); n <- 150
  tm <- round(rexp(n), 1) + 0.05; st <- sample(0:2, n, TRUE, c(0.3, 0.4, 0.3)); times <- c(0.3, 0.8, 1.5); tau <- 2
  pv <- asNamespace("omnireg")$aj_pseudo(tm, st, 1L, times, tau)
  full <- aj(tm, st, 1, times, tau)
  loo <- t(vapply(seq_len(n), function(i) aj(tm[-i], st[-i], 1, times, tau), numeric(4)))
  expect_equal(pv$surv, n * matrix(full[1:3], n, 3, byrow = TRUE) - (n - 1) * loo[, 1:3], tolerance = 1e-12)
  expect_equal(pv$rmst, n * full[4] - (n - 1) * loo[, 4], tolerance = 1e-10)
  d <- data.frame(tm, cause = factor(c("cens", "relapse", "death")[st + 1], levels = c("cens", "relapse", "death")), x = rnorm(n))
  f <- reg(Surv(tm, cause) ~ x, d, family = pseudo_obs("cif", times = times, cause = "relapse"))
  expect_equal(length(coef(f)), 4L)
  g <- reg(Surv(tm, cause) ~ 1, d, family = pseudo_obs("rmtl", tau = tau, cause = "relapse"))
  expect_equal(unname(coef(g)), mean(n * full[4] - (n - 1) * loo[, 4]), tolerance = 1e-10)
  expect_error(reg(Surv(tm, cause) ~ x, d, family = pseudo_obs("cif", times = 1, cause = "other")), "not a level")
})

test_that("Aalen's nonparametric additive model and the mean cumulative function equal timereg and Lawless-Nadeau", {
  skip_if_not_installed("timereg")
  set.seed(1); n <- 250; x <- rnorm(n); z <- rbinom(n, 1, .5); t <- rexp(n, 0.5 + 0.3 * (x > 0) + 0.2 * z); cc <- runif(n, 0, 4)
  d <- data.frame(tm = pmin(t, cc), st = as.numeric(t <= cc), x, z)
  a <- timereg::aalen(Surv(tm, st) ~ x + z, data = d, robust = 1, n.sim = 0)
  f <- suppressWarnings(reg(Surv(tm, st) ~ x + z, d, family = aalen())); k <- match(f$time, a$cum[, 1])
  expect_false(anyNA(k))
  expect_equal(unname(f$cum), unname(a$cum[k, -1]), tolerance = 1e-10)
  expect_equal(unname(f$var), unname(a$var.cum[k, -1]), tolerance = 1e-10)
  expect_equal(unname(f$robvar), unname(a$robvar.cum[k, -1]), tolerance = 1e-10)
  expect_equal(unname(coef(f, times = 1)[1, -1]), unname(f$cum[findInterval(1, f$time), ]))
  set.seed(2)
  r <- do.call(rbind, lapply(1:60, function(i) { g <- i %% 2; tt <- cumsum(rexp(8, 0.5 + 0.5 * g)); tt <- tt[tt < 5]
    s <- c(0, tt); data.frame(id = i, g = g, start = s, stop = c(tt, 5), event = c(rep(1, length(tt)), 0)) }))
  m <- reg_mcf(Surv(start, stop, event) ~ g, r, id = "id")
  cluster <- survival::cluster
  dd <- r[r$g == 0, ]; a3 <- timereg::aalen(Surv(start, stop, event) ~ 1 + cluster(id), data = dd, robust = 1, n.sim = 0)
  c0 <- m$curves[m$curves$group == "0", ]; k3 <- match(c0$time, a3$cum[, 1])
  expect_equal(c0$mcf, unname(a3$cum[k3, 2]), tolerance = 1e-10)
  expect_equal(c0$std.error^2, unname(a3$robvar.cum[k3, 2]), tolerance = 1e-10)
  expect_equal(nrow(m$differences) > 0, TRUE); expect_s3_class(plot(m), "ggplot"); expect_s3_class(plot(f), "ggplot")
})

test_that("clustered RMST: the influence-function variance and its cluster sums", {
  set.seed(4); K <- 40; m <- 6; cl <- rep(1:K, each = m); u <- rnorm(K, 0, 0.6)[cl]; g <- rep(rbinom(K, 1, 0.5), each = m)
  t <- rexp(K * m, 0.1 * exp(u - 0.4 * g)); cc <- runif(K * m, 2, 20)
  d <- data.frame(tm = pmin(t, cc), st = as.numeric(t <= cc), g = factor(g), cl, own = seq_len(K * m))
  b <- reg_rmst(Surv(tm, st) ~ g, d, tau = 10, cluster = "own")
  # closed form of sum_i IF_i^2: sum_k A_k^2 d_k (Y_k - d_k) / Y_k^3
  i <- d$g == "0"; tm <- d$tm[i]; st <- d$st[i]; et <- sort(unique(tm[st == 1 & tm <= 10]))
  dk <- sapply(et, function(s) sum(tm == s & st == 1)); Yk <- sapply(et, function(s) sum(tm >= s)); S <- cumprod(1 - dk / Yk)
  A <- rev(cumsum(rev(S * diff(c(et, 10)))))
  expect_equal(b$groups$se[1], sqrt(sum(A^2 * dk * (Yk - dk) / Yk^3)), tolerance = 1e-12)
  c2 <- reg_rmst(Surv(tm, st) ~ g, d, tau = 10, cluster = d$cl)
  IF0 <- omnireg:::km_rmst_if(rep(-Inf, sum(i)), tm, st, 10)
  expect_equal(c2$groups$se[1], sqrt(sum(rowsum(IF0, d$cl[i])^2)), tolerance = 1e-12)
  expect_equal(c2$groups$rmst, b$groups$rmst); expect_output(print(c2), "cluster-robust")
})

test_that("constructors masked by survival, timereg or glmmTMB still mean omnireg's inside reg()", {
  d <- dat_rp(120)
  e <- new.env(parent = globalenv())
  e$ridge <- function(...) stop("masked ridge"); e$pseudo_obs <- function(...) stop("masked pseudo_obs")
  e$cox <- function(...) stop("masked cox"); e$d <- d
  f1 <- eval(quote(reg(Surv(time, status) ~ x + g, d, family = pseudo_obs("rmst", tau = 2))), e)
  f2 <- reg(Surv(time, status) ~ x + g, d, family = pseudo_obs("rmst", tau = 2))
  expect_equal(f1$beta, f2$beta)
  expect_equal(eval(quote(reg(Surv(time, status) ~ x + g, d, family = cox())), e)$beta,
               reg(Surv(time, status) ~ x + g, d, family = cox())$beta)
  expect_equal(eval(quote(reg(Surv(time, status) ~ x + g, d, family = cox)), e)$beta,
               reg(Surv(time, status) ~ x + g, d, family = cox())$beta)
  set.seed(1); X <- matrix(rnorm(120 * 5), 120); y <- drop(X %*% c(1, -1, 0, 0, 0)) + rnorm(120); e$X <- X; e$y <- y
  p1 <- eval(quote(reg_penalized(X, y, penalty = ridge(), tune = reg_tune("cv", foldid = rep(1:5, 24)))), e)
  p2 <- reg_penalized(X, y, penalty = ridge(), tune = reg_tune("cv", foldid = rep(1:5, 24)))
  expect_equal(coef(p1), coef(p2))
  e$fam <- cox()
  expect_equal(eval(quote(reg(Surv(time, status) ~ x + g, d, family = fam)), e)$beta, f2 <- reg(Surv(time, status) ~ x + g, d, family = cox())$beta)
  e$myfam <- function() stop("user's own"); expect_error(eval(quote(reg(Surv(time, status) ~ x, d, family = myfam())), e), "user's own")
})

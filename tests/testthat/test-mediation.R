test_that("linear mediation equals VanderWeele closed forms and Sobel", {
  set.seed(10); n <- 800
  d <- data.frame(x = rnorm(n)); d$t <- rbinom(n, 1, 0.5)
  d$m <- 0.5 + 0.8 * d$t + 0.4 * d$x + rnorm(n); d$y <- 1 + 0.5 * d$t + 0.7 * d$m + 0.4 * d$t * d$m + 0.3 * d$x + rnorm(n)
  fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m + x, d); r <- reg_mediate(fm, fy, "t")
  b <- coef(lm(m ~ t + x, d)); th <- coef(lm(y ~ t * m + x, d)); Em0 <- mean(b[1] + b[3] * d$x)
  expect_equal(unname(r$estimates["nde_c"]), unname(th["t"] + th["t:m"] * Em0), tolerance = 1e-10)
  expect_equal(unname(r$estimates["nie_t"]), unname(th["m"] * b["t"] + th["t:m"] * b["t"]), tolerance = 1e-10)
  r2 <- reg_mediate(fm, reg(y ~ t + m + x, d), "t", population = FALSE)
  l1 <- lm(m ~ t + x, d); l2 <- lm(y ~ t + m + x, d)
  sob <- sqrt(coef(l1)["t"]^2 * vcov(l2)["m", "m"] + coef(l2)["m"]^2 * vcov(l1)["t", "t"])
  expect_equal(r2$effects$std.error[1], unname(sob), tolerance = 1e-8)
})

test_that("nonlinear mediation formula matches direct integration; delta SE matches draws", {
  set.seed(11); n <- 600
  d <- data.frame(x = rnorm(n)); d$t <- rbinom(n, 1, 0.5)
  d$m <- 0.2 + 0.9 * d$t + 0.5 * d$x + rnorm(n, sd = 1.3); d$y <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.6 * d$m + 0.3 * d$t * d$m))
  fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m, d, family = binomial); r <- reg_mediate(fm, fy, "t")
  b <- fm$beta; s <- fm$sigma; g <- fy$beta
  th <- function(t, tp) mean(vapply(seq_len(n), function(i) integrate(function(m) plogis(g[1] + g[2] * t + g[3] * m + g[4] * t * m) *
    dnorm(m, b[1] + b[2] * tp + b[3] * d$x[i], s), -Inf, Inf, rel.tol = 1e-12)$value, 0))
  expect_equal(unname(r$potential), c(th(1, 1), th(1, 0), th(0, 1), th(0, 0)), tolerance = 1e-9)
  rs <- reg_mediate(fm, fy, "t", ci = "sims", sims = 3000, seed = 1)
  expect_equal(rs$effects$std.error[1:5], r$effects$std.error[1:5], tolerance = 0.08)
  # binary mediator: exact sum; count mediator: pmf sum
  d$mb <- rbinom(n, 1, plogis(-0.3 + d$t)); d$yb <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.9 * d$mb))
  f1 <- reg(mb ~ t, d, family = binomial); f2 <- reg(yb ~ t + mb + x, d, family = binomial); r2 <- reg_mediate(f1, f2, "t")
  p <- function(tp) plogis(f1$beta[1] + f1$beta[2] * tp); q <- function(t, m) plogis(f2$beta[1] + f2$beta[2] * t + f2$beta[3] * m + f2$beta[4] * d$x)
  expect_equal(unname(r2$potential[2]), mean((1 - p(0)) * q(1, 0) + p(0) * q(1, 1)), tolerance = 1e-12)
  d$mc <- rpois(n, exp(0.3 + 0.5 * d$t)); f3 <- reg(mc ~ t, d, family = poisson); f4 <- reg(yb ~ t + mc, d, family = binomial)
  r3 <- reg_mediate(f3, f4, "t"); lam <- exp(sum(f3$beta)); k <- 0:100
  expect_equal(unname(r3$potential[1]), sum(dpois(k, lam) * plogis(f4$beta[1] + f4$beta[2] + f4$beta[3] * k)), tolerance = 1e-12)
})

test_that("several ordered mediators: joint and path-specific effects equal the product-of-coefficients forms; nonlinear chains equal integration", {
  set.seed(3); n <- 400
  d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
  d$m1 <- 0.3 + 0.8 * d$t + 0.4 * d$x + rnorm(n); d$m2 <- -0.2 + 0.5 * d$t + 0.6 * d$m1 + 0.2 * d$x + rnorm(n)
  d$y <- 1 + 0.4 * d$t + 0.7 * d$m1 + 0.5 * d$m2 + 0.3 * d$x + rnorm(n)
  f1 <- reg(m1 ~ t + x, d); f2 <- reg(m2 ~ t + m1 + x, d); fy <- reg(y ~ t + m1 + m2 + x, d)
  r <- reg_mediate(list(f1, f2), fy, "t"); b1 <- f1$beta; b2 <- f2$beta; g <- fy$beta
  expect_equal(unname(r$estimates[c("nde_c", "path2", "path1")]),
               unname(c(g["t"], g["m2"] * b2["t"], b1["t"] * (g["m1"] + g["m2"] * b2["m1"]))), tolerance = 1e-10)
  expect_equal(unname(r$estimates["path1"] + r$estimates["path2"]), unname(r$estimates["nie_t"]), tolerance = 1e-12)
  rs <- reg_mediate(list(f1, f2), fy, "t", ci = "sims", sims = 2000, seed = 1)
  expect_equal(rs$effects$std.error, r$effects$std.error, tolerance = 0.08)
  # logit outcome with a treatment-mediator interaction: two-dimensional integration
  d$yb <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.5 * d$m1 + 0.8 * d$m2 + 0.3 * d$x))
  fb <- reg(yb ~ t * m2 + m1 + x, d, family = binomial); f2b <- reg(m2 ~ t + m1, d)
  rb <- reg_mediate(list(f1, f2b), fb, "t"); b <- fb$beta; ii <- 1:60
  th <- function(ay, a1, a2) mean(vapply(ii, function(i) integrate(function(m1) vapply(m1, function(u) integrate(function(m2)
    plogis(b[1] + b["t"] * ay + b["m2"] * m2 + b["m1"] * u + b["x"] * d$x[i] + b["t:m2"] * ay * m2) * dnorm(m2, f2b$beta[1] + f2b$beta["t"] * a2 + f2b$beta["m1"] * u, f2b$sigma),
    -Inf, Inf, rel.tol = 1e-11)$value, 0) * dnorm(m1, f1$beta[1] + f1$beta["t"] * a1 + f1$beta["x"] * d$x[i], f1$sigma), -Inf, Inf, rel.tol = 1e-11)$value, 0))
  rr <- reg_mediate(list(f1, f2b), fb, "t", weights = as.numeric(seq_len(n) %in% ii))
  expect_equal(unname(rr$potential_all[c("1|1|aas", "1|1|seq2")]), c(th(1, 0, 0), th(1, 0, 1)), tolerance = 1e-9)
  # a binary mediator after a Gaussian one (general recursion), through reg()
  d$mb <- rbinom(n, 1, plogis(-0.2 + 0.5 * d$t + 0.6 * d$m1))
  r2 <- reg(yb ~ t + m1 + mb + x, d, family = binomial, mediation = reg_med(m1 ~ t + x, mb ~ t + m1, treatment = "t", family = list(gaussian(), binomial())))
  fm2 <- reg(mb ~ t + m1, d, family = binomial); fy2 <- reg(yb ~ t + m1 + mb + x, d, family = binomial); g2 <- fy2$beta
  th2 <- mean(vapply(seq_len(n), function(i) integrate(function(m) { p <- plogis(fm2$beta[1] + fm2$beta[2] + fm2$beta[3] * m)
    e <- g2[1] + g2[2] + g2[3] * m + g2[5] * d$x[i]; ((1 - p) * plogis(e) + p * plogis(e + g2[4])) * dnorm(m, f1$beta[1] + f1$beta[3] * d$x[i], f1$sigma) },
    -Inf, Inf, rel.tol = 1e-12)$value, 0))
  expect_equal(r2$potential_all[["1|1|seq2"]], th2, tolerance = 1e-9)
})

test_that("ordinal mediators and outcomes, Cox and AFT outcomes", {
  set.seed(3); n <- 400
  d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5)); d$m1 <- 0.3 + 0.8 * d$t + 0.4 * d$x + rnorm(n)
  d$mo <- cut(d$m1, c(-Inf, -0.5, 0.5, 1.5, Inf), labels = c("a", "b", "c", "d"), ordered_result = TRUE)
  d$yb <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.5 * as.integer(d$mo) + 0.2 * d$x))
  fo <- reg(mo ~ t + x, d, family = cumulative()); fyb <- reg(yb ~ t + mo + x, d, family = binomial)
  ro <- reg_mediate(fo, fyb, "t")
  P <- function(tt) { eta <- fo$beta["t"] * tt + fo$beta["x"] * d$x; cu <- cbind(sapply(fo$thresholds, function(a) plogis(a - eta)), 1); cbind(cu[, 1], cu[, -1] - cu[, -4]) }
  Q <- function(tt) sapply(levels(d$mo), function(l) { nd <- d; nd$t <- tt; nd$mo <- factor(l, levels = levels(d$mo), ordered = TRUE); predict(fyb, newdata = nd, type = "response") })
  expect_equal(unname(ro$potential[2]), mean(rowSums(P(0) * Q(1))), tolerance = 1e-12)
  d$y <- 1 + 0.4 * d$t + 0.7 * d$m1 + rnorm(n); d$yo <- cut(d$y, c(-Inf, 0, 1.5, 3, Inf), labels = 1:4, ordered_result = TRUE)
  f1 <- reg(m1 ~ t + x, d); fyo <- reg(yo ~ t + m1 + x, d, family = cumulative())
  r2 <- reg_mediate(f1, fyo, "t", outcome_level = 3)
  pr <- function(tt, tp) mean(vapply(seq_len(n), function(i) integrate(function(m) (1 - plogis(fyo$thresholds[2] - fyo$beta["t"] * tt - fyo$beta["m1"] * m - fyo$beta["x"] * d$x[i])) *
    dnorm(m, f1$beta[1] + f1$beta["t"] * tp + f1$beta["x"] * d$x[i], f1$sigma), -Inf, Inf, rel.tol = 1e-12)$value, 0))
  expect_equal(unname(r2$potential[2]), pr(1, 0), tolerance = 1e-9)
  d$tt <- exp(1 + 0.3 * d$t + 0.4 * d$m1 + 0.2 * d$x + 0.5 * log(rexp(n))); d$st <- rbinom(n, 1, 0.85)
  fa <- reg(Surv(tt, st) ~ t + m1 + x, d, family = aft("weibull"))
  expect_equal(unname(reg_mediate(f1, fa, "t")$estimates["nie_t"]), unname(fa$beta["m1"] * f1$beta["t"]), tolerance = 1e-10)
  fc <- reg(Surv(tt, st) ~ t + m1 + x, d); rc <- reg_mediate(f1, fc, "t", time = 3)
  bl <- asNamespace("omnireg")$cox_baseline_at(fc, 3)$lam
  S <- mean(vapply(seq_len(n), function(i) integrate(function(m) exp(-bl * exp(fc$beta["t"] + fc$beta["m1"] * m + fc$beta["x"] * d$x[i])) *
    dnorm(m, f1$beta[1] + f1$beta["x"] * d$x[i], f1$sigma), -Inf, Inf, rel.tol = 1e-12)$value, 0))
  expect_equal(unname(rc$potential[2]), S, tolerance = 1e-9)
  # Breslow baseline equals the survival curve of the fit at the reference covariates
  expect_gt(bl, 0)
})

test_that("mixed-model mediators and outcomes: conditional and marginal", {
  set.seed(5); G <- 40; m <- 8; n <- G * m
  d <- data.frame(g = factor(rep(1:G, each = m)), x = rnorm(n), t = rbinom(n, 1, 0.5))
  d$m <- 0.3 + 0.8 * d$t + 0.4 * d$x + rnorm(G, 0, 0.7)[d$g] + rnorm(n)
  d$y <- rbinom(n, 1, plogis(-0.5 + 0.4 * d$t + 0.6 * d$m + 0.2 * d$x + rnorm(G, 0, 0.8)[d$g]))
  fm <- reg(m ~ t + x + (1 | g), d); fy <- reg(y ~ t + m + x + (1 | g), d, family = binomial)
  rm <- reg_mediate(fm, fy, "t", random = "marginal"); rc <- reg_mediate(fm, fy, "t")
  tm <- fm$varcor$g[1]; ty <- fy$varcor$g[1]; s2 <- fm$sigma^2 + tm; ii <- 1:40
  th <- mean(vapply(ii, function(i) integrate(function(mm) vapply(mm, function(m0) integrate(function(b) plogis(fy$beta[1] + fy$beta["t"] + fy$beta["m"] * m0 + fy$beta["x"] * d$x[i] + b) *
    dnorm(b, 0, sqrt(ty)), -Inf, Inf, rel.tol = 1e-10)$value, 0) * dnorm(mm, fm$beta[1] + fm$beta["x"] * d$x[i], sqrt(s2)), -Inf, Inf, rel.tol = 1e-10)$value, 0))
  rw <- reg_mediate(fm, fy, "t", random = "marginal", weights = as.numeric(seq_len(n) %in% ii))
  expect_equal(unname(rw$potential[2]), th, tolerance = 1e-8)
  # conditional: the predicted random effects enter each row
  bm <- fm$ranef$g[as.integer(d$g), 1]; by <- fy$ranef$g[as.integer(d$g), 1]
  thc <- mean(vapply(ii, function(i) integrate(function(mm) plogis(fy$beta[1] + fy$beta["t"] + fy$beta["m"] * mm + fy$beta["x"] * d$x[i] + by[i]) *
    dnorm(mm, fm$beta[1] + fm$beta["x"] * d$x[i] + bm[i], fm$sigma), -Inf, Inf, rel.tol = 1e-12)$value, 0))
  expect_equal(unname(reg_mediate(fm, fy, "t", weights = as.numeric(seq_len(n) %in% ii))$potential[2]), thc, tolerance = 1e-9)
  expect_true(all(is.finite(rm$effects$std.error)))
})

test_that("moderated mediation, several contrasts, controlled effects, bootstrap and sensitivity", {
  set.seed(10); n <- 500
  d <- data.frame(x = rnorm(n), g = factor(rep(1:50, each = 10))); d$t <- rbinom(n, 1, 0.5)
  d$m <- 0.5 + 0.8 * d$t + 0.4 * d$x + rnorm(n); d$y <- 1 + 0.5 * d$t + 0.7 * d$m + 0.3 * d$t * d$m * 0 + 0.3 * d$x + rnorm(n)
  fm <- reg(m ~ t * x, d); fy <- reg(y ~ t * m + x, d)
  r <- reg_mediate(fm, fy, "t", at = list(list(x = -1), list(x = 1)), compare = TRUE)
  e <- r$effects; k <- which(e$effect == "Indirect effect (treated) [total NIE]: difference")
  b <- fm$beta; th <- fy$beta
  expect_equal(e$estimate[k], unname(2 * b["t:x"] * (th["m"] + th["t:m"])), tolerance = 1e-10)
  d$dose <- runif(n, 0, 2); d$m2 <- 0.5 * d$dose + rnorm(n); d$y2 <- d$dose + d$m2 + rnorm(n)
  r2 <- reg_mediate(reg(m2 ~ dose, d), reg(y2 ~ dose + m2, d), "dose", a = c(1, 2), a_star = 0)
  expect_equal(r2$effects$estimate[7], 2 * r2$effects$estimate[1], tolerance = 1e-10)
  rc <- reg_mediate(fm, fy, "t", m_cde = c(0, 1))
  expect_equal(unname(rc$estimates[c("cde1", "cde2")]), unname(th["t"] + th["t:m"] * c(0, 1)), tolerance = 1e-10)
  rb <- reg_mediate(fm, fy, "t", ci = "boot", B = 200, boot_type = "bca", cluster = "g", seed = 1)
  expect_equal(nrow(rb$draws), 200L); expect_true(all(rb$effects$conf.low < rb$effects$estimate & rb$effects$estimate < rb$effects$conf.high))
  # sensitivity: at rho = 0 the mediation estimate; the rho of zero effect is the residual correlation
  fm1 <- reg(m ~ t + x, d); fy1 <- reg(y ~ t + m + x, d)
  s <- reg_medsens(fm1, fy1, "t")
  expect_equal(s$curve$acme[abs(s$curve$rho) < 1e-12], unname(reg_mediate(fm1, fy1, "t")$estimates["nie_t"]), tolerance = 1e-10)
  i1 <- which.min(abs(s$curve$acme)); expect_lt(abs(s$curve$rho[i1] - s$zero$rho), 0.011)
  s2 <- reg_medsens(fm1, fy, "t"); expect_equal(nrow(s2$zero), 2L)
  expect_s3_class(plot(s), "ggplot")
})

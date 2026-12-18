tmb_ok <- function() requireNamespace("glmmTMB", quietly = TRUE)

fam_data <- function(n = 600, seed = 21) {
  set.seed(seed)
  g <- factor(sample(30, n, TRUE)); x <- rnorm(n); b <- rnorm(30, 0, 0.4)
  mu <- exp(0.7 + 0.4 * x + b[g])
  rtw <- function(mu, phi, p) { lam <- mu^(2 - p) / (phi * (2 - p)); N <- rpois(length(mu), lam)
    vapply(seq_along(mu), function(i) sum(rgamma(N[i], (2 - p) / (p - 1), scale = phi * (p - 1) * mu[i]^(p - 1))), 0) }
  pos <- function(r) { y <- r(); while (any(y == 0)) { i <- y == 0; y[i] <- r()[i] }; y }
  d <- data.frame(x, g,
    ynb = rnbinom(n, size = 1.5, mu = mu),
    ypos = pos(function() rnbinom(n, size = 2, mu = mu)),
    yh = { y <- rnbinom(n, size = 2, mu = mu); y[runif(n) < 0.3] <- 0; y },
    yt = 1 + 0.5 * x + b[g] + 0.8 * rt(n, 4),
    yln = rlnorm(n, 0.5 + 0.3 * x + b[g], 0.4),
    ygl = rnorm(n, exp(1 + 0.2 * x + 0.3 * b[g]), 0.5),
    ytw = rtw(mu, 1.2, 1.6),
    yob = { p <- plogis(0.3 + 0.5 * x + b[g]); u <- runif(n); y <- rbeta(n, p * 5, (1 - p) * 5); y[u < 0.1] <- 0; y[u > 0.92] <- 1; y },
    yzig = { y <- rgamma(n, 2, 2 / mu); y[runif(n) < 0.25] <- 0; y },
    yzgp = { y <- rpois(n, mu); y[runif(n) < 0.2] <- 0; y },
    s = rbinom(n, 10, plogis(rbeta(n, 2, 2) * 2 - 1 + 0.3 * x + b[g])))
  d$f <- 10 - d$s
  d
}

test_that("new families match glmmTMB's log-likelihood and estimates", {
  skip_if_not(tmb_ok())
  d <- fam_data()
  T <- asNamespace("glmmTMB")
  cases <- list(
    list(ynb ~ x + (1 | g), nbinom1(), T$nbinom1(), list()),
    list(ynb ~ x + (1 | g), nbinom12(), T$nbinom12(), list()),
    list(ynb ~ x + (1 | g), genpois(), T$genpois(), list()),
    list(cbind(s, f) ~ x + (1 | g), betabinomial(), T$betabinomial(), list()),
    list(yt ~ x + (1 | g), t_family(), T$t_family(), list()),
    list(yln ~ x + (1 | g), lognormal(), T$lognormal(), list()),
    list(ygl ~ x + (1 | g), gaussian("log"), gaussian("log"), list()),
    list(ypos ~ x + (1 | g), truncated_poisson(), T$truncated_poisson(), list()),
    list(ypos ~ x + (1 | g), truncated_nbinom1(), T$truncated_nbinom1(), list()),
    list(ypos ~ x + (1 | g), truncated_genpois(), T$truncated_genpois(), list()),
    list(yh ~ x + (1 | g), truncated_nbinom2(), T$truncated_nbinom2(), list(ziformula = ~ x)),
    list(ytw ~ x + (1 | g), tweedie(), T$tweedie(), list()),
    list(yob ~ x + (1 | g), ordbeta(), T$ordbeta(), list()),
    list(yzig ~ x + (1 | g), Gamma("log"), T$ziGamma("log"), list(ziformula = ~ 1)),
    list(yzgp ~ x + (1 | g), genpois(), T$genpois(), list(ziformula = ~ 1)),
    list(ynb ~ x + (1 | g), nbinom1(), T$nbinom1(), list(dispformula = ~ x)))
  if (requireNamespace("gsl", quietly = TRUE)) cases <- c(cases, list(list(ynb ~ x + (1 | g), bell(), T$bell(), list())))
  for (cs in cases) {
    m1 <- do.call(reg, c(list(cs[[1]], d, family = cs[[2]]), cs[[4]]))
    m2 <- suppressWarnings(do.call(glmmTMB::glmmTMB, c(list(cs[[1]], d, family = cs[[3]]), cs[[4]])))
    lab <- paste(cs[[2]]$family, cs[[2]]$link)
    expect_lt(abs(m1$logLik - as.numeric(logLik(m2))), 1e-4, label = lab)
    expect_equal(unname(m1$beta), unname(glmmTMB::fixef(m2)$cond), tolerance = 1e-3, label = lab)
    fp <- T$family_params(m2)          # glmmTMB reports t df, Tweedie power, skew-normal shape and ordbeta cutpoints
    if (!is.null(m1$family_params) && length(fp)) expect_equal(unname(m1$family_params$estimate), unname(fp), tolerance = 1e-3, label = lab)
  }
})

test_that("COM-Poisson, truncated COM-Poisson and skew-normal agree with likelihoods coded in R", {
  set.seed(4); n <- 150; x <- rnorm(n)
  d <- data.frame(x, yc = rpois(n, exp(1 + 0.4 * x)), yr = 1 + 0.5 * x + 0.6 * (abs(rnorm(n)) * 0.8 + 0.6 * rnorm(n)))
  d$yp <- pmax(d$yc, 1)
  lfac <- lgamma(0:400 + 1)
  cmp_ll <- function(y, mu, nu, trunc = FALSE) {
    vapply(seq_along(y), function(i) {
      lz <- function(lx) { v <- (0:400) * lx - nu * lfac; m <- max(v); m + log(sum(exp(v - m))) }
      mean_k <- function(lx) { v <- (0:400) * lx - nu * lfac; w <- exp(v - max(v)); sum((0:400) * w) / sum(w) }
      lx <- uniroot(function(z) mean_k(z) - mu[i], c(-30, 30), tol = 1e-13)$root
      l <- y[i] * lx - nu * lfac[y[i] + 1] - lz(lx)
      if (trunc) l - log1p(-exp(-lz(lx))) else l }, 0)
  }
  m <- reg(yc ~ x, d, family = compois())
  expect_equal(m$logLik, sum(cmp_ll(d$yc, m$fitted, exp(-m$disp_coef))), tolerance = 1e-8)
  f <- function(p) -sum(cmp_ll(d$yc, exp(p[1] + p[2] * d$x), exp(-p[3])))
  o <- optim(c(m$beta, m$disp_coef), f, control = list(reltol = 1e-12))
  expect_gt(-o$value - m$logLik, -1e-8); expect_lt(-o$value - m$logLik, 1e-5)
  mt <- reg(yp ~ x, d, family = truncated_compois())
  expect_equal(mt$logLik, sum(cmp_ll(d$yp, exp(mt$eta), exp(-mt$disp_coef), TRUE)), tolerance = 1e-8)
  sn_ll <- function(y, mu, sd, a) { de <- a / sqrt(1 + a^2); om <- sd / sqrt(1 - 2 * de^2 / pi); xi <- mu - om * de * sqrt(2 / pi)
    z <- (y - xi) / om; log(2) - log(om) + dnorm(z, log = TRUE) + pnorm(a * z, log.p = TRUE) }
  ms <- reg(yr ~ x, d, family = skewnormal())
  expect_equal(ms$logLik, sum(sn_ll(d$yr, ms$fitted, exp(ms$disp_coef), ms$family_params$raw)), tolerance = 1e-8)
  os <- optim(c(ms$beta, ms$disp_coef, ms$family_params$raw), function(p) -sum(sn_ll(d$yr, p[1] + p[2] * d$x, exp(p[3]), p[4])),
              control = list(reltol = 1e-12))
  expect_lt(-os$value - ms$logLik, 1e-5)
})

test_that("gradients of every new family match finite differences (Richardson)", {
  set.seed(3)
  n <- 300; g <- factor(sample(20, n, TRUE)); x <- rnorm(n); b <- rnorm(20, 0, 0.4); mu <- exp(0.7 + 0.4 * x + b[g])
  d <- data.frame(x, g, yc = rnbinom(n, size = 2, mu = mu), yp = pmax(rnbinom(n, size = 2, mu = mu), 1),
    yr = 1 + 0.5 * x + b[g] + rt(n, 5), ypos = rgamma(n, 2, 2 / mu), yob = { y <- rbeta(n, 2, 3); y[1:25] <- 0; y[26:40] <- 1; y },
    ytw = { y <- rgamma(n, 1, 1 / mu); y[runif(n) < 0.2] <- 0; y }, s = rbinom(n, 8, 0.4))
  d$f <- 8 - d$s
  cases <- list(list(yc ~ x + (1 | g), nbinom1()), list(yc ~ x + (1 | g), genpois()), list(cbind(s, f) ~ x + (1 | g), betabinomial()),
    list(yr ~ x + (1 | g), t_family()), list(ypos ~ x + (1 | g), lognormal()), list(ypos ~ x + (1 | g), gaussian("log")),
    list(ypos ~ x + (1 | g), Gamma("inverse")), list(yc ~ x + (1 | g), poisson("sqrt")), list(yp ~ x + (1 | g), truncated_poisson()),
    list(yp ~ x + (1 | g), truncated_nbinom2()), list(yp ~ x + (1 | g), truncated_nbinom1()), list(yp ~ x + (1 | g), truncated_genpois()),
    list(yc ~ x + (1 | g), compois()), list(yp ~ x + (1 | g), truncated_compois()), list(ytw ~ x + (1 | g), tweedie()),
    list(yr ~ x + (1 | g), skewnormal()), list(yob ~ x + (1 | g), ordbeta()), list(yc ~ x + (1 | g), nbinom12()), list(yc ~ x + (1 | g), bell()),
    list(yc ~ x + (1 | g), truncated_nbinom2(), ~ x), list(yc ~ x + (1 | g), nbinom1(), ~ 1), list(ytw ~ x + (1 | g), Gamma(), ~ 1),
    list(ytw ~ x + (1 | g), lognormal(), ~ x))
  for (cs in cases) {
    e <- omnireg:::fit_model(cs[[1]], d, cs[[2]], FALSE, NULL, NULL, NULL, NULL, "none", 1L, NULL, list(), "auto", NULL, quote(reg()),
                             environment(), devFunOnly = TRUE, ziformula = if (length(cs) > 2) cs[[3]] else ~0)
    par <- e$par0; nth <- length(e$theta0); par[seq_len(nth)] <- par[seq_len(nth)] * 0.8 + 0.1; par[-seq_len(nth)] <- par[-seq_len(nth)] + 0.05
    D <- function(i, h) { a <- bb <- par; a[i] <- a[i] + h; bb[i] <- bb[i] - h
      (omnireg:::engine_dev(e$ptr, a) - omnireg:::engine_dev(e$ptr, bb)) / (2 * h) }
    gn <- vapply(seq_along(par), function(i) (4 * D(i, 1e-3) - D(i, 2e-3)) / 3, 0)
    ga <- omnireg:::engine_grad(e$ptr, par)
    expect_lt(max(abs(ga - gn) / pmax(1, abs(gn))), 2e-6, label = paste(cs[[2]]$family, cs[[2]]$link))
  }
})

test_that("hurdle and truncated moments are exact; predictions and simulations are consistent", {
  d <- fam_data(400, 8)
  m <- reg(yh ~ x + (1 | g), d, family = truncated_nbinom2(), ziformula = ~ x)
  i <- 5; mu_i <- exp(m$eta[i]); k <- exp(m$disp_coef); pz <- m$zprob[i]
  yy <- 0:3000; p <- dnbinom(yy, size = k, mu = mu_i); pt <- p / (1 - p[1]); pt[1] <- 0
  ph <- (1 - pz) * pt; ph[1] <- pz; E <- sum(yy * ph); V <- sum(yy^2 * ph) - E^2
  expect_equal(unname(m$fitted[i]), E, tolerance = 1e-10)
  expect_equal(unname((m$y[i] - m$fitted[i])^2 / residuals(m, "pearson")[i]^2), V, tolerance = 1e-8)
  expect_equal(unname(predict(m, type = "conditional")[i]), sum(yy * pt), tolerance = 1e-10)
  nd <- data.frame(x = c(-1, 0, 1), g = factor(c(1, 2, 99), levels = c(levels(d$g), "99")))
  expect_equal(predict(m, nd, type = "response", re.form = NA)[2], unname(predict(m, data.frame(x = 0, g = factor(2)), type = "response", re.form = NA)))
  s <- simulate(m, 200, seed = 1)
  expect_lt(abs(mean(as.matrix(s) == 0) - mean(m$zprob)), 0.03)
  mo <- reg(yob ~ x + (1 | g), d, family = ordbeta())
  so <- simulate(mo, 100, seed = 2)
  expect_lt(abs(mean(as.matrix(so)) - mean(predict(mo, type = "response"))), 0.01)
  mt <- reg(yt ~ x + (1 | g), d, family = t_family())
  expect_output(print(summary(mt)), "df:")
  expect_true(is.finite(reg_r2(mt)$R2_marginal))
})

test_that("deviance residuals: glm and glmmTMB where defined, the saturated likelihood otherwise", {
  set.seed(11); n <- 150; d <- data.frame(x = rnorm(n), g = factor(sample(10, n, TRUE)))
  eta <- 0.5 + 0.4 * d$x + rnorm(10, 0, 0.3)[d$g]
  d$cnt <- rnbinom(n, mu = exp(eta), size = 2); d$cnt[1:3] <- 0; d$tc <- pmax(d$cnt, 1)
  d$pr <- pmin(pmax(plogis(eta + rnorm(n, 0, 0.5)), 0.01), 0.99); d$pos <- exp(eta + rnorm(n, 0, 0.4)); d$cont <- eta + rt(n, 4) * 0.5
  g1 <- glm(cnt ~ x, poisson, d); expect_equal(unname(residuals(reg(cnt ~ x, d, family = poisson()), type = "deviance")), unname(residuals(g1, "deviance")), tolerance = 1e-6)
  g2 <- glm(pos ~ x, Gamma(link = "log"), d)
  o2 <- reg(pos ~ x, d, family = Gamma(link = "log"))
  # likelihood-scaled: glm's unscaled Gamma deviance residuals times the square root of the estimated shape
  expect_equal(unname(residuals(o2, type = "deviance")), unname(residuals(g2, "deviance")) * sqrt(o2$dispersion[["estimate"]]), tolerance = 1e-5)
  skip_if_not_installed("glmmTMB")
  m <- suppressWarnings(glmmTMB::glmmTMB(cnt ~ x + (1 | g), d, family = glmmTMB::nbinom2()))
  expect_equal(unname(residuals(reg(cnt ~ x + (1 | g), d, family = nbinom2()), type = "deviance")), unname(residuals(m, type = "deviance")), tolerance = 1e-4)
  # families without a closed-form saturated mean: each observation's log-likelihood maximized over its mean
  for (cs in list(list(cnt ~ x + (1 | g), nbinom1()), list(tc ~ x, truncated_nbinom2()), list(pr ~ x + (1 | g), beta_family()),
                  list(cont ~ x, t_family()), list(pos ~ x, lognormal()))) {
    o <- reg(cs[[1]], d, family = cs[[2]]); r <- residuals(o, type = "deviance")
    ptr <- omnireg:::engine_ptr(o); et <- o$eta; lf <- omnireg:::engine_family_derivs(ptr, et)[, 1]
    ref <- vapply(1:15, function(i) { f <- function(e) { v <- et; v[i] <- e; omnireg:::engine_family_derivs(ptr, v)[i, 1] }
      lo <- if (o$family$link %in% c("log", "logit")) -40 else et[i] - 50
      l <- max(optimize(f, c(lo, et[i] + 20), maximum = TRUE, tol = 1e-12)$objective, f(et[i]))
      sign(o$y[i] - fitted(o)[i]) * sqrt(max(2 * (l - lf[i]), 0)) }, 0)
    expect_equal(unname(r[1:15]), unname(ref), tolerance = 1e-6)
  }
})

# Interval-censored proportional hazards (ic_cox): against icenReg, coxph and brute-force maximization of the
# same likelihood (exact, left, right and interval-censored times; left truncation; strata; weights; frailty)

ns <- asNamespace("omnireg")

# brute-force likelihood over (beta, log masses) on the solver layout a fit reports
brute_ll <- function(fit, X, theta, sigma = 0, cl = NULL, nc = 0L, nAGQ = 9L) {
  I <- fit$iccox$index; n <- nrow(X); p <- ncol(X)
  gh <- ns$gh_normal(nAGQ)
  w <- if (is.null(fit$weights)) rep(1, n) else fit$weights
  lam <- numeric(I$K); free <- which(!I$bs[-1]); lam[free] <- exp(theta[p + seq_along(free)])
  ns$ic_ll_cpp(X, rep(0, n), w, I$xlo, I$xhi, I$elo, I$ehi, I$ty, I$K, I$bs, theta[seq_len(p)], lam,
               if (is.null(cl)) rep(-1L, n) else cl, nc, sigma, gh$z / sqrt(2), gh$w * sqrt(pi))
}

test_that("exact and right-censored times give the Cox (Breslow) estimate", {
  set.seed(3); n <- 400; x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.4)
  tt <- rexp(n, exp(0.6 * x1 - 0.5 * x2)); cc <- rexp(n, 0.4)
  d <- data.frame(t = pmin(tt, cc), s = as.integer(tt <= cc), x1 = x1, x2 = x2)
  f <- reg(Surv(t, s) ~ x1 + x2, d, family = ic_cox())
  m <- survival::coxph(survival::Surv(t, s) ~ x1 + x2, d, ties = "breslow", control = survival::coxph.control(timefix = FALSE))
  expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-8)
  expect_equal(f$logLik - f$iccox$loglik0, diff(m$loglik), tolerance = 1e-8)
  # the profile likelihood is the partial likelihood up to a constant, so the profile standard errors are Cox's
  expect_equal(unname(sqrt(diag(f$vcov))), unname(sqrt(diag(vcov(m)))), tolerance = 2e-3)
  # tied event times: Breslow ties
  d$t <- round(d$t, 1) + 0.1
  f2 <- reg(Surv(t, s) ~ x1 + x2, d, family = utils::modifyList(ic_cox(), list(vcov = "none")))
  m2 <- survival::coxph(survival::Surv(t, s) ~ x1 + x2, d, ties = "breslow", control = survival::coxph.control(timefix = FALSE))
  expect_equal(unname(f2$beta), unname(coef(m2)), tolerance = 1e-8)
})

test_that("interval-censored data match icenReg at larger n with continuous inspection times", {
  skip_if_not_installed("icenReg")
  set.seed(4); n <- 3000; x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.5)
  T <- rweibull(n, 1.5, exp(-(0.5 * x1 - 0.7 * x2) / 1.5))
  d <- data.frame(L = T * runif(n, 0.5, 1), R = T * runif(n, 1, 1.5), x1 = x1, x2 = x2)
  d$R[sample(n, 300)] <- Inf
  f <- reg(Surv(L, R, type = "interval2") ~ x1 + x2, d, family = utils::modifyList(ic_cox(), list(vcov = "none")))
  m <- icenReg::ic_sp(cbind(L, R) ~ x1 + x2, data = d, model = "ph", bs_samples = 0)
  expect_true(f$logLik >= m$llk - 1e-9)
  expect_equal(f$logLik, m$llk, tolerance = 1e-9)
  expect_equal(unname(f$beta), unname(m$coefficients), tolerance = 1e-5)
  expect_equal(f$convergence, 0L)
})

test_that("left truncation, strata, weights and mixed censoring maximize the likelihood", {
  set.seed(5); n <- 60; x <- rnorm(n); s <- rbinom(n, 1, 0.5); wts <- sample(1:3, n, TRUE)
  T <- rexp(n, exp(0.6 * x)); E <- runif(n, 0, 0.3); keep <- T > E
  T <- T[keep]; E <- E[keep]; x <- x[keep]; s <- s[keep]; wts <- wts[keep]; n <- length(T)
  L <- pmax(E, floor(T * 4) / 4); R <- ifelse(runif(n) < 0.3, Inf, floor(T * 4) / 4 + 0.25)
  L[R == Inf] <- pmax(E[R == Inf], pmin(T[R == Inf], 0.5)); ex <- runif(n) < 0.2 & is.finite(R); L[ex] <- R[ex] <- T[ex]
  d <- data.frame(L = L, R = R, x = x, s = s, E = E, w = wts)
  f <- reg(Surv(L, R, type = "interval2") ~ x + strata(s), d, family = ic_cox(entry = ~ E), weights = w)
  X <- matrix(d$x); I <- f$iccox$index; nfree <- sum(!I$bs[-1])
  nll <- function(th) -brute_ll(f, X, th)
  st <- c(0, rep(log(0.1), nfree))
  best <- NULL
  for (r in 1:3) { o <- stats::optim(st, nll, method = "BFGS", control = list(maxit = 20000, reltol = 1e-15)); if (is.null(best) || o$value < best$value) best <- o; st <- o$par }
  expect_true(f$logLik >= -best$value - 1e-9)
  expect_equal(f$logLik, -best$value, tolerance = 1e-7)
  expect_equal(unname(f$beta), best$par[1], tolerance = 1e-4)
  # the reported likelihood is the likelihood at the reported masses
  lam <- I$mass; th <- c(f$beta, log(pmax(lam[!I$bs[-1]], 1e-300)))
  expect_equal(brute_ll(f, X, th), f$logLik, tolerance = 1e-10)
})

test_that("masses that only raise the likelihood are infinite: the survival function drops to zero", {
  # the last observation interval of the latest subject is (2, 3]: no one is known to survive past 2
  d <- data.frame(L = c(0, 1, 1, 2, 0.5, 1.5), R = c(1, 2, Inf, 3, 2.5, Inf), x = c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2))
  d$R[3] <- 1.8
  f <- reg(Surv(L, R, type = "interval2") ~ x, d, family = utils::modifyList(ic_cox(), list(vcov = "none")))
  b <- f$iccox$baseline
  expect_true(is.finite(f$logLik))
  expect_equal(tail(b$surv, 1), 0)
  expect_true(any(is.infinite(b$mass)))
})

test_that("a normal random intercept maximizes the adaptive-quadrature likelihood", {
  set.seed(7); G <- 25; m <- 4; n <- G * m; g <- rep(1:G, each = m); b <- rnorm(G, 0, 0.8); x <- rnorm(n)
  T <- rexp(n, exp(0.5 * x + b[g])); L <- floor(T * 3) / 3; R <- L + 1/3; cens <- runif(n) < 0.2; R[cens] <- Inf; L[cens] <- pmin(T[cens], 0.4)
  d <- data.frame(L = L, R = R, x = x, g = factor(g))
  f <- reg(Surv(L, R, type = "interval2") ~ x + (1 | g), d, family = ic_cox())
  X <- matrix(x); I <- f$iccox$index; nfree <- sum(!I$bs[-1])
  nll <- function(th) -brute_ll(f, X, th[-2], sigma = exp(th[2]), cl = I$cl, nc = I$nc)
  o <- stats::optim(c(0, log(0.5), rep(log(0.1), nfree)), nll, method = "BFGS", control = list(maxit = 50000, reltol = 1e-15))
  expect_true(f$logLik >= -o$value - 1e-8)
  expect_equal(unname(f$beta), o$par[1], tolerance = 1e-4)
  expect_equal(f$iccox$frailty_sd, exp(o$par[2]), tolerance = 1e-4)
  expect_true(all(is.finite(sqrt(diag(f$vcov)))))
  expect_equal(nrow(f$ranef$g), G)
})

test_that("the Surv constructors and cox() dispatch reach the interval-censored model", {
  set.seed(8); n <- 200; x <- rnorm(n); T <- rexp(n, exp(0.5 * x)); C <- runif(n, 0.2, 2)
  d <- data.frame(t = pmin(T, C), lc = as.integer(T > C), x = x)
  # left-censored data: event observed (status 1) or only known to have happened before t (status 0)
  fl <- reg(Surv(t, 1 - lc, type = "left") ~ x, d, family = cox())
  expect_identical(fl$type, "ic_cox")
  d2 <- data.frame(L = ifelse(d$lc == 1, -Inf, d$t), R = d$t, x = x)
  f2 <- reg(Surv(L, R, type = "interval2") ~ x, d2, family = ic_cox())
  expect_equal(fl$beta, f2$beta, tolerance = 1e-10)
  expect_equal(fl$logLik, f2$logLik, tolerance = 1e-10)
  # interval2 coding of open ends as in survival::Surv
  s <- Surv(c(1, NA, 2, -Inf), c(2, 3, Inf, 4), type = "interval2")
  expect_equal(unname(unclass(s)[, 3]), c(3, 2, 0, 2))
})

test_that("bootstrap standard errors run over subjects and clusters", {
  set.seed(9); n <- 120; x <- rnorm(n); T <- rexp(n, exp(0.5 * x)); L <- floor(T * 4) / 4; R <- L + 0.25
  d <- data.frame(L = L, R = R, x = x)
  f <- reg(Surv(L, R, type = "interval2") ~ x, d, family = ic_cox(vcov = "boot", B = 20))
  expect_true(is.finite(f$vcov[1, 1]) && f$vcov[1, 1] > 0)
})

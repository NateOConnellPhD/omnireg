# Fast checks from the validation suite (tools/validation): invariances, conventions shared with lm / glm / lme4,
# edge cases that must stop with a reason, and the covariance formulas written out from their papers.

test_that("zero weights equal dropped rows; frequency weights equal duplicated rows", {
  set.seed(1); d <- data.frame(g = factor(rep(1:10, each = 6)), x = rnorm(60)); d$y <- 1 + d$x + rnorm(10)[d$g] + rnorm(60)
  w <- rep(1, 60); w[c(3, 17, 40)] <- 0
  a <- reg(y ~ x + (1 | g), d, weights = w); b <- reg(y ~ x + (1 | g), d[w > 0, ])
  expect_equal(a$beta, b$beta, tolerance = 1e-10); expect_equal(a$sigma, b$sigma, tolerance = 1e-10)
  expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-10)
  d$k <- rpois(60, 2); fw <- sample(1:3, 60, TRUE)
  a <- reg(k ~ x, d, family = poisson(), weights = fw); b <- reg(k ~ x, d[rep(seq_len(60), fw), ], family = poisson())
  expect_equal(a$beta, b$beta, tolerance = 1e-10); expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-10)
})

test_that("nbinom2(theta = ) holds theta fixed: equal to glm with the same family object; theta -> Inf gives Poisson", {
  set.seed(2); d <- data.frame(x = rnorm(200)); d$y <- rnbinom(200, mu = exp(1 + 0.5 * d$x), size = 2)
  for (th in c(0.5, 2, 10)) {
    a <- reg(y ~ x, d, family = nbinom2(theta = th)); b <- glm(y ~ x, nbinom2(theta = th), d, control = glm.control(epsilon = 1e-12))
    expect_equal(unname(a$beta), unname(coef(b)), tolerance = 1e-7)
    expect_equal(as.numeric(logLik(a)), sum(dnbinom(d$y, size = th, mu = fitted(b), log = TRUE)), tolerance = 1e-9)
    expect_equal(deviance(b), sum(nbinom2(theta = th)$dev.resids(d$y, fitted(b), 1)), tolerance = 1e-12)
  }
  expect_equal(reg(y ~ x, d, family = nbinom2(theta = 1e8))$beta, reg(y ~ x, d, family = poisson())$beta, tolerance = 1e-6)
  expect_error(nbinom2(theta = -1), "positive")
  expect_error(reg(y ~ x, d, family = nbinom2(theta = 2), dispformula = ~ x), "dispformula")
})

test_that("penalized negative binomial fits take nbinom2(theta = ) and agree with glmnet on the same family", {
  skip_if_not_installed("glmnet")
  set.seed(14); n <- 300; p <- 8; x <- matrix(rnorm(n * p), n); y <- rnbinom(n, mu = exp(0.3 + drop(x[, 1:3] %*% c(0.5, -0.4, 0.3))), size = 2)
  fam <- nbinom2(theta = 2)
  g <- glmnet::glmnet(x, y, family = fam, control = list(thresh = 1e-16, maxit = 1e8, epsnr = 1e-14, mxitnr = 1000))   # glmnet's IRLS tightened
  r <- omnireg:::pen_run(x, y, rep(1, n), rep(0, n), omnireg:::pen_settings(p, omnireg:::pen_family_codes(fam), thresh = 1e-16, maxit = 1e8), lambda = g$lambda)
  B <- matrix(0, p, length(r$lambda)); if (length(r$beta_x)) B[cbind(r$beta_i + 1, rep(seq_along(r$lambda), diff(r$beta_p)))] <- r$beta_x
  G <- as.matrix(rbind(g$a0, g$beta)); expect_lt(max(abs(rbind(r$a0, B) - G)) / max(abs(G)), 1e-6)
  expect_error(reg(y ~ ., data.frame(y, x), family = nbinom2(), penalty = lasso()), "nbinom2\\(theta")
})

test_that("separated data warn; Firth matches the inverse-information convention", {
  set.seed(3); x <- c(rnorm(20, -2), rnorm(20, 2)); d <- data.frame(x, y = as.numeric(x > 0))
  expect_warning(reg(y ~ x, d, family = binomial()), "separated")
  f <- reg(y ~ x, d, family = binomial(), penalty = "firth")
  X <- cbind(1, x); p <- plogis(drop(X %*% f$beta))
  # modified score zero at the estimate, covariance (X'WX)^{-1} at the estimate (Heinze & Schemper 2002)
  h <- rowSums((X %*% solve(crossprod(X * sqrt(p * (1 - p))))) * X) * p * (1 - p)
  expect_lt(max(abs(crossprod(X, d$y - p + h * (0.5 - p)))), 1e-8)
  expect_equal(unname(vcov(f)), unname(solve(crossprod(X * sqrt(p * (1 - p))))), tolerance = 1e-8)
})

test_that("random effects the data cannot identify stop with a reason", {
  set.seed(4); g <- rep(1:20, each = 5); d <- data.frame(x = rnorm(100), g = factor(g), gf = factor(g), obs = factor(1:100))
  d$y <- d$x + rnorm(20)[g] + rnorm(100)
  expect_error(reg(y ~ x + (1 | obs), d), "single observation")
  expect_error(reg(y ~ gf + (1 | g), d), "span of the fixed effects")
  expect_s3_class(reg(rpois(100, 2) ~ x + (1 | obs), d, family = poisson()), "regfit")
})

test_that("design conventions: aliased NA, infinite values, constants in formulas, na.action", {
  set.seed(5); d <- data.frame(x = rnorm(40)); d$x2 <- 2 * d$x; d$y <- 1 + d$x + rnorm(40)
  a <- suppressMessages(reg(y ~ x + x2, d)); b <- lm(y ~ x + x2, d)
  expect_identical(is.na(coef(a)), is.na(coef(b))); expect_equal(coef(a)[1:2], coef(b)[1:2], tolerance = 1e-10)
  d2 <- d; d2$y[2] <- Inf; expect_error(reg(y ~ x, d2), "infinite")
  d2 <- d; d2$x[2] <- -Inf; expect_error(reg(y ~ x, d2), "infinite")
  d$t <- seq(0, 1, length.out = 40)
  expect_equal(unname(coef(reg(y ~ sin(2 * pi * t), d))), unname(coef(lm(y ~ sin(2 * pi * t), d))), tolerance = 1e-10)
  d2 <- d; d2$x[c(3, 9)] <- NA
  e <- reg(y ~ x, d2, na.action = na.exclude); l <- lm(y ~ x, d2, na.action = na.exclude)
  expect_equal(residuals(e), residuals(l), tolerance = 1e-10); expect_equal(fitted(e), fitted(l), tolerance = 1e-10)
  expect_length(residuals(reg(y ~ x, d2)), 38)
  expect_error(reg(y ~ x, d2, na.action = na.fail), "na.fail")
  expect_error(reg(y ~ x, data.frame(x = c(1, 3, 4), y = c(2, 4, 5))), "exactly")      # exact fit: an error, not a crash
})

test_that("residual and fitted conventions follow glm and lme4", {
  cb <- data.frame(k = c(2, 5, 1, 7, 3, 4), n = c(10, 12, 9, 15, 11, 10), x = c(-1, 0, -2, 1, 0.5, 0.2))
  a <- reg(cbind(k, n - k) ~ x, cb, family = binomial()); b <- glm(cbind(k, n - k) ~ x, binomial, cb, control = glm.control(epsilon = 1e-14))
  expect_equal(as.vector(fitted(a)), as.vector(fitted(b)), tolerance = 1e-10)
  for (tp in c("response", "pearson", "deviance", "working")) expect_equal(as.vector(residuals(a, tp)), as.vector(residuals(b, tp)), tolerance = 1e-8)
  set.seed(6); d <- data.frame(x = rnorm(30)); d$y <- d$x + rnorm(30); f <- reg(y ~ x, d)
  expect_equal(residuals(f, "pearson"), residuals(f), tolerance = 1e-12)                 # not divided by sigma
  expect_equal(residuals(f, "normalized"), residuals(f) / sigma(f), tolerance = 1e-12)
  expect_identical(VarCorr(f), list()); expect_identical(ranef(f), list())
})

test_that("lm intervals use t quantiles on the residual df", {
  set.seed(7); d <- data.frame(x = rnorm(15)); d$y <- d$x + rnorm(15); nd <- data.frame(x = c(-1, 0, 2))
  a <- as.matrix(predict(reg(y ~ x, d), nd, interval = "prediction"))[, 1:3]; b <- predict(lm(y ~ x, d), nd, interval = "prediction")
  expect_equal(unname(a), unname(b), tolerance = 1e-10)
})

test_that("Poisson log-likelihood keeps its digits for large counts", {
  set.seed(8); d <- data.frame(x = rnorm(300)); d$y <- rpois(300, exp(12 + 0.5 * d$x))
  f <- reg(y ~ x, d, family = poisson())
  expect_equal(as.numeric(logLik(f)), sum(dpois(d$y, fitted(f), log = TRUE)), tolerance = 1e-12)
})

test_that("cluster-robust CR3 and CR2 equal their published formulas", {
  set.seed(9); G <- 15; d <- data.frame(cl = rep(1:G, times = sample(3:6, G, TRUE))); n <- nrow(d)
  d$x <- rnorm(n) + rnorm(G)[d$cl]; d$y <- 1 + d$x + rnorm(G)[d$cl] + rnorm(n); d$yb <- rbinom(n, 1, plogis(d$x))
  ids <- split(seq_len(n), d$cl); msq <- function(B, p) { e <- eigen((B + t(B)) / 2, symmetric = TRUE); e$vectors %*% diag(e$values^p, length(e$values)) %*% t(e$vectors) }
  bm <- function(Xt, et, pw) { B <- solve(crossprod(Xt)); M <- Reduce(`+`, lapply(ids, function(i) { Xi <- Xt[i, , drop = FALSE]
    u <- t(Xi) %*% msq(diag(length(i)) - Xi %*% B %*% t(Xi), pw) %*% et[i]; u %*% t(u) })); B %*% M %*% B }
  f <- reg(y ~ x, d); X <- cbind(1, d$x); e <- d$y - drop(X %*% f$beta)
  expect_equal(as.vector(vcov(f, "CR2", cluster = d$cl)), as.vector(bm(X, e, -0.5)), tolerance = 1e-8)        # Bell & McCaffrey
  expect_equal(as.vector(vcov(f, "CR3", cluster = d$cl)), as.vector(bm(X, e, -1)), tolerance = 1e-8)
  g <- reg(yb ~ x, d, family = binomial()); p <- plogis(drop(X %*% g$beta)); v <- p * (1 - p)
  expect_equal(as.vector(vcov(g, "CR3", cluster = d$cl)), as.vector(bm(X * sqrt(v), (d$yb - p) / sqrt(v), -1)), tolerance = 1e-7)
})

test_that("multi-df Satterthwaite F does not depend on how the hypothesis is written", {
  set.seed(10); d <- data.frame(g = factor(rep(1:12, each = 6)), t = rep(0:5, 12)); d$a <- factor(as.integer(d$g) %% 3)
  d$y <- 1 + 0.3 * d$t + rnorm(12)[d$g] + rnorm(72)
  f <- reg(y ~ t * a + (1 | g), d); ns <- asNamespace("omnireg")
  L <- rbind(c(0, 0, 1, 0, 0, 0), c(0, 0, 0, 1, 0, 0)); T <- matrix(c(2, 1, -1, 3), 2)
  r1 <- ns$satt_F(f, L); r2 <- ns$satt_F(f, T %*% L)
  expect_equal(r1$F, r2$F, tolerance = 1e-10); expect_equal(r1$dendf, r2$dendf, tolerance = 1e-10)
})

test_that("singular fits are flagged and LRTs for a variance use the chi-bar-square mixture", {
  set.seed(11); g <- rep(1:20, each = 6); d <- data.frame(x = rnorm(120), g = factor(g))
  d$x <- d$x - ave(d$x, g); e <- rnorm(120); d$y <- 1 + d$x + e - ave(e, g)      # no between-group variation at all
  f <- reg(y ~ x + (1 | g), d)
  expect_true(reg_singular(f)); expect_match(attr(reg_singular(f), "detail"), "zero")
  d$y <- 1 + d$x + rnorm(20)[g] + rnorm(120)
  f0 <- reg(y ~ x + (1 | g), d, REML = FALSE); f1 <- reg(y ~ x + (1 + x | g), d, REML = FALSE)
  a <- anova(f0, f1); lr <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))
  p_mix <- 0.5 * pchisq(lr, 1, lower.tail = FALSE) + 0.5 * pchisq(lr, 2, lower.tail = FALSE)
  pcol <- grep("^p", names(a))[1]
  expect_equal(a[[pcol]][2], p_mix, tolerance = 1e-8)
})

test_that("conditional variances of the random effects match the closed form for a random intercept", {
  set.seed(12); g <- rep(1:8, times = 3:10); d <- data.frame(g = factor(g), y = rnorm(length(g)) + rnorm(8)[g])
  f <- reg(y ~ 1 + (1 | g), d); pv <- attr(ranef(f, condVar = TRUE)$g, "postVar")
  tau2 <- f$varcor$g[1, 1]; s2 <- f$sigma^2; nj <- as.numeric(table(g))
  expect_equal(as.numeric(pv), 1 / (1 / tau2 + nj / s2), tolerance = 1e-8)        # given the fixed effects (as lme4)
})

test_that("results do not depend on the number of threads", {
  set.seed(13); n <- 25000; G <- 100; g <- sample(G, n, TRUE); d <- data.frame(x = rnorm(n), g = factor(g))
  d$y <- rbinom(n, 1, plogis(d$x + rnorm(G)[g]))
  old <- options(omnireg.threads = 1); a <- reg(y ~ x + (1 | g), d, family = binomial())
  options(omnireg.threads = 2); b <- reg(y ~ x + (1 | g), d, family = binomial()); options(old)
  expect_identical(a$beta, b$beta); expect_identical(a$opt_par, b$opt_par)
})

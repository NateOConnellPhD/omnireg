# Every model through reg(): the specification arguments give the same fits as the dedicated functions

test_that("nonlinear, multi-response, joint and weighting models through reg()", {
  O <- as.data.frame(datasets::Orange); O$Tree <- factor(O$Tree, ordered = FALSE)
  a <- reg_nl(circumference ~ SSlogis(age, Asym, xmid, scal), O, fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Tree,
              start = c(Asym = 192, xmid = 728, scal = 353))
  b <- reg(circumference ~ SSlogis(age, Asym, xmid, scal), O,
           nonlinear = reg_nlspec(fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Tree, start = c(Asym = 192, xmid = 728, scal = 353)))
  expect_equal(b$logLik, a$logLik); expect_equal(b$beta, a$beta)
  set.seed(2); G <- 40; id <- rep(1:G, each = 4); time <- rep(0:3, G)
  d <- data.frame(id = factor(id), time, y1 = 1 + .5 * time + rnorm(G)[id] + rnorm(4 * G), y2 = -1 + .2 * time + rnorm(G)[id] + rnorm(4 * G))
  m1 <- reg_multi(list(y1 ~ time, y2 ~ time), d, ~ 1 | id, REML = FALSE)
  m2 <- reg(list(y1 ~ time, y2 ~ time), d, REML = FALSE, multi = reg_mvspec(random = ~ 1 | id))
  expect_equal(m2$logLik, m1$logLik)
  set.seed(4); N <- 80
  b0 <- rnorm(N, 0, 0.8); trt <- rbinom(N, 1, 0.5); lam <- 0.05 * exp(0.4 * trt + 0.6 * (1 + b0)); g <- 0.18
  Tev <- log(1 - log(runif(N)) * g / lam) / g; Cn <- runif(N, 2, 10); Tm <- pmin(Tev, Cn); st <- as.numeric(Tev <= Cn)
  long <- do.call(rbind, lapply(1:N, function(i) { tt <- seq(0, Tm[i], by = 0.5); data.frame(id = i, t = tt, y = 1 + 0.3 * tt + b0[i] + rnorm(length(tt), 0, 0.5)) }))
  long$id <- factor(long$id); ds <- data.frame(id = 1:N, Tm, st, trt)
  j1 <- reg_joint(reg(y ~ t + (1 | id), long), Surv(Tm, st) ~ trt, ds, "id", "t")
  j2 <- reg(y ~ t + (1 | id), long, joint = reg_jmspec(Surv(Tm, st) ~ trt, ds, "id", "t"))
  expect_equal(j2$coefficients, j1$coefficients)
  set.seed(1); n <- 400; dd <- data.frame(x = rnorm(n)); dd$a <- rbinom(n, 1, plogis(dd$x)); dd$y <- dd$a + dd$x + rnorm(n)
  expect_equal(reg(y ~ a, dd, causal = reg_causalspec(a ~ x))$effects, reg_ipw(y ~ a, a ~ x, dd)$effects)
  expect_equal(reg(y ~ x, dd, causal = reg_causalspec(a ~ x, method = "aipw"))$effects, reg_aipw(y ~ x, a ~ x, dd)$effects)
  expect_error(reg(y ~ a, dd, weights = rep(1, n), causal = reg_causalspec(a ~ x)), "do not apply")
})

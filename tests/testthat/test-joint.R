test_that("joint model likelihood equals direct integration; quadrature converged", {
  set.seed(4); N <- 120
  b0 <- rnorm(N, 0, 0.8); trt <- rbinom(N, 1, 0.5); lam <- 0.05 * exp(0.4 * trt + 0.6 * (1 + b0)); g <- 0.18
  Tev <- log(1 - log(runif(N)) * g / lam) / g; Cn <- runif(N, 2, 10); Tm <- pmin(Tev, Cn); st <- as.numeric(Tev <= Cn)
  long <- do.call(rbind, lapply(1:N, function(i) { tt <- seq(0, Tm[i], by = 0.5); data.frame(id = i, t = tt, y = 1 + 0.3 * tt + b0[i] + rnorm(length(tt), 0, 0.5)) }))
  long$id <- factor(long$id); ds <- data.frame(id = 1:N, Tm, st, trt)
  lf <- reg(y ~ t + (1 | id), long); j <- reg_joint(lf, Surv(Tm, st) ~ trt, ds, "id", "t")
  th <- j$coefficients; ix <- j$index; beta <- th[ix$beta]; s <- exp(th[ix$ls]); sd_b <- exp(th[ix$L]); gam <- th[ix$gamma]; al <- th[ix$alpha]; lh <- th[ix$base]; kn <- j$knots
  lli <- function(i) { di <- long[long$id == i, ]; Ti <- Tm[i]
    f <- function(bb) vapply(bb, function(b) { m <- beta[1] + beta[2] * di$t + b; c0 <- gam * trt[i] + al * (beta[1] + b); sl <- al * beta[2]
      a <- kn[-length(kn)]; e <- pmin(kn[-1], Ti); k <- which(e > a); pT <- findInterval(Ti, kn, left.open = TRUE, rightmost.closed = TRUE)
      exp(sum(dnorm(di$y, m, s, log = TRUE)) + st[i] * (lh[pT] + c0 + sl * Ti) - sum(exp(lh[k] + c0) * (exp(sl * e[k]) - exp(sl * a[k])) / sl) +
          dnorm(b, 0, sd_b, log = TRUE) + 30) }, 0)
    log(integrate(f, -10 * sd_b, 10 * sd_b, rel.tol = 1e-11, subdivisions = 2000)$value) - 30 }
  expect_equal(j$logLik, sum(vapply(1:N, lli, 0)), tolerance = 1e-10)
  j2 <- reg_joint(lf, Surv(Tm, st) ~ trt, ds, "id", "t", nK = 31)
  expect_equal(j2$coefficients, j$coefficients, tolerance = 1e-8)
})

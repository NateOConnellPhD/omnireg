jm_sim <- function(N = 120, seed = 11) {
  set.seed(seed); D <- matrix(c(0.8, 0.3, 0.3, 0.5), 2); B <- matrix(rnorm(2 * N), N) %*% chol(D)
  trt <- rbinom(N, 1, 0.5); Tev <- rexp(N, 0.08 * exp(0.5 * trt + 0.6 * B[, 1] - 0.4 * B[, 2])); Cn <- runif(N, 3, 10)
  Tm <- pmin(Tev, Cn); st <- as.integer(Tev <= Cn)
  long <- do.call(rbind, lapply(1:N, function(i) data.frame(id = i, t = seq(0, Tm[i], by = 0.5))))
  long$y1 <- 1 + 0.3 * long$t + B[long$id, 1] + rnorm(nrow(long), 0, 0.5)
  long$y2 <- -0.5 + 0.1 * long$t + B[long$id, 2] + rnorm(nrow(long), 0, 0.7)
  long$yb <- rbinom(nrow(long), 1, plogis(-0.3 + 0.2 * long$t + B[long$id, 2]))
  long$yp <- rpois(nrow(long), exp(0.2 + 0.05 * long$t + B[long$id, 2]))
  list(long = long, ds = data.frame(id = 1:N, Tm, st, trt))
}

# log-likelihood at the estimates by a 30 x 30 Gauss-Hermite rule centred at each subject's mode (markers with random
# intercepts, value association, piecewise-constant baseline)
jm_brute <- function(j, long, ds, m2) {
  th <- j$coefficients; ix <- j$index; b1 <- th[ix$beta_k[[1]]]; b2 <- th[ix$beta_k[[2]]]; sg <- exp(th[ix$ls])
  L <- matrix(0, 2, 2); L[lower.tri(L, diag = TRUE)] <- th[ix$L]; diag(L) <- exp(diag(L)); Dh <- tcrossprod(L); Di <- solve(Dh)
  gam <- th[ix$gamma]; al <- th[ix$alpha]; lh <- th[ix$base]; kn <- j$knots; g <- omnireg:::gh_normal(30)
  sum(vapply(seq_len(nrow(ds)), function(i) { di <- long[long$id == i, ]; Ti <- ds$Tm[i]
    pT <- findInterval(Ti, kn, left.open = TRUE, rightmost.closed = TRUE); a <- kn[-length(kn)]; e <- pmin(kn[-1], Ti); k <- which(e > a)
    lf <- function(U) {                                   # rows of U: (b1, b2) values
      U <- rbind(U); nn <- nrow(U); one <- rep(1, nrow(di))
      e1 <- outer(U[, 1], one) + rep(b1[1] + b1[2] * di$t, each = nn); e2 <- outer(U[, 2], one) + rep(b2[1] + b2[2] * di$t, each = nn)
      Y <- function(v) matrix(v, nn, nrow(di), byrow = TRUE)
      l2 <- switch(m2, g = rowSums(stats::dnorm(Y(di$y2), e2, sg[2], log = TRUE)), b = rowSums(stats::dbinom(Y(di$yb), 1, stats::plogis(e2), log = TRUE)),
                   p = rowSums(stats::dpois(Y(di$yp), exp(e2), log = TRUE)))
      c0 <- gam * ds$trt[i] + al[1] * (b1[1] + U[, 1]) + al[2] * (b2[1] + U[, 2]); sl <- al[1] * b1[2] + al[2] * b2[2]
      rowSums(stats::dnorm(Y(di$y1), e1, sg[1], log = TRUE)) + l2 + ds$st[i] * (lh[pT] + c0 + sl * Ti) -
        exp(c0) * sum(exp(lh[k]) * (exp(sl * e[k]) - exp(sl * a[k])) / sl) - 0.5 * rowSums((U %*% Di) * U) }
    o <- stats::optim(c(0, 0), function(u) -lf(u), method = "BFGS", hessian = TRUE, control = list(reltol = 1e-14))
    Cc <- t(chol(solve(o$hessian))); Zg <- as.matrix(expand.grid(g$z, g$z)); Wg <- log(outer(g$w, g$w))
    vals <- lf(sweep(Zg %*% t(Cc), 2, o$par, `+`)) + as.vector(Wg) + 0.5 * rowSums(Zg^2)
    M <- max(vals); M + log(sum(exp(vals - M))) + log(2 * pi) + sum(log(diag(Cc))) - 0.5 * log(det(2 * pi * Dh)) }, 0))
}

test_that("joint model with two Gaussian markers: exact likelihood and correlated random effects", {
  s <- jm_sim(); long <- s$long; ds <- s$ds
  f1 <- reg(y1 ~ t + (1 | id), long); f2 <- reg(y2 ~ t + (1 | id), long)
  j <- reg_joint(list(y1 = f1, y2 = f2), survival::Surv(Tm, st) ~ trt, ds, "id", "t")
  expect_equal(j$logLik, jm_brute(j, long, ds, "g"), tolerance = 1e-9)
  j2 <- reg_joint(list(y1 = f1, y2 = f2), survival::Surv(Tm, st) ~ trt, ds, "id", "t", nK = 17)
  expect_equal(j2$coefficients, j$coefficients, tolerance = 1e-7)
  expect_equal(dim(j$D), c(2L, 2L)); expect_output(print(j), "2 longitudinal markers")
  # one marker in a list is the single-marker model
  expect_equal(reg_joint(list(f1), survival::Surv(Tm, st) ~ trt, ds, "id", "t")$coefficients,
               reg_joint(f1, survival::Surv(Tm, st) ~ trt, ds, "id", "t")$coefficients)
})

test_that("joint model with binomial and Poisson markers", {
  s <- jm_sim(); long <- s$long; ds <- s$ds
  f1 <- reg(y1 ~ t + (1 | id), long)
  for (m in c("b", "p")) {
    fm <- if (m == "b") reg(yb ~ t + (1 | id), long, family = binomial()) else reg(yp ~ t + (1 | id), long, family = poisson())
    j <- reg_joint(list(y1 = f1, y2 = fm), survival::Surv(Tm, st) ~ trt, ds, "id", "t", nK = 15)
    expect_equal(j$logLik, jm_brute(j, long, ds, m), tolerance = 1e-8)
    j2 <- reg_joint(list(y1 = f1, y2 = fm), survival::Surv(Tm, st) ~ trt, ds, "id", "t", nK = 21)
    expect_equal(j2$coefficients, j$coefficients, tolerance = 1e-5)
  }
  jb <- reg_joint(reg(yb ~ t + (1 | id), long, family = binomial()), survival::Surv(Tm, st) ~ trt, ds, "id", "t", association = "slope")
  expect_null(jb$sigma); expect_output(print(jb), "slope")
})

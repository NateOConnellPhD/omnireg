sim_dropout <- function(n, seed) {
  set.seed(seed); id <- rep(1:n, each = 4); t <- rep(0:3, n); x <- rep(rbinom(n, 1, 0.5), each = 4)
  y <- 1 + 0.5 * t + 0.8 * x + rep(rnorm(n), each = 4) + rnorm(4 * n)
  Y <- matrix(y, 4); X <- matrix(x, 4); R <- matrix(TRUE, 4, n)
  for (k in 2:4) R[k, ] <- R[k - 1, ] & (runif(n) < plogis(2 - 0.9 * Y[k - 1, ] + 0.5 * X[k, ]))
  y[!as.vector(R)] <- NA
  d <- data.frame(id, t, x, y); d$ylag <- ave(d$y, d$id, FUN = function(v) c(NA, v[-length(v)])); d
}

test_that("IPW-GEE covariance equals the stacked M-estimation sandwich (plain and stabilized weights)", {
  d <- sim_dropout(150, 4)
  obs <- !is.na(d$y); first <- !duplicated(d$id); prev <- c(NA, obs[-length(obs)]); prev[first] <- NA; ar <- !first & !is.na(prev) & prev
  Zd <- cbind(1, d$ylag, d$x)[ar, ]; Vd <- cbind(1, d$x)[ar, ]; Rd <- as.numeric(obs[ar]); idd <- d$id[ar]
  Xo <- cbind(1, d$t, d$x)[obs, ]; yo <- d$y[obs]; ido <- d$id[obs]; U <- unique(d$id)
  for (stab in c(FALSE, TRUE)) {
    f <- reg_ipw_gee(y ~ t + x, d, id = "id", waves = "t", dropout = ~ ylag + x, stabilize = if (stab) ~ x else NULL)
    np <- if (stab) 8 else 6
    psi <- function(th) {
      pr <- plogis(drop(Zd %*% th[4:6])); a <- rep(1, nrow(d)); a[ar] <- pr; num <- rep(1, nrow(d))
      if (stab) { pn <- plogis(drop(Vd %*% th[7:8])); b <- rep(1, nrow(d)); b[ar] <- pn; num <- ave(b, d$id, FUN = cumprod) }
      w <- (num / ave(a, d$id, FUN = cumprod))[obs]; M <- matrix(0, length(U), np)
      r1 <- rowsum(Xo * (w * (yo - drop(Xo %*% th[1:3]))), ido); M[match(rownames(r1), U), 1:3] <- r1
      r2 <- rowsum(Zd * (Rd - pr), idd); M[match(rownames(r2), U), 4:6] <- r2
      if (stab) { r3 <- rowsum(Vd * (Rd - pn), idd); M[match(rownames(r3), U), 7:8] <- r3 }
      M }
    th <- c(coef(f), coef(f$ipw$dropout))
    if (stab) th <- c(th, coef(reg(.remain ~ x, transform(d[ar, ], .remain = Rd), family = binomial())))
    P <- psi(th); expect_lt(max(abs(colSums(P))), 1e-8)
    J <- sapply(seq_len(np), function(j) { h <- 1e-6; a <- th; b <- th; a[j] <- a[j] + h; b[j] <- b[j] - h; (colSums(psi(a)) - colSums(psi(b))) / (2 * h) })
    V <- solve(J) %*% crossprod(P) %*% t(solve(J))
    expect_equal(unname(sqrt(diag(vcov(f)))), sqrt(diag(V))[1:3], tolerance = 1e-6)
    expect_true(all(sqrt(diag(vcov(f, "robust"))) > 0))
  }
  d2 <- d; d2$y[d2$id == 1] <- c(1, NA, 2, NA)
  expect_error(reg_ipw_gee(y ~ t + x, d2, id = "id", waves = "t", dropout = ~ ylag + x), "monotone")
})

ord_data <- function(n, seed, Tm = 3) {
  set.seed(seed); id <- rep(1:n, each = Tm); t <- rep(seq_len(Tm) - 1, n); x <- rnorm(n * Tm)
  Z <- matrix(rnorm(n * Tm), n) * sqrt(0.5) + rnorm(n) * sqrt(0.5); u <- qlogis(pnorm(as.vector(t(Z))))
  data.frame(id, t, x, y = cut(0.5 * x + 0.3 * t + u, c(-Inf, -0.5, 0.8, Inf), ordered_result = TRUE))
}

test_that("ordinal GEE: independence equals ML with the expected-information sandwich", {
  d <- ord_data(120, 1)
  f0 <- reg(y ~ x + t, d, family = cumulative())
  fi <- reg(y ~ x + t, d, family = cumulative(), id = id, waves = t, corstr = "independence")
  expect_equal(fi$beta, f0$beta, tolerance = 1e-10); expect_equal(fi$thresholds, f0$thresholds, tolerance = 1e-10)
  th <- c(fi$thresholds, fi$beta); X <- cbind(d$x, d$t); yy <- as.integer(d$y)
  pk <- function(th) { cp <- cbind(0, plogis(outer(-drop(X %*% th[3:4]), th[1:2], "+")), 1); cp[, -1] - cp[, -4] }
  ll <- function(th) { P <- pk(th); log(P[cbind(seq_along(yy), yy)]) }
  Jl <- lapply(1:4, function(j) { h <- 1e-6; a <- th; b <- th; a[j] <- a[j] + h; b[j] <- b[j] - h; list((pk(a) - pk(b)) / (2 * h), (ll(a) - ll(b)) / (2 * h)) })
  P0 <- pk(th); I <- matrix(0, 4, 4); for (j in 1:4) for (k in 1:4) I[j, k] <- sum(Jl[[j]][[1]] * Jl[[k]][[1]] / P0)
  S <- rowsum(sapply(Jl, `[[`, 2), d$id)
  V <- solve(I) %*% crossprod(S) %*% solve(I)
  expect_equal(unname(sqrt(diag(fi$gee$Vfull$robust))), sqrt(diag(V)), tolerance = 1e-7)
  expect_equal(unname(sqrt(diag(fi$gee$Vfull$model))), sqrt(diag(solve(I))), tolerance = 1e-7)
})

test_that("ordinal GEE with wave-pair global odds ratios solves its estimating equations; sandwich exact", {
  d <- ord_data(80, 2); d <- d[-c(5, 17, 40, 41), ]
  fu <- reg(y ~ x + t, d, family = cumulative(), id = id, waves = t, corstr = "unstructured")
  fe <- reg(y ~ x + t, d, family = cumulative(), id = id, waves = t, corstr = "exchangeable")
  expect_true(fe$gee$alpha > 1)
  H <- function(u, v, p) { S <- 1 + (p - 1) * (u + v); 2 * p * u * v / (S + sqrt(S^2 - 4 * p * (p - 1) * u * v)) }
  th <- c(fu$thresholds, fu$beta); psi <- fu$gee$alpha
  pid <- function(s, t) { a <- min(s, t); b <- max(s, t); a * 3 - a * (a + 1) / 2 + (b - a - 1) + 1 }
  U <- list(); B <- matrix(0, 4, 4)
  for (ix in split(seq_len(nrow(d)), d$id)) {
    m <- length(ix); X <- cbind(d$x, d$t)[ix, , drop = FALSE]; F <- plogis(outer(-drop(X %*% th[3:4]), th[1:2], "+")); f <- F * (1 - F)
    yy <- as.integer(d$y[ix]); w <- d$t[ix]; r <- as.vector(t(outer(yy, 1:2, "<=") * 1 - F))
    D <- do.call(rbind, lapply(1:m, function(j) cbind(diag(f[j, ]), -f[j, ] %o% X[j, ])))
    V <- matrix(0, 2 * m, 2 * m)
    for (j in 1:m) for (l in 1:m) for (a in 1:2) for (b in 1:2)
      V[(j - 1) * 2 + a, (l - 1) * 2 + b] <- if (j == l) F[j, min(a, b)] - F[j, a] * F[j, b] else H(F[j, a], F[l, b], psi[pid(w[j], w[l])]) - F[j, a] * F[l, b]
    U[[length(U) + 1]] <- drop(t(D) %*% solve(V, r)); B <- B + t(D) %*% solve(V, D)
  }
  U <- do.call(rbind, U)
  expect_lt(max(abs(colSums(U))), 1e-6)
  Vr <- solve(B) %*% crossprod(U) %*% solve(B)
  expect_equal(unname(sqrt(diag(fu$gee$Vfull$robust))), sqrt(diag(Vr)), tolerance = 1e-7)
  expect_equal(ncol(predict(fu, type = "prob")), 3)
  expect_error(summary(fu, vcov = "MD"), "not available")
})

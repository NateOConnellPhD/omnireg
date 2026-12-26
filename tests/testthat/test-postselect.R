# Inference after penalized regression (reg_postselect): the nodewise lasso against the engine, the selection
# polyhedron against refits along the line through y, the truncated normal, the least-squares identity of the
# one-step correction, the ridge projection without projection bias, and coverage of the selective intervals

ps_dat <- function(n = 80, p = 40, rho = 0.5, seed = 1, b = c(1.5, -1, 0.75)) {
  set.seed(seed); X <- matrix(rnorm(n * p), n); for (j in 2:p) X[, j] <- rho * X[, j - 1] + X[, j]
  colnames(X) <- paste0("x", seq_len(p)); y <- drop(X[, seq_along(b)] %*% b) + rnorm(n)
  list(X = X, y = y)
}
std_cols <- function(X) { Xs <- scale(X, scale = FALSE); Xs / rep(sqrt(colSums(Xs^2) / nrow(X)), each = nrow(X)) }

test_that("nodewise lasso in covariance form equals the engine's lasso; cross-validation equals per-fold engine fits", {
  set.seed(4); n <- 60; p <- 25; X <- matrix(rnorm(n * p), n); for (j in 2:p) X[, j] <- 0.6 * X[, j - 1] + X[, j]
  Xs <- std_cols(X); C <- crossprod(Xs) / n; diag(C) <- 0
  grid <- max(abs(C)) * 1e-3^seq(0, 1, length.out = 40)
  sel <- rep(-1L, p); sel[c(2, 9)] <- 29L
  Z <- omnireg:::ps_nodewise_cpp(Xs, grid, sel, 1L, 1e-15, 1000000L)$Z
  for (j in c(2, 9)) {
    f <- omnireg:::ps_lasso(Xs[, -j], Xs[, j], lambda = grid[1:30], thresh = 1e-15)
    expect_equal(Z[, j], drop(Xs[, j] - Xs[, -j] %*% f$beta[, 30]), tolerance = 1e-6)
  }
  folds <- rep_len(0:4, n)
  cv1 <- omnireg:::ps_nodewise_cv_cpp(Xs, folds, grid, 1L, 1e-15, 1000000L)
  cv2 <- omnireg:::ps_nodewise_cv_stop_cpp(Xs, folds, grid, 2L, 1e-15, 1000000L, 1000L)$cv
  cvr <- numeric(length(grid))
  for (j in seq_len(p)) for (k in 0:4) {
    tr <- folds != k; m <- colMeans(Xs[tr, ]); A <- Xs[tr, ] - rep(m, each = sum(tr)); B <- Xs[!tr, ] - rep(m, each = sum(!tr))
    f <- omnireg:::ps_lasso(A[, -j], A[, j], lambda = grid, thresh = 1e-15)
    cvr <- cvr + colSums((B[, j] - B[, -j] %*% f$beta)^2)
  }
  expect_equal(cv1, cvr, tolerance = 1e-6); expect_equal(cv2, cvr, tolerance = 1e-6)
  ab <- omnireg:::ps_nodewise_cpp(Xs, grid, rep(-1L, p), 1L, 1e-15, 1000000L)
  f <- omnireg:::ps_lasso(Xs[, -5], Xs[, 5], lambda = grid, thresh = 1e-15); Zp <- Xs[, 5] - Xs[, -5] %*% f$beta
  expect_equal(ab$A[5, ], colSums(Zp^2) / n, tolerance = 1e-6); expect_equal(ab$B[5, ], colSums(Zp * Xs[, 5]) / n, tolerance = 1e-6)
})

test_that("the one-step correction with exact nodewise residuals is least squares; debiased output is consistent", {
  d <- ps_dat(n = 120, p = 30)
  f <- reg_penalized(d$X, d$y, penalty = lasso(), tune = reg_tune("cv", foldid = rep(1:10, 12)))
  pr <- omnireg:::ps_problem(f)
  Z <- vapply(seq_len(pr$p), function(j) stats::lm.fit(pr$Xs[, -j], pr$Xs[, j])$residuals, numeric(pr$n))
  r <- pr$yc - drop(pr$Xs %*% pr$beta_s)
  b <- (pr$beta_s + drop(crossprod(Z, r)) / colSums(Z * pr$Xs)) / pr$s
  expect_equal(unname(b), unname(stats::coef(stats::lm(d$y ~ d$X))[-1]), tolerance = 1e-10)
  a <- reg_postselect(f, sigma = 1.3)
  expect_equal(a$conf.high - a$estimate, stats::qnorm(0.975) * a$std.error, tolerance = 1e-12)
  expect_equal(a$p.value, 2 * stats::pnorm(-abs(a$estimate / a$std.error)), tolerance = 1e-12)
  expect_equal(a$p.adjusted, stats::p.adjust(a$p.value, "holm"))
  expect_equal(attr(a, "sigma"), 1.3)
  expect_identical(attr(a, "method"), "debiased")
  w <- reg_postselect(f, sigma = 1.3, adjust = "westfall", nsim = 4000)
  expect_true(all(w$p.adjusted >= w$p.value - 1e-12)); expect_true(all(w$p.adjusted <= pmin(1, w$p.value * pr$p) + 1e-12))
  expect_true(all(w$conf.low.sim <= w$conf.low & w$conf.high.sim >= w$conf.high))
  rb <- reg_postselect(f, robust = TRUE, sigma = 1.3); expect_false(isTRUE(all.equal(rb$std.error, a$std.error)))
})

test_that("ridge projection without projection bias (p < n) is the ridge estimate with no bias bound", {
  d <- ps_dat(n = 150, p = 20)
  f <- reg_penalized(d$X, d$y, penalty = ridge(), tune = reg_tune("cv", foldid = rep(1:10, 15)))
  a <- reg_postselect(f, sigma = 1)
  pr <- omnireg:::ps_problem(f); n <- pr$n
  bR <- solve(crossprod(pr$Xs) / n + diag(1 / n, pr$p), crossprod(pr$Xs, pr$yc) / n)
  expect_equal(a$estimate, unname(drop(bR) / pr$s), tolerance = 1e-9)
  expect_true(all(a$bias.bound < 1e-8))
  Sh <- crossprod(pr$Xs) / n; Ai <- solve(Sh + diag(1 / n, pr$p)); Om <- Ai %*% Sh %*% Ai
  expect_equal(a$std.error, unname(sqrt(diag(Om) / n) / pr$s), tolerance = 1e-9)
  expect_identical(attr(a, "method"), "ridge_projection")
})

test_that("the selection polyhedron of the lasso and the elastic net equals the set where refits keep the support and signs", {
  d <- ps_dat(n = 100, p = 30, seed = 2)
  for (pen in list(lasso(), elastic_net(0.5))) {
    f <- reg_penalized(d$X, d$y, penalty = pen, tune = reg_tune("cv", foldid = rep(1:10, 10)))
    s <- reg_postselect(f, method = "selective", sigma = 1)
    pr <- omnireg:::ps_problem(f); M <- unname(which(pr$beta_s != 0)); sg <- sign(pr$beta_s[M]); n <- pr$n
    a1 <- n * f$lambda * pr$alpha; a2 <- n * f$lambda * (1 - pr$alpha) / sqrt(mean(pr$yc^2))
    Xa <- rbind(pr$Xs, sqrt(a2) * diag(pr$p)); na <- nrow(Xa)
    sel_at <- function(yy) { b <- omnireg:::ps_lasso(Xa, c(yy - mean(yy), rep(0, pr$p)), lambda = a1 / na, thresh = 1e-15)$beta[, 1]
      identical(unname(which(b != 0)), M) && all(sign(b[M]) == sg) }
    expect_true(sel_at(d$y))
    XM <- pr$Xs[, M]
    for (k in 1:2) {
      eta <- drop(XM %*% solve(crossprod(XM))[, k]); est <- sum(eta * d$y); cv <- eta / sum(eta^2)
      edge <- function(dir) { lo <- 0; hi <- 0.01; while (sel_at(d$y + dir * hi * cv)) hi <- hi * 2
        for (it in 1:45) { mid <- (lo + hi) / 2; if (sel_at(d$y + dir * mid * cv)) lo <- mid else hi <- mid }; (lo + hi) / 2 }
      expect_equal(c(est - edge(-1), est + edge(1)) / pr$s[M[k]], c(s$trunc.low[k], s$trunc.high[k]), tolerance = 1e-6)
    }
  }
})

test_that("truncated normal distribution function in the tails and the selective intervals' coverage", {
  F <- function(x, mu, s, a, b, lower = TRUE) {
    v <- (stats::pnorm((x - mu) / s) - stats::pnorm((a - mu) / s)) / (stats::pnorm((b - mu) / s) - stats::pnorm((a - mu) / s))
    if (lower) v else 1 - v }
  expect_equal(omnireg:::ps_tn_cdf(0.3, 0, 1, -1, 2), F(0.3, 0, 1, -1, 2), tolerance = 1e-14)
  expect_equal(omnireg:::ps_tn_cdf(4.5, 0, 1, 4, 5), F(4.5, 0, 1, 4, 5), tolerance = 1e-10)
  expect_equal(omnireg:::ps_tn_cdf(10.5, 0, 1, 10, 11), F(-10.5, 0, 1, -11, -10, lower = FALSE), tolerance = 1e-12)
  v <- omnireg:::ps_tn_cdf(40.5, 0, 1, 40, 41)          # the direct form gives 0/0
  expect_true(is.finite(v) && v > 0.99 && v < 1)
  expect_equal(omnireg:::ps_tn_cdf(-40.5, 0, 1, -41, -40), 1 - v, tolerance = 1e-12)
  q <- omnireg:::ps_tn_invert(1.2, 1, 0.5, Inf, 0.975); expect_equal(omnireg:::ps_tn_cdf(1.2, q, 1, 0.5, Inf), 0.975, tolerance = 1e-8)
  set.seed(5); n <- 50; p <- 10; X <- matrix(rnorm(n * p), n); for (j in 2:p) X[, j] <- 0.4 * X[, j - 1] + X[, j]; colnames(X) <- paste0("x", 1:p)
  b0 <- c(1.2, 0, 0.5, 0, 0, -0.4, rep(0, 4)); mu <- drop(X %*% b0); Xc <- scale(X, scale = FALSE)
  cover <- c()
  for (r in 1:400) { y <- mu + rnorm(n)
    f <- reg_penalized(X, y, penalty = lasso(lambda = 0.15), tune = reg_tune("none"))
    s <- tryCatch(suppressWarnings(reg_postselect(f, method = "selective", sigma = 1, adjust = "none")), error = function(e) NULL)
    if (is.null(s)) next
    M <- match(s$term, colnames(X)); tg <- drop(solve(crossprod(Xc[, M]), crossprod(Xc[, M], mu - mean(mu))))
    cover <- c(cover, s$conf.low <= tg & tg <= s$conf.high)
  }
  expect_gt(length(cover), 1000)
  expect_lt(abs(mean(cover) - 0.95), 4 * sqrt(0.95 * 0.05 / length(cover)))
})

test_that("scaled lasso, penalty level and errors", {
  expect_equal(omnireg:::ps_lam0(100, 200), {
    k <- stats::uniroot(function(k) k - stats::qnorm(1 - k / 200)^4 - 2 * stats::qnorm(1 - k / 200)^2, c(1e-8, 100), tol = 1e-12)$root
    sqrt(2) * stats::qnorm(1 - k / 200) / 10 }, tolerance = 1e-8)
  d <- ps_dat(n = 80, p = 100, seed = 3); Xs <- std_cols(d$X); yc <- d$y - mean(d$y)
  sc <- omnireg:::ps_scaled_lasso(Xs, yc)
  expect_equal(sc$sigma, sqrt(sum((yc - Xs %*% sc$beta)^2) / 80), tolerance = 1e-6)
  f <- reg_penalized(d$X, d$y, penalty = lasso(), tune = reg_tune("cv", foldid = rep(1:10, 8)))
  expect_error(reg_postselect(f, sigma = "ls"), "n > p")
  expect_error(reg_postselect(reg_penalized(d$X, d$y, penalty = ridge(), tune = reg_tune("cv", foldid = rep(1:10, 8))), method = "debiased"), "ridge_projection")
  fb <- reg_penalized(d$X, d$y > 0, family = "binomial", penalty = lasso(), tune = reg_tune("cv", foldid = rep(1:10, 8)))
  expect_error(reg_postselect(fb, method = "selective"), "debiased")
  expect_s3_class(reg_postselect(f, nodewise = "theory"), "reg_postselect")
  expect_output(print(reg_postselect(f, method = "selective")), "polyhedral")
})

test_that("logistic and Poisson: with exact nodewise residuals the one-step estimator is a Newton step from the fit", {
  set.seed(9); n <- 300; p <- 20; X <- matrix(rnorm(n * p), n); colnames(X) <- paste0("x", 1:p)
  for (fam in c("binomial", "poisson")) {
    eta <- -0.3 + X[, 1] - 0.7 * X[, 2] + 0.5 * X[, 3]
    y <- if (fam == "binomial") rbinom(n, 1, plogis(eta)) else rpois(n, exp(0.3 * eta))
    f <- reg_penalized(X, y, family = fam, penalty = lasso(), tune = reg_tune("cv", foldid = rep(1:10, 30)))
    pr <- omnireg:::ps_problem(f)
    wt <- if (fam == "binomial") stats::plogis(pr$a0 + X %*% pr$beta) * (1 - stats::plogis(pr$a0 + X %*% pr$beta)) else exp(pr$a0 + X %*% pr$beta)
    expect_equal(unname(drop(crossprod(sqrt(drop(wt)), pr$Xs))), rep(0, p), tolerance = 1e-8)
    Z <- vapply(1:p, function(j) stats::lm.fit(pr$Xs[, -j], pr$Xs[, j])$residuals, numeric(n))
    b <- (pr$beta_s + drop(crossprod(Z, pr$resid)) / colSums(Z * pr$Xs)) / pr$s
    Xt <- cbind(1, X); be <- c(pr$a0, pr$beta); et <- drop(Xt %*% be)
    mu <- if (fam == "binomial") stats::plogis(et) else exp(et); w <- if (fam == "binomial") mu * (1 - mu) else mu
    expect_equal(unname(b), unname(drop(be + solve(crossprod(Xt, Xt * w), crossprod(Xt, y - mu)))[-1]), tolerance = 1e-10)
    a <- reg_postselect(f)
    expect_identical(attr(a, "sigma_method"), "dispersion 1")
    expect_true(all(a$conf.low < a$conf.high))
  }
})

test_that("selective inference equals selectiveInference::fixedLassoInf: statistic, truncation limits, one-sided p values", {
  skip_if_not_installed("selectiveInference")
  for (sd_ in c(3, 9)) {
    set.seed(sd_); n <- 80; p <- if (sd_ == 3) 15 else 120
    X <- matrix(rnorm(n * p), n); for (j in 2:p) X[, j] <- 0.4 * X[, j - 1] + X[, j]
    X <- std_cols(X); colnames(X) <- paste0("x", 1:p)
    y <- drop(X[, 1:3] %*% c(1, -0.7, 0.5)) + rnorm(n); lam <- 0.12 + 0.01 * sd_
    f <- reg_penalized(X, y, penalty = lasso(lambda = lam), tune = reg_tune("none"))
    o <- reg_postselect(f, method = "selective", sigma = 1, adjust = "none")
    si <- selectiveInference::fixedLassoInf(X, y, beta = coef(f)[-1], lambda = n * lam, sigma = 1, alpha = 0.05, type = "partial",
                                            intercept = TRUE, tol.beta = 1e-8)
    expect_identical(unname(si$vars), match(o$term, colnames(X)))
    sg <- si$sign
    expect_equal(drop(si$vmat %*% y), o$estimate, tolerance = 1e-12)
    expect_equal(cbind(si$vlo, si$vup), cbind(ifelse(sg > 0, o$trunc.low, -o$trunc.high), ifelse(sg > 0, o$trunc.high, -o$trunc.low)), tolerance = 1e-10)
    F0 <- vapply(seq_along(sg), function(k) omnireg:::ps_tn_cdf(o$estimate[k], 0, o$std.error[k], o$trunc.low[k], o$trunc.high[k]), 0)
    z <- abs(o$estimate / o$std.error); ok <- z < 5          # selectiveInference's double-precision arithmetic underflows further out
    expect_equal(si$pv[ok], ifelse(sg > 0, 1 - F0, F0)[ok], tolerance = 1e-8)
    for (k in seq_along(sg)) {                               # our limits have exact 2.5% tails
      Fk <- function(mu) omnireg:::ps_tn_cdf(o$estimate[k], mu, o$std.error[k], o$trunc.low[k], o$trunc.high[k])
      if (is.finite(o$conf.low[k])) expect_equal(1 - Fk(o$conf.low[k]), 0.025, tolerance = 1e-8)
      if (is.finite(o$conf.high[k])) expect_equal(Fk(o$conf.high[k]), 0.025, tolerance = 1e-8)
    }
  }
})

test_that("debiased lasso and ridge projection equal hdi's lasso.proj and ridge.proj; scaled lasso equals scalreg", {
  skip_if_not_installed("hdi"); skip_if_not_installed("scalreg")
  set.seed(11); n <- 100; p <- 60; X <- matrix(rnorm(n * p), n); for (j in 2:p) X[, j] <- 0.5 * X[, j - 1] + X[, j]; colnames(X) <- paste0("x", 1:p)
  y <- drop(X[, c(1, 20, 40)] %*% c(1, -1, 0.75)) + rnorm(n)
  f <- reg_penalized(X, y, penalty = lasso(), tune = reg_tune("cv", foldid = rep(1:10, 10)))
  pr <- omnireg:::ps_problem(f); Xs <- pr$Xs; yc <- pr$yc
  sc <- omnireg:::ps_scaled_lasso(Xs, yc)
  expect_equal(sc$sigma, scalreg::scalreg(Xs, yc)$hsigma, tolerance = 1e-4)
  set.seed(1); Z <- omnireg:::ps_nodewise(Xs, "cv")
  zx <- colSums(Z * Xs); b <- pr$beta_s + drop(crossprod(Z, yc - Xs %*% pr$beta_s)) / zx; se <- sc$sigma * sqrt(colSums(Z^2)) / abs(zx)
  h <- suppressWarnings(suppressMessages(hdi::lasso.proj(Xs, yc, standardize = FALSE, betainit = pr$beta_s, sigma = sc$sigma, Z = Z,
                                                         suppress.grouptesting = TRUE)))
  expect_equal(unname(b), unname(h$bhat), tolerance = 1e-10)
  expect_equal(unname(2 * stats::pnorm(-abs(b / se))), unname(h$pval), tolerance = 1e-10)
  # hdi's own nodewise residuals (its folds and grid): the same common cross-validated penalty rule
  hz <- suppressWarnings(suppressMessages(hdi::lasso.proj(Xs, yc, standardize = FALSE, betainit = pr$beta_s, sigma = sc$sigma, return.Z = TRUE,
                                                          suppress.grouptesting = TRUE)))
  zxh <- colSums(hz$Z * Xs); bh <- pr$beta_s + drop(crossprod(hz$Z, yc - Xs %*% pr$beta_s)) / zxh
  expect_lt(stats::median(abs(b - bh) / se), 0.05)
  binit <- omnireg:::ps_cv_lasso(Xs, yc)
  local_mocked_bindings(ps_cv_lasso = function(Xs, yc, nfolds = 10) binit, .package = "omnireg")
  fr <- reg_penalized(X, y, penalty = ridge(), tune = reg_tune("cv", foldid = rep(1:10, 10)))
  ro <- reg_postselect(fr, sigma = sc$sigma, adjust = "none")
  rh <- suppressWarnings(hdi::ridge.proj(Xs, yc, standardize = FALSE, lambda = 1, betainit = binit, sigma = sc$sigma, suppress.grouptesting = TRUE))
  expect_equal(as.numeric(ro$estimate * pr$s), as.numeric(rh$bhat), tolerance = 1e-10)
  expect_equal(ro$p.value, as.numeric(rh$pval), tolerance = 1e-10)
  expect_equal(as.numeric(cbind(ro$conf.low, ro$conf.high) * pr$s), as.numeric(stats::confint(rh, level = 0.95)), tolerance = 1e-10)
})

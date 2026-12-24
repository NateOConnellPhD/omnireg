# Penalized regression: the engine against glmnet, ncvreg and grpreg at strict thresholds, the
# cross-validation curves and slopes against their definitions, and O'Connell's procedure.

pr <- function(...) omnireg:::pen_run(...)
ps <- function(...) omnireg:::pen_settings(...)
pfc <- function(f) omnireg:::pen_family_codes(f)
coefm <- function(r, p, nlp = 1) {
  B <- matrix(0, p * nlp, length(r$lambda))
  if (length(r$beta_x)) B[cbind(r$beta_i + 1, rep(seq_along(r$lambda), diff(r$beta_p)))] <- r$beta_x
  rbind(r$a0, B)
}

sim_x <- function(n, p, seed) { set.seed(seed); matrix(rnorm(n * p), n, p) }

test_that("lasso and elastic-net paths agree with glmnet (gaussian, binomial, poisson; weights, offsets)", {
  skip_if_not_installed("glmnet")
  x <- sim_x(300, 20, 1); n <- 300; p <- 20
  w <- runif(n, 0.5, 2); off <- rnorm(n, 0, 0.3)
  yg <- drop(x[, 1:4] %*% c(1, -0.8, 0.5, 0.3)) + rnorm(n)
  yb <- rbinom(n, 1, plogis(drop(x[, 1:4] %*% c(1, -0.8, 0.5, 0.3))))
  yp <- rpois(n, exp(drop(x[, 1:4] %*% c(0.4, -0.3, 0.2, 0.1))))
  for (fam in c("gaussian", "binomial", "poisson")) for (a in c(1, 0.4)) {
    y <- switch(fam, gaussian = yg, binomial = yb, poisson = yp)
    g <- glmnet::glmnet(x, y, family = fam, alpha = a, weights = w, offset = off, control = list(thresh = 1e-16, maxit = 1e8))
    r <- pr(x, y, w, off, ps(p, pfc(fam), alpha = a, thresh = 1e-16, maxit = 1e8), lambda = g$lambda)
    B <- as.matrix(rbind(g$a0, g$beta))
    expect_lt(max(abs(coefm(r, p) - B)) / max(abs(B)), 1e-6)
  }
  # default sequences: same penalties
  g <- glmnet::glmnet(x, yb, family = "binomial")
  r <- pr(x, yb, rep(1, n), NULL, ps(p, pfc("binomial")))
  m <- min(length(g$lambda), length(r$lambda))
  expect_equal(r$lambda[1:m], g$lambda[1:m], tolerance = 1e-12)
})

test_that("sparse predictors give the dense solution", {
  skip_if_not_installed("Matrix")
  set.seed(2); n <- 300; p <- 30
  xs <- Matrix::rsparsematrix(n, p, 0.2); x <- as.matrix(xs)
  y <- drop(x[, 1:3] %*% c(1, -1, 0.5)) + rnorm(n)
  for (fam in c("gaussian", "binomial")) {
    yy <- if (fam == "binomial") as.numeric(y > 0) else y
    a <- pr(x, yy, rep(1, n), NULL, ps(p, pfc(fam), thresh = 1e-16, maxit = 1e8))
    b <- pr(xs, yy, rep(1, n), NULL, ps(p, pfc(fam), thresh = 1e-16, maxit = 1e8), lambda = a$lambda)
    expect_lt(max(abs(coefm(a, p) - coefm(b, p))), 1e-8)
  }
})

test_that("multinomial (grouped and not) and several gaussian responses agree with glmnet", {
  skip_if_not_installed("glmnet")
  x <- sim_x(300, 10, 3); n <- 300; p <- 10; K <- 3
  eta <- cbind(0, x[, 1:2] %*% c(1, -1), x[, 2:3] %*% c(0.5, 0.5))
  yc <- apply(exp(eta) / rowSums(exp(eta)), 1, function(q) sample(1:K, 1, prob = q))
  for (grp in c(FALSE, TRUE)) {
    g <- glmnet::glmnet(x, factor(yc), family = "multinomial", type.multinomial = if (grp) "grouped" else "ungrouped",
                        control = list(thresh = 1e-16, maxit = 1e8))
    r <- pr(x, yc - 1, rep(1, n), NULL, ps(p, pfc("multinomial"), thresh = 1e-16, maxit = 1e8, nclass = K, grouped = grp), lambda = g$lambda)
    B <- rbind(g$a0, do.call(rbind, lapply(1:K, function(k) as.matrix(g$beta[[k]]))))
    expect_lt(max(abs(coefm(r, p, K) - B)) / max(abs(B)), 1e-7)
  }
  Y <- cbind(x[, 1] + rnorm(n), 3 * x[, 2] - x[, 1] + rnorm(n, 0, 2), rnorm(n, 5, 0.5))
  g <- glmnet::glmnet(x, Y, family = "mgaussian", control = list(thresh = 1e-16, maxit = 1e8))
  r <- pr(x, Y, rep(1, n), NULL, ps(p, pfc("mgaussian"), thresh = 1e-16, maxit = 1e8, nclass = 3), lambda = g$lambda, nresp = 3L)
  B <- rbind(g$a0, do.call(rbind, lapply(1:3, function(k) as.matrix(g$beta[[k]]))))
  expect_lt(max(abs(coefm(r, p, 3) - B)) / max(abs(B)), 1e-9)
})

test_that("Cox paths (Breslow and Efron, strata, entry times) agree with glmnet", {
  skip_if_not_installed("glmnet")
  library(survival)
  x <- sim_x(300, 12, 4); n <- 300; p <- 12
  tt <- rexp(n, exp(x[, 1] - 0.7 * x[, 2])); cc <- rexp(n, 0.3)
  time <- round(pmin(tt, cc), 1) + 0.1; status <- as.numeric(tt <= cc)
  st <- sample(1:3, n, TRUE); start <- pmax(0, time - runif(n, 0.5, 3))
  for (cfg in list(list(ties = "breslow"), list(ties = "efron"), list(ties = "efron", strata = st), list(ties = "breslow", start = start, strata = st))) {
    gy <- if (is.null(cfg$start)) Surv(time, status) else Surv(cfg$start, time, status)
    if (!is.null(cfg$strata)) gy <- glmnet::stratifySurv(gy, cfg$strata)
    g <- glmnet::glmnet(x, gy, family = "cox", cox.ties = cfg$ties, control = list(thresh = 1e-14, maxit = 1e7))
    ex <- list(status = status, ties = as.integer(cfg$ties == "efron"), start = cfg$start,
               strata = if (is.null(cfg$strata)) NULL else as.integer(factor(cfg$strata)) - 1L)
    r <- pr(x, time, rep(1, n), NULL, ps(p, pfc("cox"), intercept = FALSE, thresh = 1e-14, maxit = 1e7), lambda = g$lambda, extra = ex)
    B <- as.matrix(g$beta)
    expect_lt(max(abs(coefm(r, p)[-1, ] - B)) / max(abs(B)), 1e-5)
  }
})

test_that("MCP and SCAD agree with ncvreg (squared error, including p > n)", {
  skip_if_not_installed("ncvreg")
  x <- sim_x(100, 150, 5); n <- 100; p <- 150
  y <- drop(x[, 1:5] %*% c(3, -2, 2, 1, -1)) + rnorm(n)
  for (pen in c("MCP", "SCAD")) {
    f <- ncvreg::ncvreg(x, y, penalty = pen, eps = 1e-12, max.iter = 1e6)
    r <- pr(x, y, rep(1, n), NULL, ps(p, pfc("gaussian"), penalty = tolower(pen), gamma = f$gamma, thresh = 1e-16, maxit = 1e8), lambda = f$lambda)
    expect_lt(max(abs(coefm(r, p) - f$beta)) / max(abs(f$beta)), 1e-8)
  }
})

test_that("group lasso, group MCP and group SCAD agree with grpreg; the sparse group lasso meets its optimality conditions", {
  skip_if_not_installed("grpreg")
  x <- sim_x(300, 18, 6); n <- 300; p <- 18
  group <- rep(1:6, each = 3)
  y <- drop(x[, 1:6] %*% c(1, -1, 0.5, 0.8, 0, -0.6)) + rnorm(n)
  for (pen in c("grLasso", "grMCP", "grSCAD")) {
    gm <- if (pen == "grSCAD") 4 else 3
    f <- grpreg::grpreg(x, y, group, penalty = pen, eps = 1e-13, max.iter = 1e7)
    r <- pr(x, y, rep(1, n), NULL, ps(p, pfc("gaussian"), penalty = c(grLasso = "lasso", grMCP = "mcp", grSCAD = "scad")[[pen]], gamma = gm,
                                       thresh = 1e-15, maxit = 1e8), lambda = f$lambda, extra = list(group = group - 1L, group_mult = rep(sqrt(3), 6)))
    expect_lt(max(abs(coefm(r, p) - f$beta)) / max(abs(f$beta)), 1e-7)
  }
  # sparse group lasso: optimality conditions on the standardized scale
  m <- colMeans(x); s <- sqrt(colMeans(sweep(x, 2, m)^2)); xs <- sweep(sweep(x, 2, m), 2, s, "/")
  tau <- 0.4
  r <- pr(x, y, rep(1, n), NULL, ps(p, pfc("gaussian"), thresh = 1e-15, maxit = 1e8), extra = list(group = group - 1L, group_mult = rep(sqrt(3), 6), sgl_tau = tau))
  A <- coefm(r, p)
  for (k in c(10, 30, length(r$lambda))) {
    lam <- r$lambda[k]; b <- A[-1, k] * s
    gr <- drop(crossprod(xs, y - A[1, k] - x %*% A[-1, k])) / n
    for (gk in 1:6) {
      jj <- which(group == gk); nb <- sqrt(sum(b[jj]^2))
      if (nb == 0) expect_lte(sqrt(sum(pmax(abs(gr[jj]) - lam * tau, 0)^2)), lam * (1 - tau) * sqrt(3) + 1e-7)
      else for (j in jj) {
        if (b[j] != 0) expect_lt(abs(gr[j] - lam * tau * sign(b[j]) - lam * (1 - tau) * sqrt(3) * b[j] / nb), 1e-7)
        else expect_lte(abs(gr[j]), lam * tau + 1e-7)
      }
    }
  }
})

test_that("cross-validation curves and their exact right slopes match their definitions", {
  x <- sim_x(200, 15, 7); n <- 200; p <- 15
  y <- drop(x[, 1:3] %*% c(1, -0.8, 0.5)) + rnorm(n)
  yb <- rbinom(n, 1, plogis(drop(x[, 1:3] %*% c(1, -0.8, 0.5))))
  set.seed(1); f <- omnireg:::pen_folds_cpp(n, 3L, 2L, integer(0))
  for (fam in c("gaussian", "binomial")) {
    yy <- if (fam == "gaussian") y else yb
    sp <- ps(p, pfc(fam), thresh = 1e-15, maxit = 1e8)
    grid <- pr(x, yy, rep(1, n), NULL, ps(p, pfc(fam)))$lambda[1:40]
    cv <- omnireg:::pen_cv_curves_cpp(x, yy, rep(1, n), sp, f, grid, 2L, FALSE, numeric(0), grid[20] * c(0.97, 1.0))
    loss <- function(yv, eta) if (fam == "gaussian") (yv - eta)^2 else 2 * (log1p(exp(eta)) - yv * eta)
    curve_at <- function(r, lam) {
      tot <- 0
      for (k in 1:3) {
        tr <- f[, r] != k
        fit <- pr(x[tr, ], yy[tr], rep(1, sum(tr)), NULL, sp, lambda = lam)
        B <- coefm(fit, p)
        eta <- sweep(x[!tr, , drop = FALSE] %*% B[-1, , drop = FALSE], 2, B[1, ], "+")
        tot <- tot + colSums(loss(yy[!tr], eta))
      }
      tot / n
    }
    for (r in 1:2) {
      expect_equal(cv$curves[r, ], curve_at(r, grid), tolerance = 1e-8)
      # right slope by a one-sided difference within a stretch with fixed status
      lam0 <- grid[20] * 0.97; h <- lam0 * 1e-6
      num <- (curve_at(r, lam0 + h) - curve_at(r, lam0)) / h
      expect_equal(cv$slopes[r, 1], num, tolerance = 1e-4)
    }
  }
})

test_that("slopes at the default threshold are those of the exact fold fits", {
  x <- sim_x(300, 15, 11); n <- 300; p <- 15
  eta <- drop(x[, 1:4] %*% c(1, -0.8, 0.5, 0.3))
  ys <- list(gaussian = eta + rnorm(n), binomial = rbinom(n, 1, plogis(eta)), poisson = rpois(n, exp(eta / 2)))
  set.seed(2); f <- omnireg:::pen_folds_cpp(n, 2L, 3L, integer(0))
  for (fam in names(ys)) {
    yy <- ys[[fam]]
    grid <- pr(x, yy, rep(1, n), NULL, ps(p, pfc(fam)))$lambda[1:50]
    # slope points along much of the grid (where the squared-error lasso's fold paths are followed exactly)
    pts <- sort(c(grid[2:49] * 0.985, grid[c(12, 25, 40)] * 0.95), decreasing = TRUE)
    def <- omnireg:::pen_cv_curves_cpp(x, yy, rep(1, n), ps(p, pfc(fam)), f, grid, 2L, FALSE, numeric(0), pts)
    strict <- omnireg:::pen_cv_curves_cpp(x, yy, rep(1, n), ps(p, pfc(fam), thresh = 1e-15, maxit = 1e8), f, grid, 2L, FALSE,
                                          numeric(0), pts)
    expect_equal(def$slopes, strict$slopes, tolerance = 1e-7)
    expect_equal(def$slope.loss, strict$slope.loss, tolerance = 1e-9)
  }
})

test_that("followed path knots are the bisection's knots, and exact", {
  kn <- function(x, y, sp, g, w = rep(1, nrow(x)), off = numeric(0)) {
    strict <- sp; strict$thresh <- 1e-18; strict$maxit <- 1e7
    a <- omnireg:::pen_knots_cpp(x, y, w, strict, off, g, 1e-10, 60L, 2L)
    s2 <- strict; s2$lower <- rep(-1e300, ncol(x))       # a finite limit forces bisection
    b <- omnireg:::pen_knots_cpp(x, y, w, s2, off, g, 1e-10, 60L, 2L)
    list(a = a, b = b)
  }
  same <- function(k) {
    a <- data.frame(v = k$a$var, l = k$a$lambda, ab = k$a$above); b <- data.frame(v = k$b$var, l = k$b$lambda, ab = k$b$above)
    expect_equal(nrow(a), nrow(b))
    d <- sapply(seq_len(nrow(b)), function(i) { c <- which(a$v == b$v[i] & a$ab == b$ab[i]); min(abs(a$l[c] / b$l[i] - 1)) })
    expect_lt(max(d), 1e-7)
    expect_equal(k$a$nbisected, 0L)
  }
  scan <- function(lam, nscan = 4) {
    m <- length(lam); fr <- seq_len(nscan) / (nscan + 1)
    sort(unique(c(lam, unlist(lapply(seq_len(m - 1), function(i) exp(log(lam[i]) + fr * (log(lam[i + 1]) - log(lam[i]))))))), decreasing = TRUE)
  }
  x <- sim_x(150, 30, 21); x[, 2] <- x[, 1] + 0.5 * x[, 2]
  eta <- drop(x[, 1:5] %*% c(1, -1, 0.8, 0.5, -0.5))
  y <- eta + rnorm(150); yb <- rbinom(150, 1, plogis(eta)); yp <- rpois(150, exp(eta / 3))
  pf <- c(0, rep(1, 29)); w <- runif(150, 0.5, 2); off <- rnorm(150, 0, 0.2)
  for (case in list(list(y, "gaussian", 1), list(y, "gaussian", 0.5), list(yb, "binomial", 1), list(yb, binomial("probit"), 0.8), list(yp, "poisson", 1))) {
    sp <- ps(30, pfc(case[[2]]), alpha = case[[3]], penalty.factor = pf)
    lam <- 0.7 * pr(x, case[[1]], w, NULL, sp)$lambda[1:60]
    same(kn(x, case[[1]], sp, if (identical(case[[2]], "gaussian") && case[[3]] == 1) lam else scan(lam), w = w,
            off = if (identical(case[[2]], "gaussian")) numeric(0) else off))
  }
  # p > n: the followed lasso knots satisfy the optimality conditions on either side (an exact
  # active-set solve), where bisection between coordinate-descent fits may not
  n <- 60; p <- 150; x <- sim_x(n, p, 22); y <- drop(x[, 1:5] %*% c(2, -1, 1, 1, -1)) + rnorm(n)
  sp <- ps(p, pfc("gaussian")); lam <- 0.7 * pr(x, y, rep(1, n), NULL, sp)$lambda
  strict <- sp; strict$thresh <- 1e-18; strict$maxit <- 1e7
  k <- omnireg:::pen_knots_cpp(x, y, rep(1, n), strict, numeric(0), lam, 1e-10, 60L, 2L)
  sd1 <- function(v) sqrt(mean((v - mean(v))^2))
  xs <- scale(x, scale = apply(x, 2, sd1)); ysd <- sd1(y); yst <- (y - mean(y)) / ysd
  G <- crossprod(xs) / n; c0 <- drop(crossprod(xs, yst)) / n
  exact <- function(l) {
    ls <- l / ysd; bb <- numeric(p); A <- integer(0); s <- numeric(p)
    for (it in 1:500) {
      gr <- c0 - drop(G %*% bb); out <- setdiff(seq_len(p), A); viol <- out[abs(gr[out]) > ls]
      if (!length(viol)) return(bb)
      j <- viol[which.max(abs(gr[viol]))]; A <- c(A, j); s[j] <- sign(gr[j])
      repeat {
        bA <- solve(G[A, A, drop = FALSE], c0[A] - ls * s[A]); bad <- which(sign(bA) != s[A])
        if (!length(bad)) break
        A <- A[-bad[1]]
      }
      bb[] <- 0; bb[A] <- bA
    }
    stop("no convergence")
  }
  for (i in round(seq(1, length(k$var), length.out = 6))) {
    v <- k$var[i] + 1
    expect_equal(exact(k$lambda[i] * (1 + 1e-8))[v] != 0, as.logical(k$above[i]))
    expect_equal(exact(k$lambda[i] * (1 - 1e-8))[v] != 0, as.logical(k$below[i]))
  }
})

test_that("O'Connell's procedure: reported penalty, certification and reruns", {
  x <- sim_x(250, 12, 8); n <- 250; colnames(x) <- paste0("v", 1:12)
  y <- drop(x[, 1:3] %*% c(1, -0.6, 0.3)) + rnorm(n)
  set.seed(11); a <- reg_penalized(x, y, tune = reg_tune(budget = 40, nthreads = 1))
  set.seed(11); b <- reg_penalized(x, y, tune = reg_tune(budget = 40, nthreads = 2))
  expect_identical(a$tune$lambda.hat, b$tune$lambda.hat)                       # the number of threads does not matter
  expect_equal(a$lambda, sqrt(1 / 2) * a$tune$lambda.hat)
  expect_equal(unname(coef(a)), unname(coef(reg_penalized(x, y, penalty = lasso(lambda = a$lambda, thresh = 1e-12)))), tolerance = 1e-4)
  v <- a$tune$diagnostics$variables
  expect_true(all(v$status %in% c("certified", "unresolved", "not assessed", "unpenalized", "fixed")))
  expect_true(all(v$p.include >= 0 & v$p.include <= 1))
  expect_true(all(c("v1", "v2") %in% names(coef(a))[coef(a) != 0]))
  gl <- reg_grid_law(a)
  expect_equal(sum(gl$law$prob), 1)
  sl <- reg_sampling_law(a, nsim = 50, ncopy = 20)
  expect_true(all(sl$coefficients$p.retain[sl$coefficients$role == "signal"] == 1))
  # fixed partitions
  f <- omnireg:::pen_folds_cpp(n, 2L, 10L, integer(0))
  c1 <- reg_penalized(x, y, tune = reg_tune(foldid = f))
  expect_equal(c1$tune$nrep, 10L)
  expect_equal(c1$tune$cvm, colMeans(c1$tune$curves))
})

test_that("reg() with a penalty: formula, factors, groups from terms, prediction", {
  set.seed(9); n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n), f = factor(sample(letters[1:4], n, TRUE)))
  d$y <- d$x1 - 0.5 * (d$f == "c") + rnorm(n)
  d$yb <- rbinom(n, 1, plogis(d$x1))
  fit <- reg(y ~ x1 + x2 + x3 + f, d, penalty = lasso(lambda = 0.05))
  X <- model.matrix(~ x1 + x2 + x3 + f, d)[, -1]
  fm <- reg_penalized(X, d$y, penalty = lasso(lambda = 0.05))
  expect_equal(coef(fit), coef(fm), tolerance = 1e-10)
  expect_equal(unname(predict(fit, newdata = d[1:5, ])), unname(drop(cbind(1, X[1:5, ]) %*% coef(fm))), tolerance = 1e-10)
  g <- reg(y ~ x1 + x2 + x3 + f, d, penalty = group_lasso(lambda = 0.08))
  b <- coef(g)
  expect_true(length(unique(b[c("fb", "fc", "fd")] != 0)) == 1)              # the factor enters as a whole
  cvb <- reg(yb ~ x1 + x2 + x3 + f, d, family = binomial(), penalty = "ridge", tune = reg_tune(nfolds = 5))
  expect_identical(cvb$method, "cv")
  expect_true(all(predict(cvb, d[1:4, ], type = "response") > 0 & predict(cvb, d[1:4, ], type = "response") < 1))
})

test_that("lambda.min.ratio is not read as a fixed lambda", {
  set.seed(1); x <- matrix(rnorm(400), 100); y <- x[, 1] + rnorm(100)
  f <- reg_penalized(x, y, penalty = lasso(lambda.min.ratio = 0.01), tune = reg_tune("cv", nfolds = 5))
  expect_identical(f$method, "cv")
  expect_equal(min(f$path$lambda) / max(f$path$lambda), 0.01, tolerance = 1e-8)
  expect_error(lasso(lambda = NA), "nonnegative")
})

test_that("ridge cross-validation in closed form equals the coordinate-descent fold paths", {
  set.seed(2); n <- 150; p <- 20; x <- matrix(rnorm(n * p), n) %*% chol(0.5 + diag(0.5, p)); x[, 3] <- 10 * x[, 3] + 4
  y <- drop(x %*% rnorm(p, 0, 0.3)) + rnorm(n); w <- runif(n, 0.5, 2); fid <- sample(rep(1:5, 30))
  pen <- omnireg::ridge(thresh = 1e-14)
  a <- reg_penalized(x, y, penalty = pen, weights = w, tune = reg_tune("cv", foldid = fid))
  op <- options(omnireg.ridge_svd = FALSE); on.exit(options(op))
  b <- reg_penalized(x, y, penalty = pen, weights = w, tune = reg_tune("cv", foldid = fid))
  options(op)
  expect_equal(a$tune$cvm, b$tune$cvm, tolerance = 1e-6)
  expect_equal(a$tune$cvsd, b$tune$cvsd, tolerance = 1e-6)
  expect_equal(a$lambda, b$lambda)
})

test_that("cross-validation that stops past the minimum gives the full grid's selection and curves", {
  set.seed(3); n <- 400; p <- 300; x <- matrix(rnorm(n * p), n); b <- c(rnorm(10), rep(0, p - 10))
  for (fam in c("gaussian", "binomial", "poisson")) {
    eta <- drop(x %*% b) / 3
    y <- switch(fam, gaussian = eta + rnorm(n), binomial = rbinom(n, 1, plogis(eta)), poisson = rpois(n, exp(eta / 2)))
    fid <- sample(rep(1:5, length.out = n))
    a <- reg_penalized(x, y, family = fam, penalty = lasso(), tune = reg_tune("cv", foldid = fid))
    f <- reg_penalized(x, y, family = fam, penalty = lasso(), tune = reg_tune("cv", foldid = fid, stop_after = Inf))
    ok <- !is.na(a$tune$cvm)
    expect_true(all(!is.na(f$tune$cvm)))
    expect_equal(a$tune$cvm[ok], f$tune$cvm[ok], tolerance = 1e-3)
    expect_equal(a$lambda, f$lambda)
    expect_gte(sum(ok) - a$tune$index[["min"]], 10)
  }
})

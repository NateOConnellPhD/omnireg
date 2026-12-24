lava_data <- function(n = 60, p = 12, seed = 3) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n) %*% chol(0.3 + diag(0.7, p)); X[, 2] <- X[, 2] * 5 + 3
  colnames(X) <- paste0("x", seq_len(p))
  y <- drop(X %*% c(2, -1, rep(0.15, p - 2))) + rnorm(n)
  list(X = X, y = y)
}
# the standardized problem of lava, computed here directly: centered columns scaled to mean square 1
lava_std <- function(X, y) {
  n <- nrow(X); xm <- colMeans(X); s <- sqrt(colMeans(sweep(X, 2, xm)^2))
  list(Z = sweep(sweep(X, 2, xm), 2, s, "/"), ys = y - mean(y), s = s, xm = xm, n = n)
}

test_that("lava meets the optimality conditions of its objective and reaches the lasso and ridge limits", {
  d <- lava_data(); X <- d$X; y <- d$y; st <- lava_std(X, y); n <- nrow(X)
  for (l2 in c(0.02, 0.5, 5)) {
    l <- c(reg_penalized(X, y, penalty = lava(lambda2 = l2, nlambda = 40), tune = "none")$lambda1[[1]][15], l2)
    f <- reg_penalized(X, y, penalty = lava(lambda = l[1], lambda2 = l[2], thresh = 1e-14))
    th <- coef(f, part = "total")[-1] * st$s; be <- coef(f, part = "dense") * st$s; de <- coef(f, part = "sparse") * st$s
    expect_equal(unname(th), unname(be + de), tolerance = 1e-12)
    g <- drop(crossprod(st$Z, st$ys - st$Z %*% th)) / n
    expect_equal(unname(g), unname(l[2] * be), tolerance = 1e-8)              # ridge stationarity of the dense part
    nz <- de != 0
    expect_true(any(nz))
    expect_equal(unname(g[nz]), unname(l[1] * sign(de[nz])), tolerance = 1e-8) # lasso conditions of the sparse part
    expect_true(all(abs(g[!nz]) <= l[1] + 1e-8))
    expect_equal(unname(coef(f)[1]), mean(y) - sum(st$xm * coef(f)[-1]), tolerance = 1e-10)
  }
  # lambda2 -> Inf: the lasso; lambda1 -> Inf: ridge
  fl <- reg_penalized(X, y, penalty = lava(lambda = 0.1, lambda2 = 1e9, thresh = 1e-14))
  fz <- reg_penalized(X, y, penalty = lasso(lambda = 0.1, thresh = 1e-14))
  expect_equal(unname(coef(fl)), unname(coef(fz)), tolerance = 1e-6)
  fr <- reg_penalized(X, y, penalty = lava(lambda = 1e3, lambda2 = 0.3))
  br <- solve(crossprod(st$Z) + n * 0.3 * diag(ncol(X)), crossprod(st$Z, st$ys)) / st$s
  expect_equal(unname(coef(fr)[-1]), unname(drop(br)), tolerance = 1e-10)
  expect_true(all(coef(fr, part = "sparse") == 0))
  # ridge() fits y / sd(y), so its lambda is sd(y) times lava's lambda2
  fr2 <- reg_penalized(X, y, penalty = omnireg::ridge(lambda = 0.3 * sqrt(mean((y - mean(y))^2)), thresh = 1e-16))
  expect_equal(unname(coef(fr)), unname(coef(fr2)), tolerance = 1e-7)
})

test_that("lava's degrees of freedom equal the divergence of its fitted values", {
  d <- lava_data(40, 8, 5); X <- d$X; y <- d$y
  pen <- lava(lambda = 0.08, lambda2 = 0.4, thresh = 1e-15)
  f <- reg_penalized(X, y, penalty = pen)
  h <- 1e-6
  div <- sum(vapply(seq_along(y), function(i) {
    y2 <- y; y2[i] <- y2[i] + h
    (predict(reg_penalized(X, y2, penalty = pen))[i] - fitted(f)[i]) / h
  }, 0))
  expect_equal(f$df, div, tolerance = 1e-4)
})

test_that("post-lava adds the projection of the lava residuals on the selected columns", {
  d <- lava_data(); X <- d$X; y <- d$y
  f <- reg_penalized(X, y, penalty = lava(lambda = 0.1, lambda2 = 0.3, thresh = 1e-14))
  J <- which(coef(f, part = "sparse") != 0)
  u <- residuals(f)
  Xc <- cbind(1, X[, J, drop = FALSE])
  expect_equal(unname(predict(f, which = "relaxed")), unname(fitted(f) + drop(Xc %*% qr.solve(Xc, u))), tolerance = 1e-8)
  fr <- reg_penalized(X, y, penalty = lava(lambda = 0.1, lambda2 = 0.3, thresh = 1e-14, relax = TRUE))
  expect_equal(coef(fr), coef(f, which = "relaxed"), tolerance = 1e-12)
})

test_that("lava's cross-validation curve is the held-out error of fits to the training folds", {
  d <- lava_data(80, 10, 7); X <- d$X; y <- d$y
  set.seed(1); fid <- sample(rep(1:4, 20))
  f <- reg_penalized(X, y, penalty = lava(nlambda2 = 4, nlambda = 20), tune = reg_tune("cv", foldid = fid))
  expect_equal(dim(f$tune$cvm), c(20L, 4L))
  j <- 2; i <- 7; l1 <- f$lambda1[[j]][i]; l2 <- f$lambda2[j]
  e <- unlist(lapply(1:4, function(k) {
    tr <- fid != k
    g <- reg_penalized(X[tr, ], y[tr], penalty = lava(lambda = l1, lambda2 = l2, thresh = 1e-10))
    y[!tr] - predict(g, X[!tr, ])
  }))
  expect_equal(f$tune$cvm[i, j], mean(e^2), tolerance = 1e-6)
  im <- which(f$tune$cvm == min(f$tune$cvm), arr.ind = TRUE)
  expect_equal(unname(f$lambda), c(f$lambda1[[im[2]]][im[1]], f$lambda2[im[2]]))
  g <- coef(f, lambda1 = f$lambda[["lambda1"]], lambda2 = f$lambda[["lambda2"]])
  expect_equal(coef(f), g, tolerance = 1e-6)
})

test_that("lava through reg(), SURE tuning, weights and methods", {
  d <- lava_data(100, 6, 11); dd <- data.frame(d$X, y = d$y, f = factor(rep(c("a", "b", "c"), length.out = 100)))
  set.seed(2)
  fit <- reg(y ~ ., dd, penalty = lava(nlambda2 = 5, nlambda = 30))
  expect_s3_class(fit, "reg_lava")
  expect_equal(names(coef(fit))[1:3], c("(Intercept)", "x1", "x2"))
  expect_equal(unname(predict(fit, dd[1:4, ])), unname(fitted(fit)[1:4]), tolerance = 1e-10)
  expect_output(print(fit), "lambda1")
  td <- generics::tidy(fit); expect_equal(td$estimate, unname(coef(fit)))
  fs <- reg(y ~ ., dd, penalty = lava(nlambda2 = 5, nlambda = 30), tune = "sure")
  M <- fs$tune$sure; im <- which(M == min(M, na.rm = TRUE), arr.ind = TRUE)
  expect_equal(unname(fs$lambda), c(fs$lambda1[[im[2]]][im[1]], fs$lambda2[im[2]]))
  expect_identical(fs$tune$sigma_from, "least squares")
  # integer frequency weights equal repeated rows
  X <- d$X[1:40, ]; y <- d$y[1:40]; w <- rep(1:2, 20)
  a <- reg_penalized(X, y, penalty = lava(lambda = 0.05, lambda2 = 0.2, thresh = 1e-14), weights = w)
  b <- reg_penalized(X[rep(1:40, w), ], y[rep(1:40, w)], penalty = lava(lambda = 0.05, lambda2 = 0.2, thresh = 1e-14))
  expect_equal(coef(a), coef(b), tolerance = 1e-8)
  expect_error(reg(y ~ x1 + (1 | f), dd, penalty = lava()), "random effects")
  expect_error(reg_penalized(d$X, d$y > 0, family = "binomial", penalty = lava()), "squared-error")
})

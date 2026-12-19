# Penalized mixed models: exact optimality against dense formulas, limits against the unpenalized fits

pmm_data <- function(seed = 5, G = 40, m = 7, p = 10) {
  set.seed(seed); n <- G * m
  X <- matrix(rnorm(n * p), n, p); colnames(X) <- paste0("x", 1:p); g <- rep(1:G, each = m); t <- rep(seq(0, 1, length.out = m), G)
  y <- 0.5 + 1.2 * X[, 1] - 0.8 * X[, 2] + 0.3 * X[, 3] + rnorm(G)[g] + rnorm(G, 0, .5)[g] * t + rnorm(n, 0, .8)
  list(d = data.frame(y, X, g = factor(g), t), X = X, g = g, t = t, n = n, G = G, p = p,
       fml = as.formula(paste("y ~", paste(colnames(X), collapse = " + "), "+ (1 + t | g)")))
}

# the gradient of -l/n in the standardized coefficients, from the dense marginal covariance
pmm_kkt <- function(f, D) {
  S <- f$varcor$g; s2 <- f$sigma^2; Zl <- cbind(1, D$t); n <- D$n
  V <- diag(s2, n); for (k in 1:D$G) { i <- which(D$g == k); V[i, i] <- V[i, i] + Zl[i, ] %*% S %*% t(Zl[i, ]) }
  Xf <- cbind(1, D$X); sdx <- c(1, apply(D$X, 2, function(x) sqrt(mean((x - mean(x))^2))))
  r <- D$d$y - drop(Xf %*% f$beta); Vi <- solve(V)
  list(grad = drop(crossprod(Xf, Vi %*% r)) / n / sdx, bs = f$beta * sdx, r = r,
       ll = -0.5 * (n * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(r * (Vi %*% r))))
}

test_that("the lasso, elastic net, MCP and SCAD solutions meet the KKT conditions and the covariance step is the ML of the residuals", {
  D <- pmm_data()
  pdash <- function(type, b, l1, l2, ga) {
    a <- abs(b); sg <- sign(b)
    switch(type, enet = l1 * sg, mcp = sg * pmax(l1 - a / ga, 0), scad = sg * ifelse(a <= l1, l1, pmax(ga * l1 - a, 0) / (ga - 1))) + l2 * b }
  cases <- list(list(lasso(lambda = 0.08), 0.08, "enet", 1, 3), list(elastic_net(alpha = 0.5, lambda = 0.1), 0.1, "enet", 0.5, 3),
                list(mcp(lambda = 0.1), 0.1, "mcp", 1, 3), list(scad(lambda = 0.1), 0.1, "scad", 1, 3.7),
                list(mcp(lambda = 0.25, gamma = 2), 0.25, "mcp", 1, 2), list(scad(lambda = 0.3), 0.3, "scad", 1, 3.7))
  for (cs in cases) {
    f <- reg(D$fml, D$d, penalty = cs[[1]], tune = "none")
    expect_s3_class(f, "reg_penmm")
    k <- pmm_kkt(f, D); lam <- cs[[2]]; pf <- c(0, rep(1, D$p)); l1 <- lam * pf * cs[[4]]; l2 <- lam * pf * (1 - cs[[4]])
    nz <- k$bs != 0
    expect_lt(max(abs(k$grad[nz][-1] - pdash(cs[[3]], k$bs[nz][-1], l1[nz][-1], l2[nz][-1], cs[[5]]))), 1e-10)
    expect_lt(abs(k$grad[1]), 1e-10)
    if (any(!nz)) expect_lte(max(abs(k$grad[!nz]) / l1[!nz]), 1 + 1e-8)
    dd <- D$d; dd$r <- k$r
    expect_equal(k$ll, as.numeric(reg(r ~ 0 + (1 + t | g), dd, REML = FALSE)$logLik), tolerance = 1e-10)
  }
})

test_that("with no penalty the fit is the ML mixed model (slopes, weights and offset, nested, crossed, diagonal)", {
  D <- pmm_data(); d <- D$d
  f0 <- reg(D$fml, d, penalty = lasso(lambda = 1e-10), tune = "none"); m0 <- reg(D$fml, d, REML = FALSE)
  expect_equal(f0$beta, m0$beta, tolerance = 1e-6)
  expect_equal(f0$logLik, m0$logLik, tolerance = 1e-10)
  expect_equal(unname(fitted(f0)), unname(fitted(m0)), tolerance = 1e-6)
  set.seed(3); w <- runif(D$n, 0.5, 2); o <- rnorm(D$n, 0, 0.2)
  f1 <- reg(D$fml, d, penalty = lasso(lambda = 1e-10), tune = "none", weights = w, offset = o)
  m1 <- reg(D$fml, d, REML = FALSE, weights = w, offset = o)
  expect_equal(f1$logLik, m1$logLik, tolerance = 1e-10)
  d$sch <- factor(rep(1:20, each = 14)); d$cls <- factor(rep(1:40, each = 7))
  fn <- as.formula(paste("y ~", paste(colnames(D$X), collapse = " + "), "+ (1 | sch) + (1 | sch:cls)"))
  f2 <- reg(fn, d, penalty = lasso(lambda = 1e-10), tune = "none")
  expect_equal(f2$logLik, reg(fn, d, REML = FALSE)$logLik, tolerance = 1e-10)
  expect_equal(f2$nblock, 20L)
  set.seed(9); d$a <- factor(sample(1:12, D$n, TRUE)); d$bb <- factor(sample(1:9, D$n, TRUE))
  fc <- as.formula(paste("y ~", paste(colnames(D$X), collapse = " + "), "+ (1 | a) + (1 | bb)"))
  # both crossed variances are near zero: the surface is flat to 1e-5 there and two local optima differ by 2e-5 in
  # the log-likelihood, so the comparison is to that precision
  expect_equal(reg(fc, d, penalty = lasso(lambda = 1e-10), tune = "none")$logLik, reg(fc, d, REML = FALSE)$logLik, tolerance = 1e-7)
  fdg <- as.formula(paste("y ~", paste(colnames(D$X), collapse = " + "), "+ diag(1 + t | g)"))
  expect_equal(reg(fdg, d, penalty = lasso(lambda = 1e-10), tune = "none")$logLik, reg(fdg, d, REML = FALSE)$logLik, tolerance = 1e-10)
})

test_that("penalized quasi-likelihood matches a dense PQL fit (binomial, Poisson) and the Laplace deviance", {
  set.seed(7); G <- 25; m <- 8; n <- G * m
  X <- matrix(rnorm(n * 3), n, 3); colnames(X) <- paste0("x", 1:3); g <- rep(1:G, each = m)
  for (fam in c("binomial", "poisson")) {
    eta <- 0.2 + 0.6 * X[, 1] - 0.5 * X[, 2] + rnorm(G, 0, 0.6)[g]
    y <- if (fam == "binomial") rbinom(n, 1, plogis(eta)) else rpois(n, exp(eta))
    d <- data.frame(y, X, g = factor(g))
    f <- reg(y ~ x1 + x2 + x3 + (1 | g), d, family = fam, penalty = lasso(lambda = 1e-10), tune = "none")
    # dense PQL: working response and weights, ML of the working model with residual variances 1/w
    Xf <- cbind(1, X); Z <- outer(g, 1:G, "==") * 1
    li <- stats::make.link(if (fam == "binomial") "logit" else "log")
    beta <- c(li$linkfun(mean(y)), 0, 0, 0); b <- numeric(G); lsd <- 0
    for (it in 1:200) {
      e <- drop(Xf %*% beta + Z %*% b); mu <- li$linkinv(e); w <- if (fam == "binomial") mu * (1 - mu) else mu
      z <- e + (y - mu) / w
      nll <- function(q) { V <- diag(1 / w) + exp(2 * q) * tcrossprod(Z); Vi <- solve(V)
        bt <- solve(crossprod(Xf, Vi %*% Xf), crossprod(Xf, Vi %*% z)); r <- z - Xf %*% bt
        0.5 * (determinant(V)$modulus + sum(r * (Vi %*% r))) }
      lsd <- optimize(nll, c(-6, 3), tol = 1e-12)$minimum
      V <- diag(1 / w) + exp(2 * lsd) * tcrossprod(Z); Vi <- solve(V)
      bn <- drop(solve(crossprod(Xf, Vi %*% Xf), crossprod(Xf, Vi %*% z)))
      b <- drop(exp(2 * lsd) * t(Z) %*% Vi %*% (z - Xf %*% bn))
      if (max(abs(bn - beta)) < 1e-12) break; beta <- bn }
    expect_equal(unname(f$beta), unname(bn), tolerance = 1e-6)
    expect_equal(sqrt(f$varcor$g[1, 1]), exp(lsd), tolerance = 1e-5)
    # Laplace deviance at the solution: the engine's own Laplace approximation at the same beta and SD
    ns <- asNamespace("omnireg"); fi <- ns$family_info(get(fam)())
    eng <- ns$engine_new(list(X = matrix(0, n, 0), y = as.numeric(y), codes = list(as.integer(g) - 1L), Xt = list(matrix(1, n, 1)), nlev = as.integer(G),
                              family = fi$code, reml = FALSE, mode = 0L, offset = drop(Xf %*% f$beta), link = fi$linkcode, pw = rep(1, n), nx = 0L,
                              pred = 0L, penalized = TRUE, init = TRUE))
    expect_equal(f$path$deviance, ns$engine_dev(eng, f$solutions[[1]]$psi), tolerance = 1e-8)
  }
})

test_that("paths, tuning, adaptive lasso and methods", {
  D <- pmm_data(); d <- D$d
  f <- reg(D$fml, d, penalty = lasso())
  expect_equal(f$tune, "bic"); expect_equal(nrow(f$path), 50L)
  expect_true(all(c("x1", "x2", "x3") %in% names(which(f$beta != 0))))
  expect_equal(unname(predict(f)), unname(predict(f, newdata = d)), tolerance = 1e-12)
  expect_equal(unname(predict(f, newdata = d, re.form = NA)), unname(f$fixed.predictors), tolerance = 1e-12)
  nd <- d[1:2, ]; nd$g <- factor(c("1", "999"))
  pr <- predict(f, newdata = nd); expect_equal(unname(pr[2]), unname(predict(f, newdata = nd, re.form = NA)[2]))
  expect_s3_class(logLik(f), "logLik"); expect_equal(nobs(f), D$n)
  expect_equal(dim(ranef(f)$g), c(D$G, 2L)); expect_equal(dim(VarCorr(f)$g), c(2L, 2L))
  expect_equal(length(residuals(f)), D$n)
  expect_equal(ncol(coef(f, lambda = f$path$lambda[c(5, 20)])), 2L)
  expect_s3_class(plot(f), "ggplot")
  expect_output(print(f), "Penalized linear mixed model")
  fa <- reg(D$fml, d, penalty = adaptive_lasso()); expect_true(all(c("x1", "x2") %in% names(which(fa$beta != 0))))
  set.seed(2); fc <- reg(D$fml, d, penalty = lasso(), tune = "cv"); expect_true("cv" %in% names(fc$path))
  fa2 <- reg(D$fml, d, penalty = lasso(), tune = "aic"); expect_equal(fa2$tune, "aic")
  fm <- reg(D$fml, d, penalty = mcp()); expect_s3_class(fm, "reg_penmm")
  fb <- reg(y ~ x1 + x2 + x3 + (1 | g), transform(d, y = rbinom(D$n, 1, plogis(y - 0.5))), family = binomial, penalty = lasso())
  expect_output(print(fb), "binomial, PQL")
  expect_true(all(predict(fb, type = "response") > 0 & predict(fb, type = "response") < 1))
  expect_error(reg(D$fml, d, penalty = group_lasso()), "penalized mixed models")
})

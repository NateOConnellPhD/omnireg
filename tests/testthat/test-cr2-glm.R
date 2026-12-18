# CR2 (Bell and McCaffrey 2002) for a working model, written from its definition (Pustejovsky and Tipton 2018,
# eqs. 4-6): working covariance Phi (block diagonal by cluster), W = Phi^-1, M = (X' W X)^-1, Phi_j = D_j' D_j,
# B_j = D_j (Phi_j - X_j M X_j') D_j' (the cluster block of (I - H) Phi (I - H)' when W = Phi^-1),
# A_j = D_j' B_j^{-1/2} D_j and V = M [sum_j u_j u_j'] M with u_j = X_j' W_j A_j e_j. For a GLM the working model is
# on the response scale: design d mu / d eta times X, Phi = diag(Var(y)), e = y - mu.
cr2_definition <- function(X, Phi, e, cl) {
  M <- solve(crossprod(X, solve(Phi, X)))
  inv_root <- function(B) { s <- eigen(B, symmetric = TRUE); s$vectors %*% diag(ifelse(s$values > 1e-12, 1 / sqrt(s$values), 0), nrow(B)) %*% t(s$vectors) }
  meat <- matrix(0, ncol(X), ncol(X))
  for (i in split(seq_along(cl), cl)) {
    Xj <- X[i, , drop = FALSE]; Pj <- Phi[i, i, drop = FALSE]; Dj <- chol(Pj)
    Aj <- t(Dj) %*% inv_root(Dj %*% (Pj - Xj %*% M %*% t(Xj)) %*% t(Dj)) %*% Dj
    uj <- crossprod(Xj, solve(Pj, Aj %*% e[i]))
    meat <- meat + tcrossprod(uj)
  }
  M %*% meat %*% M
}

test_that("CR2 for non-gaussian models: the response-scale working model, extended to nested random effects", {
  set.seed(3); G <- 25; d <- data.frame(cl = rep(1:G, times = sample(3:8, G, TRUE))); n <- nrow(d)
  d$x <- rnorm(n); d$z <- rnorm(G)[d$cl] + rnorm(n); d$y <- rpois(n, exp(0.2 + 0.4 * d$x + 0.2 * d$z + rnorm(G, 0, 0.4)[d$cl]))
  d$nt <- sample(2:9, n, TRUE); d$s <- rbinom(n, d$nt, plogis(-0.2 + 0.5 * d$x + rnorm(G, 0, 0.5)[d$cl])); d$yc <- 1 + d$x + rnorm(G)[d$cl] + rnorm(n)
  g <- glm(y ~ x + z, poisson, d); o <- reg(y ~ x + z, d, family = poisson())
  expect_equal(as.numeric(vcov(o, type = "CR2", cluster = d$cl)), as.numeric(cr2_definition(fitted(g) * model.matrix(g), diag(fitted(g)), d$y - fitted(g), d$cl)), tolerance = 1e-8)
  gb <- glm(cbind(s, nt - s) ~ x + z, binomial, d); ob <- reg(cbind(s, nt - s) ~ x + z, d, family = binomial()); p <- fitted(gb)
  expect_equal(as.numeric(vcov(ob, type = "CR2", cluster = d$cl)), as.numeric(cr2_definition(p * (1 - p) * model.matrix(gb), diag(p * (1 - p) / d$nt), d$s / d$nt - p, d$cl)), tolerance = 1e-8)
  # the working-model code reproduces the gaussian LMM CR2
  ol <- reg(yc ~ x + z + (1 | cl), d)
  expect_equal(as.numeric(omnireg:::cr2_glm_pieces(ol, d$cl)$V), as.numeric(vcov(ol, type = "CR2")), tolerance = 1e-10)
  om <- reg(y ~ x + z + (1 | cl), d, family = poisson())
  V2 <- vcov(om, type = "CR2"); expect_true(all(eigen(V2)$values > 0))
  sm <- summary(om, vcov = "CR2")$fixed
  expect_true(all(sm$df > 5 & sm$df < G))
  expect_error(vcov(reg(y ~ x + s(z), d, family = poisson()), type = "CR2", cluster = d$cl), "nested")
})

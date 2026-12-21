# Adaptive quadrature over nested grouping factors: one node is the Laplace approximation; many nodes equal the
# marginal likelihood computed by a fixed high-order Gauss-Hermite rule at every level.

test_that("nested AGQ: Laplace at one node, exact integral at many, crossed factors refused", {
  ns <- asNamespace("omnireg")
  set.seed(5); A <- 5; B <- 3; m <- 3
  e <- expand.grid(v = 1:m, b = 1:B, a = 1:A); e$a <- factor(e$a); e$ab <- interaction(e$a, e$b); e$x <- rnorm(nrow(e))
  e$y <- rbinom(nrow(e), 1, plogis(0.2 + 0.6 * e$x + rnorm(A, 0, 0.7)[e$a] + rnorm(A * B, 0, 0.9)[as.integer(e$ab)]))
  f <- reg(y ~ x + (1 | a/b), transform(e, b = factor(b)), family = binomial(), nAGQ = 15)
  ptr <- ns$engine_ptr(f); ep <- f$epar; lv <- f$agq$nested
  expect_equal(ns$agq_dev(ptr, ep, 1L, nested = lv), ns$engine_dev(ptr, ep), tolerance = 1e-10)
  g <- vapply(f$re, `[[`, "", "group"); th <- setNames(ep[1:2], g); be <- ep[3:4]
  gh <- ns$gh_normal(100); eta0 <- drop(cbind(1, e$x) %*% be); ll <- 0
  for (a in levels(e$a)) { ia <- which(e$a == a)
    la <- vapply(gh$z, function(v1) { s <- 0
      for (bb in unique(as.character(e$ab[ia]))) { ib <- ia[e$ab[ia] == bb]
        E <- outer(eta0[ib] + th["a"] * v1, th[g != "a"] * gh$z, `+`)
        lb <- colSums(e$y[ib] * E - log1p(exp(E))); mx <- max(lb); s <- s + mx + log(sum(gh$w * exp(lb - mx))) }
      s }, 0)
    mx <- max(la); ll <- ll + mx + log(sum(gh$w * exp(la - mx))) }
  expect_equal(ns$agq_dev(ptr, ep, 25L, nested = lv), -2 * ll, tolerance = 1e-9)
  expect_lt(abs(as.numeric(logLik(f)) - as.numeric(logLik(reg(y ~ x + (1 | a/b), transform(e, b = factor(b)), family = binomial(), nAGQ = 25)))), 1e-6)
  e$c <- factor(rep(1:2, length.out = nrow(e)))
  expect_error(reg(y ~ x + (1 | a) + (1 | c), e, family = binomial(), nAGQ = 5), "nested")
})

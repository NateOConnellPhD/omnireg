test_that("the multivariate t adjustment handles singular, structured and general correlations", {
  # references computed once with mvtnorm (the union of the tail events by its exact decomposition into pieces, each
  # to 1e-8; qmvt to 1e-5; the factor case to 1e-6; the general case to 1e-7)
  ns <- asNamespace("omnireg")
  # all pairwise differences of five means: a singular correlation (rank 4)
  k <- 5; M <- t(utils::combn(k, 2, function(ij) { v <- numeric(k); v[ij[1]] <- 1; v[ij[2]] <- -1; v })); set.seed(1)
  A <- crossprod(matrix(rnorm(k * k), k)) + diag(k); R <- cov2cor(M %*% A %*% t(M))
  r <- ns$mvt_adjust_cpp(c(1.5, 2.5, 3.8, 5.5), R, 30, 0.95)
  ref1 <- c(0.5159830538, 0.09662435965, 0.004383712613, 4.240893857e-05)
  expect_lt(max(abs(r$p - ref1)), 1e-3)
  expect_lt(max(abs(r$p / ref1 - 1)[ref1 < 0.05 & ref1 >= 1e-4]), 0.02)   # 1% at three standard errors, 3% below 1e-4
  expect_lt(abs(r$p[4] / ref1[4] - 1), 0.05)
  expect_equal(r$crit, 2.80603246552, tolerance = 2e-3)
  # treatment versus control with a covariate: diagonal plus rank two, integrated over the factors
  K <- 12; set.seed(4); n <- 40 * K; d <- data.frame(a = factor(sample(sprintf("L%02d", 1:K), n, TRUE)), x = rnorm(n))
  X <- model.matrix(~ a + x, d); Lc <- cbind(0, diag(K - 1), 0); R2 <- cov2cor(Lc %*% solve(crossprod(X)) %*% t(Lc))
  fr <- ns$low_rank_factor(R2); expect_equal(ncol(fr$Lam), 2L)
  expect_equal(tcrossprod(fr$Lam) + diag(fr$psi), R2, tolerance = 1e-10)
  rf <- ns$mvt_factor_adjust(c(1, 2, 2.7, 3.5), R2, fr, 50, 0.95)
  expect_lt(max(abs(rf$p - c(0.9461831672, 0.3170523339, 0.07501317454, 0.009193310676))), 1e-5)
  expect_equal(rf$crit, 2.86825992979, tolerance = 1e-4)
  # an unstructured correlation (general lattice)
  set.seed(7); B <- matrix(rnorm(36), 6); R3 <- cov2cor(crossprod(B) + diag(6))
  expect_null(ns$low_rank_factor(R3))
  r3 <- ns$mvt_adjust_cpp(c(1.5, 2.6), R3, 0, 0.95)
  expect_lt(max(abs(r3$p - c(0.5089755325, 0.04947171592))), 1e-3)
})

test_that("Scheffe uses the rank of the contrasts and revpairwise follows emmeans's order", {
  skip_if_not_installed("emmeans")
  set.seed(9); n <- 300; d <- data.frame(f = factor(sample(letters[1:5], n, TRUE)), x = rnorm(n)); d$y <- as.numeric(d$f) / 3 + d$x + rnorm(n)
  f <- reg(y ~ f + x, d); m <- lm(y ~ f + x, d); em <- emmeans::emmeans(m, ~ f)
  for (meth in c("eff", "del.eff")) {
    a <- effects(f, ~ f, contrast = meth, adjust = "scheffe")$contrasts
    b <- as.data.frame(summary(emmeans::contrast(em, meth), adjust = "scheffe"))
    expect_equal(a$p.value, b$p.value, tolerance = 1e-8)
  }
  a <- effects(f, ~ f, contrast = "revpairwise", adjust = "none")$contrasts
  b <- as.data.frame(summary(emmeans::contrast(em, "revpairwise"), adjust = "none"))
  expect_equal(gsub(" ", "", as.character(a$contrast)), gsub(" ", "", as.character(b$contrast)))
  expect_equal(a$estimate, b$estimate, tolerance = 1e-8)
})

test_that("treatment versus control with many levels and Tukey with many levels are fast", {
  K <- 60; set.seed(10); n <- 30 * K; d <- data.frame(a = factor(sample(sprintf("L%02d", 1:K), n, TRUE)), x = rnorm(n)); d$y <- rnorm(K)[d$a] + d$x + rnorm(n)
  f <- reg(y ~ a + x, d)
  expect_lt(system.time(e <- effects(f, ~ a, contrast = "trt.vs.ctrl"))[["elapsed"]], 20)
  expect_true(all(e$contrasts$p.value >= 0 & e$contrasts$p.value <= 1))
  expect_lt(system.time(effects(f, ~ a))[["elapsed"]], 20)
})

test_that("batched Kenward-Roger df equal the one-row tests, and Type II equals its definition", {
  set.seed(4); dd <- data.frame(g = factor(rep(1:30, each = 8)), t = rep(0:7, 30), tr = factor(rep(sample(c("a", "b", "c"), 30, TRUE), each = 8)))
  dd$y <- rnorm(30)[dd$g] + 0.3 * dd$t + rnorm(30, 0, 0.1)[dd$g] * dd$t + rnorm(240)
  f <- reg(y ~ tr * t + (t | g), dd)
  L <- rbind(diag(6), c(0, 1, -1, 0, 0, 0), c(0, 0, 0, 0, 1, 1))
  one <- vapply(seq_len(nrow(L)), function(i) omnireg:::kr_test(f, L[i, , drop = FALSE])$dendf, 0)
  expect_equal(omnireg:::kr_df1(f, L), one, tolerance = 1e-10)
  # Type II hypothesis rows against the projection definition L = A2. - A21 A11^- A1.
  set.seed(2); n <- 600; d <- data.frame(f = factor(sample(3, n, TRUE)), h = factor(sample(4, n, TRUE)), x = rnorm(n)); d$y <- rnorm(n) + d$x * (d$f == 2)
  m <- reg(y ~ f * h + x * f, d); Ls <- omnireg:::type2_L(m); X <- m$X; A <- crossprod(X); asg <- attr(X, "assign")
  i <- which(attr(terms(m$formula), "term.labels") == "h"); c2 <- which(asg == i); c1 <- which(asg %in% c(0, which(attr(terms(m$formula), "term.labels") %in% c("f", "x", "f:x"))))
  L0 <- A[c2, ] - A[c2, c1] %*% solve(A[c1, c1]) %*% A[c1, ]; L0[, c1] <- 0
  expect_equal(unname(Ls$h), unname(zapsmall(L0)), tolerance = 1e-8)
})

test_that("spaghetti plots accept a time variable outside the model", {
  set.seed(3); d <- data.frame(id = factor(rep(1:20, each = 5)), visit = rep(1:5, 20), x = rnorm(100)); d$y <- rnorm(20)[d$id] + d$x + rnorm(100)
  f <- reg(y ~ x + (1 | id), d)
  g <- reg_plot_spaghetti(f, time = "visit", group = "id")
  expect_s3_class(g, "ggplot"); expect_silent(ggplot2::ggplot_build(g))
  expect_error(reg_plot_spaghetti(f, time = "nope", group = "id"), "not a column")
})

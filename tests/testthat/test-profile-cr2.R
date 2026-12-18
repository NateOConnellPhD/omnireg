test_that("profile-likelihood intervals match lme4", {
  skip_if_not_installed("lme4")
  data(sleepstudy, package = "lme4"); data(cbpp, package = "lme4")
  f <- reg(Reaction ~ Days + (Days | Subject), sleepstudy)
  p <- reg_profile(f)
  r <- suppressMessages(confint(lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy), method = "profile", signames = FALSE))
  expect_equal(unname(as.matrix(p[, c("conf.low", "conf.high")])), unname(r), tolerance = 1e-4)
  g <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial)
  q <- suppressMessages(confint(lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial), method = "profile", signames = FALSE))
  expect_equal(unname(as.matrix(reg_profile(g)[, c("conf.low", "conf.high")])), unname(q), tolerance = 1e-3)
})

test_that("CR2 equals HC2 without random effects and the dense definition with them; BM df and HTZ", {
  skip_if_not_installed("sandwich")
  data(sleepstudy, package = "lme4")
  l <- reg(Reaction ~ Days, sleepstudy)
  expect_equal(c(vcov(l, "CR2", cluster = seq_len(180))), c(sandwich::vcovHC(lm(Reaction ~ Days, sleepstudy), "HC2")), tolerance = 1e-10)
  set.seed(2); sl <- sleepstudy[sample(180, 150), ]; sl$f3 <- factor(sample(c("a", "b", "c"), 150, TRUE))
  f <- reg(Reaction ~ Days + f3 + (Days | Subject), sl)
  X <- f$X; n <- nrow(X); sub <- as.integer(factor(sl$Subject)); J <- max(sub)
  Z <- matrix(0, n, 2 * J); for (i in 1:n) { Z[i, 2 * sub[i] - 1] <- 1; Z[i, 2 * sub[i]] <- sl$Days[i] }
  V <- Z %*% kronecker(diag(J), f$varcor$Subject) %*% t(Z) + f$sigma^2 * diag(n); W <- solve(V)
  M <- solve(t(X) %*% W %*% X); IH <- diag(n) - X %*% M %*% t(X) %*% W
  e <- sl$Reaction - drop(X %*% f$beta); meat <- 0; AWX <- list()
  for (j in 1:J) { r <- which(sub == j); D <- chol(V[r, r]); B <- D %*% IH[r, ] %*% V %*% t(IH[r, ]) %*% t(D)
    eb <- eigen((B + t(B)) / 2, symmetric = TRUE); A <- t(D) %*% eb$vectors %*% diag(1 / sqrt(eb$values)) %*% t(eb$vectors) %*% D
    AWX[[j]] <- A %*% W[r, r] %*% X[r, ]; v <- t(AWX[[j]]) %*% e[r]; meat <- meat + v %*% t(v) }
  expect_equal(c(vcov(f, "CR2")), c(M %*% meat %*% M), tolerance = 1e-8)
  gvec <- function(cv) sapply(1:J, function(j) t(IH[sub == j, ]) %*% (AWX[[j]] %*% M %*% cv))
  g <- gvec(c(0, 1, 0, 0)); G <- t(g) %*% V %*% g
  expect_equal(summary(f, vcov = "CR2")$fixed$df[2], sum(diag(G))^2 / sum(G^2), tolerance = 1e-8)
  # HTZ for the 2-df test of f3, from Isserlis moments of the CR2 quadratic form
  L <- rbind(c(0, 0, 1, 0), c(0, 0, 0, 1)); gs <- lapply(1:2, function(s) gvec(L[s, ]))
  Om <- matrix(0, 2, 2); for (s in 1:2) for (t in 1:2) Om[s, t] <- sum(diag(t(gs[[s]]) %*% V %*% gs[[t]]))
  eo <- eigen(Om, symmetric = TRUE); R <- eo$vectors %*% diag(1 / sqrt(eo$values)) %*% t(eo$vectors)
  gt <- lapply(1:2, function(s) gs[[1]] * R[1, s] + gs[[2]] * R[2, s])
  Gst <- function(s, t) t(gt[[s]]) %*% V %*% gt[[t]]
  den <- 0; for (s in 1:2) for (t in 1:2) den <- den + sum(Gst(s, s) * Gst(t, t)) + sum(Gst(s, t) * t(Gst(s, t)))
  eta <- 6 / den
  a <- anova(f, vcov = "CR2"); expect_equal(a$DenDF[a$term == "f3"], eta - 1, tolerance = 1e-8)
})

sp_data <- function(nl = 40, n = 400, seed = 9) {
  set.seed(seed)
  loc <- data.frame(lx = runif(nl, 0, 10), ly = runif(nl, 0, 10))
  D <- as.matrix(dist(loc)); S <- 0.8^2 * exp(-D / 3); f <- drop(t(chol(S + diag(1e-10, nl))) %*% rnorm(nl))
  li <- sample(nl, n, TRUE); x <- rnorm(n)
  d <- data.frame(x, lx = loc$lx[li], ly = loc$ly[li], y = 1 + 0.5 * x + f[li] + rnorm(n, 0, 0.5), grp = factor(1))
  d$yc <- rpois(n, exp(0.3 + 0.3 * x + f[li]))
  d$pos <- numFactor(d$lx, d$ly); d$tpos <- numFactor(round(d$lx, 3))
  d
}

test_that("numFactor levels hold the coordinates", {
  f <- numFactor(c(2, 1, 2), c(5, 3, 5))
  expect_equal(levels(f), c("(1,3)", "(2,5)"))
  expect_equal(omnireg:::parse_coords(levels(f)), matrix(c(1, 2, 3, 5), 2))
})

test_that("exp, gau, mat, ou and rr structures match glmmTMB", {
  skip_if_not_installed("glmmTMB")
  d <- sp_data()
  d$pos_t <- glmmTMB::numFactor(d$lx, d$ly); d$tpos_t <- glmmTMB::numFactor(round(d$lx, 3))
  cases <- list(
    list(y ~ x + exp(0 + pos | grp), y ~ x + exp(pos_t + 0 | grp), gaussian()),
    list(y ~ x + gau(0 + pos | grp), y ~ x + gau(pos_t + 0 | grp), gaussian()),
    list(y ~ x + mat(0 + pos | grp), y ~ x + mat(pos_t + 0 | grp), gaussian()),
    list(yc ~ x + exp(0 + pos | grp), yc ~ x + exp(pos_t + 0 | grp), poisson()),
    list(y ~ x + ou(0 + tpos | grp), y ~ x + ou(tpos_t + 0 | grp), gaussian()))
  for (cs in cases) {
    m1 <- reg(cs[[1]], d, family = cs[[3]], REML = FALSE)
    m2 <- suppressWarnings(glmmTMB::glmmTMB(cs[[2]], d, family = cs[[3]]))
    expect_lt(abs(m1$logLik - as.numeric(logLik(m2))), 1e-4, label = deparse(cs[[1]]))
    expect_equal(unname(m1$beta), unname(glmmTMB::fixef(m2)$cond), tolerance = 1e-4)
  }
  set.seed(2); ni <- 80; nt <- 5; L <- matrix(c(1, .8, .6, .4, .2, 0, .5, -.4, .3, .6), nt, 2)
  U <- matrix(rnorm(ni * 2), ni) %*% t(L)
  dd <- expand.grid(id = factor(1:ni), trait = factor(paste0("t", 1:nt)))
  dd$y <- 1 + as.integer(dd$trait) * 0.2 + U[cbind(as.integer(dd$id), as.integer(dd$trait))] + rnorm(nrow(dd), 0, 0.5)
  r1 <- reg(y ~ trait + rr(0 + trait | id, d = 2), dd, REML = FALSE)
  r2 <- suppressWarnings(glmmTMB::glmmTMB(y ~ trait + rr(0 + trait | id, d = 2), dd))
  expect_lt(abs(r1$logLik - as.numeric(logLik(r2))), 1e-4)
  expect_equal(unname(r1$varcor$id), unname(glmmTMB::VarCorr(r2)$cond$id[, ]), tolerance = 1e-3)
  expect_equal(qr(r1$varcor$id)$rank, 2L)
})

test_that("spatial GLMM gradients (through the structure map) match finite differences; output is compact", {
  d <- sp_data(25, 200, 4)
  e <- omnireg:::fit_model(yc ~ x + exp(0 + pos | grp), d, poisson(), FALSE, NULL, NULL, NULL, NULL, "none", 1L, NULL, list(), "auto",
                           NULL, quote(reg()), environment(), devFunOnly = TRUE)
  th <- e$map$theta(e$map$start) * 0.9; par <- c(th, e$par0[-seq_along(e$map$start)] + 0.05)
  D <- function(i, h) { a <- b <- par; a[i] <- a[i] + h; b[i] <- b[i] - h
    (omnireg:::engine_dev(e$ptr, a) - omnireg:::engine_dev(e$ptr, b)) / (2 * h) }
  idx <- c(1, 2, 27, 300, length(par) - 1, length(par))
  gn <- vapply(idx, function(i) (4 * D(i, 1e-3) - D(i, 2e-3)) / 3, 0)
  expect_lt(max(abs(omnireg:::engine_grad(e$ptr, par)[idx] - gn) / pmax(1, abs(gn))), 2e-6)
  m <- reg(yc ~ x + exp(0 + pos | grp), d, family = poisson())
  out <- capture.output(print(m)); expect_true(any(grepl("range", out))); expect_lt(length(out), 30)
  rt <- omnireg:::re_table(m); expect_equal(rt$type, c("sd", "range"))
})

test_that("predictions at new positions krige the spatial random effects (glmmTMB with unobserved levels)", {
  skip_if_not_installed("glmmTMB")
  set.seed(7); gr <- expand.grid(x = 1:8, y = 1:8); k <- nrow(gr)
  b <- drop(t(chol(exp(-as.matrix(dist(gr)) / 3))) %*% rnorm(k)) * 0.8
  d <- gr[rep(seq_len(k), 3), ]; d$g <- factor(1); d$y_ <- 1 + b[rep(seq_len(k), 3)] + rnorm(3 * k, 0, 0.4)
  d$cnt <- rpois(3 * k, exp(0.5 + b[rep(seq_len(k), 3)]))
  newp <- data.frame(x = c(2.5, 4.3, 9, 0.5, 3), y = c(3.5, 6.1, 9, 2, 3)); newp$g <- factor(1)
  posall <- glmmTMB::numFactor(c(d$x, newp$x), c(d$y, newp$y))
  d$pos <- posall[seq_len(nrow(d))]; newp$pos <- posall[nrow(d) + seq_len(nrow(newp))]
  d$pos2 <- numFactor(d$x, d$y); newp$pos2 <- numFactor(newp$x, newp$y)
  m <- suppressWarnings(glmmTMB::glmmTMB(y_ ~ 1 + exp(0 + pos | g), data = d, REML = FALSE))
  o <- reg(y_ ~ 1 + exp(0 + pos2 | g), d, REML = FALSE)
  expect_equal(as.numeric(predict(o, newdata = newp)), as.numeric(predict(m, newdata = newp, allow.new.levels = TRUE)), tolerance = 1e-6)
  m2 <- suppressWarnings(glmmTMB::glmmTMB(cnt ~ 1 + mat(0 + pos | g), data = d, family = poisson()))
  o2 <- reg(cnt ~ 1 + mat(0 + pos2 | g), d, family = poisson())
  expect_equal(as.numeric(predict(o2, newdata = newp)), as.numeric(predict(m2, newdata = newp, allow.new.levels = TRUE)), tolerance = 1e-5)
  # a fitted position (3, 3) keeps its own random effect; prediction intervals use the marginal variance at new positions
  expect_equal(as.numeric(predict(o, newdata = newp[5, ])), as.numeric(predict(o, newdata = d[d$x == 3 & d$y == 3, ][1, ])))
  pi0 <- predict(o, newdata = newp, re.form = NA, interval = "prediction")
  expect_true(all(is.finite(pi0$lower)))
})

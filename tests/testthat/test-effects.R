test_that("marginal means, contrasts, interaction contrasts and slopes match emmeans", {
  skip_if_not_installed("emmeans"); skip_if_not_installed("lmerTest")
  set.seed(4); ns <- 24; d <- expand.grid(subj = factor(1:ns), cond = factor(c("a", "b", "c")), rep = 1:3)
  d$grp <- factor(ifelse(as.integer(d$subj) <= 12, "ctl", "trt")); d$x <- rnorm(nrow(d))
  d$y <- 1 + (d$cond == "b") * .5 + 0.3 * d$x + 0.4 * d$x * (d$grp == "trt") + rnorm(ns, 0, .7)[d$subj] + rnorm(nrow(d))
  d <- d[-sample(nrow(d), 20), ]
  f <- reg(y ~ cond * grp + x * grp + (1 | subj) + (1 | subj:cond), d)
  r <- lmerTest::lmer(y ~ cond * grp + x * grp + (1 | subj) + (1 | subj:cond), d)
  chk <- function(a, b, tol = 1e-4) { expect_equal(a$estimate, b$estimate, tolerance = tol); expect_equal(a$std.error, b$SE, tolerance = tol)
    expect_equal(a$df, b$df, tolerance = 1e-3); if (!is.null(b$p.value)) expect_equal(a$p.value, b$p.value, tolerance = 1e-4) }
  em <- emmeans::emmeans(r, ~ cond, lmer.df = "satterthwaite")
  e <- effects(f, ~ cond); b <- as.data.frame(summary(em)); names(b)[2] <- "estimate"; chk(e$means, b)
  chk(e$contrasts, as.data.frame(summary(pairs(em))))
  chk(effects(f, ~ cond | grp, ddf = "KR")$contrasts, as.data.frame(summary(pairs(emmeans::emmeans(r, ~ cond | grp, lmer.df = "kenward-roger")))))
  chk(effects(f, ~ cond * grp)$interaction,
      as.data.frame(summary(emmeans::contrast(emmeans::emmeans(r, ~ cond * grp, lmer.df = "satterthwaite"), interaction = c("pairwise", "pairwise")))))
  et <- emmeans::emtrends(r, ~ grp, var = "x", lmer.df = "satterthwaite"); es <- effects(f, ~ x | grp)
  b <- as.data.frame(summary(et)); names(b)[2] <- "estimate"; chk(es$slopes, b); chk(es$contrasts, as.data.frame(summary(pairs(et))))
  # Dunnett: the exact multivariate-t adjustment (emmeans's adjust = "mvt"; randomized quasi-Monte Carlo on both sides)
  skip_if_not_installed("mvtnorm")
  set.seed(1); et <- effects(f, ~ cond, contrast = "trt.vs.ctrl")$contrasts
  set.seed(1); bt <- as.data.frame(summary(emmeans::contrast(em, "trt.vs.ctrl"), adjust = "mvt"))
  expect_equal(et$estimate, bt$estimate, tolerance = 1e-4); expect_equal(et$std.error, bt$SE, tolerance = 1e-4)
  expect_equal(et$p.value, bt$p.value, tolerance = 2e-3)
  chk(effects(f, ~ cond, adjust = "holm")$contrasts, as.data.frame(summary(pairs(em, adjust = "holm"))))
})

test_that("ordinal latent means match emmeans on clmm", {
  skip_if_not_installed("emmeans"); skip_if_not_installed("ordinal")
  data(wine, package = "ordinal")
  o <- reg(rating ~ temp * contact + (1 | judge), wine, family = cumulative(), nAGQ = 10)
  c1 <- ordinal::clmm(rating ~ temp * contact + (1 | judge), data = wine, nAGQ = 10)
  a <- reg_means(o, ~ temp | contact); b <- as.data.frame(summary(emmeans::emmeans(c1, ~ temp | contact)))
  expect_equal(a$estimate, b$emmean, tolerance = 1e-4); expect_equal(a$std.error, b$SE, tolerance = 1e-3)
  p <- reg_means(o, ~ temp, type = "prob"); expect_equal(as.numeric(tapply(p$estimate, p$temp, sum)), c(1, 1), tolerance = 1e-10)
})

test_that("bias-adjusted back-transformed means: exact second-order adjustment, as emmeans", {
  set.seed(1); d <- data.frame(g = factor(rep(c("a", "b", "c"), 40)), x = rnorm(120)); d$y <- rpois(120, exp(0.3 + 0.4 * (d$g == "b") + 0.2 * d$x))
  for (lk in c("logit", "probit", "cloglog")) {
    f <- reg(cbind(y, 10) ~ g + x, d, family = binomial(link = lk)); fam <- stats::binomial(link = lk)
    rl <- reg_means(f, ~ g, type = "link"); rb <- reg_means(f, ~ g, type = "response", bias_adjust = TRUE, sigma = 0.6)
    h <- 1e-4; e <- rl$estimate
    d1 <- (fam$mu.eta(e + h) - fam$mu.eta(e - h)) / (2 * h)
    expect_equal(rb$estimate, fam$linkinv(e) + 0.18 * d1, tolerance = 1e-7)
  }
  f <- reg(y ~ g + x, d, family = poisson()); rb <- reg_means(f, ~ g, type = "response", bias_adjust = TRUE, sigma = 0.5)
  rl <- reg_means(f, ~ g, type = "link")
  expect_equal(rb$estimate, exp(rl$estimate) * 1.125, tolerance = 1e-12); expect_equal(rb$std.error, exp(rl$estimate) * 1.125 * rl$std.error, tolerance = 1e-12)
  skip_if_not_installed("emmeans")
  m <- stats::glm(y ~ g + x, stats::poisson, d)
  e <- summary(emmeans::emmeans(m, "g", type = "response", bias.adjust = TRUE, sigma = 0.5))
  expect_equal(rb$estimate, e$rate, tolerance = 1e-7); expect_equal(rb$std.error, e$SE, tolerance = 1e-5)
})

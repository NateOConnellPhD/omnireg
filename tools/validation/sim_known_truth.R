# Simulations with known parameters: coverage of fixed effects and variance components, type I error, bias.
# These do not depend on any other package. Run: Rscript tools/validation/sim_known_truth.R [nsim]
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
suppressMessages({ library(omnireg); library(future.apply) })
options(omnireg.threads = 1)
plan(multicore, workers = max(1, parallel::detectCores() - 0))
args <- commandArgs(TRUE); nsim <- if (length(args)) as.integer(args[1]) else 500L
covers <- function(ci, truth) as.numeric(ci[, 1] <= truth & truth <= ci[, 2])

# ---- linear mixed model: (1 + x | g), a within-group slope and a null group-level covariate
sim_lmm <- function(G, m, seed) {
  set.seed(seed); g <- rep(seq_len(G), each = m); x <- rnorm(G * m); w <- rep(rnorm(G), each = m)
  S <- matrix(c(1, 0.3 * 0.5, 0.3 * 0.5, 0.25), 2); b <- MASS::mvrnorm(G, c(0, 0), S)
  y <- 1 + 0.5 * x + 0 * w + b[g, 1] + b[g, 2] * x + rnorm(G * m)
  data.frame(y, x, w, g = factor(g))
}
lmm_one <- function(s, G, m) {
  d <- sim_lmm(G, m, s); f <- reg(y ~ x + w + (1 + x | g), d)
  ciz <- confint(f, ddf = "asymptotic")["x", , drop = FALSE]; cis <- confint(f, ddf = "satterthwaite")["x", , drop = FALSE]
  cik <- confint(f, ddf = "kenward-roger")["x", , drop = FALSE]
  ps <- summary(f, ddf = "satterthwaite")$fixed; pk <- summary(f, ddf = "kenward-roger")$fixed; pz <- summary(f, ddf = "asymptotic")$fixed
  cp <- tryCatch(confint(f, method = "profile"), error = function(e) NULL)
  vc <- f$varcor$g; est <- c(sd0 = sqrt(vc[1, 1]), sd1 = sqrt(vc[2, 2]), rho = vc[1, 2] / sqrt(vc[1, 1] * vc[2, 2]), sigma = f$sigma)
  truth <- c(1, 0.5, 0.3, 1)
  prof <- if (is.null(cp)) rep(NA, 4) else covers(cp[c("sd_(Intercept)|g", "sd_x|g", "cor_x.(Intercept)|g", "sigma"), , drop = FALSE], truth)
  c(cov_z = covers(ciz, 0.5), cov_satt = covers(cis, 0.5), cov_kr = covers(cik, 0.5),
    rej_z = pz$p.value[pz$term == "w"] < 0.05, rej_satt = ps$p.value[ps$term == "w"] < 0.05, rej_kr = pk$p.value[pk$term == "w"] < 0.05,
    prof_sd0 = prof[1], prof_sd1 = prof[2], prof_rho = prof[3], prof_sigma = prof[4], est - truth)
}

# ---- boundary: the true random-slope variance is 0; LRT of (1 | g) against (1 + x | g)
lrt_one <- function(s, G = 30, m = 8) {
  set.seed(s); g <- rep(seq_len(G), each = m); x <- rnorm(G * m); y <- 1 + 0.5 * x + rnorm(G)[g] + rnorm(G * m)
  d <- data.frame(y, x, g = factor(g))
  f0 <- reg(y ~ x + (1 | g), d); f1 <- reg(y ~ x + (1 + x | g), d)
  lr <- max(0, 2 * (f1$logLik - f0$logLik)); a <- anova(f0, f1)
  c(naive = stats::pchisq(lr, 2, lower.tail = FALSE) < 0.05,
    mixture = 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE) + 0.5 * stats::pchisq(lr, 2, lower.tail = FALSE) < 0.05,
    anova = utils::tail(a$p.value, 1) < 0.05)
}

# ---- GLMMs: binomial, Poisson, cumulative logit with a random intercept (SD 1, 0.6, 0.8)
glmm_one <- function(s, fam) {
  set.seed(s); G <- 50; m <- 10; g <- rep(seq_len(G), each = m); x <- rnorm(G * m); w <- rep(rnorm(G), each = m)
  sdu <- switch(fam, binomial = 1, poisson = 0.6, ordinal = 0.8); u <- rnorm(G, 0, sdu)[g]
  eta <- 0.7 * x + 0 * w + u
  d <- data.frame(x, w, g = factor(g))
  if (fam == "binomial") { d$y <- rbinom(G * m, 1, plogis(-0.5 + eta)); f <- reg(y ~ x + w + (1 | g), d, family = binomial()) }
  if (fam == "poisson") { d$y <- rpois(G * m, exp(0.3 + eta)); f <- reg(y ~ x + w + (1 | g), d, family = poisson()) }
  if (fam == "ordinal") { d$y <- cut(eta + rlogis(G * m), c(-Inf, -1, 0.5, 2, Inf), ordered_result = TRUE); f <- reg(y ~ x + w + (1 | g), d, family = cumulative()) }
  sx <- summary(f)$fixed
  cp <- tryCatch(confint(f, method = "profile"), error = function(e) NULL)
  c(cov_wald = covers(confint(f)["x", , drop = FALSE], 0.7), rej_w = sx$p.value[sx$term == "w"] < 0.05,
    cov_prof_beta = if (is.null(cp)) NA else covers(cp["x", , drop = FALSE], 0.7),
    cov_prof_sd = if (is.null(cp)) NA else covers(cp["sd_(Intercept)|g", , drop = FALSE], sdu),
    bias_beta = unname(f$beta["x"]) - 0.7, bias_sd = sqrt(f$varcor$g[1]) - sdu)
}

summ <- function(R, label) {
  m <- colMeans(R, na.rm = TRUE); se <- apply(R, 2, function(v) stats::sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))))
  data.frame(scenario = label, metric = names(m), value = round(m, 4), mc_se = round(se, 4), row.names = NULL)
}
run <- function(f, ...) do.call(rbind, future_lapply(seq_len(nsim), f, ..., future.seed = TRUE))
out <- rbind(summ(run(lmm_one, G = 30, m = 8), "LMM G=30 m=8"), summ(run(lmm_one, G = 10, m = 6), "LMM G=10 m=6"),
             summ(run(lrt_one), "LRT, slope variance 0"),
             summ(run(glmm_one, fam = "binomial"), "binomial GLMM"), summ(run(glmm_one, fam = "poisson"), "Poisson GLMM"),
             summ(run(glmm_one, fam = "ordinal"), "ordinal GLMM"))
print(out, row.names = FALSE)

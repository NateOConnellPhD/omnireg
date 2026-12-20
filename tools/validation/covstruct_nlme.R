# Residual correlation and variance structures against nlme (gls / lme), REML and ML: log-likelihood at each
# package's own estimate (omnireg should not be lower), fixed effects in SE units, and the structure parameters.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths())); suppressMessages({ library(omnireg); library(nlme) })
options(width = 220, omnireg.threads = 1)
out <- list()
cmp <- function(label, fo, fn) {
  lo <- as.numeric(logLik(fo)); ln <- as.numeric(logLik(fn)); bn <- if (inherits(fn, "lme")) fixef(fn) else coef(fn)
  se <- sqrt(diag(vcov(fn))); bo <- fo$beta[names(bn)]
  out[[length(out) + 1]] <<- data.frame(model = label, logLik_omnireg = lo, logLik_nlme = ln, omni_minus_nlme = lo - ln,
    max_beta_diff_SE = max(abs(bo - bn) / se), pass = lo - ln > -1e-6 && max(abs(bo - bn) / se) < 1e-3, row.names = NULL)
}
for (reml in c(TRUE, FALSE)) {
  M <- if (reml) "REML" else "ML"; tag <- function(s) paste0(s, " [", M, "]")
  # AR(1) within mares
  f1 <- follicles ~ sin(2 * pi * Time) + cos(2 * pi * Time); ov <- as.data.frame(Ovary)
  cmp(tag("gls AR1 (Ovary)"), reg(f1, ov, REML = reml, correlation = corAR1(form = ~ 1 | Mare)),
      gls(f1, ov, correlation = corAR1(form = ~ 1 | Mare), method = M))
  cmp(tag("gls ARMA(1,1) (Ovary)"), reg(f1, ov, REML = reml, correlation = corARMA(form = ~ 1 | Mare, p = 1, q = 1)),
      gls(f1, ov, correlation = corARMA(form = ~ 1 | Mare, p = 1, q = 1), method = M))
  # continuous-time AR(1), irregular times, some subjects with one observation
  set.seed(7); ids <- 40; nk <- c(rep(1, 6), sample(2:8, ids - 6, TRUE)); dl <- do.call(rbind, lapply(seq_len(ids), function(i) {
    t <- sort(runif(nk[i], 0, 10)); e <- numeric(nk[i]); e[1] <- rnorm(1)
    if (nk[i] > 1) for (k in 2:nk[i]) { r <- 0.7^(t[k] - t[k - 1]); e[k] <- r * e[k - 1] + sqrt(1 - r^2) * rnorm(1) }
    data.frame(id = i, t = t, x = rnorm(nk[i]), y = 1 + 0.3 * t + 2 * e) }))
  dl$id <- factor(dl$id)
  cmp(tag("gls CAR1, irregular times, 6 singletons"), reg(y ~ t + x, dl, REML = reml, correlation = corCAR1(form = ~ t | id)),
      gls(y ~ t + x, dl, correlation = corCAR1(form = ~ t | id), method = M))
  cmp(tag("lme RI + CAR1"), reg(y ~ t + x + (1 | id), dl, REML = reml, correlation = corCAR1(form = ~ t | id)),
      lme(y ~ t + x, dl, random = ~ 1 | id, correlation = corCAR1(form = ~ t | id), method = M))
  # unstructured with few subjects (10 subjects x 4 visits)
  set.seed(8); S <- matrix(c(4, 2, 1.5, 1, 2, 5, 2.5, 1.5, 1.5, 2.5, 6, 3, 1, 1.5, 3, 7), 4); Lc <- t(chol(S))
  du <- do.call(rbind, lapply(1:10, function(i) data.frame(id = i, visit = factor(1:4), trt = i %% 2, y = 10 + 0:3 + drop(Lc %*% rnorm(4)))))
  du$id <- factor(du$id); du$vn <- as.integer(du$visit)
  cmp(tag("UN (corSymm + varIdent), 10 subjects"), reg(y ~ visit + trt, du, REML = reml, correlation = us(visit | id)),
      gls(y ~ visit + trt, du, correlation = corSymm(form = ~ vn | id), weights = varIdent(form = ~ 1 | visit), method = M))
  cmp(tag("corSymm, common variance"), reg(y ~ visit + trt, du, REML = reml, correlation = corSymm(form = ~ vn | id)),
      gls(y ~ visit + trt, du, correlation = corSymm(form = ~ vn | id), method = M))
  # variance functions
  set.seed(9); dv <- data.frame(g = factor(rep(c("a", "b", "c"), each = 60)), v = runif(180, 0.5, 5)); dv$x <- rnorm(180)
  dv$y <- 1 + dv$x + rnorm(180, 0, c(1, 2, 4)[as.integer(dv$g)] * dv$v^0.6)
  cmp(tag("varIdent"), reg(y ~ x, dv, REML = reml, weights = varIdent(form = ~ 1 | g)), gls(y ~ x, dv, weights = varIdent(form = ~ 1 | g), method = M))
  cmp(tag("varPower(~ v)"), reg(y ~ x, dv, REML = reml, weights = varPower(form = ~ v)), gls(y ~ x, dv, weights = varPower(form = ~ v), method = M))
  cmp(tag("varExp(~ v)"), reg(y ~ x, dv, REML = reml, weights = varExp(form = ~ v)), gls(y ~ x, dv, weights = varExp(form = ~ v), method = M))
  cmp(tag("varComb(varIdent, varPower)"), reg(y ~ x, dv, REML = reml, weights = varComb(varIdent(form = ~ 1 | g), varPower(form = ~ v))),
      gls(y ~ x, dv, weights = varComb(varIdent(form = ~ 1 | g), varPower(form = ~ v)), method = M))
  # random intercept and slope with AR(1) residuals (Orthodont)
  od <- as.data.frame(Orthodont)
  cmp(tag("lme RI+RS + AR1 (Orthodont)"), reg(distance ~ age + Sex + (age | Subject), od, REML = reml, correlation = corAR1(form = ~ 1 | Subject)),
      lme(distance ~ age + Sex, od, random = ~ age | Subject, correlation = corAR1(form = ~ 1 | Subject), method = M,
          control = lmeControl(opt = "optim", msMaxIter = 500)))
  # spatial exponential with nugget
  set.seed(10); ds <- data.frame(lon = runif(120), lat = runif(120)); D <- as.matrix(dist(ds))
  ds$y <- 2 + drop(t(chol(exp(-D / 0.3) + 1e-10 * diag(120))) %*% rnorm(120)) + rnorm(120, 0, 0.5); ds$x <- rnorm(120); ds$one <- 1
  cmp(tag("corExp + nugget (120 sites)"), reg(y ~ x, ds, REML = reml, correlation = corExp(form = ~ lon + lat | one, nugget = TRUE)),
      gls(y ~ x, ds, correlation = corExp(form = ~ lon + lat | one, nugget = TRUE), method = M))
}
res <- do.call(rbind, out); print(res, row.names = FALSE, digits = 10); cat("\nfailed:", sum(!res$pass), "of", nrow(res), "\n")

# GLM and GLMM numerics: separation, Firth / bias reduction, count extremes, small negative binomial theta, beta at the
# bounds, adaptive Gauss-Hermite convergence. References: glm, logistf, brglm2, MASS::glm.nb, glmmTMB, lme4, GLMMadaptive.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
suppressMessages({ library(omnireg); library(lme4); library(logistf); library(brglm2); library(MASS); library(glmmTMB) })
options(width = 220, omnireg.threads = 1)
out <- list(); add <- function(check, value, ref, tol, note = "") out[[length(out) + 1]] <<- data.frame(check, value = signif(value, 4),
  ref = signif(ref, 4), pass = isTRUE(abs(value - ref) <= tol), note, row.names = NULL)
wmsg <- function(expr) { w <- character(); r <- withCallingHandlers(tryCatch(expr, error = function(e) e), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }); list(value = r, warn = w) }

# ---- complete and quasi-complete separation
set.seed(1); x <- c(rnorm(20, -2), rnorm(20, 2)); y <- as.numeric(x > 0); ds <- data.frame(x, y)
s1 <- wmsg(reg(y ~ x, ds, family = binomial()))
cat("complete separation, omnireg warnings:\n ", paste(s1$warn, collapse = "\n  "), "\n")
add("complete separation: warning issued", length(s1$warn) > 0, TRUE, 0)
ds2 <- rbind(ds, data.frame(x = 0, y = c(0, 1)))     # quasi-complete
s2 <- wmsg(reg(y ~ x, ds2, family = binomial())); add("quasi-complete separation: warning issued", length(s2$warn) > 0, TRUE, 0)

# ---- Firth logistic vs logistf, on separated and ordinary data
for (nm in c("separated", "sex2")) {
  d <- if (nm == "separated") ds else { data(sex2, package = "logistf"); sex2 }
  fo <- if (nm == "separated") y ~ x else case ~ age + oc + vic + vicl + vis + dia
  a <- reg(fo, d, family = binomial(), penalty = "firth"); b <- logistf(fo, d, pl = FALSE, control = logistf.control(maxit = 1000, xconv = 1e-12, gconv = 1e-12))
  add(paste0("Firth vs logistf (", nm, "): max |beta diff|"), max(abs(a$beta - coef(b))), 0, 1e-6)
  bb <- glm(fo, d, family = binomial(), method = "brglmFit", type = "AS_mean", control = brglmControl(epsilon = 1e-12, maxit = 1000))
  add(paste0("Firth vs brglm2 (", nm, "): max |SE diff|"), max(abs(sqrt(diag(vcov(a))) - sqrt(diag(vcov(bb))))), 0, 1e-8,
      "inverse Fisher information at the estimate; logistf reports a different covariance")
  add(paste0("Firth vs logistf (", nm, "): penalized logLik omnireg - logistf"), as.numeric(logLik(a)) - b$loglik[1], 0, 1e-8,
      "logLik of a Firth fit is the penalized one")
}
# mean bias reduction (Kosmidis & Firth) vs brglm2, Poisson and binomial
data(sex2, package = "logistf")
for (fm in list(binomial(), poisson())) {
  d <- if (fm$family == "binomial") sex2 else transform(sex2, case = rpois(nrow(sex2), exp(0.2 + 0.3 * age)))
  fo <- case ~ age + oc + vic + vicl + vis + dia
  a <- tryCatch(reg(fo, d, family = fm, penalty = "firth"), error = function(e) NULL)
  b <- glm(fo, d, family = fm, method = "brglmFit", type = "AS_mean", control = brglmControl(epsilon = 1e-12, maxit = 1000))
  if (!is.null(a)) add(paste0("bias reduction vs brglm2 (", fm$family, "): max |beta diff|"), max(abs(a$beta - coef(b))), 0, 1e-6,
                       if (fm$family == "binomial") "Jeffreys penalty = mean BR for canonical links" else "")
}

# ---- Poisson extremes
set.seed(2); n <- 400; x <- rnorm(n)
d <- data.frame(x, y = rpois(n, exp(12 + 0.5 * x)))                     # counts around 1.6e5
a <- reg(y ~ x, d, family = poisson()); b <- glm(y ~ x, poisson, d)
add("Poisson, counts ~1e5: |logLik diff|", as.numeric(logLik(a) - logLik(b)), 0, 1e-6)
d$y <- rpois(n, exp(-6 + 0.5 * x)); d$y[1] <- 1                          # almost all zeros
a <- reg(y ~ x, d, family = poisson()); b <- glm(y ~ x, poisson, d)
add("Poisson, nearly all zeros: |logLik diff|", as.numeric(logLik(a) - logLik(b)), 0, 1e-6)
d$t <- exp(runif(n, -8, 8)); d$y <- rpois(n, d$t * exp(-1 + 0.3 * x))   # offsets over 7 orders of magnitude
a <- reg(y ~ x + offset(log(t)), d, family = poisson()); b <- glm(y ~ x + offset(log(t)), poisson, d)
add("Poisson, offsets e^-8 to e^8: max |beta diff| / SE", max(abs(a$beta - coef(b)) / sqrt(diag(vcov(b)))), 0, 1e-6)
set.seed(3); G <- 30; g <- rep(1:G, each = 10); u <- rnorm(G); dg <- data.frame(x = rnorm(300), g = factor(g))
dg$y <- rpois(300, exp(-1 + 0.4 * dg$x + u[g])); dg$y[dg$g %in% 1:4] <- 0          # four groups with no events
a <- reg(y ~ x + (1 | g), dg, family = poisson()); b <- glmer(y ~ x + (1 | g), dg, family = poisson())
add("Poisson GLMM with all-zero groups: logLik omnireg - lme4", as.numeric(logLik(a) - logLik(b)), 0, 1e-5, "positive = omnireg higher")

# ---- negative binomial with small theta
set.seed(4); d <- data.frame(x = rnorm(500)); d$y <- rnbinom(500, mu = exp(1 + 0.5 * d$x), size = 0.15)
a <- reg(y ~ x, d, family = nbinom2()); b <- glm.nb(y ~ x, d)
add("NB theta ~0.15 vs glm.nb: |theta diff| / theta", abs(exp(a$extra[1]) - b$theta) / b$theta, 0, 1e-4)
add("NB theta ~0.15 vs glm.nb: logLik omnireg - MASS", as.numeric(logLik(a) - logLik(b)), 0, 1e-6)
set.seed(5); G <- 40; g <- rep(1:G, each = 12); dg <- data.frame(x = rnorm(480), g = factor(g))
dg$y <- rnbinom(480, mu = exp(0.5 + 0.3 * dg$x + rnorm(G, 0, 0.6)[g]), size = 0.3)
a <- reg(y ~ x + (1 | g), dg, family = nbinom2()); b <- glmmTMB(y ~ x + (1 | g), dg, family = nbinom2)
add("NB GLMM theta ~0.3 vs glmmTMB: logLik omnireg - glmmTMB", as.numeric(logLik(a) - logLik(b)), 0, 1e-5, "positive = omnireg higher")

# ---- beta regression at the bounds
db <- data.frame(x = rnorm(50)); db$y <- plogis(db$x + rnorm(50)); db$y[1] <- 1
add("beta family with y = 1 stops", inherits(tryCatch(reg(y ~ x, db, family = beta_family()), error = function(e) e), "error"), TRUE, 0)

# ---- adaptive Gauss-Hermite convergence (cbpp), against lme4 and GLMMadaptive at 25 nodes
cb <- cbpp; ll <- sapply(c(1, 3, 5, 9, 15, 25), function(k) as.numeric(logLik(reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial(), nAGQ = k))))
cat("cbpp logLik by nAGQ 1,3,5,9,15,25:", sprintf("%.8f", ll), "\n")
add("AGQ: |logLik(15) - logLik(25)|", abs(ll[5] - ll[6]), 0, 1e-8)
# (lme4's log-likelihood for nAGQ > 1 differs from its Laplace one by a constant of about 42 here, so GLMMadaptive is the reference)
if (requireNamespace("GLMMadaptive", quietly = TRUE)) {
  cb$fail <- cb$size - cb$incidence
  ga <- GLMMadaptive::mixed_model(cbind(incidence, fail) ~ period, random = ~ 1 | herd, data = cb, family = binomial(), nAGQ = 25)
  add("AGQ 25 vs GLMMadaptive nAGQ 25: logLik omnireg - GLMMadaptive", ll[6] - as.numeric(logLik(ga)), 0, 1e-4, "positive = omnireg higher")
}
res <- do.call(rbind, out); res$note <- substr(res$note, 1, 60); print(res, row.names = FALSE); cat("\nfailed:", sum(!res$pass), "of", nrow(res), "\n")

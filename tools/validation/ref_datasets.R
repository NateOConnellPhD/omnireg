# Reference datasets: each package's deviance evaluated at both packages' estimates (lme4 / glmmTMB / ordinal / nlme),
# independent Laplace evaluators written here for the cases where the references disagree, and optimum checks.
# Run from the package root: Rscript tools/validation/ref_datasets.R
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
source(file.path("tools", "validation", "harness.R"))
suppressMessages({ library(ordinal); library(glmmTMB) }); options(width = 250, omnireg.threads = 1)
res <- list()
data(sleepstudy, package = "lme4")
for (reml in c(TRUE, FALSE)) res[[length(res) + 1]] <- cross_lmm(paste0("sleepstudy ", if (reml) "REML" else "ML"),
  reg(Reaction ~ Days + (Days | Subject), sleepstudy, REML = reml), lmer(Reaction ~ Days + (Days | Subject), sleepstudy, REML = reml))
res[[length(res) + 1]] <- cross_lmm("sleepstudy uncorrelated", reg(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), sleepstudy),
                                    lmer(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), sleepstudy))
res[[length(res) + 1]] <- cross_lmm("Penicillin crossed", reg(diameter ~ 1 + (1 | plate) + (1 | sample), Penicillin), lmer(diameter ~ 1 + (1 | plate) + (1 | sample), Penicillin))
res[[length(res) + 1]] <- cross_lmm("Pastes nested", reg(strength ~ 1 + (1 | batch/cask), Pastes), lmer(strength ~ 1 + (1 | batch/cask), Pastes))
Or <- as.data.frame(nlme::Orthodont)
res[[length(res) + 1]] <- cross_lmm("Orthodont slopes", reg(distance ~ age + Sex + (age | Subject), Or), lmer(distance ~ age + Sex + (age | Subject), Or))
f1 <- cbind(incidence, size - incidence) ~ period + (1 | herd)
res[[length(res) + 1]] <- cross_glmm("cbpp Laplace", reg(f1, cbpp, family = binomial()), glmer(f1, cbpp, family = binomial()), f1, cbpp, binomial())
if (requireNamespace("mlmRev", quietly = TRUE)) {
  data(Contraception, package = "mlmRev"); Co <- Contraception; Co$use01 <- as.integer(Co$use == "Y")
  f2 <- use01 ~ age + I(age^2) + urban + livch + (urban | district)
  res[[length(res) + 1]] <- cross_glmm("Contraception slopes", reg(f2, Co, family = binomial()), suppressWarnings(glmer(f2, Co, family = binomial())), f2, Co, binomial())
}
gt <- grouseticks; gt$cHEIGHT <- gt$HEIGHT - mean(gt$HEIGHT)
f3 <- TICKS ~ YEAR + cHEIGHT + (1 | BROOD) + (1 | INDEX) + (1 | LOCATION)
res[[length(res) + 1]] <- cross_glmm("grouseticks Poisson", reg(f3, gt, family = poisson()), glmer(f3, gt, family = poisson()), f3, gt, poisson())
t1 <- system.time(fo <- reg(y ~ service + (1 | s) + (1 | d) + (1 | dept), InstEval))[3]
t2 <- system.time(fl <- lmer(y ~ service + (1 | s) + (1 | d) + (1 | dept), InstEval))[3]
res[[length(res) + 1]] <- cross_lmm("InstEval crossed (73k rows)", fo, fl)
R <- verdict(do.call(rbind, res))
print(R[, c("model", "omni_dev_at_omni", "omni_dev_at_ref", "ref_dev_at_ref", "ref_dev_at_omni", "max_beta_diff_SE", "grad_SE", "min_eig",
            "omni_better_own", "omni_better_ref", "optimum")], digits = 12, row.names = FALSE)
cat(sprintf("\nInstEval time: omnireg %.1f s, lme4 %.1f s\n", t1, t2))
# a comparison passes when omnireg's optimum is at least as good by both packages' objectives and is a stationary point
pass_rows <- R$omni_better_own & R$omni_better_ref & R$optimum

cat("\nIndependent evaluators (written here) where references disagree\n")
# cbpp: Laplace deviance with the conditional modes solved to machine precision
X <- model.matrix(~ period, cbpp); g <- as.integer(cbpp$herd); y <- cbpp$incidence; nn <- cbpp$size
lap <- function(th, b) { u <- numeric(15); eta0 <- drop(X %*% b)
  for (it in 1:100) { eta <- eta0 + th * u[g]; mu <- plogis(eta); gr <- th * tapply(y - nn * mu, g, sum) - u; H <- th^2 * tapply(nn * mu * (1 - mu), g, sum) + 1
    st <- gr / H; u <- u + st; if (max(abs(st)) < 1e-14) break }
  eta <- eta0 + th * u[g]; mu <- plogis(eta); H <- th^2 * tapply(nn * mu * (1 - mu), g, sum) + 1
  -2 * sum(dbinom(y, nn, mu, log = TRUE)) + sum(log(H)) + sum(u^2) }
fo <- reg(f1, cbpp, family = binomial()); fl <- glmer(f1, cbpp, family = binomial())
po <- c(sqrt(fo$varcor$herd[1]), fo$beta); pl <- c(getME(fl, "theta"), fixef(fl))
cat(sprintf("  cbpp Laplace deviance: at omnireg's estimate %.10f, at lme4's %.10f (lower is better)\n", lap(po[1], po[-1]), lap(pl[1], pl[-1])))
# wine: cumulative-logit Laplace deviance with analytic derivatives
data(wine, package = "ordinal")
fo <- reg(rating ~ temp + contact + (1 | judge), wine, family = cumulative()); fc <- clmm(rating ~ temp + contact + (1 | judge), data = wine)
X <- model.matrix(~ temp + contact, wine)[, -1]; y <- as.integer(wine$rating); g <- as.integer(wine$judge)
lap_ord <- function(th, b, s) {
  G <- max(g); u <- numeric(G); eta0 <- drop(X %*% b); tt <- c(-Inf, th, Inf)
  der <- function(eta) { a <- tt[y + 1] - eta; bb <- tt[y] - eta; A <- plogis(a); B <- plogis(bb); fa <- dlogis(a); fb <- dlogis(bb)
    P <- A - B; P1 <- -fa + fb; P2 <- fa * (1 - 2 * A) - fb * (1 - 2 * B); list(l = log(P), d1 = P1 / P, d2 = P2 / P - (P1 / P)^2) }
  for (it in 1:200) { d <- der(eta0 + s * u[g]); gr <- s * tapply(d$d1, g, sum) - u; H <- -s^2 * tapply(d$d2, g, sum) + 1
    st <- gr / H; u <- u + st; if (max(abs(st)) < 1e-14) break }
  d <- der(eta0 + s * u[g]); H <- -s^2 * tapply(d$d2, g, sum) + 1
  -2 * sum(d$l) + sum(log(H)) + sum(u^2) }
cat(sprintf("  wine Laplace deviance: at omnireg's estimate %.10f, at clmm's %.10f; reported: omnireg %.10f, clmm %.10f\n",
            lap_ord(fo$thresholds, fo$beta, sqrt(fo$varcor$judge[1])), lap_ord(fc$alpha, fc$beta, fc$ST$judge[1]),
            -2 * as.numeric(logLik(fo)), -2 * as.numeric(logLik(fc))))
# grouseticks negative binomial: glmmTMB's own objective at both estimates
f4 <- TICKS ~ YEAR + cHEIGHT + (1 | BROOD) + (1 | LOCATION)
fo <- reg(f4, gt, family = nbinom2()); ft <- suppressWarnings(glmmTMB(f4, gt, family = nbinom2()))
pt <- ft$fit$par; nmp <- names(pt); po <- pt; po[nmp == "beta"] <- fo$beta[names(fixef(ft)$cond)]
th_o <- if (!is.null(fo$family_params)) fo$family_params$estimate[1] else exp(fo$extra[1]); po[nmp == "betadisp"] <- log(th_o)
vn <- names(VarCorr(ft)$cond); po[nmp == "theta"] <- log(sqrt(sapply(vn, function(v) fo$varcor[[v]][1])))
cat(sprintf("  grouseticks NB, glmmTMB objective: at glmmTMB's estimate %.10f, at omnireg's %.10f; theta %.6f vs %.6f\n",
            ft$obj$fn(pt), ft$obj$fn(po), th_o, sigma(ft)))
fo <- reg(distance ~ age + Sex + (age | Subject), Or, REML = FALSE); fn <- nlme::lme(distance ~ age + Sex, random = ~ age | Subject, data = Or, method = "ML")
cat(sprintf("  Orthodont ML vs nlme: logLik %.10f vs %.10f; max beta difference %.2e SE\n", as.numeric(logLik(fo)), as.numeric(logLik(fn)),
            max(abs(fo$beta - nlme::fixef(fn)) / sqrt(diag(vcov(fn))))))
cat("\nfailed:", sum(!pass_rows), "of", length(pass_rows), "\n")

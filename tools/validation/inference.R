# Inference against lmerTest / pbkrtest (Satterthwaite and Kenward-Roger), emmeans (marginal means, contrasts,
# multiplicity adjustments), sandwich (cluster-robust CR0-CR3 for lm / glm), an explicit implementation of the
# Pustejovsky-Tipton CR2 for a mixed model, and log-likelihood parameter counts.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
suppressMessages({ library(omnireg); library(lme4); library(lmerTest); library(pbkrtest); library(emmeans); library(sandwich); library(glmmTMB) })
options(width = 220, omnireg.threads = 1); out <- list()
source(file.path("tools", "validation", "harness.R"))   # theta_for(), lme4_terms()
add <- function(check, disc, tol) out[[length(out) + 1]] <<- data.frame(check, discrepancy = signif(disc, 3), tol, pass = isTRUE(disc <= tol), row.names = NULL)
rd <- function(a, b) { if (!length(a) || length(a) != length(b) || anyNA(a)) return(Inf); max(abs(a - b) / pmax(abs(b), 1e-300)) }

# ---- Satterthwaite and Kenward-Roger t tests and F tests (balanced, unbalanced, crossed)
data(sleepstudy, package = "lme4"); set.seed(11); ss_u <- sleepstudy[-sample(nrow(sleepstudy), 40), ]
ss_u$grp <- factor(as.integer(ss_u$Subject) %% 3)
cases <- list(list("sleepstudy", Reaction ~ Days + (Days | Subject), sleepstudy),
              list("sleepstudy unbalanced + between factor", Reaction ~ Days * grp + (Days | Subject), ss_u),
              list("Penicillin crossed", diameter ~ 1 + (1 | plate) + (1 | sample), as.data.frame(Penicillin)))
for (cs in cases) {
  # lmerTest evaluated at omnireg's estimates (lme4 restarted there), so that the df, SE and F computations are
  # compared on the same parameters: on flat likelihoods (6 samples in Penicillin) lme4 stops elsewhere, lower
  fo <- reg(cs[[2]], cs[[3]]); fl0 <- lme4::lmer(cs[[2]], cs[[3]])
  fl <- lmerTest::lmer(cs[[2]], cs[[3]], start = list(theta = theta_for(fo$varcor, fo$sigma, lme4_terms(fl0)$groups, lme4_terms(fl0)$cols)),
                       control = lmerControl(optimizer = "nloptwrap", optCtrl = list(xtol_abs = 1e-12, ftol_abs = 1e-14, maxeval = 1e5)))
  add(sprintf("%s: lme4 restarted at omnireg's estimate does not improve on it", cs[[1]]), max(0, as.numeric(logLik(fl) - logLik(fo))), 1e-9)
  for (dd in c("Satterthwaite", "Kenward-Roger")) {
    a <- summary(fo, ddf = tolower(dd))$fixed; b <- coef(summary(fl, ddf = dd)); a <- a[match(rownames(b), a$term), ]
    add(sprintf("%s: %s df (relative)", cs[[1]], dd), rd(a$df, b[, "df"]), 1e-4)
    add(sprintf("%s: %s SE (relative)", cs[[1]], dd), rd(a$std.error, b[, 2]), 1e-5)
    add(sprintf("%s: %s p-value (relative)", cs[[1]], dd), rd(a$p.value, b[, ncol(b)]), 1e-3)
  }
  if (length(attr(terms(lme4::nobars(cs[[2]])), "term.labels"))) for (dd in c("Satterthwaite", "Kenward-Roger")) {
    a <- as.data.frame(anova(fo, type = "III", ddf = tolower(dd))); b <- as.data.frame(anova(fl, type = 3, ddf = dd))
    a <- a[match(rownames(b), a$term), , drop = FALSE]
    add(sprintf("%s: type III F (%s), F statistic", cs[[1]], dd), rd(a$F, b[, "F value"]), 1e-5)
    add(sprintf("%s: type III F (%s), denominator df", cs[[1]], dd), rd(a$DenDF, b[, "DenDF"]), 1e-4)
  }
}

# ---- marginal means and contrasts vs emmeans (lm, glm, lmer with Kenward-Roger)
wb <- warpbreaks; fo <- reg(breaks ~ wool * tension, wb); fl <- lm(breaks ~ wool * tension, wb)
m_o <- reg_means(fo, ~ tension | wool); m_e <- as.data.frame(emmeans(fl, ~ tension | wool))
add("lm: marginal means vs emmeans", rd(m_o$estimate, m_e$emmean), 1e-10); add("lm: their SEs", rd(m_o$std.error, m_e$SE), 1e-10)
for (adj in c("tukey", "holm", "bonferroni", "sidak", "scheffe")) {
  c_o <- reg_contrasts(m_o, fo, "pairwise", adjust = adj); c_e <- as.data.frame(pairs(emmeans(fl, ~ tension | wool), adjust = adj))
  add(sprintf("lm pairwise (%s): estimates", adj), rd(c_o$estimate, c_e$estimate), 1e-10)
  add(sprintf("lm pairwise (%s): adjusted p", adj), rd(c_o$p.value, c_e$p.value), if (adj == "tukey") 1e-3 else 1e-8)
}
m1 <- reg_means(fo, ~ tension); e1 <- as.data.frame(emmeans(fl, ~ tension))
add("lm: means averaged over wool", rd(m1$estimate, e1$emmean), 1e-10)
c_o <- reg_contrasts(reg_means(fo, ~ tension), fo, "trt.vs.ctrl", adjust = "dunnett"); c_e <- as.data.frame(contrast(emmeans(fl, ~ tension), "trt.vs.ctrl", adjust = "dunnett"))
add("lm trt.vs.ctrl (Dunnett): adjusted p, absolute (both by randomized multivariate-t integration)", max(abs(c_o$p.value - c_e$p.value)), 2e-3)
gl <- glm(cbind(incidence, size - incidence) ~ period, binomial, cbpp, control = glm.control(epsilon = 1e-14, maxit = 100)); go <- reg(cbind(incidence, size - incidence) ~ period, cbpp, family = binomial())
mo <- reg_means(go, ~ period, type = "response"); me <- as.data.frame(emmeans(gl, ~ period, type = "response"))
add("binomial glm: response-scale means vs emmeans", rd(mo$estimate, me$prob), 1e-8); add("binomial glm: their SEs (delta method)", rd(mo$std.error, me$SE), 1e-6)
co <- reg_contrasts(reg_means(go, ~ period), go, "pairwise", type = "response", adjust = "none"); ce <- as.data.frame(pairs(emmeans(gl, ~ period), type = "response", adjust = "none"))
add("binomial glm: pairwise odds ratios", rd(co$estimate, ce$odds.ratio), 1e-8)
ss_u$Days_f <- factor(pmin(ss_u$Days, 3)); fo <- reg(Reaction ~ Days_f * grp + (1 | Subject), ss_u); fl <- lme4::lmer(Reaction ~ Days_f * grp + (1 | Subject), ss_u)
mo <- reg_means(fo, ~ Days_f, ddf = "kenward-roger"); me <- as.data.frame(emmeans(fl, ~ Days_f, lmer.df = "kenward-roger"))
add("lmer: means (KR) vs emmeans", rd(mo$estimate, me$emmean), 1e-6); add("lmer: KR SE", rd(mo$std.error, me$SE), 1e-4); add("lmer: KR df", rd(mo$df, me$df), 1e-3)
mo <- reg_means(fo, ~ Days_f, ddf = "satterthwaite"); me <- as.data.frame(emmeans(fl, ~ Days_f, lmer.df = "satterthwaite"))
add("lmer: Satterthwaite df vs emmeans", rd(mo$df, me$df), 1e-3)

# ---- cluster-robust covariances for lm and glm vs sandwich::vcovCL
set.seed(12); G <- 25; d <- data.frame(cl = rep(1:G, times = sample(3:9, G, TRUE))); n <- nrow(d)
d$x <- rnorm(n) + rnorm(G)[d$cl]; d$w <- rnorm(G)[d$cl]; d$y <- 1 + d$x + 0.5 * d$w + rnorm(G)[d$cl] + rnorm(n); d$yb <- rbinom(n, 1, plogis(d$x))
for (fm in c("gaussian", "binomial")) {
  fo <- if (fm == "gaussian") reg(y ~ x + w, d) else reg(yb ~ x + w, d, family = binomial())
  fl <- if (fm == "gaussian") lm(y ~ x + w, d) else glm(yb ~ x + w, binomial, d, control = glm.control(epsilon = 1e-14, maxit = 100))
  for (tp in c("CR0", "CR1", "CR2", "CR3")) {
    Vo <- tryCatch(vcov(fo, type = tp, cluster = d$cl), error = function(e) NULL)
    st <- c(CR0 = "HC0", CR1 = "HC1", CR2 = "HC2", CR3 = "HC3")[tp]
    Vs <- vcovCL(fl, cluster = d$cl, type = st, cadjust = tp != "CR0")   # with sandwich's cluster adjustment, HC2 / HC3 are Bell-McCaffrey's CR2 / CR3
    if (tp == "CR1") Vs2 <- vcovCL(fl, cluster = d$cl, type = "HC0", cadjust = TRUE)   # G / (G - 1) only
    if (fm == "gaussian" || tp %in% c("CR0", "CR1"))
      add(sprintf("%s: %s vs sandwich::vcovCL(%s)", fm, tp, st), if (is.null(Vo)) Inf else if (tp == "CR1") min(rd(Vo, Vs), rd(Vo, Vs2)) else rd(Vo, Vs), 1e-8)
  }
}
# GLM CR2 and CR3 written out (sandwich's HC2 / HC3 for glm use another hat matrix, so they are not the reference):
# CR2 by Pustejovsky & Tipton with the response-scale working model (design D X, Phi = diag Var(y), residuals y - mu);
# CR3 by Bell & McCaffrey on the IRLS working model (whitened design and working residuals, A_j = (I - H_jj)^{-1})
gl <- glm(yb ~ x + w, binomial, d, control = glm.control(epsilon = 1e-14, maxit = 100)); go <- reg(yb ~ x + w, d, family = binomial())
X <- model.matrix(gl); mu <- fitted(gl); v <- mu * (1 - mu); Xb <- X * v; ids <- split(seq_len(n), d$cl); e <- d$yb - mu
M <- solve(crossprod(Xb, Xb / v))
msq <- function(B, p) { ev <- eigen((B + t(B)) / 2, symmetric = TRUE); ev$vectors %*% diag(pmax(ev$values, 1e-12)^p, length(ev$values)) %*% t(ev$vectors) }
meat <- Reduce(`+`, lapply(ids, function(i) { Dj <- diag(sqrt(v[i]), length(i)); Xi <- Xb[i, , drop = FALSE]
  Bj <- Dj %*% (diag(v[i], length(i)) - Xi %*% M %*% t(Xi)) %*% t(Dj); Aj <- t(Dj) %*% msq(Bj, -0.5) %*% Dj
  u <- t(Xi) %*% (Aj %*% e[i] / v[i]); u %*% t(u) }))
add("binomial: CR2 vs the Pustejovsky-Tipton formula (response-scale working model)", rd(vcov(go, type = "CR2", cluster = d$cl), M %*% meat %*% M), 1e-8)
Xt <- X * sqrt(v); et <- (d$yb - mu) / sqrt(v); B <- solve(crossprod(Xt))
meat <- Reduce(`+`, lapply(ids, function(i) { Xi <- Xt[i, , drop = FALSE]; u <- t(Xi) %*% msq(diag(length(i)) - Xi %*% B %*% t(Xi), -1) %*% et[i]; u %*% t(u) }))
add("binomial: CR3 vs the Bell-McCaffrey formula (IRLS working model)", rd(vcov(go, type = "CR3", cluster = d$cl), B %*% meat %*% B), 1e-8)

# ---- CR2 for a random-intercept LMM: Pustejovsky & Tipton (2018), written out from the paper
fo <- reg(y ~ x + w + (1 | cl), d); Vo <- vcov(fo, type = "CR2", cluster = d$cl)
X <- model.matrix(~ x + w, d); tau2 <- fo$varcor$cl[1]; s2 <- fo$sigma^2; ids <- split(seq_len(n), d$cl)
Phi <- lapply(ids, function(i) s2 * diag(length(i)) + tau2); Wj <- lapply(Phi, solve)
M <- solve(Reduce(`+`, Map(function(i, W) crossprod(X[i, , drop = FALSE], W %*% X[i, , drop = FALSE]), ids, Wj)))
b <- M %*% Reduce(`+`, Map(function(i, W) crossprod(X[i, , drop = FALSE], W %*% d$y[i]), ids, Wj)); e <- d$y - drop(X %*% b)
msqrt_inv <- function(B) { ev <- eigen((B + t(B)) / 2, symmetric = TRUE); ev$vectors %*% diag(1 / sqrt(pmax(ev$values, 1e-12)), length(ev$values)) %*% t(ev$vectors) }
meat <- Reduce(`+`, Map(function(i, P, W) {
  Dj <- chol(P); Xi <- X[i, , drop = FALSE]
  Bj <- Dj %*% (P - Xi %*% M %*% t(Xi)) %*% t(Dj)     # (I - H)_j Phi (I - H)_j' with W = Phi^{-1}
  Aj <- t(Dj) %*% msqrt_inv(Bj) %*% Dj; u <- t(Xi) %*% W %*% Aj %*% e[i]; u %*% t(u) }, ids, Phi, Wj))
Vpt <- M %*% meat %*% M
add("LMM random intercept: CR2 vs the Pustejovsky-Tipton formula", rd(Vo, Vpt), 1e-6)

# ---- parameter counts behind AIC
k <- function(f) attr(logLik(f), "df")
add("lm: df = p + 1", abs(k(reg(y ~ x + w, d)) - k(lm(y ~ x + w, d))), 0)
add("glm binomial: df = p", abs(k(reg(yb ~ x + w, d, family = binomial())) - k(glm(yb ~ x + w, binomial, d))), 0)
add("lmer (Days | Subject): df = 6", abs(k(reg(Reaction ~ Days + (Days | Subject), sleepstudy)) - k(lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy))), 0)
add("glmer binomial (1 | herd): df = 5", abs(k(reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial())) -
      k(glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial()))), 0)
gt <- lme4::grouseticks
add("NB GLMM: df counts theta", abs(k(reg(TICKS ~ YEAR + (1 | BROOD), gt, family = nbinom2())) - k(glmmTMB(TICKS ~ YEAR + (1 | BROOD), gt, family = nbinom2))), 0)
add("zero-inflated Poisson: df counts the zero model", abs(k(reg(TICKS ~ YEAR + (1 | BROOD), gt, family = poisson(), ziformula = ~ 1)) -
      k(glmmTMB(TICKS ~ YEAR + (1 | BROOD), gt, family = poisson, ziformula = ~ 1))), 0)
add("diag (x || g) structure: df", abs(k(reg(Reaction ~ Days + (Days || Subject), sleepstudy)) - k(lme4::lmer(Reaction ~ Days + (Days || Subject), sleepstudy))), 0)
res <- do.call(rbind, out); print(res, row.names = FALSE); cat("\nfailed:", sum(!res$pass), "of", nrow(res), "\n")

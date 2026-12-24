# Invariance checks: the answer must not change, or must change in a known way. Each row: the largest discrepancy
# and its tolerance (relative to the scale of the quantity).
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
suppressMessages({ library(omnireg); library(lme4) })
rows <- list()
chk <- function(name, disc, tol = 1e-7) {
  msg <- ""; disc <- tryCatch(disc, error = function(e) { msg <<- conditionMessage(e); NA_real_ })
  rows[[length(rows) + 1]] <<- data.frame(check = name, discrepancy = signif(disc, 3), tol = tol, pass = is.finite(disc) && disc <= tol, error = substr(msg, 1, 70))
}
rel <- function(a, b) max(abs(unlist(a) - unlist(b)) / pmax(1, abs(unlist(b))))
srt <- function(v) { if (is.null(v)) return(NA); v <- as.matrix(v); if (is.null(rownames(v))) v else v[order(rownames(v)), order(colnames(v)), drop = FALSE] }
same_fit <- function(f1, f2) max(rel(f1$logLik, f2$logLik), rel(f1$beta[sort(names(f1$beta))], f2$beta[sort(names(f2$beta))]),
                                 { v1 <- Filter(Negate(is.null), f1$varcor); v2 <- Filter(Negate(is.null), f2$varcor)
                                   if (length(v1)) rel(lapply(v1, srt), lapply(v2, srt)) else 0 })
ss <- sleepstudy; set.seed(11); perm <- sample(nrow(ss))
# 1. row permutation
chk("permute rows: LMM (Days | Subject)", same_fit(reg(Reaction ~ Days + (Days | Subject), ss), reg(Reaction ~ Days + (Days | Subject), ss[perm, ])))
cb <- cbpp; pc <- sample(nrow(cb))
chk("permute rows: binomial GLMM", same_fit(reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial()),
                                             reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb[pc, ], family = binomial())))
data(wine, package = "ordinal"); pw <- sample(nrow(wine))
chk("permute rows: ordinal mixed", same_fit(reg(rating ~ temp + contact + (1 | judge), wine, family = cumulative()), reg(rating ~ temp + contact + (1 | judge), wine[pw, ], family = cumulative())))
# 2. relabel / reorder group IDs and factor levels
ss2 <- ss; ss2$Subject <- factor(paste0("S", as.integer(ss$Subject) * 7 %% 19), levels = sample(unique(paste0("S", as.integer(ss$Subject) * 7 %% 19))))
chk("relabel and reorder group IDs", same_fit(reg(Reaction ~ Days + (Days | Subject), ss), reg(Reaction ~ Days + (Days | Subject), ss2)))
cb2 <- cb; cb2$period <- factor(cb2$period, levels = c("3", "1", "4", "2"))
fa <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial()); fb <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb2, family = binomial())
chk("reorder factor levels: logLik and fitted values", max(rel(fa$logLik, fb$logLik), rel(fitted(fa), fitted(fb))))
# 3. rescale and center a predictor
f1 <- reg(Reaction ~ Days + (Days | Subject), ss); ss3 <- transform(ss, D1000 = Days * 1000, Dc = Days - 4.5)
f2 <- reg(Reaction ~ D1000 + (D1000 | Subject), ss3); f3 <- reg(Reaction ~ Dc + (Dc | Subject), ss3)
# (the REML criterion carries the Jacobian of the X reparameterization: +2 log(1000) here; the ML likelihood is invariant)
chk("rescale x by 1000: slope / 1000, SD x 1000, REML criterion + 2 log 1000", max(rel(f2$beta["D1000"] * 1000, f1$beta["Days"]),
    rel(f2$deviance - 2 * log(1000), f1$deviance), rel(sqrt(f2$varcor$Subject[2, 2]) * 1000, sqrt(f1$varcor$Subject[2, 2]))), 1e-6)
f1m <- reg(Reaction ~ Days + (Days | Subject), ss, REML = FALSE); f2m <- reg(Reaction ~ D1000 + (D1000 | Subject), ss3, REML = FALSE)
chk("rescale x by 1000: ML log-likelihood invariant", rel(f2m$logLik, f1m$logLik), 1e-8)
chk("center x: slope and logLik same", max(rel(f3$beta["Dc"], f1$beta["Days"]), rel(f3$logLik, f1$logLik)), 1e-6)
g1 <- reg(y ~ x, data.frame(y = rbinom(200, 1, 0.4), x = rnorm(200)), family = binomial())
d4 <- data.frame(y = rbinom(300, 1, 0.4), x = rnorm(300)); h1 <- reg(y ~ x, d4, family = binomial()); h2 <- reg(y ~ I(x * 1e6), d4, family = binomial())
chk("GLM: x scaled 1e6", max(rel(h2$beta[2] * 1e6, h1$beta[2]), rel(h2$logLik, h1$logLik)), 1e-6)
# 4. contrasts
fs <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial(), contrasts = list(period = "contr.sum"))
chk("treatment vs sum contrasts: logLik and fitted", max(rel(fs$logLik, fa$logLik), rel(fitted(fs), fitted(fa))))
# 5-7. weights
chk("no weights vs all weights 1: LMM", same_fit(f1, reg(Reaction ~ Days + (Days | Subject), ss, weights = rep(1, nrow(ss)))))
dd <- data.frame(y = rpois(60, 3), x = rnorm(60), w = sample(1:4, 60, TRUE)); dup <- dd[rep(seq_len(60), dd$w), ]
chk("frequency weights vs duplicated rows: Poisson GLM", same_fit(reg(y ~ x, dd, family = poisson(), weights = w), reg(y ~ x, dup, family = poisson())))
db <- data.frame(y = rbinom(80, 1, 0.5), x = rnorm(80), w = sample(1:3, 80, TRUE)); dupb <- db[rep(seq_len(80), db$w), ]
chk("frequency weights vs duplicated rows: logistic GLM", same_fit(reg(y ~ x, db, family = binomial(), weights = w), reg(y ~ x, dupb, family = binomial())))
z <- rep(1, nrow(ss)); z[c(3, 50, 120)] <- 0
fz <- reg(Reaction ~ Days + (Days | Subject), ss, weights = z); fd <- reg(Reaction ~ Days + (Days | Subject), ss[z > 0, ])
chk("zero weights vs dropped rows: LMM (estimates)", max(rel(fz$beta, fd$beta), rel(fz$varcor, fd$varcor), rel(fz$sigma, fd$sigma)), 1e-6)
zz <- rep(1, nrow(cb)); zz[c(2, 9)] <- 0
gz <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial(), weights = zz)
gd <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb[zz > 0, ], family = binomial())
chk("zero weights vs dropped rows: binomial GLMM", max(rel(gz$beta, gd$beta), rel(gz$varcor, gd$varcor)), 1e-6)
# 8. nested IDs repeated across parents
pa <- Pastes; pa$cask2 <- factor(as.integer(pa$cask))
n1 <- reg(strength ~ 1 + (1 | batch/cask2), pa); n2 <- reg(strength ~ 1 + (1 | batch) + (1 | batch:cask2), pa); n3 <- reg(strength ~ 1 + (1 | batch) + (1 | sample), pa)
chk("(1 | a/b) = (1 | a) + (1 | a:b) = unique IDs", max(rel(n1$logLik, n2$logLik), rel(n1$logLik, n3$logLik), rel(n1$beta, n3$beta)))
# 9. random intercept = compound symmetry
ri <- reg(Reaction ~ Days + (1 | Subject), ss)
cs <- reg(Reaction ~ Days, ss, correlation = nlme::corCompSymm(form = ~ 1 | Subject))
chk("random intercept = compound symmetry (gls)", max(rel(ri$logLik, cs$logLik), rel(ri$beta, cs$beta)), 1e-6)
# 10. two-level ordinal = logistic regression; 13. reversed order flips signs
d2 <- data.frame(x = rnorm(300), z = rnorm(300)); d2$y <- rbinom(300, 1, plogis(0.3 + 0.8 * d2$x - 0.5 * d2$z)); d2$yo <- factor(d2$y, ordered = TRUE)
o2 <- reg(yo ~ x + z, d2, family = cumulative()); l2 <- reg(y ~ x + z, d2, family = binomial())
# P(Y <= 0) = F(theta - eta), so P(Y = 1) = F(eta - theta): the slopes are the logistic ones and theta = -intercept
chk("two-level cumulative logit = logistic", max(rel(o2$beta, l2$beta[-1]), rel(o2$thresholds, -l2$beta[1]), rel(o2$logLik, l2$logLik)), 1e-7)
w2 <- wine; w2$rr <- factor(w2$rating, levels = rev(levels(w2$rating)), ordered = TRUE)
o5 <- reg(rating ~ temp + contact, wine, family = cumulative()); o6 <- reg(rr ~ temp + contact, w2, family = cumulative())
chk("reverse ordinal levels: coefficients flip", max(rel(-o6$beta, o5$beta), rel(-rev(o6$thresholds), o5$thresholds), rel(o5$logLik, o6$logLik)), 1e-7)
om5 <- reg(rating ~ temp + contact + (1 | judge), wine, family = cumulative()); om6 <- reg(rr ~ temp + contact + (1 | judge), w2, family = cumulative())
chk("reverse ordinal levels, mixed: logLik", rel(om5$logLik, om6$logLik), 1e-9)
chk("reverse ordinal levels, mixed: coefficients flip (in SE units)", max(abs(-om6$beta - om5$beta) / sqrt(diag(om5$vcov))), 1e-3)
# 11. continuation ratio logit = binomial on the sequential expansion
y <- as.integer(wine$rating); K <- 5; ex <- do.call(rbind, lapply(seq_len(nrow(wine)), function(i) { j <- seq_len(min(y[i], K - 1))
  data.frame(stage = factor(j, levels = 1:(K - 1)), yy = as.integer(j == y[i]), temp = wine$temp[i], contact = wine$contact[i]) }))
cr <- reg(rating ~ temp + contact, wine, family = cratio()); gb <- reg(yy ~ 0 + stage + temp + contact, ex, family = binomial())
chk("continuation-ratio logit = binomial on expanded data", max(rel(cr$logLik, gb$logLik), rel(abs(cr$beta), abs(gb$beta[c("tempwarm", "contactyes")]))), 1e-6)
# 12. negative binomial with theta -> Inf is Poisson
dp <- data.frame(x = rnorm(400)); dp$y <- rpois(400, exp(0.5 + 0.4 * dp$x))
nb <- reg(y ~ x, dp, family = nbinom2(theta = 1e8)); po <- reg(y ~ x, dp, family = poisson())
chk("negative binomial, theta = 1e8, = Poisson", max(rel(nb$beta, po$beta), rel(nb$logLik, po$logLik)), 1e-6)
res <- do.call(rbind, rows); options(width = 250); print(res, row.names = FALSE)
cat("\nfailed:", sum(!res$pass), "of", nrow(res), "\n")

# omnireg reference manual

This document is the complete reference for omnireg: every model,
family, link, covariance structure, penalty, prior, option and function,
with what each computes and how. Part I is a guide organised by task;
its tables are generated from the package’s own code, so they list
exactly what the installed version accepts. Part II reproduces the help
page of every exported function and method, grouped by topic, with all
arguments, details, algorithms and examples. Use the table of contents
to move between them; every example runs as written.

## Part I. Guide

### 1. One function: `reg()`

`reg(formula, data, family, ...)` fits every model. The formula and the
family choose the model; further arguments add structure (random effects
come from the formula, residual correlation from `correlation`,
penalties from `penalty`, survey designs from `design`, Bayesian fitting
from `method = "bayes"`). Specifications turn the call into another kind
of model, so nothing needs a second fitting function:

| Model | Call |
|----|----|
| Linear, generalized linear and mixed models | `reg(y ~ x + (1 + t \| g), d, family = ...)` |
| Generalized additive (mixed) models | `reg(y ~ s(x) + te(u, v) + (1 \| g), d)` |
| Zero-inflated, hurdle and dispersion models | `reg(y ~ x, d, family = nbinom2(), ziformula = ~ x, dispformula = ~ z)` |
| Ordinal (cumulative, continuation ratio, adjacent category) | `reg(o ~ x, d, family = cumulative("logit"))` |
| Multinomial | `reg(cls ~ x, d, family = multinomial())` |
| Residual correlation within clusters (gls/lme) | `reg(y ~ x + (1 \| g), d, correlation = corAR1(form = ~ t \| g))` |
| GEE (also ordinal; IPW for dropout) | `reg(y ~ x, d, family = binomial, id = g, corstr = "exchangeable")`, [`reg_ipw_gee()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw_gee.md) |
| Survey-weighted models | `reg(y ~ x, design = svy_design(...))` |
| Robust and quantile regression | `reg(y ~ x, d, family = robust())`, `reg(y ~ x + (1 \| g), d, family = quantile_family(0.5))` |
| Cox, Fine-Gray, frailty, interval-censored Cox | `reg(Surv(t, d) ~ x + strata(s) + (1 \| g), d)`, `family = fine_gray("cause")`, [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md) |
| Parametric survival (AFT, flexible, piecewise) | `family = aft("weibull")`, `psurv("gengamma")`, [`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md), [`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md) |
| RMST regression, pseudo-observations, additive hazards | `family = rmst(tau)`, `pseudo_obs(...)`, [`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md) |
| Penalized regression (also with random effects) | `reg(y ~ ., d, penalty = lasso())` |
| Bayesian fits of any of the likelihood models | `reg(..., method = "bayes", prior = reg_prior(...))` |
| Nonlinear mixed models | `reg(y ~ SSlogis(x, A, m, s), d, nonlinear = reg_nlspec(...))` |
| Several responses with shared random effects | `reg(list(y1 ~ x, y2 ~ x), d, multi = reg_mvspec(~ 1 \| id))` |
| Joint longitudinal and survival models | `reg(y ~ t + (1 \| id), long, joint = reg_jmspec(...))` |
| Average treatment effects (IPW, AIPW) | `reg(y ~ a, d, causal = reg_causalspec(a ~ x))` |
| Causal mediation | `reg(y ~ a + m + x, d, mediation = reg_medspec(m ~ a + x, treatment = "a"))` |

The arguments of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md):

| argument      | default                      |
|:--------------|:-----------------------------|
| formula       | (required)                   |
| data          | (required)                   |
| family        | gaussian()                   |
| REML          | NULL                         |
| weights       | NULL                         |
| offset        | NULL                         |
| correlation   | NULL                         |
| cov           | NULL                         |
| ziformula     | ~0                           |
| dispformula   | ~1                           |
| penalty       | c(“none”, “firth”)           |
| tune          | NULL                         |
| nAGQ          | 1L                           |
| contrasts     | NULL                         |
| control       | list()                       |
| method        | c(“likelihood”, “bayes”)     |
| start         | NULL                         |
| id            | NULL                         |
| corstr        | “independence”               |
| waves         | NULL                         |
| Mv            | 1                            |
| R             | NULL                         |
| scale_fix     | FALSE                        |
| scale_value   | 1                            |
| prior         | NULL                         |
| chains        | 4                            |
| iter          | 2000                         |
| warmup        | floor(iter/2)                |
| adapt_delta   | 0.8                          |
| max_treedepth | 10                           |
| seed          | NULL                         |
| factorization | c(“auto”, “sparse”, “block”) |
| map           | NULL                         |
| select        | FALSE                        |
| discrete      | FALSE                        |
| pql           | FALSE                        |
| design        | NULL                         |
| mediation     | NULL                         |
| nonlinear     | NULL                         |
| multi         | NULL                         |
| joint         | NULL                         |
| causal        | NULL                         |
| na.action     | na.omit                      |

An argument that a branch of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
cannot use is an error, never ignored.

### 2. Families and links

Every family with the links it accepts, generated by asking the
package’s family table (`family_info()`) about each link:

| family | links | extra parameter | zero part |
|:---|:---|:---|:---|
| gaussian | identity, log, inverse | sigma (SD) | none |
| binomial | log, logit, probit, cloglog |  | none |
| poisson | identity, log, sqrt |  | zi |
| nbinom2 | log | k (NB2 size) | zi |
| nbinom1 | identity, log, sqrt | phi (NB1 dispersion) | zi |
| nbinom12 | identity, log, sqrt | phi (NB1 dispersion) | zi |
| genpois | identity, log, sqrt | phi (dispersion) | zi |
| compois | identity, log, sqrt | phi (1/nu) | zi |
| bell | identity, log, sqrt |  | zi |
| Gamma | identity, log, inverse | shape | hurdle |
| lognormal | identity, log, inverse | sigma (SD) | hurdle |
| beta | logit | phi (precision) | none |
| ordbeta | logit | phi (precision) | none |
| betabinomial | logit, probit, cloglog | phi (precision) | zi |
| t | identity, log, inverse | sigma (scale) | none |
| skewnormal | identity, log, inverse | sigma (SD) | none |
| tweedie | identity, log, sqrt | phi (dispersion) | none |
| truncated_poisson | log |  | hurdle |
| truncated_nbinom2 | log | k (NB2 size) | hurdle |
| truncated_nbinom1 | log | phi (NB1 dispersion) | hurdle |
| truncated_genpois | log | phi (dispersion) | hurdle |
| truncated_compois | log | phi (1/nu) | hurdle |
| cumulative | logit, probit, cloglog |  | none |
| cratio | logit, probit, cloglog |  | none |
| aft_weibull | identity | sigma (scale) | none |
| aft_lognormal | identity | sigma (scale) | none |
| aft_loglogistic | identity | sigma (scale) | none |
| aft_exponential | identity |  | none |
| aft_gaussian | identity | sigma (scale) | none |
| aft_logistic | identity | sigma (scale) | none |

“zero part” says what `ziformula` adds: zero inflation (`zi`) or a
hurdle (zeros only from the zero model). Further families:
[`multinomial()`](https://nateoconnellphd.github.io/omnireg/reference/multinomial.md),
[`acat()`](https://nateoconnellphd.github.io/omnireg/reference/acat.md)
(adjacent category), `tobit(left, right)`, `fine_gray(cause)`,
[`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md),
[`robust()`](https://nateoconnellphd.github.io/omnireg/reference/robust.md)
(MM and Huber estimation), `quantile_family(tau)`,
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md),
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
[`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
[`rmst()`](https://nateoconnellphd.github.io/omnireg/reference/rmst.md),
[`pseudo_obs()`](https://nateoconnellphd.github.io/omnireg/reference/pseudo_obs.md),
[`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md).
Each has a help page in Part II.

Factor responses. Binomial models take a two-level factor (the second
level is the event), multinomial models an unordered factor, ordinal
families an ordered factor. With the gaussian family an ordered factor
is modeled as a continuous score on its level codes 1, …, K; when
`family` is not given the fit warns, naming the coding and pointing to
[`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md)
for the ordinal model. An unordered factor or character response with
the gaussian family has no numeric scale and stops.

### 3. Random effects and covariance structures

Random-effects terms use lme4’s syntax: `(1 | g)`, `(1 + t | g)`,
`(1 | a/b)` (nested), `(1 | a) + (1 | b)` (crossed), `(1 || g)`
(uncorrelated). A structure function around a term sets its covariance,
e.g. `diag(1 + t | g)`, `ar1(0 + visit | id)`,
`propto(0 + animal | animal, K)`, `rr(0 + trait | id, d = 2)`,
`exp(0 + pos | g)`; custom structures go through
`cov = list(g = reg_cov(...))`. The structures:

| structure | covariance |
|:---|:---|
| us | unstructured (general positive-definite) |
| diag | diagonal, separate variances |
| homdiag | diagonal, one variance |
| cs | compound symmetry, separate variances |
| homcs | compound symmetry, one variance |
| ar1 | first-order autoregressive |
| hetar1 | AR(1) with separate variances |
| toep | Toeplitz (banded correlations), separate variances |
| homtoep | Toeplitz, one variance |
| propto | proportional to a given matrix (relatedness, pedigree) |
| exp | spatial / continuous-time exponential; also gau() (Gaussian), mat() (Matern, smoothness estimated) and ou() over numFactor() positions |
| rr | reduced rank (factor analytic) |
| fixed | fixed covariance (not estimated) |
| custom | user-supplied parametrization (cov =) |
| penalty | smoothing penalty (used by smooth terms) |

Variance components are estimated by REML (Gaussian, default) or ML, and
by the Laplace approximation or adaptive Gauss-Hermite quadrature
(`nAGQ`) for other families; `pql = TRUE` gives penalized
quasi-likelihood. The engine (src/lmm.cpp) forms the penalized
least-squares system blockwise or sparsely (`factorization`), with
analytic gradients and an average-information Newton optimizer on the
covariance parameters.

### 4. Smooth terms

`s()`, `te()`, `ti()`, `t2()` with bases `tp`, `ts`, `ds`, `cr`, `cs`,
`cc`, `ps`, `cp`, `bs`, `ad`, `gp`, `sos`, `re`, `fs`, `sz`, `mrf`;
`by =` variables; sum-to-zero and side constraints. Smooths are
penalized random effects, so they combine with every other part of a
model. Fixed-term splines: [`ns()`](https://rdrr.io/r/splines/ns.html),
[`bs()`](https://rdrr.io/r/splines/bs.html),
[`poly()`](https://rdrr.io/r/stats/poly.html),
[`rcs()`](https://nateoconnellphd.github.io/omnireg/reference/rcs.md).

### 5. Penalties and tuning

[`lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`elastic_net()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`mcp()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`scad()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`sparse_group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
[`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
with shared arguments (`penalty_factor`, `lambda`, `nlambda`,
`standardize`, limits, `relax`).
[`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)
chooses the penalty: O’Connell’s certified repeated K-fold procedure
(default for the lasso and elastic net), cross-validation, or BIC/AIC
for mixed models. With random-effects terms the penalties act on the
fixed effects of linear and generalized linear mixed models (penalized
Laplace likelihood for GLMMs), and `ranef = TRUE` selects random effects
too (see
[`?reg_penalties`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
section “Mixed models”).

### 6. Bayesian fits and priors

`method = "bayes"` samples the same likelihood by NUTS (Stan’s
adaptation) in C++. Priors
([`reg_prior()`](https://nateoconnellphd.github.io/omnireg/reference/reg_prior.md)):

| Parameter | Priors |
|----|----|
| fixed effects `b`, `intercept` | `flat`, `normal(m, s)`, `student_t(df, m, s)`, `cauchy(m, s)`; per coefficient with a named list |
| random-effect SDs `sd`, residual SD `sigma` | `uniform`, `half_normal(s)`, `half_t(df, s)`, `half_cauchy(s)`, `exponential(rate)` |
| correlation matrices `cor` | `lkj(eta)` |
| extra family parameters `extra` | `flat`, `normal(m, s)` |

`reg_bayes(fit)` samples a likelihood fit;
[`reg_loo()`](https://nateoconnellphd.github.io/omnireg/reference/reg_loo.md)
gives PSIS-LOO.

### 7. Survival

[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
(omnireg’s own) takes right, left, interval, `interval2`,
counting-process and competing-risk (`Surv(time, cause)`) data. Cox
models: Efron, Breslow or exact ties, strata, `tt()`, delayed entry,
log-normal frailties and random slopes (any lme4-style term, integrated
partial likelihood as coxme), a shared gamma frailty
(`cox(frailty = "gamma")`, as coxph) or nested gamma frailties
(`(1 | a/b)`), and marginal survival and RMST from frailty fits
(`reg_survfit(marginal = TRUE)`). Joint frailty models for recurrent and
terminal events
([`reg_joint_frailty()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint_frailty.md)).
Fine-Gray models
([`fine_gray()`](https://nateoconnellphd.github.io/omnireg/reference/fine_gray.md),
delayed entry included; interval-censored competing risks with
`event =`), cure models
([`cure()`](https://nateoconnellphd.github.io/omnireg/reference/cure.md)),
relative survival (`bhazard =` in
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md)
and
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md)),
Markov multi-state models
([`reg_msprep()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msprep.md),
[`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md),
[`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md),
[`reg_elos()`](https://nateoconnellphd.github.io/omnireg/reference/reg_elos.md);
semi-Markov prediction by simulation,
[`reg_mssample()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mssample.md)).
[`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md):
semiparametric Cox for any censoring, by the constrained Newton method.
Parametric models: AFT families with left truncation,
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md)
(generalized gamma, generalized F, Gompertz),
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md)
(Royston-Parmar),
[`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md).
Restricted means:
[`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md),
[`rmst()`](https://nateoconnellphd.github.io/omnireg/reference/rmst.md);
pseudo-observations of survival, RMST, cumulative incidence and time
lost
([`pseudo_obs()`](https://nateoconnellphd.github.io/omnireg/reference/pseudo_obs.md));
additive hazards
([`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md));
log-rank tests
([`reg_logrank()`](https://nateoconnellphd.github.io/omnireg/reference/reg_logrank.md));
curves
([`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)).
Kaplan-Meier summary tables and plots with the numbers at risk are in
section 10.

### 8. Causal inference and mediation

[`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md),
[`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md)
(or `reg(causal = reg_causalspec(...))`),
[`reg_evalue()`](https://nateoconnellphd.github.io/omnireg/reference/reg_evalue.md).
[`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md):
natural, path-specific and controlled effects for one or several ordered
mediators (Gaussian, binary, count, ordinal), any GLM, ordinal, Cox or
AFT outcome, mixed models (conditional or marginal), moderated
mediation, delta/quasi-Bayesian/bootstrap (BCa, cluster) intervals;
interventional effects (`estimand = "interventional"`) with
exposure-induced confounders;
[`reg_medsens()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medsens.md)
for sensitivity to unmeasured mediator-outcome confounding (linear and
probit models).

### 9. After the fit

The S3 methods of a fit (`regfit`):

[`anova()`](https://rdrr.io/r/stats/anova.html), `augment()`,
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`deviance()`](https://rdrr.io/r/stats/deviance.html),
[`df.residual()`](https://rdrr.io/r/stats/df.residual.html),
[`drop1()`](https://rdrr.io/r/stats/add1.html),
[`effects()`](https://rdrr.io/r/stats/effects.html), `emm_basis()`,
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`fixef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md),
[`formula()`](https://rdrr.io/r/stats/formula.html), `get_coef()`,
`get_predict()`, `get_vcov()`, `glance()`,
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`print()`](https://rdrr.io/r/base/print.html),
[`ranef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md),
`recover_data()`,
[`residuals()`](https://rdrr.io/r/stats/residuals.html), `set_coef()`,
[`sigma()`](https://rdrr.io/r/stats/sigma.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`summary()`](https://rdrr.io/r/base/summary.html), `tidy()`,
[`update()`](https://rdrr.io/r/stats/update.html),
[`VarCorr()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md),
[`vcov()`](https://rdrr.io/r/stats/vcov.html)

Methods for the other result classes:

| class | methods |
|:---|:---|
| default | fixef, ranef, VarCorr |
| omni_csc | \[, as.matrix, dim, dimnames, print |
| omni_surv | \[, as.character, as.data.frame, as.matrix, format, is.na, length, print |
| rcs | makepredictcall |
| reg_aalen | coef, plot, print |
| reg_aipw | print |
| reg_anova | print, tidy |
| reg_binned | plot |
| reg_boot | confint, plot, print, tidy |
| reg_cif | plot, print |
| reg_cohens_d | print |
| reg_contrasts | plot, print |
| reg_convergence | print |
| reg_corspec | formula, print |
| reg_drop1 | print |
| reg_effects | plot, print, tidy |
| reg_egger | print |
| reg_equiv | print |
| reg_eta2 | print |
| reg_evalue | print |
| reg_grid_law | print |
| reg_icfg | coef, logLik, nobs, predict, print, summary, vcov |
| reg_influence | print |
| reg_ipw | print |
| reg_jn | plot, print |
| reg_joint | coef, logLik, print, vcov |
| reg_jointfrailty | coef, logLik, nobs, print, summary, vcov |
| reg_lava | coef, fitted, nobs, plot, predict, print, residuals, tidy |
| reg_logrank | print |
| reg_loo | print |
| reg_mcf | plot, print |
| reg_means | plot, print |
| reg_mediate | print |
| reg_medsens | plot, print |
| reg_meta | coef, confint, logLik, nobs, plot, predict, print, summary, vcov |
| reg_meta_mh | coef, print, vcov |
| reg_meta_mv | coef, logLik, print, vcov |
| reg_meta_struct | logLik, print |
| reg_mfx | print, tidy |
| reg_mi | print, summary, tidy |
| reg_mi_effects | print |
| reg_msfit | print |
| reg_mssample | print |
| reg_multi | coef, logLik, print, vcov |
| reg_nestedfrailty | coef, logLik, nobs, print, summary, vcov |
| reg_pen | coef, fitted, glance, nobs, plot, predict, print, summary, tidy |
| reg_penalty | print |
| reg_penmm | coef, fitted, logLik, nobs, plot, predict, print, ranef, residuals, VarCorr |
| reg_performance | print |
| reg_plots | print |
| reg_power | plot, print |
| reg_power_sim | plot, print |
| reg_prior | print |
| reg_probtrans | plot, print |
| reg_pubtab | print |
| reg_quantiles | plot, print |
| reg_rmst | print |
| reg_roc | plot, print |
| reg_sample_size | plot, print |
| reg_sampling_law | print |
| reg_simres | plot, print |
| reg_simstudy | plot, print, summary |
| reg_simsummary | print |
| reg_stdcoef | print |
| reg_subgroups | plot |
| reg_surv_ate | print |
| reg_svymixed | print, summary |
| reg_table_list | print |
| reg_td_accuracy | plot, print |
| reg_trimfill | print |
| reg_uv | print |
| reg_varcomb | formula |
| reg_varspec | formula, print |
| reg_zph | print |
| summary.reg_pen | print |
| summary.reg_svymixed | print |
| summary.regfit | print |

Estimated marginal means, contrasts and slopes come from
`effects(fit, ~ a | b, contrast = , adjust = )`, on the link or response
scale, with Satterthwaite or Kenward-Roger df for mixed models. The
multiplicity adjustments are `"tukey"` (the studentized range),
`"dunnett"` and `"mvt"` (the exact multivariate t of the contrasts),
`"sidak"`, `"bonferroni"`, `"holm"`, `"hochberg"`, `"hommel"`, `"fdr"`,
`"BY"` and `"scheffe"` (with the rank of the contrasts as its df), and
the confidence intervals use the same critical values. The multivariate
t is computed in one of three ways:

- a correlation with one common factor (all contrasts of a balanced or
  unbalanced one-way layout against one reference): two-dimensional
  Gauss-Hermite quadrature;
- a diagonal plus a matrix of rank two or three (treatment versus
  control in a model additive in the factor, with one or two covariates;
  the rank is found from the off-diagonal blocks of the correlation):
  Gauss-Hermite quadrature over the common factors on a grid of
  thresholds, integrated over the t’s scale, with no Monte Carlo;
- any other correlation, singular ones included (all pairwise
  differences): one randomized lattice rule with shared points for every
  threshold (Genz and Bretz 2009), with each p value between the
  unadjusted p and Sidak’s bound, and p values below 0.02 bracketed by
  exact bivariate bounds (Hunter’s and Dawson and Sankoff’s) or, for up
  to 30 contrasts, computed term by term to 1% relative accuracy.

### 10. Publication tables and figures

| Output | Function |
|----|----|
| Model tables (one or several models; effects, ANOVA, effect sizes, AMEs, pooled imputations) | [`reg_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table.md) |
| Unadjusted and adjusted estimates side by side | [`reg_univariable()`](https://nateoconnellphd.github.io/omnireg/reference/reg_univariable.md) |
| Characteristics by group (“Table 1”), weighted balance tables | [`reg_table1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table1.md) |
| Kaplan-Meier summary: N, events, median with CI, survival at chosen times, log-rank test | [`reg_km_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_km_table.md) |
| Kaplan-Meier curves or cumulative incidence with CI bands, censoring marks, log-rank p and numbers at risk | [`reg_plot_km()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_km.md) |
| Treatment effect by subgroup with interaction tests, and its forest plot | [`reg_subgroups()`](https://nateoconnellphd.github.io/omnireg/reference/reg_subgroups.md), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) |
| Coefficient forest plot, random-effect caterpillar, diagnostics, effect and interaction plots | [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods, `reg_plot_*()` |
| Word documents of any of these tables and plots | [`reg_docx()`](https://nateoconnellphd.github.io/omnireg/reference/reg_docx.md) |

The tables render in HTML, LaTeX or markdown (kableExtra), as data
frames, or into Word, with `reg_table(x, format = )`.
[`reg_table1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table1.md)
gives mean (SD) or median \[Q1, Q3\] and n (%) of the non-missing values
per level, a missing row where values are missing, p values (Welch’s t
test or one-way ANOVA; Wilcoxon rank-sum or Kruskal-Wallis; chi-square,
or Fisher’s exact test where an expected count is below 5) and
standardized mean differences (Yang and Dalton’s for categorical
variables); with `weights` it gives weighted summaries and SMDs without
tests.
[`reg_km_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_km_table.md)
reproduces
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)’s
medians, confidence limits and probabilities.
[`reg_subgroups()`](https://nateoconnellphd.github.io/omnireg/reference/reg_subgroups.md)
refits the model with each treatment-by-subgroup interaction and reports
the effect within each subgroup (odds, rate or hazard ratios on the
ratio scale) with the Wald test of the interaction.

``` r

set.seed(7); n <- 300
tr <- data.frame(arm = factor(sample(c("Control", "Drug"), n, TRUE)), age = round(rnorm(n, 62, 10)),
                 sex = factor(sample(c("F", "M"), n, TRUE)), stage = factor(sample(c("I", "II", "III"), n, TRUE)))
ev <- rexp(n, 0.05 * exp(0.4 * (tr$arm == "Control"))); cens <- runif(n, 5, 40)
tr$time <- pmin(ev, cens); tr$status <- as.integer(ev <= cens)
tr$resp <- rbinom(n, 1, plogis(-0.3 + 0.6 * (tr$arm == "Drug")))
reg_table(reg_table1(tr, by = "arm", vars = c("age", "sex", "stage"), labels = c(age = "Age, years")))
```

[TABLE]

``` r

reg_table(reg_km_table(Surv(time, status) ~ arm, tr, times = c(10, 20)))
```

| arm | N | Events | Median (95% CI) | S(10), % (95% CI) | S(20), % (95% CI) |
|:---|:--:|:--:|:--:|:--:|:--:|
| Control | 141 | 95 | 11.2 (9.5, 15.0) | 56.2 (48.4, 65.2) | 28.2 (20.7, 38.4) |
| Drug | 159 | 101 | 13.5 (10.8, 16.6) | 60.5 (53.2, 68.8) | 38.9 (31.3, 48.5) |
|  Kaplan-Meier estimates; 95% confidence intervals on the log survival scale; NR: not reached. |  |  |  |  |  |
|  Log-rank test: chi-square = 1.18 on 1 df, p = 0.277. |  |  |  |  |  |

``` r

reg_plot_km(Surv(time, status) ~ arm, tr)
```

![](reference_files/figure-html/pubtables-1.png)

``` r

plot(reg_subgroups(reg(resp ~ arm + age, tr, family = binomial()), "arm", c("sex", "stage")))
```

![](reference_files/figure-html/pubtables-2.png)

### 11. Bootstrap, simulation studies, power and sample size

[`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md)
bootstraps any fit of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
and any quantity computed from it: the default is the fixed effects, the
random-effect SDs and correlations and the residual SD, and `statistic`
takes any function of the refit (contrasts from
[`effects()`](https://rdrr.io/r/stats/effects.html), predictions, an
AUC, an ICC, survival at a time point). Given a data frame and a
function of the data, it bootstraps a whole analysis. Rows are resampled
for models without random effects and whole clusters for mixed models
and GEE (`type = "cluster"`, with nested grouping variables relabeled);
`type` also takes `"parametric"`, `"residual"` and `"wild"` (with
`cluster`, the wild cluster bootstrap). The intervals are percentile,
BCa, basic and normal, with a bootstrap p value for each statistic, and
`confint(fit, method = "boot")` uses the same machinery.

Power and sample size by simulation start from a data-generating
function.
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
lays out a study (subjects, clusters of fixed or variable size, repeated
measures with dropout, arms randomized by subject or by cluster in a
given ratio, covariates at each level) and
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
draws an outcome from a model written as it is fitted, with the fixed
effects named by their model-matrix columns, random effects given by SDs
and correlations or by ICCs, and gaussian, binomial, Poisson, negative
binomial, ordinal or Weibull survival outcomes. Any function that
returns a data set can stand in for them.
[`reg_power_sim()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power_sim.md)
runs the generator and the model over a grid of parameters (numbers of
clusters, cluster sizes, ICCs, effects) and reports power at each alpha
with Monte Carlo intervals; a grid point without an effect gives the
type I error.
[`reg_sample_size()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sample_size.md)
solves for the number of subjects or clusters, the cluster size or the
detectable effect: it simulates a few values over a range, fits a probit
curve of power to the rejections and puts further simulations where the
curve crosses the target, then checks the answer by a final simulation.
[`reg_simstudy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simstudy.md)
compares estimators over conditions with the performance measures of
Morris, White and Crowther (2019): bias, empirical and model SEs, MSE,
coverage and rejection rates, each with its Monte Carlo SE.

Each replicate after the first in a chunk is refitted on the first one’s
design when only the response and the variables of the fixed effects
change (re-randomized arms, freshly drawn covariates): the
random-effects design, covariance structures and model frame are reused.
Replicates run in chunks with their own seeds, in parallel under
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
and the results depend on the seed alone.

``` r

dgm <- function(p) {
  d <- reg_design(clusters = p$k, cluster_size = 10, arms = 2, allocation = "cluster")
  reg_simdata(d, y ~ arm + (1 | cluster), coef = c("(Intercept)" = 0, armtreatment = 0.4), icc = p$icc)
}
pw <- reg_power_sim(dgm, y ~ arm + (1 | cluster), test = "armtreatment",
                    grid = list(k = c(10, 20, 30), icc = c(0.02, 0.1)), nsim = 100, seed = 1)
pw
#> Simulation power: 6 grid points x 100 replicates (1.0 s); 95% Clopper-Pearson intervals
#>   k  icc power conf.low conf.high n_ok failed
#>  10 0.02  0.47    0.369     0.572  100      0
#>  20 0.02  0.68    0.579     0.770  100      0
#>  30 0.02  0.85    0.765     0.914  100      0
#>  10 0.10  0.25    0.169     0.347  100      0
#>  20 0.10  0.48    0.379     0.582  100      0
#>  30 0.10  0.64    0.538     0.734  100      0
plot(pw)
```

![](reference_files/figure-html/simulation-1.png)

### 12. Computation

The engines are C++ (Rcpp, RcppEigen, OpenMP;
`options(omnireg.threads =)` sets the threads). Mixed models solve the
penalized least-squares problem by blockwise or sparse Cholesky
factorization with analytic gradients; GLMMs use penalized iteratively
reweighted least squares inside a Laplace or adaptive quadrature
likelihood; penalized regression uses coordinate descent with strong
rules; penalized mixed models run coordinate descent on the Gram matrix
assembled block by block and Newton steps on the covariance profile;
survival models use sorted risk-set sweeps (one pass per gradient). Each
help page in Part II says what its function computes and how, with the
algorithm’s references, and the NEWS file lists every validation against
established software with its tolerance.

## Part II. Function reference

### Fitting models

#### Fit a regression model, with or without random effects

Topics: `reg`

##### Description

[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
fits linear, generalized linear, ordinal, beta and zero-inflated models,
with or without random effects, by (RE)ML or Laplace/adaptive
Gauss-Hermite quadrature.

##### Usage

``` R
reg(
  formula,
  data,
  family = gaussian(),
  REML = NULL,
  weights = NULL,
  offset = NULL,
  correlation = NULL,
  cov = NULL,
  ziformula = ~0,
  dispformula = ~1,
  penalty = c("none", "firth"),
  tune = NULL,
  nAGQ = 1L,
  contrasts = NULL,
  control = list(),
  method = c("likelihood", "bayes"),
  start = NULL,
  id = NULL,
  corstr = "independence",
  waves = NULL,
  Mv = 1,
  R = NULL,
  scale_fix = FALSE,
  scale_value = 1,
  prior = NULL,
  chains = 4,
  iter = 2000,
  warmup = floor(iter/2),
  adapt_delta = 0.8,
  max_treedepth = 10,
  seed = NULL,
  factorization = c("auto", "sparse", "block"),
  map = NULL,
  select = FALSE,
  discrete = FALSE,
  pql = FALSE,
  design = NULL,
  mediation = NULL,
  nonlinear = NULL,
  multi = NULL,
  joint = NULL,
  causal = NULL,
  na.action = na.omit
)
```

##### Arguments

|  |  |
|----|----|
| `formula` | lme4-style formula. Random-effects terms: (1 \| g), (1 + x \| g), (x \|\| g), nested (1 \| a/b) and crossed terms. Covariance structures wrap a term: diag(), homdiag(), cs(), homcs(), ar1(), hetar1(), toep(), homtoep(), propto(term, K); us() is the default. Penalized smooths: s(x), s(x, by = f), te(x, z) (mgcv bases, smoothing parameters by (RE)ML). Regression splines ns(), bs(), poly() and rcs() can be used as fixed terms. |
| `data` | data frame |
| `family` | gaussian(), binomial(link), poisson(), nbinom2(), Gamma("log"), beta_family(), cumulative(link) (ordinal cumulative link), cratio(link) (continuation ratio). With the gaussian family an ordered-factor response is modeled as continuous on its level codes 1, …, K (with a warning when `family` is not given, pointing to cumulative()); an unordered factor or character response stops. A family written as a call to its constructor, such as [`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md) or [`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), is omnireg’s even where a package attached later (timereg, glmmTMB, VGAM) has a function of that name; so is a penalty such as [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md) (survival). |
| `REML` | restricted maximum likelihood. The default (NULL) is TRUE for linear mixed models (profiled REML) and FALSE otherwise; TRUE for other families integrates the fixed effects out with the random effects in the Laplace approximation (flat prior), as glmmTMB’s REML = TRUE. |
| `weights` | prior weights (precision weights for gaussian; for binomial with a proportion response, the number of trials), or a residual variance function ([`var_ident()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md), [`var_power()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md), …; nlme’s are accepted) |
| `offset` | offset added to the linear predictor |
| `correlation` | residual correlation within clusters for linear mixed models: an nlme correlation ([`car1()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), [`arma()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), [`symm()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), spatial [`sp_exp()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), …, the visit structures [`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`toep()`](https://nateoconnellphd.github.io/omnireg/reference/us.md); nlme’s corStruct objects are accepted), e.g. car1(time \| id) |
| `cov` | named list of custom covariance structures (reg_cov()) for random-effects terms, by grouping-factor name |
| `ziformula` | one-sided formula for the zero-inflation probability (logit link; fixed effects), e.g. ~ 1 or ~ x; Poisson and nbinom2 families. Default ~0 (none) |
| `dispformula` | one-sided formula for the log dispersion (NB2 size k, Gamma shape, beta precision); default ~1 (constant) |
| `penalty` | "none", "firth" (Firth’s bias-reduction penalty; binomial and Poisson models without random effects), or a penalty for penalized regression: [`lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`elastic_net()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`mcp()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`scad()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`sparse_group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md), [`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md) (gaussian, binomial, Poisson and other GLM families, multinomial, several gaussian responses (`cbind(y1, y2) ~ …`) and Cox models; with random-effects terms, the fixed effects of linear and generalized linear mixed models, see the "Mixed models" section of reg_penalties). The penalty level is chosen as `tune` says. Penalized fits give no standard errors. |
| `tune` | for penalized fits: how the penalty level is chosen, [`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md) (default: O’Connell’s procedure for the lasso and elastic net, cross-validation otherwise; BIC for mixed models) |
| `nAGQ` | number of adaptive Gauss-Hermite points per random-effect dimension (1 = Laplace); \> 1 needs the random-effects terms on one grouping factor, or on factors nested in one another (integrated level by level) |
| `contrasts` | contrasts for factors, as in model.matrix |
| `control` | list: factr, pgtol, maxit, m (L-BFGS-B settings) |
| `method` | "likelihood" (default: ML, REML or Laplace / quadrature) or "bayes" (posterior sampling of the same model by NUTS; see prior, chains, iter). Gaussian models integrate the random effects out analytically. |
| `start` | optional list(psi = , beta = , extra = ) of starting values |
| `id` | cluster variable: giving it fits generalized estimating equations (GEE) instead of a likelihood model. The formula then has no random-effects terms. |
| `corstr` | GEE working correlation: "independence" (default), "exchangeable", "ar1", "m-dependent", "unstructured" or "fixed". With `family = cumulative()` (ordinal GEE: a cumulative-link marginal model, Lipsitz, Kim and Zhao 1994) the working association between two responses of a cluster is a global odds ratio: "independence" (the estimates are the cumulative-link ML estimates, with cluster-robust covariance), "exchangeable" (one odds ratio for all pairs) or "unstructured" (one per pair of waves), estimated by moment equations; the robust, CR1 and model-based covariances are available |
| `waves` | GEE: position of each observation within its cluster (time); default the data order |
| `Mv` | GEE: number of lags for "m-dependent" |
| `R` | GEE: the working correlation matrix for corstr = "fixed" (one row per wave) |
| `scale_fix`, `scale_value` | GEE: fix the scale parameter at scale_value instead of estimating it |
| `prior` | priors for method = "bayes", from reg_prior(); default flat on fixed effects, uniform on SDs, LKJ(1) |
| `chains`, `iter`, `warmup` | number of chains, iterations per chain (including warmup), warmup iterations |
| `adapt_delta` | target acceptance rate of the step-size adaptation (raise toward 0.95 after divergences) |
| `max_treedepth` | maximum NUTS tree depth |
| `seed` | random seed for the chains |
| `factorization` | sparse-matrix method: "auto", "sparse" or "block" |
| `map` | fix or tie parameters, as glmmTMB’s map: a list with any of `beta` (fixed effects), `cov` (covariance parameters, in the order of `fit`$`map`$`names`), `zi`, `disp` (zero-inflation and dispersion coefficients) and `family` (family parameters). Each is a vector with one entry per parameter: NA fixes the parameter at its value in `start` (`start`$`beta</code>, <code>start`$`psi`, `start$extra`; the default start otherwise) and equal values tie parameters to one estimate. |
| `select` | smooth-term selection (as mgcv’s `select = TRUE`): each smooth also gets a penalty on its null space, so the whole term can be shrunk out of the model |
| `discrete` | for large data with smooth terms (as mgcv’s `bam(discrete = TRUE)`): the smooths’ covariates are rounded to an equal-spaced grid (1000 values for one-variable smooths, 200 per axis for two-variable smooths, 40 for more; or a number of values given here), and the engine forms its cross-products over the distinct basis rows instead of all observations. An approximation: the fit is the model for the rounded covariates. |
| `pql` | fit binomial and poisson models by penalized quasi-likelihood (performance iteration, as [`mgcv::bam`](https://rdrr.io/pkg/mgcv/man/bam.html)): each step fits the weighted gaussian working model by REML (or ML), with the scale held at 1. Much faster than the Laplace fit for large data; the estimates are PQL’s, which can be biased for binary data with large variance components. Every method then works on the fit as usual. With a `penalty` and random effects, `pql = TRUE` fits the penalized GLMM by penalized quasi-likelihood (as glmmLasso) instead of the penalized Laplace likelihood. |
| `design` | a complex survey design from svy_design(): design-weighted estimates with linearization standard errors. With random effects (one grouping factor, Gaussian, binomial or Poisson), a two-level model by multilevel pseudo-likelihood with `svy_design(weights = ~ cluster_weight + unit_weight)` and the design-based sandwich covariance |
| `mediation` | causal mediation: [`reg_medspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medspec.md) with the mediator models; `formula` is then the outcome model, each mediator model is fitted with the same data, weights and other arguments, and the result is that of [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md) on the fits |
| `nonlinear` | nonlinear mixed model: [`reg_nlspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md); `formula` is `⁠response ~ nonlinear expression⁠` (fitted by [`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)) |
| `multi` | several responses with shared random effects and correlated residuals: [`reg_mvspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md); `formula` is a list of formulas, one per response (fitted by [`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md)) |
| `joint` | joint longitudinal and survival model: [`reg_jmspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md); `formula` is the longitudinal mixed model, fitted first, then the joint model by [`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md) |
| `causal` | average treatment effects by weighting: [`reg_causalspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md); `formula` is the outcome model `y ~ treatment` (IPW) or `y ~ covariates` (AIPW), fitted by [`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md) or [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md) |
| `na.action` | rows with missing values are left out of the fit; `na.omit` (default) gives residuals, fitted values and predictions for the rows used, `na.exclude` pads them with `NA` to one value per row of `data`, `na.fail` stops when any row is incomplete |

##### Details

Every argument that is given acts on the fit: an argument the chosen
kind of model cannot use is an error rather than silently ignored.
Arguments at their defaults, and `start`, `control` and `factorization`,
are always accepted.

##### Lifecycle

Stable, except these experimental parts (validated by simulation,
internal consistency or against a reference for part of the model class;
their interface and defaults may change): Bayesian fits
(`method = “bayes”`), quantile regression with random effects, robust
(DAS-tau) mixed models, survey-weighted mixed models, and penalized fits
with random effects. See the README’s Maturity section.

#### Count, continuous and bounded families beyond those in stats

Topics: `reg_families`, `nbinom2`, `nbinom1`, `nbinom12`, `genpois`,
`compois`, `bell`, `truncated_poisson`, `truncated_nbinom2`,
`truncated_nbinom1`, `truncated_genpois`, `truncated_compois`,
`betabinomial`, `beta_family`, `ordbeta`, `t_family`, `lognormal`,
`skewnormal`, `tweedie`

##### Description

Constructors for the families that
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
fits in addition to [`gaussian()`](https://rdrr.io/r/stats/family.html),
[`binomial()`](https://rdrr.io/r/stats/family.html),
[`poisson()`](https://rdrr.io/r/stats/family.html) and
[`Gamma()`](https://rdrr.io/r/stats/family.html) from stats (which also
take the links listed below). Each has a dispersion parameter modelled
by `dispformula` (log scale) unless noted, and some have a further
family parameter estimated with it. A truncated family combined with
`ziformula` is a hurdle model; so is
[`Gamma()`](https://rdrr.io/r/stats/family.html) or
[`lognormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
with `ziformula` (zeros from the hurdle, positives from the family).

##### Usage

``` R
nbinom2(link = "log", theta = NULL)

nbinom1(link = "log")

nbinom12(link = "log")

genpois(link = "log")

compois(link = "log")

bell(link = "log")

truncated_poisson(link = "log")

truncated_nbinom2(link = "log")

truncated_nbinom1(link = "log")

truncated_genpois(link = "log")

truncated_compois(link = "log")

betabinomial(link = "logit")

beta_family(link = "logit")

ordbeta(link = "logit")

t_family(link = "identity")

lognormal(link = "log")

skewnormal(link = "identity")

tweedie(link = "log")
```

##### Arguments

|  |  |
|----|----|
| `link` | link function name |
| `theta` | [`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md) only: a fixed dispersion k (a positive number); `NULL` (default) estimates it |

##### Details

- [`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  negative binomial, Var = mu + mu^2 / k (dispersion k).
  `nbinom2(theta = k)` holds k at the given value instead of estimating
  it (penalized negative binomial fits need it fixed).

- [`nbinom1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  negative binomial, Var = mu (1 + phi).

- [`nbinom12()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  Var = mu (1 + phi + mu / psi); psi is the family parameter.

- [`genpois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  generalized Poisson (Consul), Var = mu phi; phi \< 1 is
  underdispersion.

- [`compois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  Conway-Maxwell-Poisson in the mean parameterization of Huang (2017),
  nu = 1 / phi.

- [`bell()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  Bell distribution, Var = mu (1 + W(mu)); no dispersion parameter.

- [`truncated_poisson()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  [`truncated_nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  [`truncated_nbinom1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  [`truncated_genpois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  [`truncated_compois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  zero-truncated counts (hurdle models with `ziformula`).

- [`betabinomial()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  Var = m mu (1 - mu) (phi + m) / (phi + 1), with
  `cbind(successes, failures)`.

- [`beta_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  responses in (0, 1), Var = mu (1 - mu) / (1 + phi).

- [`ordbeta()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  ordered beta (Kubinec 2022) for responses in \[0, 1\] with exact 0s
  and 1s; the two cutpoints are the family parameters.

- [`t_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  Student t with location mu, scale sigma and degrees of freedom (family
  parameter).

- [`lognormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  lognormal with mean mu and standard deviation sigma on the data scale.

- [`skewnormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  skew-normal with mean mu, standard deviation sigma and shape (family
  parameter).

- [`tweedie()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md):
  Tweedie with Var = phi mu^power, 1 \< power \< 2 (family parameter);
  exact zeros allowed.

Links: counts take "log" (default), "identity" or "sqrt";
[`betabinomial()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
"logit", "probit" or "cloglog";
[`t_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
and
[`skewnormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
"identity", "log" or "inverse";
[`lognormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
"log", "identity" or "inverse";
[`gaussian()`](https://rdrr.io/r/stats/family.html) also "log" and
"inverse"; [`Gamma()`](https://rdrr.io/r/stats/family.html) "log",
"inverse" and "identity";
[`poisson()`](https://rdrr.io/r/stats/family.html) "log", "identity" and
"sqrt"; [`binomial()`](https://rdrr.io/r/stats/family.html) "logit",
"probit", "cloglog" and "log".

#### Numeric factor of positions for spatial and continuous-time covariance structures

Topics: `numFactor`

##### Description

Codes one or more coordinate vectors as a factor whose levels hold the
coordinates, "(x,y)", for use in
[`exp()`](https://rdrr.io/r/base/Log.html), `gau()`, `mat()` and `ou()`
random-effects terms, e.g. `reg(y ~ x + exp(0 + pos | g), d)` with
`d``$pos &lt;- numFactor(d$``lon, d$lat)`.

##### Usage

``` R
numFactor(x, ...)
```

##### Arguments

|          |                                    |
|----------|------------------------------------|
| `x`, `…` | coordinate vectors of equal length |

#### Custom random-effects covariance structure

Topics: `reg_cov`

##### Description

Custom random-effects covariance structure

##### Usage

``` R
reg_cov(
  fun,
  start,
  lower = rep(-Inf, length(start)),
  upper = rep(Inf, length(start)),
  names = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `fun` | function of a parameter vector returning the k x k covariance matrix of the term (relative to the residual variance in linear mixed models) |
| `start`, `lower`, `upper` | starting values and bounds for the parameters |
| `names` | optional parameter names |

#### Residual covariance structures by visit (mixed models for repeated measures)

Topics: `us`, `toep`, `toeph`, `cs`, `csh`, `ar1`, `ar1h`

##### Description

For the `correlation` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md):
the residuals of each subject get a covariance over the levels of the
visit factor, as the mmrm package and SAS PROC MIXED’s REPEATED
statement.
[`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md) is
unstructured (a variance per visit and a correlation per pair of
visits);
[`toep()`](https://nateoconnellphd.github.io/omnireg/reference/us.md)
Toeplitz (a correlation per lag, common variance),
[`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md)
compound symmetry,
[`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md)
first-order autoregressive over visit order; the `h` versions give each
visit its own variance. Kenward-Roger df for
[`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md)
treat the covariance elements as the parameters (SAS; mmrm’s
"Kenward-Roger-Linear").

##### Usage

``` R
us(x)

toep(x)

toeph(x)

cs(x)

csh(x)

ar1(x)

ar1h(x)
```

##### Arguments

|     |                   |
|-----|-------------------|
| `x` | `visit | subject` |

##### Value

a residual-structure specification

##### Examples

``` R
## Not run: reg(FEV1 ~ ARMCD * AVISIT, fev_data, correlation = us(AVISIT | USUBJID))
```

#### Residual correlation structures on positions or coordinates

Topics: `car1`, `arma`, `symm`, `sp_exp`, `sp_gau`, `sp_lin`,
`sp_ratio`, `sp_sph`

##### Description

omnireg’s own constructors for the `correlation` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(gaussian models), the structures of nlme’s `corCAR1()`, `corARMA()`,
`corSymm()` and the spatial `corExp()`, `corGaus()`, `corLin()`,
`corRatio()`, `corSpher()`; nlme’s objects are accepted as well. Give
`position | cluster` (or `x + y | cluster` for the spatial ones; leave
out `⁠| cluster⁠` for one cluster). For visit-indexed structures
(unstructured, Toeplitz, compound symmetry, AR(1) over visits, with or
without heterogeneous variances) see
[`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md).

- [`car1()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md):
  continuous-time AR(1), correlation phi^\|t - s\| for real times (phi
  in (0, 1)); for integer times it is the AR(1) that respects gaps;

- [`arma()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md):
  ARMA(p, q) over integer positions (stationary and invertible through
  partial autocorrelations);

- [`symm()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md):
  a general correlation between positions with a common variance
  (canonical partial correlations);

- [`sp_exp()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_gau()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_lin()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_ratio()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_sph()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md):
  exponential, Gaussian, linear, rational quadratic and spherical
  correlation in the Euclidean distance between coordinates, optionally
  with a nugget.

##### Usage

``` R
car1(x)

arma(x, p = 0L, q = 0L)

symm(x)

sp_exp(x, nugget = FALSE)

sp_gau(x, nugget = FALSE)

sp_lin(x, nugget = FALSE)

sp_ratio(x, nugget = FALSE)

sp_sph(x, nugget = FALSE)
```

##### Arguments

|  |  |
|----|----|
| `x` | `position | cluster`, or `x + y | cluster` for the spatial structures |
| `p`, `q` | autoregressive and moving-average orders |
| `nugget` | add a nugget effect (spatial structures) |

##### Value

a correlation specification

##### Examples

``` R
## Not run: 
reg(y ~ time, d, correlation = car1(time | id))
reg(y ~ x, d, correlation = sp_exp(lon + lat | region, nugget = TRUE))

## End(Not run)
```

#### Residual variance functions

Topics: `var_ident`, `var_power`, `var_exp`, `var_constpower`,
`var_fixed`, `var_comb`

##### Description

omnireg’s own constructors for the `weights` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(gaussian models), the variance functions of nlme’s `varIdent()`,
`varPower()`, `varExp()`, `varConstPower()`, `varFixed()` and
`varComb()`; nlme’s objects are accepted as well. The residual SD is
sigma times

- `var_ident(g)`: a ratio per level of `g` (the first level 1);

- `var_power(v)`: \|v\|^delta;

- `var_exp(v)`: exp(delta v);

- `var_constpower(v)`: c + \|v\|^delta (c \> 0);

- `var_fixed(v)`: sqrt(v) (variance proportional to v, no parameter);

- `var_comb(…)`: the product of several.

##### Usage

``` R
var_ident(g)

var_power(v)

var_exp(v)

var_constpower(v)

var_fixed(v)

var_comb(...)
```

##### Arguments

|     |                                |
|-----|--------------------------------|
| `g` | grouping variable              |
| `v` | variance covariate             |
| `…` | variance functions to multiply |

##### Value

a variance-function specification

##### Examples

``` R
## Not run: reg(y ~ x, d, weights = var_comb(var_ident(sex), var_power(dose)))
```

#### Restricted cubic spline basis

Topics: `rcs`

##### Description

Linear beyond the boundary knots; nk knots at Harrell’s default
quantiles, or given knots. Columns: x, then nk - 2 nonlinear terms
(scaled by the squared knot range).

##### Usage

``` R
rcs(x, nk = 5, knots = NULL)
```

##### Arguments

|         |                                                   |
|---------|---------------------------------------------------|
| `x`     | numeric vector                                    |
| `nk`    | number of knots (3 to 7) when knots are not given |
| `knots` | knot locations                                    |

#### Nonlinear mixed-effects models

Topics: `reg_nl`

##### Description

`reg_nl(height ~ SSlogis(age, Asym, xmid, scal), data, fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Tree, start = c(Asym = 200, xmid = 700, scal = 350))`
fits the model of nlme::nlme by the same Lindstrom-Bates algorithm (ML
by default, as nlme; REML = TRUE for REML). Without `random` it is
nonlinear least squares (nls). The model’s right-hand side is any R
expression in the data and the parameters; selfStart models supply their
own gradient, other expressions are differentiated numerically.

##### Usage

``` R
reg_nl(
  model,
  data,
  fixed,
  random = NULL,
  start,
  REML = FALSE,
  cov = c("us", "diag"),
  control = list()
)
```

##### Arguments

|  |  |
|----|----|
| `model` | two-sided formula: response ~ nonlinear expression |
| `data` | data frame |
| `fixed` | formula `p1 + p2 ~ 1`, or a list of formulas `p ~ covariates`, one per parameter |
| `random` | NULL, or `p1 + p2 ~ 1 | group` (general covariance), or with `cov = “diag”` independent effects |
| `start` | named starting values of the fixed effects (one per parameter, or per coefficient) |
| `REML` | REML (TRUE) or ML (FALSE, default as nlme) |
| `cov` | "us" (general, nlme’s pdSymm) or "diag" (pdDiag) covariance of the random effects |
| `control` | list: maxit (outer iterations, 50), tol (relative change, 1e-6) |

##### Value

an omnireg fit (the linear mixed model at convergence, with the
nonlinear model attached as \$nl)

#### Multi-response linear mixed model

Topics: `reg_multi`

##### Description

Fits several Gaussian outcomes jointly: outcome k has its own fixed
effects (`formulas[[k]]`) and random effects (`random`, the same terms
for every outcome), the random effects of all outcomes for a group are
correlated, and the residuals of the outcomes on the same row have an
unstructured covariance (`residual = “us”`) or independent
outcome-specific variances ("diag"). Rows where an outcome is missing
still contribute their other outcomes. The stacked model is the one
glmmTMB fits with `us(0 + outcome | id)` terms; the result carries the
fit (`⁠$fit⁠`) and the covariance matrices across outcomes.

##### Usage

``` R
reg_multi(formulas, data, random, residual = c("us", "diag"), REML = TRUE, ...)
```

##### Arguments

|  |  |
|----|----|
| `formulas` | list of two-sided formulas, one per outcome (`y1 ~ x + time`, `y2 ~ x`) |
| `data` | data frame (wide: one column per outcome) |
| `random` | random-effects formula shared by the outcomes, e.g. `~ 1 | id` or `~ 1 + time | id` |
| `residual` | "us" (correlated residuals across outcomes on a row) or "diag" |
| `REML` | REML (default) or ML |
| `…` | further arguments to [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) |

#### Quantile regression family

Topics: `quantile_family`

##### Description

`reg(y ~ x, data, family = quantile_family(0.5))` fits the conditional
tau-quantile by minimizing the check loss, as quantreg’s rq().
`summary(fit, vcov = )` chooses the standard errors: "nid" (default;
Hendricks- Koenker sandwich with a local sparsity estimate), "iid",
"ker" (Powell kernel), "boot" (xy-pairs bootstrap) or, with a cluster,
the cluster bootstrap.
[`reg_quantiles()`](https://nateoconnellphd.github.io/omnireg/reference/reg_quantiles.md)
fits several quantiles and plots the coefficients across them.

##### Usage

``` R
quantile_family(tau = 0.5, nK = 9L)
```

##### Arguments

|  |  |
|----|----|
| `tau` | the quantile, in (0, 1) |
| `nK` | Gauss-Hermite nodes per random-effect dimension (quantile mixed models with several random effects) |

##### Details

With one random-effects term,
`reg(y ~ x + (1 | g), data, family = quantile_family(tau))` fits a
linear quantile mixed model (Geraci and Bottai 2014; lqmm): asymmetric
Laplace errors at quantile tau and Gaussian random effects, so the
coefficients are conditional tau-quantile effects given the random
effects. One random effect per group (a random intercept, or a single
random slope) has an exact marginal likelihood (no quadrature). With
several random effects per group the random intercept is still
integrated exactly given the others, which leaves a smooth integrand for
an `nK`-point Gauss-Hermite rule in the remaining dimensions, centred
and scaled at each group’s posterior (lqmm applies a fixed rule to the
non-smooth integrand in every dimension). `summary(fit, vcov = )`:
"sandwich" (default; cluster-robust sandwich of the working likelihood),
"model" or "boot" (cluster bootstrap).

#### Quantile regression at several quantiles

Topics: `reg_quantiles`

##### Description

Fits `reg(formula, data, family = quantile_family(tau))` for each tau
and returns the fits with a table of the coefficients and their
confidence intervals;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
draws each coefficient against tau (as quantreg’s plot of summary.rqs)
with the least-squares estimate for reference.

##### Usage

``` R
reg_quantiles(
  formula,
  data,
  taus = c(0.1, 0.25, 0.5, 0.75, 0.9),
  vcov = "nid",
  level = 0.95,
  ...
)
```

##### Arguments

|                   |                                                |
|-------------------|------------------------------------------------|
| `formula`, `data` | as in reg()                                    |
| `taus`            | the quantiles                                  |
| `vcov`            | standard errors: "nid", "iid", "ker" or "boot" |
| `level`           | confidence level                               |
| `…`               | further arguments to reg()                     |

#### Robust linear regression and robust linear mixed models

Topics: `robust`

##### Description

`reg(y ~ x, data, family = robust())` fits an MM-estimator (default;
Yohai 1987): a fast-S estimate of the coefficients and scale (bisquare
chi, 50% breakdown) followed by a bisquare M-step at that scale with 95%
efficiency at the normal, and the asymptotic covariance of Croux, Dhaene
and Hoorelbeke (2003), which allows for the estimated scale and
asymmetric errors. `method = “M”` gives Huber, bisquare or Hampel
M-estimation by IRLS with the MAD scale, with Huber’s (1981) covariance
correction. Robustness weights are in `fit`$`robust`$`weights`.

##### Usage

``` R
robust(
  method = c("MM", "M", "DAStau"),
  psi = c("huber", "bisquare", "hampel"),
  tuning = NULL,
  nresample = 500,
  seed = NULL,
  family = NULL,
  scale_tuning = NULL,
  maxit = 500,
  tol = 1e-10
)
```

##### Arguments

|  |  |
|----|----|
| `method` | "MM" or "M" (no random effects); "DAStau" with random effects (the default there) |
| `psi` | for method "M": "huber", "bisquare" or "hampel" |
| `tuning` | tuning constants (defaults 1.345 Huber, 4.685 bisquare, c(2, 4, 8) Hampel; MM: c(chi = 1.54764, psi = 4.685061)); with random effects the smoothed Huber constant k for the residuals and the random effects (default 1.345, 95% efficiency for the fixed effects), one value or c(residuals, random effects) |
| `nresample` | fast-S subsamples |
| `seed` | optional seed for the subsampling |
| `family` | binomial() or poisson() for robust generalized linear models: Huber quasi-likelihood on Pearson residuals with the Fisher-consistency correction (Cantoni and Ronchetti 2001), tuning constant 1.345, sandwich covariance |
| `scale_tuning` | with random effects: k of the Proposal II weights in the equations for the residual SD and the variance components (default `tuning`, as robustlmm); one value, or the residual SD’s followed by one per variance component (in the order of `fit$varcor`, a [`diag()`](https://rdrr.io/r/base/diag.html) term contributing one per column). k = 2.28 gives the scale estimates 95% efficiency (Koller 2016, Table 2) |
| `maxit`, `tol` | with random effects: passes and relative tolerance of the outer (scale) iteration, accelerated by SQUAREM |

##### Details

With random effects in the formula, `family = robust()` fits a robust
linear mixed model by the design-adaptive scale estimating equations of
Koller (2016; method "DAStau"): fixed and random effects from Huberized
Henderson equations (smoothed Huber psi on the residuals and on the
spherical random effects), and the residual SD and each variance
component from design-adaptive scale equations with Proposal II weights.
Random-effect terms need a diagonal covariance: scalar terms,
[`diag()`](https://rdrr.io/r/base/diag.html) terms and `homdiag()` terms
on any grouping factors, crossed or nested. The covariance of the fixed
effects is the sandwich of the linearized estimating equations; tests
are Wald z tests. There is no likelihood, so no logLik, AIC or
likelihood-ratio tests. Robustness weights of the observations and of
the random effects are in `fit`$`robust`$`weights` and
`fit`$`robust`$`re_weights`.

#### Survey design specification

Topics: `svy_design`

##### Description

Passed to `reg(…, design = svy_design(…))`. Sampling units by stage
(`ids = ~ psu` or `~ psu + ssu`, `~ 1` for none), strata (`~ stratum`,
one per stage at most), sampling weights, and finite population
corrections (population sizes or sampling fractions, one per stage).
`nest = TRUE` relabels PSUs within strata. `lonely_psu` sets what a
stratum with one PSU contributes (as options(survey.lonely.psu)).

##### Usage

``` R
svy_design(
  ids = ~1,
  strata = NULL,
  weights = NULL,
  fpc = NULL,
  nest = FALSE,
  lonely_psu = c("fail", "adjust", "average", "remove", "certainty"),
  subset = NULL,
  scale = c("size", "effective", "none")
)
```

##### Arguments

|  |  |
|----|----|
| `ids`, `strata`, `weights`, `fpc` | one-sided formulas (or NULL) |
| `nest` | relabel PSU ids within strata |
| `lonely_psu` | "fail", "adjust", "average", "remove" or "certainty" |
| `subset` | optional logical expression (evaluated in the data): a domain; the variance keeps every PSU |
| `scale` | models with random effects: how the unit weights are scaled within each cluster before they enter the cluster’s likelihood: "size" (to sum to the cluster’s sample size, the default), "effective" (to its effective sample size, (sum w)^2 / sum w^2) or "none" |

##### Details

With random effects in the formula (two-level designs: every term on one
grouping factor), `weights` takes two variables,
`~ cluster_weight + unit_weight`: the clusters’ sampling weights and the
units’ weights given their cluster. The model is fitted by multilevel
pseudo-likelihood (Pfeffermann et al. 1998; Rabe-Hesketh and Skrondal
2006) for gaussian, binomial and Poisson families (closed form for
gaussian, Laplace or `nAGQ` adaptive quadrature otherwise), with
design-based standard errors; the PSUs default to the clusters.

#### Multinomial (baseline-category logit) family

Topics: `multinomial`

##### Description

`reg(y ~ x + (1 | g), data, family = multinomial())` for a factor
response with K levels: K - 1 logits against the first level, each with
its own coefficients. A random-effects term gets K - 1 effects per level
(one per logit) with an unstructured covariance by default, so the
category effects of a cluster are correlated. Fits without random
effects are multinomial logistic regression (nnet’s multinom). A
two-column or K-column count matrix (cbind) is accepted as the response.

##### Usage

``` R
multinomial(ref = NULL)
```

##### Arguments

|       |                                                            |
|-------|------------------------------------------------------------|
| `ref` | the reference (baseline) category; default the first level |

#### Adjacent-category logit family

Topics: `acat`

##### Description

`reg(y ~ x, data, family = acat())` for an ordered response: log(P(Y =
k + 1) / P(Y = k)) = theta_k + x’beta, with one slope per predictor
(parallel = TRUE, as VGAM’s acat(parallel = TRUE)) or one per logit.
Random effects enter every adjacent logit equally (scaled by the
category number on the baseline scale).

##### Usage

``` R
acat(parallel = TRUE)
```

##### Arguments

|  |  |
|----|----|
| `parallel` | one slope per predictor (TRUE) or one per adjacent logit (FALSE) |

#### Ordinal regression, cumulative link: P(Y \<= j) = F(alpha_j - eta)

Topics: `cumulative`

##### Description

With `nominal = ~ x` the thresholds depend on x (partial proportional
odds: alpha_j + x’gamma_j), and with `scale = ~ z` the latent scale is
exp(z’zeta): P(Y \<= j) = F((alpha_j + x’gamma_j - eta) / exp(z’zeta)),
as ordinal::clm. Nominal and scale effects are for models without random
effects.

##### Usage

``` R
cumulative(link = "logit", nominal = NULL, scale = NULL)
```

##### Arguments

|  |  |
|----|----|
| `link` | "logit" (proportional odds), "probit" or "cloglog" |
| `nominal`, `scale` | one-sided formulas of the nominal (threshold) and scale effects |

#### Ordinal regression, continuation ratio (sequential) link: P(Y = j \| Y \>= j) = F(alpha_j - eta)

Topics: `cratio`

##### Description

Ordinal regression, continuation ratio (sequential) link: P(Y = j \| Y
\>= j) = F(alpha_j - eta)

##### Usage

``` R
cratio(link = "logit")
```

##### Arguments

|        |                                |
|--------|--------------------------------|
| `link` | "logit", "probit" or "cloglog" |

### Penalized regression

#### Penalties for penalized regression

Topics: `lava`, `reg_penalties`, `lasso`, `elastic_net`, `ridge`, `mcp`,
`scad`, `group_lasso`, `sparse_group_lasso`, `adaptive_lasso`

##### Description

Penalty specifications for the `penalty` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(and for
[`reg_penalized()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalized.md)).
The fit minimizes the (weighted) average negative log-likelihood of the
model plus the penalty, along a path of penalty levels , by coordinate
descent on standardized predictors (Friedman, Hastie and Tibshirani
2010), with strong-rule screening (Tibshirani et al. 2012). The penalty
level is chosen as set by `tune` in
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(see
[`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)).

##### Usage

``` R
lava(lambda2 = NULL, nlambda2 = 10, sigma = NULL, ...)

lasso(...)

elastic_net(alpha = 0.5, ...)

ridge(...)

mcp(gamma = 3, alpha = 1, ...)

scad(gamma = 3.7, alpha = 1, ...)

group_lasso(
  groups = NULL,
  penalty = c("lasso", "mcp", "scad"),
  gamma = NULL,
  alpha = 1,
  multiplier = NULL,
  ...
)

sparse_group_lasso(groups = NULL, mix = 0.5, multiplier = NULL, ...)

adaptive_lasso(
  weights = NULL,
  init = c("ridge", "unpenalized"),
  power = 1,
  alpha = 1,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `lambda2` | lava: the ridge penalty of the dense part, a value or a grid (default: `nlambda2` values, see Details) |
| `nlambda2` | lava: number of values in the default grid of `lambda2` |
| `sigma` | lava with `tune = “sure”`: the error SD (default: estimated, see [`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)) |
| `…` | shared penalty arguments listed above |
| `alpha` | elastic-net mixing parameter (1 lasso, 0 ridge) |
| `gamma` | concavity parameter of MCP (default 3) or SCAD (default 3.7) |
| `groups` | group of each column of the design matrix (excluding the intercept): a vector, or `NULL` for one group per formula term |
| `penalty` | for [`group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md): `“lasso”`, `“mcp”` or `“scad”` of the group norm |
| `multiplier` | optional penalty multiplier of each group (default square root of its size) |
| `mix` | share of the lasso part in the sparse group lasso |
| `weights` | adaptive lasso: the penalty factors’ base estimates (one per column) |
| `init` | adaptive lasso: initial estimate when `weights` is not given |
| `power` | adaptive lasso: exponent of the weights |

##### Details

- [`lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md):
  `_j f_j |_j|`.

- `elastic_net(alpha)`: `_j f_j {|_j| + (1-)_j^2/2}`.

- [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md):
  the elastic net with `alpha = 0`.

- `mcp(gamma)`, `scad(gamma)`: the minimax concave (Zhang 2010) and
  smoothly clipped absolute deviation (Fan and Li 2001) penalties
  (Breheny and Huang 2011), with an optional ridge part (`alpha < 1`).
  The objective is that of ncvreg: for squared error the response is not
  standardized.

- `group_lasso(groups)`: `_g m_g |_g|`, with `_g` the coefficients of
  the group’s columns orthonormalized with respect to the observation
  weights (Yuan and Lin 2006; Breheny and Huang 2015), so a group enters
  or leaves as a whole; `penalty` `“mcp”` or `“scad”` gives the group
  MCP or SCAD of the group norm. By default each term of the formula (a
  factor’s dummy columns, a spline basis) is one group and `m_g` is the
  square root of the group’s size.

- `sparse_group_lasso(groups, mix)`: `{_j f_j|_j| + (1-)_g m_g |_g|}`
  with = `mix` (Simon, Friedman, Hastie and Tibshirani 2013): sparse
  groups that are themselves sparse.

- [`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md):
  the lasso with penalty factors `1/|_j|^{power}` from an initial
  estimate (Zou 2006): a ridge fit tuned by cross-validation
  (`init = “ridge”`), or the unpenalized fit (`init = “unpenalized”`),
  or `weights` given directly.

- [`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md):
  a dense plus a sparse signal (Chernozhukov, Hansen and Liao 2017): the
  coefficients are `= + `, minimizing
  `|y - - X(+ )|^2/(2n) + _2||^2/2 + _1_j f_j|_j|`, a ridge part and a
  lasso part (squared error). `_1` is on the scale of
  [`lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  so lava tends to `lasso(lambda = lambda1)` as `_2` grows, and to ridge
  as `_1` grows. `_2` is the ridge penalty of the objective as written,
  on the response’s own scale;
  [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  like glmnet’s `alpha = 0`, fits the response divided by its SD `s_y`,
  so its `lambda` equals `s_y_2`. The paper’s `(_1, _2)` are `(2_1, _2)`
  here. The dense part is profiled out exactly, which leaves a lasso on
  transformed data with as many rows as the rank of `X` (the paper’s
  Theorem 3.1), solved along a path in `_1` by the coordinate-descent
  engine at each `_2` of a grid (`nlambda2` values of `n_2` from 10 to
  `10^{-4}` times the largest squared singular value of the standardized
  design, or `lambda2`). Both penalties are chosen by cross-validation
  over the grid (`tune = “cv”`, the default) or by Stein’s unbiased risk
  estimate (`tune = “sure”`) with the paper’s degrees of freedom
  (Theorem 3.2). `coef(fit, part = “dense”)` and `part = “sparse”` give
  the two parts; `which = “relaxed”` (or `relax = TRUE`) gives
  post-lava, the least-squares refit of the sparse part on its support
  with the dense part held (the paper’s Section 3.4).
  [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) also take
  `lambda1` and `lambda2`, refitted exactly. Shared arguments used by
  lava: `penalty_factor` (of the sparse part), `standardize`, `thresh`,
  `maxit`, `nlambda`, `lambda_min_ratio`, `lambda` (`_1`: a value or a
  grid) and `relax`.

Arguments shared by all penalties (passed through `…`): `penalty_factor`
(relative penalty of each column, rescaled to sum to the number of
columns as in glmnet; 0 leaves a column unpenalized, `Inf` excludes it),
`exclude`, `lower_limits`, `upper_limits`, `standardize` (default
`TRUE`; coefficients are reported on the original scale), `thresh`
(convergence threshold, default `1e-7`), `maxit`, `dfmax`, `pmax`,
`nlambda` (default 100), `lambda_min_ratio`, `lambda` (a penalty level,
which fixes the fit, or a grid), `type_gaussian` (`“covariance”` or
`“naive”` updates for squared error) and `relax` (report the relaxed
fit: the unpenalized refit on the selected support); for mixed models
also `ranef` and `ranef_factor` (random-effect selection, below).

##### Value

a penalty specification (class `“reg_penalty”`)

##### Lifecycle

[`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
is experimental: it is checked against the optimality conditions of its
objective, its lasso and ridge limits and the paper’s degrees of freedom
and post-lava identity, but not yet against another implementation; its
defaults (the grid of `lambda2`) may change.

##### Mixed models

With random-effects terms in the formula (`(1 + t | g)`, nested and
crossed terms, the covariance structures of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)),
the lasso, ridge, elastic net, adaptive lasso, MCP and SCAD penalize the
fixed effects of a linear mixed model (gaussian) or a generalized linear
mixed model (binomial, poisson); the result has class `“reg_penmm”`. A
linear mixed model minimizes exactly

`-(, , ^2)/n + P(),`

the marginal likelihood penalized as in Schelldorfer, Buhlmann and van
de Geer (2011). Two exact steps meet: coordinate descent in the fixed
effects at given covariance parameters, run on the Gram matrix
`X’V^{-1}X` assembled block by block over the connected components of
observations and levels (so a sweep costs nothing in the number of
observations), and a Newton iteration in the covariance parameters on
their profile, which is continuously differentiable with gradient from
the envelope theorem: on the pattern of active coefficients, signs and
(MCP, SCAD) pieces the penalty is quadratic and the fixed effects and
residual variance have closed forms. At the solution the
Karush-Kuhn-Tucker conditions hold in the fixed effects and the
covariance parameters are stationary. Generalized linear mixed models
minimize the Laplace deviance of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)’s
fit plus the penalty, by proximal Newton (Lee, Sun and Saunders 2014):
the quadratic model takes the Laplace fixed-effect information and
differences of the exact gradient in the covariance parameters,
coordinate descent solves it with the penalty, and an Armijo search
accepts the step; at `lambda = 0` the fit is
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)’s
Laplace fit, and the solutions meet the Karush-Kuhn-Tucker conditions of
the penalized Laplace likelihood. `pql = TRUE` in
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
uses penalized quasi-likelihood instead (Breslow and Clayton 1993), as
glmmLasso (Groll and Tutz 2014) and rPQL (Hui, Muller and Welsh 2017):
the working linear mixed model, with residual variance 1, is solved
exactly at each update of the working response.

`ranef = TRUE` also selects random effects: the variances of independent
random-effect components (terms `(1 | g)`, `(1 + x || g)` or
`diag(1 + x | g)`) get the penalty `n_k r_k_k` on `_k ` (relative
variances for linear mixed models), with adaptive weights
`r_k = f / _k^{power}` from the unpenalized fit (`ranef_factor` = `f`,
default 1). A variance is zero exactly when its one-sided score at zero
is below its penalty, so the selection is a penalized boundary score
test; the deviance is smooth in the variance on . With selection the
penalty is chosen on relaxed fits (`relax`, default `TRUE` then): every
pair of a fixed-effect support and a random-effect support met along the
path is refitted without penalty and scored by its information
criterion, so the shrinkage of the variances does not drive the choice
and the two kinds of effects need not enter in step; the selected model
is reported by its unpenalized fit (`⁠$supports⁠` lists the candidates).
Unstructured terms (`(1 + x | g)`) are not selected: give them as `||`
terms. The penalty level is chosen by BIC (the default for
`tune = “auto”`), `“aic”`, or (linear mixed models) `“cv”`, which leaves
out whole blocks and scores their marginal likelihood; information
criteria use the exact (gaussian) or Laplace likelihood. The adaptive
lasso takes its weights from the unpenalized mixed-model fit (ridge with
a small penalty when there are at least as many columns as
observations). Methods: `print`, `coef` (any `lambda` of the path),
`predict` (`re.form = NA` for the population level; levels not in the
fit get zero random effects), `fitted`, `residuals`, `logLik`, `ranef`,
`VarCorr`, `plot` (the coefficient path).

##### References

Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. Journal of
Statistical Software 33(1). Tibshirani, R. et al. (2012). Strong rules
for discarding predictors in lasso-type problems. JRSS B 74, 245-266.
Breheny, P. and Huang, J. (2011). Coordinate descent algorithms for
nonconvex penalized regression. Annals of Applied Statistics 5, 232-253.
Breheny, P. and Huang, J. (2015). Group descent algorithms for nonconvex
penalized linear and logistic regression models with grouped predictors.
Statistics and Computing 25, 173-187. Simon, N., Friedman, J., Hastie,
T. and Tibshirani, R. (2013). A sparse-group lasso. JCGS 22, 231-245.
Zou, H. (2006). The adaptive lasso and its oracle properties. JASA 101,
1418-1429. Chernozhukov, V., Hansen, C. and Liao, Y. (2017). A lava
attack on the recovery of sums of dense and sparse signals. Annals of
Statistics 45, 39-76. Schelldorfer, J., Buhlmann, P. and van de Geer, S.
(2011). Estimation for high-dimensional linear mixed-effects models
using l1-penalization. Scandinavian Journal of Statistics 38, 197-214.
Groll, A. and Tutz, G. (2014). Variable selection for generalized linear
mixed models by L1-penalized estimation. Statistics and Computing 24,
137-154. Hui, F. K. C., Muller, S. and Welsh, A. H. (2017). Joint
selection in mixed models using regularized PQL. JASA 112, 1323-1333.
Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
generalized linear mixed models. JASA 88, 9-25.

##### Examples

``` R
set.seed(1)
d <- data.frame(matrix(rnorm(200 * 10), 200))
d$y <- d$X1 - 0.5 * d$X2 + rnorm(200)
fit <- reg(y ~ ., d, penalty = lasso(), tune = reg_tune(nrep = 10, certify = FALSE))
coef(fit)

# the fixed effects of a linear mixed model
d$g <- factor(rep(1:20, each = 10)); d$y <- d$y + rnorm(20)[d$g]
fm <- reg(y ~ X1 + X2 + X3 + X4 + X5 + (1 | g), d, penalty = lasso())
fm
predict(fm, newdata = d[1:3, ])
```

#### How the penalty level is chosen

Topics: `reg_tune`

##### Description

`method = “oconnell”` carries out the procedure of O’Connell ("The
target and stability of cross-validated lasso"): the cross-validation
curves of many random K-fold partitions are averaged before minimizing,
the model is refitted at the selected penalty multiplied by
`a_K = {(K-1)/K}^{1/2}`, which corrects for training sets smaller than
the full sample, and the number of partitions is chosen by a sequential
rule that certifies, coefficient by coefficient, that an independent
analysis of the same data would report the same status (with probability
of disagreement at most `eta`). The penalty is searched on the grid
refined around the minimum of the averaged curve; status boundaries and
the exact right slopes of the curves there give each coefficient’s flip
probability, an upper confidence bound for it and its certification; the
grid law gives the law of the reported model over reruns. It covers the
lasso and elastic net (alpha \> 0) with a smooth loss used for fitting
and validation: squared error, and the deviance of binomial, Poisson and
other GLM families (noncanonical links included), without coefficient
limits.

##### Usage

``` R
reg_tune(
  method = c("auto", "oconnell", "cv", "none", "bic", "aic", "sure"),
  nfolds = NULL,
  nrep = NULL,
  certify = TRUE,
  eta = 0.1,
  gamma = 0.05,
  budget = 640,
  rule = c("min", "1se"),
  vars = NULL,
  candidates = NULL,
  at = NULL,
  foldid = NULL,
  groups = NULL,
  stratify = FALSE,
  nsim = 5000,
  nthreads = NULL,
  stop_after = 10
)
```

##### Arguments

|  |  |
|----|----|
| `method` | "auto", "oconnell", "cv", "none", or "sure" ([`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)); for penalized mixed models also "bic" (what "auto" and "oconnell" mean there) and "aic"; mixed-model cross-validation leaves out whole blocks (default 5 folds) |
| `nfolds` | number of folds K (default 2 for O’Connell’s procedure, 10 for cross-validation) |
| `nrep` | partitions: the pilot of the certification, or the number used (default 20 for O’Connell’s procedure, 1 for cross-validation) |
| `certify` | choose the number of partitions by the certification rule (O’Connell) |
| `eta` | tolerated probability that two independent analyses disagree about a coefficient, and that a rerun reports a competing minimum (O’Connell) |
| `gamma` | error probability of each certification, spent over the looks (O’Connell) |
| `budget` | largest number of partitions; looks at `nrep`, `⁠2 nrep⁠`, `⁠4 nrep⁠`, … (O’Connell) |
| `rule` | "min" or "1se" (cross-validation) |
| `vars` | coefficients (names or indices) whose certification stops the repetitions (O’Connell) |
| `candidates` | penalties to treat as competing candidates (O’Connell) |
| `at` | penalties at which to report the slope law (O’Connell) |
| `foldid` | optional n x R matrix (or vector) of fold labels 1..K: fixed partitions |
| `groups` | optional grouping of the observations: each group is kept in one fold |
| `stratify` | `TRUE` to assign folds within outcome classes, or a vector of strata |
| `nsim` | Monte Carlo draws for the grid law (O’Connell) |
| `nthreads` | number of threads (default `getOption(“omnireg.threads”)`, else the physical cores) |
| `stop_after` | cross-validation (`“cv”`, and lava’s): the fold paths of a partition stop once the minimum of its curve lies this many grid points behind them, so the small-penalty end of the grid, where the fits are slowest, is fitted only when it can hold the minimum; if the averaged curve’s minimum then falls within this many points of where the partitions stopped, the whole grid is fitted. `Inf` fits the whole grid. Not used by O’Connell’s procedure, whose certification reads the whole grid. |

##### Details

`method = “cv”`: ordinary (optionally repeated) K-fold cross-validation,
with the penalty that minimizes the averaged curve (`rule = “min”`) or
the largest within one standard error of the minimum (`rule = “1se”`).
The validation loss is the deviance (squared error for gaussian; the
multinomial deviance; the cross-validated partial likelihood of Verweij
and van Houwelingen (1993) for Cox models).

`method = “auto”` (default) uses `“oconnell”` where it applies and
`“cv”` otherwise (ridge, MCP, SCAD, group penalties, adaptive lasso,
multinomial, several responses and Cox models). `method = “none”`
returns the whole path; coefficients and predictions are then requested
at a penalty level.

`method = “sure”` (for
[`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
only) minimizes Stein’s unbiased estimate of the prediction risk,
`RSS/n + 2^2 df/n`, over the grid of both penalties, with the degrees of
freedom of Chernozhukov, Hansen and Liao (2017, Theorem 3.2). is
`lava(sigma = )` if given, else the least-squares residual SD when the
design has full column rank and at least 10 residual degrees of freedom,
else the residual SD of the cross-validated lasso with its number of
nonzero coefficients as degrees of freedom (Reid, Tibshirani and
Friedman 2016). For lava, `“auto”` means `“cv”`; the 1-SE rule takes the
largest `_1` within one standard error of the minimum at the selected
`_2`.

Partitions are drawn with R’s random number generator (set a seed for
reproducibility) and fold paths run in `nthreads` threads; results do
not depend on the number of threads.

##### Value

a tuning specification (class `“reg_tune”`)

##### References

O’Connell, N. The target and stability of cross-validated lasso. Bonett,
D. G. (2006). Approximate confidence interval for standard deviation of
nonnormal distributions. Computational Statistics and Data Analysis 50,
775-782. Verweij, P. J. M. and van Houwelingen, H. C. (1993).
Cross-validation in survival analysis. Statistics in Medicine 12,
2305-2314. Reid, S., Tibshirani, R. and Friedman, J. (2016). A study of
error variance estimation in lasso regression. Statistica Sinica 26,
35-67.

#### Penalized regression on a design matrix

Topics: `reg_penalized`

##### Description

The matrix interface of penalized fits: the same engine, penalties and
tuning as `reg(…, penalty = )`, for a predictor matrix (dense or a
sparse `dgCMatrix`, fitted without densifying) and a response.

##### Usage

``` R
reg_penalized(
  x,
  y,
  family = "gaussian",
  penalty = lasso(),
  tune = reg_tune(),
  weights = NULL,
  offset = NULL,
  intercept = TRUE,
  strata = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `x` | predictor matrix without an intercept column (numeric matrix, data frame of numeric columns, or sparse matrix) |
| `y` | response: numeric; binary (factor, logical, 0/1) or two-column counts for binomial; counts for Poisson; a factor for multinomial; a numeric matrix for several gaussian responses; a `Surv` object for Cox models |
| `family` | family object or name ("gaussian", "binomial", "poisson", "multinomial", "cox", or a glm family such as `Gamma(“log”)`) |
| `penalty` | a penalty from reg_penalties |
| `tune` | a tuning specification from [`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md) |
| `weights` | observation weights |
| `offset` | offset of the linear predictor |
| `intercept` | fit an unpenalized intercept |
| `strata` | Cox models: stratum of each observation |

##### Value

an object of class `“reg_pen”`

#### The grid law of a model chosen by O’Connell’s procedure

Topics: `reg_grid_law`

##### Description

Equation (grid-law) of O’Connell, "The target and stability of
cross-validated lasso". The model reported when search penalty k is
selected is `_{(k)} = b_D(a_K`*`k)`*. For an average of R curves the
selection probabilities are those of the minimizer of a Gaussian vector
with the partition mean of the stored curves and their partition
covariance divided by R; the reported coefficients then have mean `M`
and covariance `M{() - `^(`T}M`)`T`, and a prediction takes its value
under `{(k)}` with probability `_k`. Variation over partitions, with the
data held fixed.

##### Usage

``` R
reg_grid_law(
  fit,
  nrep = NULL,
  newdata = NULL,
  type = c("link", "response"),
  cov = FALSE,
  nsim = 5000
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) fit tuned by O’Connell’s procedure |
| `nrep` | number of partitions in the rerun (default the number used), or `“single”` for the observed frequencies of the stored partitions taken one at a time |
| `newdata` | optional data at which to give the mean and standard deviation of predictions |
| `type` | "link" or "response" for the predictions |
| `cov` | return the covariance matrix of the coefficients |
| `nsim` | Monte Carlo draws for the selection probabilities |

##### Value

a list of class `“reg_grid_law”`

#### Sampling variation of the selection (O’Connell’s procedure)

Topics: `reg_sampling_law`

##### Description

Repetition removes the variation that comes from the folds. What remains
is variation over datasets: with the folds averaged out, the corrected
analysis retains the signals and those null coefficients that survive
thresholding at the target penalty, and both the target and the
surviving set change from one dataset to the next (Section 5.3 of
O’Connell, "The target and stability of cross-validated lasso").
[`reg_sampling_law()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sampling_law.md)
estimates that law by simulating the paper’s local experiment with its
unknowns replaced by estimates: the score `W` is drawn from `N(0, )`;
for each draw the target is the minimizer of
`E{C(u; a_K W + K^{-1/2} Z) W}` (Theorem 1), the expectation taken over
`ncopy` copies `Z`; and the retained set is the support of the local fit
at that target.

##### Usage

``` R
reg_sampling_law(fit, signals = NULL, nsim = 300, ncopy = 100, seed = 1)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) fit tuned by O’Connell’s procedure (lasso, with an intercept, without observation weights; gaussian, binomial or Poisson) |
| `signals` | optional names or indices of the coefficients to treat as signals |
| `nsim` | number of simulated datasets (scores) |
| `ncopy` | number of copies of the score used for each target |
| `seed` | seed for the simulation (the session’s random number stream is left untouched) |

##### Details

The Hessian `H` is that of the loss at the reported model, and `= H`
with the residual variance for squared error and 1 for the likelihoods.
Which coefficients are signals is not identified by the lasso and must
be supplied or estimated: by default the signals are the retained
coefficients whose Wald statistic in the unpenalized refit of the
reported model exceeds `(n)^{1/2}`. The result is conditional on that
classification and, like the theorem it simulates, a fixed-dimensional
approximation.

##### Value

a list of class `“reg_sampling_law”`: `coefficients` (role, retained,
`p.retain`, the probability over datasets that the corrected analysis
retains it, and `sampling.var`), `target` (mean and standard deviation
over datasets of the target penalty, on the scale of ),
`expected.disagreements` and `signals`

#### Plots of a penalized fit

Topics: `plot.reg_pen`, `tidy.reg_pen`

##### Description

- `“path”` :

  the coefficient paths against log(lambda), with the selected penalty.

- `“cv”` :

  the cross-validation curve. For O’Connell’s procedure:
  single-partition curves (grey), their average (black), the selected
  penalty (dashed) and the corrected penalty `a_K` (solid), and
  competing minima (circles). For cross-validation: the mean curve with
  one standard error, and the min and 1se penalties.

- `“law”` :

  O’Connell’s procedure: the law of the selected penalty over reruns,
  `P(_R )`, from the grid law on the search set (steps) and the slope
  law of Theorem 3(b) at the refined penalties (points).

- `“stability”` :

  O’Connell’s procedure: for each coefficient whose status changes in
  the search, the grid-law probability that two reruns disagree about
  it, against `eta`.

##### Usage

``` R
## S3 method for class 'reg_pen'
plot(
  x,
  y,
  type = c("path", "cv", "law", "stability"),
  max_curves = 100,
  zoom = TRUE,
  ...
)

## S3 method for class 'reg_pen'
tidy(x, ...)
```

##### Arguments

|  |  |
|----|----|
| `x` | a penalized [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) fit |
| `y` | not used |
| `type` | "path", "cv", "law" or "stability" |
| `max_curves` | largest number of single-partition curves drawn |
| `zoom` | restrict `“cv”` to penalties where the averaged curve is within 10% of its range of the minimum |
| `…` | not used |

##### Value

a ggplot object

#### Predictions from a penalized mixed model

Topics: `predict.reg_penmm`

##### Description

Predictions from a penalized mixed model

##### Usage

``` R
## S3 method for class 'reg_penmm'
predict(
  object,
  newdata = NULL,
  type = c("link", "response"),
  re.form = NULL,
  lambda = NULL,
  newoffset = NULL,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `object` | a `reg_penmm` fit (from [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) with random-effects terms and a penalty). |
| `newdata` | optional data frame; the fitted rows when missing. |
| `type` | `“link”` (linear predictor) or `“response”`. |
| `re.form` | `NULL` (the default) adds the predicted random effects, zero for levels not in the fit; `NA` or `~0` gives the population-level prediction. |
| `lambda` | optional penalty from the path (nearest one used); the selected penalty by default. With `lambda`, the random effects are those of that solution. |
| `newoffset` | offset for `newdata`. |
| `…` | unused. |

##### Value

A numeric vector.

### Survival

#### Survival response

Topics: `Surv`

##### Description

`Surv(time, event)` (right-censored), `Surv(start, stop, event)`
(counting process: delayed entry, time-varying covariates),
`Surv(time, event, type = “left”)`,
`Surv(time, time2, event, type = “interval”)` or
`Surv(left, right, type = “interval2”)` (interval censoring; `NA` marks
an open end). The event indicator is logical, 0/1, 1/2 (2 = event) or,
for competing risks, a factor whose first level means censored.

##### Usage

``` R
Surv(
  time,
  time2,
  event,
  type = c("right", "left", "interval", "counting", "interval2", "mstate"),
  origin = 0
)
```

##### Arguments

|  |  |
|----|----|
| `time` | follow-up time, or the start of the interval for counting-process data |
| `time2` | stop time (counting process) or upper limit (interval censoring) |
| `event` | event indicator |
| `type` | "right", "left", "interval", "counting", "interval2" or "mstate"; by default from the arguments given |
| `origin` | subtracted from the times |

##### Value

a matrix of class `c(“omni_surv”, “Surv”)` with a `“type”` attribute

#### Cox proportional hazards models

Topics: `cox`

##### Description

`reg(Surv(time, status) ~ x + strata(s) + (1 | g), data)` fits a Cox
model; a
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
response with no family gives
[`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md).
The baseline hazard is left unspecified and the coefficients maximize
the partial likelihood. Random-effects terms (frailties, random slopes,
any covariance structure) are integrated out by the Laplace
approximation of the partial likelihood, as coxme.

##### Usage

``` R
cox(
  ties = c("efron", "breslow", "exact"),
  tt = NULL,
  frailty = c("lognormal", "gamma"),
  theta = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `ties` | "efron" (default, as coxph), "breslow" or "exact" |
| `tt` | function (or list of functions) for `tt()` terms |
| `frailty` | distribution of a random intercept’s frailty: "lognormal" (default) or "gamma" |
| `theta` | for `frailty = “gamma”`, a fixed frailty variance (default `NULL`: estimated) |

##### Details

Formula specials: `strata(…)` gives each stratum its own baseline
hazard; `cluster(id)` gives cluster-robust (sandwich) standard errors.
`Surv(start, stop, event)` counting-process data give time-varying
covariates and delayed entry.

Tied event times: "efron" (default, as coxph) and "breslow" approximate
the partial likelihood; "exact" is the exact partial likelihood of the
discrete-time model (Kalbfleisch and Prentice 1973; coxph’s "exact"): at
each time the tied events against the risk set form one matched set,
computed by the recursion for elementary symmetric polynomials. With
"exact", martingale and deviance residuals and survival curves use the
Breslow form at the exact estimate (as survival does); case weights,
`cluster()` and random effects are not available.

Time-transformed covariates (coxph’s `tt()`): a term `tt(x)` enters as
`tt(x, t, …)` evaluated at each event time t for every subject at risk
then, with `tt` given here (one function, or a list with one per `tt()`
term, called as `f(x, t, riskset, weights)` with vectors over the
expanded rows). The data are split at the event times of each stratum
(one row per subject per event time it is at risk for), as coxph does.

Nested gamma frailties: `frailty = “gamma”` with nested random
intercepts `(1 | a/b)` fits the model of Rondeau, Filleul and Joly
(2006), hazard Z_a W_ab lambda0(t) exp(x’beta) with independent gamma
frailties of mean 1 and variances alpha (clusters) and eta (subgroups),
a nonparametric baseline, the marginal likelihood maximized with the
baseline profiled out and profile-likelihood standard errors (class
`“reg_nestedfrailty”`).

Shared gamma frailty (`frailty = “gamma”`, coxph’s
`frailty(g, distribution = “gamma”)`): with one random intercept
`(1 | g)`, the frailties exp(omega_g) are gamma with mean 1 and variance
theta. For fixed theta the penalized partial likelihood PL(beta,
omega) - (1 / theta) sum(exp(omega_g) - omega_g) is maximized by Newton
steps that need one pass over the data each: the exact gradient, the
exact information of beta and of beta with omega (from the score and
Schoenfeld residuals), and the omega block as its diagonal less one
rank-one term per stratum (exact along the common shift of omega, which
the partial likelihood cannot see), solved by the Schur complement and
the Woodbury identity in O(n p + p^2 q); a line search keeps each step
an ascent, so the limit is the exact maximum. That maximum is the EM
fixed point of the marginal likelihood (Klein 1992; Therneau, Grambsch
and Pankratz 2003), and theta maximizes the integrated likelihood on the
partial-likelihood scale (coxph’s "I-likelihood"): PL(beta, omega) plus,
over groups g, lgamma(1/theta + D_g) - lgamma(1/theta) + D_g log theta -
(1/theta + D_g) log(1 + theta A_g) - D_g omega_g + exp(omega_g) A_g,
with D_g the group’s events and A_g its cumulative hazard. By the
envelope theorem its derivative in theta is the partial derivative with
A held fixed, so theta is the root of that score (bracketed, then
Brent’s root finder, each inner fit warm-started); theta = 0 (no
frailty) when that is larger. Coefficient SEs are from the inverse of
the exact penalized information (coxph’s `se(coef)` uses a diagonal
approximation of the frailty block when there are more than 5 groups, so
it differs slightly). With `theta` given, it is held fixed. The default
lognormal frailty is the Gaussian random intercept of the
Laplace-approximated integrated partial likelihood (coxme).

##### Value

a family object for
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)

#### Fine-Gray competing-risks regression

Topics: `fine_gray`

##### Description

`reg(Surv(time, cause) ~ x, data, family = fine_gray(“relapse”))` fits
the proportional subdistribution hazards model of Fine and Gray (1999)
for one cause of failure, where `cause` is a factor whose first level
means censored. Subjects who fail from a competing cause stay in the
risk set with inverse-probability-of-censoring weights: the data are
expanded (Geskus 2011) and fitted as a weighted Cox model, so strata and
random effects work as in
[`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md).
Standard errors are robust by subject (models without random effects).

##### Usage

``` R
fine_gray(
  cause,
  ties = c("efron", "breslow"),
  event = NULL,
  vcov = c("profile", "none")
)
```

##### Arguments

|  |  |
|----|----|
| `cause` | the failure type of interest (a level of the status factor) |
| `ties` | "efron" (default) or "breslow" (cmprsk::crr’s estimating equations) |
| `event` | interval-censored data: one-sided formula of the variable giving the cause of each observed event |
| `vcov` | interval-censored data: "profile" (profile-likelihood standard errors) or "none" |

##### Details

Delayed entry: `Surv(entry, time, status)` (one row per subject). The
weights then also carry the truncation distribution (Geskus 2011): r(t)
/ r(T) with r(t) = Y(t) / S(t-), the number under observation over the
all-cause product-limit survival, which is n G(t-) without truncation;
the null model’s cumulative incidence is then the Aalen-Johansen
estimate with delayed entry. The censoring and truncation distributions
use the case weights. The expanded data have one row per subject plus,
for each competing-cause subject, one row per run of event times with a
common weight (built in C++). Interval-censored competing risks:
`reg(Surv(left, right, type = “interval2”) ~ x, data, family = fine_gray(cause, event = ~ type))`,
with `type` the cause of each observed event (ignored for right-censored
rows), fits proportional subdistribution hazards for every cause
jointly, F_k(t \| x) = 1 - exp(-Lambda_k(t) exp(x’beta_k)), by
nonparametric maximum likelihood (Mao, Lin and Zeng 2017): an event of
cause k in (left, right\] contributes F_k(right) - F_k(left), a subject
event-free at left 1 - sum_k F_k(left), an exact time (left = right) the
jump of F_k there. Each Lambda_k is a step function with masses at the
right ends of the cause’s events; the masses and coefficients are found
jointly by projected Newton, with the Hessian’s mass blocks assembled
from reverse cumulative sums over the time grid (C++). Standard errors
come from the profile likelihood (Zeng, Mao and Lin 2016). The result
(class `“reg_icfg”`) reports the coefficients of every cause;
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) give the cause of interest
(`cause = “all”` for all), `predict(fit, newdata, times)` the cumulative
incidence.

#### Accelerated failure time and censored regression families

Topics: `aft`, `tobit`

##### Description

`aft(dist)` fits parametric survival models to a
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
response, as survreg: right-censored `Surv(time, status)`, left-censored
`Surv(time, status, type = “left”)` and interval-censored
`Surv(lower, upper, type = “interval2”)` data. The linear predictor is
the location of log time (Weibull, exponential, lognormal, log-logistic)
or of the response itself ("gaussian", "logistic"), and the scale is a
dispersion parameter, so `dispformula` models it. Random effects work as
in any other family. `tobit(left, right)` is censored normal regression
of a numeric response censored at known bounds.

##### Usage

``` R
aft(
  dist = c("weibull", "exponential", "lognormal", "loglogistic", "gaussian", "logistic"),
  entry = NULL
)

tobit(left = 0, right = Inf)
```

##### Arguments

|  |  |
|----|----|
| `dist` | "weibull", "exponential", "lognormal", "loglogistic", "gaussian" or "logistic" |
| `entry` | one-sided formula giving each subject’s entry (left truncation) time |
| `left`, `right` | censoring bounds of the response (values at or beyond them are censored) |

##### Details

Left truncation (delayed entry): `Surv(start, stop, event)`
counting-process data, or `entry = ~ e` with any censoring type; each
subject’s likelihood is then conditional on survival to its entry time
(as flexsurv).

#### Conditional logistic regression

Topics: `clogistic`

##### Description

`reg(case ~ x + strata(set), data, family = clogistic())` fits the
conditional likelihood of matched sets (as survival’s `clogit()`): with
`method = “exact”` (default) the exact conditional likelihood, which
handles sets with several cases; "efron" and "breslow" are the Cox-model
approximations (identical to the exact likelihood when every set has one
case). Coefficients are log odds ratios within sets.

##### Usage

``` R
clogistic(method = c("exact", "efron", "breslow"))
```

##### Arguments

|          |                               |
|----------|-------------------------------|
| `method` | "exact", "efron" or "breslow" |

#### Proportional hazards model for interval-censored data

Topics: `ic_cox`

##### Description

`reg(Surv(left, right, type = “interval2”) ~ x, data, family = ic_cox())`
fits the semiparametric proportional hazards model for any mix of exact,
left-, right- and interval-censored times. The baseline is the
nonparametric maximum likelihood estimate: a step cumulative hazard with
jumps on the Turnbull intervals of each stratum, estimated jointly with
the coefficients.
[`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md)
dispatches here for `Surv(…, type = “interval” / “interval2” / “left”)`
responses.

##### Usage

``` R
ic_cox(vcov = c("profile", "boot"), B = 200, entry = NULL, nAGQ = 9L)
```

##### Arguments

|  |  |
|----|----|
| `vcov` | "profile" (default) or "boot" |
| `B` | bootstrap samples |
| `entry` | one-sided formula giving each subject’s entry (left truncation) time |
| `nAGQ` | quadrature nodes for the random intercept |

##### Details

- Observation intervals are (left, right\]; left = 0, -Inf or NA means
  left-censored, right = Inf or NA right-censored, left = right an exact
  time. `Surv(time, status)` and `Surv(start, stop, status)` data are
  accepted too (the start time is the entry time).

- Likelihood: an interval-censored time contributes S(left) - S(right),
  a right-censored time S(left), an exact time the hazard jump at the
  time times S(time) (the Breslow form, so with exact and right-censored
  data only the estimate is the Cox partial-likelihood estimate with
  Breslow ties), each conditional on survival to the entry time under
  left truncation (`entry = ~ e`, or counting-process data).

- `strata()` terms give each stratum its own baseline; case weights and
  offsets; a random intercept `(1 | g)` (normal on the log-hazard scale:
  log-normal frailty), integrated by adaptive Gauss-Hermite quadrature
  with `nAGQ` nodes at each cluster’s posterior mode.

- Computation: a constrained Newton method on the masses and the
  coefficients (and log frailty SD) jointly; each step solves the Newton
  subproblem under the constraint that masses are nonnegative exactly,
  by an active-set method on sparse (graph-Laplacian) systems, starting
  from the smallest set of masses that meets every observation interval.
  Masses whose likelihood only rises are infinite (the survival function
  drops to zero there) and are handled in closed form.

- Standard errors from the profile likelihood (Zeng, Mao and Lin 2016):
  its second differences at the estimate, each profile maximized over
  the baseline (and the frailty SD); or `vcov = “boot”` (bootstrap over
  subjects, or over clusters with random effects; in parallel under
  future.apply).

#### Flexible parametric survival models

Topics: `flexsurv_rp`

##### Description

Royston and Parmar’s models: the log cumulative hazard
(`scale = “hazard”`, proportional hazards), log cumulative odds
(`“odds”`, proportional odds) or probit of the survival function
(`“normal”`) is a restricted cubic spline in log time plus the linear
predictor, as flexsurv’s `flexsurvspline()`. `k` internal knots sit at
quantiles of the log event times, the boundary knots at their extremes
(or give `knots`). Right censoring and delayed entry
(`Surv(start, stop, event)`).

##### Usage

``` R
flexsurv_rp(
  k = 1,
  scale = c("hazard", "odds", "normal"),
  knots = NULL,
  bhazard = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `k` | number of internal knots |
| `scale` | "hazard", "odds" or "normal" |
| `knots` | optional knots on the log-time scale (boundary knots included) |
| `bhazard` | relative survival: the expected (population) hazard at each row’s exit time, as a one-sided formula or column name (from a life table matched on age, sex and calendar year); the spline then models the excess hazard, h(t) = h*(t) + lambda(t \| x), and each event contributes log(h* + lambda) + log S of the excess model (Nelson, Lambert et al. 2007; as flexsurv’s and rstpm2’s `bhazard`) |

#### Piecewise exponential survival models

Topics: `pw_exp`

##### Description

`reg(Surv(time, status) ~ x + (1 | g), data, family = pw_exp(cuts))`
splits follow-up at `cuts` and fits the Poisson model for the events
with log exposure time as offset and one log baseline hazard per
interval (proportional hazards with a step-function baseline). Random
effects (shared frailties on the log-normal scale), smooths and every
option of the engine apply. Coefficients `⁠interval[a,b)⁠` are the log
baseline hazards.

##### Usage

``` R
pw_exp(cuts)
```

##### Arguments

|        |                                      |
|--------|--------------------------------------|
| `cuts` | interior cut points of the time axis |

#### Generalized gamma, generalized F and Gompertz survival models

Topics: `psurv`

##### Description

`reg(Surv(time, status) ~ x, data, family = psurv(“gengamma”))` fits a
parametric survival model with the covariates on the location of log
time (generalized gamma, generalized F: accelerated failure time) or on
the log rate (Gompertz: proportional hazards), by maximum likelihood.

##### Usage

``` R
psurv(dist = c("gengamma", "genf", "gompertz"), entry = NULL, bhazard = NULL)
```

##### Arguments

|  |  |
|----|----|
| `dist` | "gengamma", "genf" or "gompertz" |
| `entry` | one-sided formula giving each subject’s entry (left truncation) time |
| `bhazard` | relative survival: the expected (population) hazard at each row’s exit time, as a one-sided formula or column name; the model is then for the excess hazard, h(t) = h*(t) + lambda(t \| x), and each event contributes log(h* + lambda) + log S of the excess model (as flexsurv’s `bhazard`) |

##### Details

- "gengamma": Prentice’s (1974) generalized gamma, log T = mu + sigma W
  with W = log(G / g) / Q, G ~ Gamma(g = Q^-2); Q = 1 is the Weibull, Q
  = sigma the gamma, Q = 0 the lognormal. Ancillary parameters sigma and
  Q.

- "genf": Prentice’s (1975) generalized F, W = log(F) / d with F ~ F(2
  m1, 2 m2), d = (Q^2 + 2P)^(1/2), m1 = 2 / (d (d + Q)), m2 = 2 / (d
  (d - Q)); P = 0 is the generalized gamma, so it nests the gamma,
  Weibull, lognormal and log-logistic. Ancillary parameters sigma, Q and
  P.

- "gompertz": hazard b exp(a t) with log b the linear predictor;
  ancillary parameter a (any sign; a \< 0 gives a cured fraction exp(b /
  a)).

Right-, left- and interval-censored data through
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md),
left truncation through `Surv(start, stop, event)` or `entry = ~ e`,
case weights and offsets. The coefficients’ score and information are
exact; those of the ancillary parameters come from differences of the
likelihood.
[`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)
gives survival curves with delta-method intervals. Parametrizations
follow flexsurv’s, so its estimates are directly comparable.

#### Restricted mean survival time regression

Topics: `rmst`

##### Description

`reg(Surv(time, status) ~ x, data, family = rmst(tau))` models the
restricted mean survival time E\[min(T, tau) \| x\] directly (Tian, Zhao
and Wei 2014): g(E\[min(T, tau) \| x\]) = x’beta with g the identity
(differences in mean time) or log (ratios). The estimating equation
weights each subject whose restricted time is observed (an event before
tau, or follow-up reaching tau) by the inverse of the Kaplan-Meier
estimate of the censoring distribution at that time. Standard errors are
the sandwich of the estimating equation’s influence functions including
the term for the estimated censoring distribution (so they are not
conservative). Right-censored data; case weights.

##### Usage

``` R
rmst(tau, link = c("identity", "log"))
```

##### Arguments

|        |                     |
|--------|---------------------|
| `tau`  | restriction time    |
| `link` | "identity" or "log" |

#### Pseudo-observation regression for survival, restricted mean survival, cumulative incidence and time lost

Topics: `pseudo_obs`

##### Description

`reg(Surv(time, status) ~ x, data, family = pseudo_obs(“survival”, times = c(1, 2, 3)))`
replaces each subject’s outcome by its jackknife pseudo-observation of
the Kaplan-Meier estimate (Andersen, Hansen and Klein 2004): n S(t) -
(n - 1) S\_(-i)(t), at each time, or of the restricted mean (the
integral of S from 0 to tau) with `pseudo_obs(“rmst”, tau =)`. With
competing risks, `Surv(time, cause)` (a factor whose first level is
censoring) and `pseudo_obs(“cif”, times, cause =)` use the
Aalen-Johansen cumulative incidence of the cause (Andersen, Klein and
Rosthoj 2003; Klein and Andersen 2005), and
`pseudo_obs(“rmtl”, tau =, cause =)` the restricted mean time lost to
the cause (the integral of its cumulative incidence to tau; Andersen
2013). The leave-one-out estimators are exact closed forms in O(n log
n). The pseudo-observations are fitted by a GEE with independence
working correlation over subjects (robust standard errors), with a
separate intercept per time when several times are given. Links:
"cloglog" (default for survival: proportional hazards at the times),
"logit", "log", "identity"; for the restricted mean "identity" (default)
or "log". The leave-one-out estimates for all subjects take O(n log n)
in all.

##### Usage

``` R
pseudo_obs(
  type = c("survival", "rmst", "cif", "rmtl"),
  times = NULL,
  tau = NULL,
  link = NULL,
  cause = NULL
)
```

##### Arguments

|         |                                                                 |
|---------|-----------------------------------------------------------------|
| `type`  | "survival", "rmst", "cif" or "rmtl"                             |
| `times` | time points (survival, cif)                                     |
| `tau`   | restriction time (rmst, rmtl)                                   |
| `link`  | link function of the mean model                                 |
| `cause` | the cause of interest (cif, rmtl): a level of the status factor |

#### Additive hazards regression (Lin and Ying 1994)

Topics: `addhaz`

##### Description

`reg(Surv(time, status) ~ x, data, family = addhaz())` fits the
semiparametric additive hazards model lambda(t \| x) = lambda0(t) +
x’beta: covariates add to the hazard (risk differences per unit time)
instead of multiplying it. The estimator is in closed form (Lin and Ying
1994), with an unspecified baseline; standard errors are robust
(sandwich of the estimating-function residuals) by default, or
model-based. Right-censored and counting-process (delayed entry,
time-varying covariates) data. The cumulative baseline hazard is
returned. timereg’s
[`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
with `const()` terms fits the same model.

##### Usage

``` R
addhaz(vcov = c("robust", "model"))
```

##### Arguments

|        |                               |
|--------|-------------------------------|
| `vcov` | "robust" (default) or "model" |

#### Aalen’s nonparametric additive hazards model

Topics: `aalen`

##### Description

`reg(Surv(time, status) ~ x, data, family = aalen())` fits lambda(t \|
x) = b0(t) + x’b(t) with every coefficient an unspecified function of
time (Aalen 1989): the estimates are the cumulative coefficients
`B(t) = _0^t b(s) ds`, a step function with steps `(X’Y X)^{-1} X’ dN`
at the event times, where the rows of X are the subjects at risk.
Variances: model-based (Aalen’s, `X^- (dN) X^{-}`) and robust (from each
subject’s martingale-residual process), with pointwise intervals.
Right-censored or counting-process (delayed entry) data with time-fixed
covariates; the estimates stop at the last event time where the at-risk
design has full rank. One sweep over the sorted entry and exit times
maintains `X’Y X`; each event time costs a factorization of a p x p
matrix and the subjects at risk. Equal to timereg’s
[`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md).
`coef(fit, times)` gives B at times; `plot(fit)` the cumulative
coefficients with bands. For constant effects use
[`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md).

##### Usage

``` R
aalen(vcov = c("robust", "model"))
```

##### Arguments

|  |  |
|----|----|
| `vcov` | "robust" (default) or "model": which variance gives the reported intervals |

#### Cure models

Topics: `cure`

##### Description

`reg(Surv(time, status) ~ x, data, family = cure(“weibull”, cure = ~ z))`
fits a parametric cure model by maximum likelihood:

##### Usage

``` R
cure(
  dist = c("weibull", "lognormal", "loglogistic", "exponential"),
  type = c("mixture", "nonmixture"),
  cure = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `dist` | latency distribution: "weibull", "lognormal", "loglogistic" or "exponential" |
| `type` | "mixture" or "nonmixture" |
| `cure` | one-sided formula for the cure model (default: the formula’s right-hand side) |

##### Details

- `type = “mixture”` (Boag 1949; Farewell 1982): S(t) = pi + (1 - pi)
  S_u(t), a fraction pi of subjects never has the event, with logit(pi)
  linear in the `cure` covariates;

- `type = “nonmixture”` (promotion time; Yakovlev and Tsodikov 1996;
  Chen, Ibrahim and Sinha 1999): S(t) = exp(-theta F_u(t)), cure
  probability exp(-theta), log(theta) linear in the `cure` covariates.

The latency distribution S_u is an accelerated failure time model in the
formula’s covariates: log T = x’beta + sigma W with W Weibull (extreme
value), lognormal, log-logistic or exponential (sigma = 1). Right-,
left- and interval-censored times (`Surv(…, type = “interval2”)`), left
truncation (`Surv(start, stop, event)`), case weights and offsets. The
score and information are exact (each observation’s log-likelihood and
its first and second derivatives in the cure and latency linear
predictors and log sigma, in one C++ pass), so the Newton iterations
converge quadratically and the standard errors are the inverse
information.

[`summary()`](https://rdrr.io/r/base/summary.html) shows the latency
coefficients, the cure model’s coefficients and log sigma;
`predict(fit, newdata, type = “cure”)` gives the cure probability,
`type = “uncured”` its complement, and
`reg_survfit(fit, newdata, times)` the population survival curve with
delta-method intervals.

##### Lifecycle

Experimental: validated against direct maximization of the likelihood
and by simulation; the interface and some defaults may change.

#### Meta-analysis and meta-regression

Topics: `meta`

##### Description

`reg(yi ~ mods, data, family = meta(~ vi))` fits the random-effects (or
fixed-effect) meta-analysis model y_i = x_i’beta + u_i + e_i, u_i ~ N(0,
tau^2), e_i ~ N(0, v_i) with known sampling variances v_i (as metafor’s
`rma()`). `yi ~ 1` is the meta-analysis of the average effect;
covariates give a meta-regression.

##### Usage

``` R
meta(
  vi = NULL,
  method = c("REML", "ML", "DL", "HE", "SJ", "PM", "EB", "HS", "FE"),
  test = c("z", "knha"),
  sei = NULL,
  slab = NULL,
  random = NULL,
  V = NULL,
  struct = "CS",
  R = NULL,
  Rscale = c("cor", "none", "cor0", "cov0"),
  fix = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `vi` | sampling variances: a one-sided formula or column name (or give `sei` for standard errors) |
| `method` | tau^2 estimator |
| `test` | "z" or "knha" |
| `sei` | standard errors instead of `vi` |
| `slab` | study labels: a one-sided formula or column name |
| `random` | multilevel meta-analysis: random intercepts such as `~ 1 | study/estimate` (nested) or a list of such terms (crossed), each level with its own variance (REML or ML, as metafor’s `rma.mv()`); levels with one row each join the diagonal of the sampling covariance and the others enter through the Woodbury identity |
| `V` | a known sampling covariance matrix (multivariate meta-analysis), instead of `vi` |
| `struct` | for `~ inner | outer` terms in `random` (in order; recycled): "CS" (compound symmetry, default), "HCS", "UN", "ID", "DIAG", "AR", "HAR", "CAR" (continuous-time AR; `time | outer`), "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH" (spatial; `x + y | outer`), or "GEN" (random intercepts and slopes `x | outer`, unstructured), as metafor’s `rma.mv()`. The marginal covariance is block diagonal over the clusters the terms define; blocks are factored in C++ and the REML or ML likelihood is maximized with its exact gradient |
| `R` | named list of known correlation matrices for `~ 1 | id` terms (phylogenetic or genetic correlation), with row and column names matching the levels of `id` |
| `Rscale` | scaling of `R`: "cor" (cov2cor), "none", "cor0" or "cov0" (as metafor) |
| `fix` | list with one entry per random-effects component (in the order the terms expand), each `NULL` or a vector of that component’s parameters with `NA` for those to estimate and values for those held fixed (variances; for the heteroscedastic structures, SDs; correlations; CAR/spatial: tau^2 and rho) |

##### Details

Estimators of tau^2 (`method`): "REML" (default) and "ML" by Fisher
scoring on the exact score to 1e-12; "DL" (DerSimonian-Laird;
Raudenbush’s generalized form for meta-regression), "HE" (Hedges), "SJ"
(Sidik-Jonkman), "PM" (Paule-Mandel: the generalized Q statistic equal
to its degrees of freedom), "EB" (Morris’s empirical Bayes, the same
estimating equation), "HS" (Hunter-Schmidt), and "FE" (tau^2 = 0).
Coefficients are weighted least squares with weights 1 / (v_i + tau^2);
`test = “knha”` gives the Knapp-Hartung adjustment (t and F tests with
k - p degrees of freedom). The SE of tau^2 is the inverse expected
information (REML and ML); for every estimator the Q-profile intervals
of [`confint()`](https://rdrr.io/r/stats/confint.html). Heterogeneity:
the residual Q test, I^2 and H^2 with the "typical" within-study
variance (k - p) / tr(P), and confidence intervals for tau^2, I^2 and
H^2 by the Q-profile method (Viechtbauer 2007). Every step costs O(k
p^2): no k x k matrix is formed.

Methods: [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) (heterogeneity),
[`predict()`](https://rdrr.io/r/stats/predict.html) (pooled or
moderator-specific effects with confidence and prediction intervals),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (forest plot),
[`reg_funnel()`](https://nateoconnellphd.github.io/omnireg/reference/reg_egger.md),
[`reg_egger()`](https://nateoconnellphd.github.io/omnireg/reference/reg_egger.md)
(regression test for funnel-plot asymmetry) and
[`reg_leave1out()`](https://nateoconnellphd.github.io/omnireg/reference/reg_leave1out.md).

#### Mantel-Haenszel and Peto meta-analysis of 2 x 2 tables

Topics: `meta_mh`

##### Description

`reg(cbind(ai, bi, ci, di) ~ 1, data, family = meta_mh(“OR”))` pools 2 x
2 tables (ai, bi: events and non-events in the first group; ci, di in
the second) with the Mantel-Haenszel estimator of the common odds ratio
(variance of Robins, Breslow and Greenland 1986), risk ratio (Greenland
and Robins 1985) or risk difference (Sato, Greenland and Robins 1989),
or with Peto’s one-step odds ratio (`“PETO”`). Also: Cochran’s Q about
the pooled estimate (per-study estimates with 1/2 added to the cells of
tables with a zero cell), I^2, the Cochran-Mantel-Haenszel test (with
continuity correction when `correct = TRUE`) and Tarone’s test of
homogeneous odds ratios. As metafor’s `rma.mh()` and `rma.peto()`.

##### Usage

``` R
meta_mh(measure = c("OR", "RR", "RD", "PETO"), correct = TRUE, slab = NULL)
```

##### Arguments

|           |                                                  |
|-----------|--------------------------------------------------|
| `measure` | "OR", "RR", "RD" or "PETO"                       |
| `correct` | continuity correction of the CMH test            |
| `slab`    | study labels: a one-sided formula or column name |

#### Funnel plot and regression test for funnel-plot asymmetry

Topics: `reg_egger`, `reg_funnel`

##### Description

`reg_funnel(fit)` plots the effects against their standard errors with
the pseudo-confidence region around the pooled estimate.
`reg_egger(fit)` adds the standard error as a moderator to the model
(Egger’s test, its mixed-effects version: same tau^2 estimator and
test), reporting the test of its coefficient and the limit estimate as
the standard error goes to 0 (as metafor’s `regtest()`).

##### Usage

``` R
reg_egger(fit, level = 0.95)

reg_funnel(fit, level = 0.95)
```

##### Arguments

|         |                                                |
|---------|------------------------------------------------|
| `fit`   | a meta-analysis from `reg(…, family = meta())` |
| `level` | confidence level                               |

#### Leave-one-out meta-analysis

Topics: `reg_leave1out`

##### Description

The model refitted without each study in turn: estimates, CIs, tau^2,
I^2 and the heterogeneity test.

##### Usage

``` R
reg_leave1out(fit)
```

##### Arguments

|       |                                                |
|-------|------------------------------------------------|
| `fit` | a meta-analysis from `reg(…, family = meta())` |

#### Trim and fill

Topics: `reg_trimfill`

##### Description

Duval and Tweedie’s (2000) nonparametric trim-and-fill analysis of a
meta-analysis without moderators: the number of studies missing on one
side of the funnel plot is estimated from the signed ranks of the
centered effects (`“L0”`, `“R0”` or `“Q0”`), the model (the same tau^2
estimator) is refitted without that many of the most extreme studies on
the other side until the count is stable, and the missing studies are
imputed as mirror images of the trimmed ones about the trimmed estimate.
The side defaults to the one indicated by Egger’s test. The SE of the
count is Duval and Tweedie’s; with `“R0”`, the test of no missing
studies has p = 2^-(R0 + 1).

##### Usage

``` R
reg_trimfill(fit, side = NULL, estimator = c("L0", "R0", "Q0"), maxiter = 100)
```

##### Arguments

|             |                                                               |
|-------------|---------------------------------------------------------------|
| `fit`       | a meta-analysis from `reg(yi ~ 1, data, family = meta(~ vi))` |
| `side`      | "left" or "right" (side of the missing studies)               |
| `estimator` | "L0", "R0" or "Q0"                                            |
| `maxiter`   | maximum iterations                                            |

#### Mean cumulative function of recurrent events

Topics: `reg_mcf`

##### Description

The expected number of events per subject by time t,
`(t) = _{t_k t} d_k / Y_k` (Nelson 1988), with each subject at risk over
its observation windows (counting-process rows
`Surv(start, stop, event)`, several per subject, or one row
`Surv(stop, event)` per event gap), for each group of the right-hand
side, with the robust variance of Lawless and Nadeau (1995) (each
subject’s residual process summed over its rows), pointwise intervals on
the log scale, and each group’s difference from the first. It is Aalen’s
additive model with an intercept only, clustered by subject, computed by
the same one-sweep engine as
[`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md).

##### Usage

``` R
reg_mcf(formula, data, id, level = 0.95)
```

##### Arguments

|           |                                               |
|-----------|-----------------------------------------------|
| `formula` | `Surv(start, stop, event) ~ group` (or `~ 1`) |
| `data`    | data frame                                    |
| `id`      | name of the subject identifier                |
| `level`   | confidence level                              |

##### Value

an object of class `“reg_mcf”` with the curves (`curves`) and
differences (`differences`)

##### Examples

``` R
set.seed(1)
one <- function(i) {
  g <- i %% 2
  tt <- cumsum(rexp(6, 0.5 + 0.5 * g)); tt <- tt[tt < 5]
  data.frame(id = i, g = g, start = c(0, tt), stop = c(tt, 5),
             event = c(rep(1, length(tt)), 0))
}
d <- do.call(rbind, lapply(1:60, one))
reg_mcf(Surv(start, stop, event) ~ g, d, id = "id")
```

#### Transition matrix of a multi-state model

Topics: `reg_transmat`

##### Description

`reg_transmat(list(c(2, 3), 3, integer(0)))` numbers the possible
transitions: element i of the list holds the states reachable directly
from state i. Shortcuts: `“illness-death”` (healthy -\> illness, healthy
-\> death, illness -\> death) and `“competing”` (state 1 to each of
`ncause` absorbing causes). The result is an S x S matrix with the
transition numbers and `NA` where no direct transition exists.

##### Usage

``` R
reg_transmat(x, names = NULL, ncause = 2)
```

##### Arguments

|          |                                                               |
|----------|---------------------------------------------------------------|
| `x`      | a list of reachable states, or "illness-death" or "competing" |
| `names`  | state names                                                   |
| `ncause` | number of causes for "competing"                              |

#### Multi-state data in long (counting-process) format

Topics: `reg_msprep`

##### Description

From one row per subject with, for each state, the time it was reached
(or the censoring time) and an indicator that it was, builds one row per
subject and transition at risk (as mstate’s `msprep()`): `id`, `from`,
`to`, `trans`, `Tstart`, `Tstop`, `time` (= Tstop - Tstart) and
`status`, plus the `keep` columns. From each state the next is the
reachable state with the earliest observed time (ties: the
lower-numbered state); with none observed the subject is censored at the
earliest of the reachable states’ times. Fit the transition hazards with
`reg(Surv(Tstart, Tstop, status) ~ … + strata(trans), data)` (clock
forward, Markov) or `Surv(time, status)` (clock reset); covariate
effects per transition come from
[`reg_expand_covs()`](https://nateoconnellphd.github.io/omnireg/reference/reg_expand_covs.md).

##### Usage

``` R
reg_msprep(
  data,
  trans,
  time,
  status,
  keep = NULL,
  id = NULL,
  start_state = 1L,
  start_time = 0
)
```

##### Arguments

|  |  |
|----|----|
| `data` | one row per subject |
| `trans` | transition matrix from [`reg_transmat()`](https://nateoconnellphd.github.io/omnireg/reference/reg_transmat.md) |
| `time`, `status` | column names (or matrices) per state; NA for the starting state |
| `keep` | columns of `data` to carry along |
| `id` | subject identifier column (default 1, 2, …) |
| `start_state`, `start_time` | starting state (default 1) and time (default 0), scalars or column names |

##### Value

a data frame of class `reg_msdata` with attribute `trans`

#### Transition-specific covariates

Topics: `reg_expand_covs`

##### Description

For each covariate, one column per transition equal to the covariate on
that transition’s rows and 0 elsewhere (factors: one column per contrast
of their treatment coding), named `cov.k` (as mstate’s `expand.covs()`),
so that
`reg(Surv(Tstart, Tstop, status) ~ age.1 + age.2 + strata(trans), msdata)`
has a separate effect per transition. Factor columns are named from the
variable and level (`longnames = TRUE`, made syntactic: level "20-40" of
`age` gives `age20.40.k`) or the contrast’s number (`age1.k`).

##### Usage

``` R
reg_expand_covs(msdata, covs, longnames = TRUE)
```

##### Arguments

|             |                                                         |
|-------------|---------------------------------------------------------|
| `msdata`    | a `reg_msdata` data frame                               |
| `covs`      | covariate names                                         |
| `longnames` | name factor columns by their levels (TRUE) or by number |

##### Value

the data with the new columns; attribute `expanded` lists them by
covariate

#### Cumulative transition hazards of a multi-state Cox model

Topics: `reg_msfit`

##### Description

From a Cox model stratified by transition (`strata(trans)`), the
cumulative hazard of each transition for a covariate profile, on the
union of all transitions’ event times, with the covariances of every
pair: the Breslow (or Efron) martingale part, plus the coefficients’
part through their joint covariance (as mstate’s `msfit()`,
`vartype = “aalen”`).

##### Usage

``` R
reg_msfit(fit, newdata = NULL, trans, variance = TRUE)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a Cox model from reg() with `strata(trans)` |
| `newdata` | one row per transition (in transition order), with the transition-specific covariates; NULL: all covariates 0 |
| `trans` | transition matrix |
| `variance` | compute the covariances |

#### Transition probabilities of a Markov multi-state model

Topics: `reg_probtrans`

##### Description

Aalen-Johansen estimates P(s, t) of being in each state at times t \> s
given the state at `predt` = s, as the product integral of the
transition hazards from
[`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
(forward in time), with standard errors from the martingale recursion of
Andersen et al. (1993) (Aalen or Greenwood type) plus, for Cox models
with covariates, the coefficients’ part through the derivative of the
product integral (de Wreede, Fiocco and Putter 2010). One pass over the
event times in C++. Valid for clock-forward (Markov) models.

##### Usage

``` R
reg_probtrans(
  msfit,
  predt = 0,
  method = c("aalen", "greenwood"),
  covariance = FALSE,
  beta = c("exact", "increments")
)
```

##### Arguments

|  |  |
|----|----|
| `msfit` | a `reg_msfit` object |
| `predt` | the starting time s |
| `method` | "aalen" (default; each step’s noise is also propagated through I + dA(t)) or "greenwood" (the first-order delta method), as mstate’s `probtrans()` |
| `covariance` | also return each starting state’s full covariance matrices |
| `beta` | for Cox models with covariates: "exact" (default) carries the derivative of the product integral in the coefficients, so their covariance enters at every pair of times; "increments" adds each time’s increment of the hazards’ covariance (coefficients’ part included) to the step’s noise, which drops that covariance across times (mstate’s `probtrans()`) |

##### Value

a list with one data frame per starting state (time, pstate1..S,
se1..S), class `reg_probtrans`

#### Expected length of stay in each state

Topics: `reg_elos`

##### Description

The area under the transition probability curves of
[`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)
from s to `tau`: for each starting state, the expected time spent in
each state before `tau` (the restricted mean time in state), exact for
the step functions.

##### Usage

``` R
reg_elos(probtrans, tau)
```

##### Arguments

|             |                          |
|-------------|--------------------------|
| `probtrans` | a `reg_probtrans` object |
| `tau`       | horizon                  |

##### Value

a matrix, starting states by states

#### Simulation-based prediction for multi-state models (Markov and semi-Markov)

Topics: `reg_mssample`

##### Description

Samples `M` paths through the multi-state model from the cumulative
transition hazards of
[`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
(or an mstate `msfit` object), as mstate’s `mssample()` (Fiocco, Putter
and van Houwelingen 2008): from each state the next transition time
follows the state’s discrete hazard (product-limit), on calendar time
for clock-forward models or on the time since entering the state for
clock-reset (semi-Markov) models, where
[`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)‘s
product integral does not apply; the transition is drawn in proportion
to the transition hazards’ increments. For a Markov model the simulated
state occupation probabilities have the Aalen-Johansen estimates as
their mean. `beta_state` (states x transitions) adds log-hazard effects
of the times at which earlier states were entered (`tstate`). The
simulation runs in C++ over threads, each path with its own generator,
so `M` in the hundreds of thousands takes a fraction of a second; the
Monte Carlo SE of each probability is returned.

##### Usage

``` R
reg_mssample(
  msfit,
  trans = NULL,
  tvec,
  history = list(state = 1, time = 0, tstate = NULL),
  M = 1e+05,
  clock = NULL,
  beta_state = NULL,
  output = c("state", "path", "data"),
  seed = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `msfit` | cumulative hazards from [`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md) or [`mstate::msfit()`](https://rdrr.io/pkg/mstate/man/msfit.html) |
| `trans` | transition matrix (default: the one in `msfit`) |
| `tvec` | times at which to give the state occupation (or path) probabilities |
| `history` | list of the starting `state` and `time` (scalars or vectors recycled over the paths) and `tstate` (entry times of earlier states, for `beta_state`) |
| `M` | number of paths |
| `clock` | "forward" or "reset" (default: from `msfit`) |
| `beta_state` | optional states x transitions matrix of effects of earlier states’ entry times |
| `output` | "state" (occupation probabilities), "path" (probabilities of each sequence of visited states) or "data" (the sampled paths in long format, as mssample’s "data") |
| `seed` | seed of the paths’ generators (default: drawn from R’s generator, so [`set.seed()`](https://rdrr.io/r/base/Random.html) applies) |

##### Value

an object of class `“reg_mssample”`

#### Cumulative incidence from an interval-censored Fine-Gray fit

Topics: `predict.reg_icfg`

##### Description

Cumulative incidence from an interval-censored Fine-Gray fit

##### Usage

``` R
## S3 method for class 'reg_icfg'
predict(object, newdata, times = object$time, cause = object$cause, ...)
```

##### Arguments

|  |  |
|----|----|
| `object` | a fit from `reg(Surv(l, r, type = “interval2”) ~ x, data, family = fine_gray(cause, event = ~ e))`. |
| `newdata` | data frame of covariate values (one curve per row). |
| `times` | time points; default the grid of the estimate. |
| `cause` | the cause whose cumulative incidence is returned (default the cause of interest). |
| `…` | unused. |

##### Value

A matrix of cumulative incidences, one row per row of `newdata`, one
column per time.

#### Joint frailty model for recurrent events and a terminal event

Topics: `reg_joint_frailty`

##### Description

Fits the joint frailty model of Rondeau, Mathoulin-Pelissier,
Jacqmin-Gadda, Brouste and Soubeyran (2007): given a subject’s frailty
`u ` Gamma(mean 1, variance ), recurrent events occur with intensity
`u, r_0(t) (x’)` and the terminal event with hazard `u^_0(t) (z’)`, so
measures how the frailty that drives recurrences also drives the
terminal event (`= 0`: the terminal event is unrelated to it). Both
baselines are nonparametric (step functions with jumps at the event
times), as in Liu, Wolfe and Huang (2004), and are profiled out: the
estimates maximize the marginal likelihood.

##### Usage

``` R
reg_joint_frailty(
  formula,
  data,
  terminal = ~1,
  id,
  death,
  gamma = NULL,
  nAGQ = 50L,
  control = list()
)
```

##### Arguments

|  |  |
|----|----|
| `formula` | `Surv(start, stop, event) ~ x` for the recurrent events |
| `data` | data frame in counting-process form |
| `terminal` | one-sided formula of the terminal-event covariates |
| `id` | subject identifier (name of a column, or a vector) |
| `death` | terminal-event indicator (name of a column, or a vector), 1 on the row where the terminal event occurs |
| `gamma` | `NULL` to estimate , or a fixed value (1: the shared frailty model of Liu et al.) |
| `nAGQ` | number of quadrature nodes |
| `control` | list: `maxit`, `tol` |

##### Details

Data are in counting-process form, one row per at-risk interval of a
subject (`Surv(start, stop, event)`, or `Surv(stop, event)` with
consecutive intervals), with the recurrent-event covariates on each row
(they may change between rows); the terminal indicator `death` is 1 on
the subject’s last row when the follow-up ended with the terminal event,
and the terminal-event covariates are taken from that row. Follow-up for
the terminal event starts at the subject’s first start time (left
truncation).

The posterior integrals over the frailty use adaptive Gauss-Hermite
quadrature on the log scale (`nAGQ` nodes; the integrand is log-concave
there), and closed forms when a subject has no terminal hazard or a
fixed is 0 or 1. Standard errors come from the profile likelihood
(central differences of the profile score; Murphy and van der Vaart
2000).

##### Value

an object of class `“reg_jointfrailty”` with `coef`, `vcov`, `theta`,
`gamma`, the baseline cumulative hazards and the posterior frailty means

##### Lifecycle

Experimental: validated against limiting cases (no frailty effect on the
terminal event: the gamma-frailty Andersen-Gill and Cox models; the
shared gamma frailty), numerical profile derivatives and simulation
(coverage); the interface and some defaults may change.

#### Survival curves from a survival model

Topics: `reg_survfit`

##### Description

For parametric models
([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md),
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
[`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md))
the curves are the model’s, with delta-method standard errors of the log
cumulative hazard from the parameters’ joint covariance (for AFT models,
the coefficients and log sigma together), at `times` (default a grid
over follow-up). For restricted mean survival times of the same
profiles, see
[`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md)
with a fitted model. For Cox models: Predicted survival curves S(t \| x)
= exp(-H0(t) exp(eta)) for each row of `newdata`, with the baseline
hazard estimated as in the fit (Breslow or Efron) and standard errors of
the cumulative hazard that include the uncertainty of the coefficients
(Tsiatis), as survfit.coxph. Confidence intervals are on the
log-survival scale. Random effects enter for known levels when re.form
is NULL.

##### Usage

``` R
reg_survfit(
  fit,
  newdata,
  times = NULL,
  level = 0.95,
  re.form = NA,
  marginal = FALSE
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a Cox or parametric survival fit |
| `newdata` | covariate profiles (one curve per row); with strata, the strata variables too |
| `times` | optional times at which to report the curves (step function values) |
| `level` | confidence level |
| `re.form` | NULL (include random effects of known levels) or NA (population level, b = 0) |
| `marginal` | for Cox models with random intercepts or a gamma frailty: population-averaged survival, the conditional survival integrated over the frailty distribution of a new cluster (gamma: (1 + theta H)^(-1/theta); log-normal: by Gauss-Hermite, with the baseline weighted by the posterior means of the frailties), with delta-method SEs that include the frailty variance’s uncertainty. [`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md) with such a fit gives the marginal restricted mean survival time |

##### Value

a data frame: curve, stratum, time, surv, cumhaz, std.err (of the
cumulative hazard), lower, upper

#### Test of proportional hazards for a Cox model

Topics: `reg_zph`

##### Description

The score test of Grambsch and Therneau for adding an interaction of
each covariate with a transform of time, with the full information
matrix of the expanded model (as survival’s `cox.zph` from version 3),
one test per model term and a global test.

##### Usage

``` R
reg_zph(fit, transform = "km", terms = TRUE)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a Cox fit from [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) |
| `transform` | "km" (1 minus the Kaplan-Meier estimate just before each time; default), "rank", "identity", "log", or a function of time |
| `terms` | one test per model term (TRUE) or per coefficient |

##### Value

a list of class "reg_zph": the table of tests, the transformed event
times and the scaled Schoenfeld residuals

#### Restricted mean survival time

Topics: `reg_rmst`

##### Description

Kaplan-Meier restricted mean survival time (and restricted mean time
lost) up to `tau` for each group of the right-hand side, with the
Greenwood-type variance (Klein and Moeschberger; as survival’s `rmean`
and survRM2), and each group against the first: the difference in RMST
and the ratios of RMST and of RMTL (CIs on the log scale for ratios).
The default `tau` is the smallest of the groups’ largest observed times.

##### Usage

``` R
reg_rmst(formula, data, tau = NULL, level = 0.95, cluster = NULL)
```

##### Arguments

|  |  |
|----|----|
| `formula` | Surv(time, status) ~ group (or ~ 1), or a fitted survival model |
| `data` | data frame (with a fitted model: the covariate profiles) |
| `tau` | truncation time |
| `level` | confidence level |
| `cluster` | cluster identifier: a column name or a vector (cluster-robust variances) |

##### Details

Given a fitted survival model instead of a formula,
`reg_rmst(fit, newdata, tau)` gives the model’s RMST for each covariate
profile (row of `newdata`): for parametric models
([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md),
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
[`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md))
the integral of the model’s survival curve, by adaptive Gauss-Kronrod
quadrature in log time, with delta-method SEs from the parameters’ joint
covariance; for Cox models the integral of the Breslow curve with
influence-function SEs (coefficients and baseline hazard). For RMST
standardized over the sample’s covariates, see
[`reg_surv_ate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_surv_ate.md).

With `cluster`, the variances come from the Kaplan-Meier RMST’s
influence function, -sum_k (dN_i(t_k) - Y_i(t_k) dLambda(t_k)) A(t_k) /
Y(t_k) with A(t_k) the area under the curve from t_k to tau, summed
within clusters (clustered or recurrent data, cluster-randomized
trials); contrasts take each cluster’s rows in both groups together. One
sorted pass per group.

#### Log-rank and Fleming-Harrington tests

Topics: `reg_logrank`

##### Description

Tests whether survival differs between the groups of the right-hand
side: the log-rank test (Mantel 1966; `⁠rho = 0, gamma = 0⁠`), the
Peto-Peto / Prentice test (`rho = 1`), and any Fleming-Harrington G(rho,
gamma) test, whose weight at time t is S(t-)^rho (1 - S(t-))^gamma with
S the pooled Kaplan-Meier estimate. The statistic is the weighted
observed minus expected events per group, referred to a chi-square with
K - 1 degrees of freedom through the hypergeometric covariance (summed
over strata for `strata()` terms). Delayed entry
(`Surv(start, stop, status)`) and case weights are allowed;
`trend = TRUE` tests a trend across ordered groups (scores 1, …, K, or
the group values when numeric) with one degree of freedom.

##### Usage

``` R
reg_logrank(formula, data, rho = 0, gamma = 0, weights = NULL, trend = FALSE)
```

##### Arguments

|  |  |
|----|----|
| `formula` | `Surv(time, status) ~ group` (several variables are crossed), optionally `+ strata(s)` |
| `data` | data frame |
| `rho`, `gamma` | Fleming-Harrington weight exponents |
| `weights` | optional case weights |
| `trend` | test for trend across ordered groups |

##### Value

an object of class `reg_logrank`: per group the number at risk at the
start, observed and expected (weighted) events; the chi-square
statistic, df and p-value

#### Cumulative incidence (Aalen-Johansen) and Gray’s test

Topics: `reg_cif`

##### Description

Cumulative incidence of each cause by group, with Aalen’s (1978)
variance, and Gray’s (1988) K-sample test of the cumulative incidence of
each cause across groups (optionally stratified; weight (1 - F)^rho).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
curves with pointwise CIs (log(-log) scale).

##### Usage

``` R
reg_cif(formula, data, strata = NULL, cencode = 0, rho = 0, level = 0.95)
```

##### Arguments

|  |  |
|----|----|
| `formula` | Surv(time, status) ~ group (or ~ 1), where status codes censoring by `cencode` and causes by other values (numbers or factor levels) |
| `data` | data frame |
| `strata` | optional variable (name) for a stratified test |
| `cencode` | the censoring code |
| `rho` | power of the weight of Gray’s test |
| `level` | confidence level |

#### Adjusted survival, risk and restricted mean survival time from a survival model

Topics: `reg_surv_ate`

##### Description

g-computation: the survival curve of the whole sample with `treatment`
set to each level, averaged over the observed covariates, at `times`,
and its integral up to `tau` (the adjusted RMST). Contrasts against the
first level: risk differences and ratios, RMST differences and ratios.

##### Usage

``` R
reg_surv_ate(fit, treatment, times = NULL, tau = NULL, level = 0.95)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a survival model from reg() without random effects: Cox or parametric |
| `treatment` | the treatment variable (a factor or binary variable of the model, not a strata variable) |
| `times` | times for survival and risk |
| `tau` | truncation time for RMST (NULL: none) |
| `level` | confidence level |

##### Details

- Cox models: standard errors from the influence functions of the
  coefficients, the baseline hazard and the covariate distribution (as
  riskRegression’s `ate()`; cluster-robust when the model has
  `cluster()`).

- Parametric models
  ([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md)
  with Weibull, exponential, lognormal or log-logistic errors,
  [`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
  [`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
  [`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md)):
  the model’s survival function averaged over the rows, the RMST by
  adaptive Gauss-Kronrod quadrature in log time (nodes shared by all
  rows, refined until the 7- and 15-point rules agree to 1e-12 tau), and
  standard errors from the delta method with the parameters’ joint
  covariance plus the variance of the covariate sample. One pass over
  the rows per arm in C++, with the gradient in every parameter
  accumulated in the same pass. Survival at `times` also works for AFT
  models on the time scale (gaussian, logistic errors).

#### Time-dependent prediction accuracy of survival models

Topics: `reg_td_accuracy`

##### Description

At each of `times`: the cumulative/dynamic AUC with inverse probability
of censoring weights (Kaplan-Meier censoring model; as timeROC’s
`weighting = “marginal”`), the IPCW Brier score of the predicted risks
(as riskRegression’s `Score(cens.model = “km”)`), the null model’s Brier
score (Kaplan-Meier risk) and the index of prediction accuracy IPA = 1 -
Brier / Brier_null; calibration in deciles of predicted risk against
Kaplan-Meier risk
([`plot()`](https://rdrr.io/r/graphics/plot.default.html)). Bootstrap
CIs (`B > 0`; the model held fixed, in parallel under future.apply).

##### Usage

``` R
reg_td_accuracy(fit, times, newdata = NULL, B = 0, level = 0.95)
```

##### Arguments

|           |                                                         |
|-----------|---------------------------------------------------------|
| `fit`     | a Cox, flexible parametric or piecewise exponential fit |
| `times`   | evaluation times                                        |
| `newdata` | optional validation data (with the survival outcome)    |
| `B`       | bootstrap samples for CIs (0 for none)                  |
| `level`   | confidence level                                        |

#### Joint model of longitudinal markers and a time to event

Topics: `reg_joint`

##### Description

Shared-random-effects joint model. Each marker is a fitted mixed model
from
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
with one random-effects term grouped by subject: a Gaussian LMM, a
binomial GLMM (logit link) or a Poisson GLMM (log link). The random
effects of all markers are jointly normal with an unstructured
covariance, and the hazard is h_i(t) = h0(t) exp(W_i gamma + sum_k
alpha_k m_ik(t)), where m_ik(t) is marker k’s linear predictor at t
(fixed plus random part: the true value of a Gaussian marker, the logit
or log mean of a binomial or Poisson one); with `association = “slope”`
its time derivative, with "both" the two. The baseline hazard is
piecewise constant (knots at quantiles of the event times, as JM) or
Weibull. The marginal likelihood integrates the random effects with a
Gauss-Hermite rule centred and scaled at each subject’s posterior
(re-centred at the joint fit until the likelihood settles) and the
cumulative hazard with Gauss-Legendre points on each baseline interval;
gradients are analytic.

##### Usage

``` R
reg_joint(
  long,
  surv,
  data_surv,
  id,
  time,
  association = "value",
  baseline = c("pwexp", "weibull"),
  knots = 6,
  nK = NULL,
  nGL = 15,
  level = 0.95
)
```

##### Arguments

|  |  |
|----|----|
| `long` | fitted longitudinal model, or a list of them (one per marker; names label the markers). Each has one random-effects term grouped by `id`, no weights, offsets or residual structures |
| `surv` | survival formula `⁠Surv(time, status) ~ baseline covariates⁠` |
| `data_surv` | one row per subject, with the subject identifier |
| `id` | name of the subject identifier (the grouping variable of the mixed models) |
| `time` | name of the time variable in the longitudinal models |
| `association` | "value", "slope" or "both"; one for all markers or one per marker |
| `baseline` | "pwexp" (piecewise constant) or "weibull" |
| `knots` | number of internal knots of the piecewise-constant baseline |
| `nK` | Gauss-Hermite nodes per random-effect dimension (default 15, 9, 7, 5, 4, 3 for 1, 2, 3, 4, 5, 6+ dimensions in all) |
| `nGL` | Gauss-Legendre points per baseline interval |
| `level` | confidence level |

##### Lifecycle

Experimental: validated against direct numerical integration of the
likelihood and against JMbayes2 (approximate agreement only); the
interface and some defaults may change.

#### Survival curves from a Cox model

Topics: `reg_plot_survival`

##### Description

Model-based survival curves with pointwise CIs (reg_survfit) for the
rows of `newdata`, or for each level of `by` with the other covariates
at typical values (means; reference levels); with `by` the Kaplan-Meier
curves of the groups are overlaid (dashed) to compare model and data.

##### Usage

``` R
reg_plot_survival(fit, newdata = NULL, by = NULL, km = TRUE, level = 0.95)
```

##### Arguments

|           |                                                      |
|-----------|------------------------------------------------------|
| `fit`     | a Cox model                                          |
| `newdata` | rows to draw curves for                              |
| `by`      | a factor of the model whose levels define the curves |
| `km`      | overlay Kaplan-Meier curves by `by`                  |
| `level`   | confidence level                                     |

#### Kaplan-Meier summary table

Topics: `reg_km_table`

##### Description

For each group of `Surv(time, status) ~ groups`: the number of subjects
and events, the median survival with its confidence interval (as
survival::survfit: the times where the confidence limits of S(t) cross
one half), and the survival probability with its confidence interval at
`times`; the log-rank test of the groups in a note.

##### Usage

``` R
reg_km_table(
  formula,
  data,
  times = NULL,
  level = 0.95,
  conf_type = c("log", "log-log", "plain"),
  digits = 1,
  pct_digits = 1,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `formula` | Surv(time, status) ~ groups (or ~ 1) |
| `data` | data frame |
| `times` | optional times for survival probabilities |
| `level` | confidence level |
| `conf_type` | "log" (default, as survfit), "log-log" or "plain" |
| `digits` | decimals of times; survival probabilities get `pct_digits` decimals as percentages |
| `pct_digits` | see digits |
| `format`, `file`, `title` | as reg_table1() |

#### Kaplan-Meier curves with the numbers at risk

Topics: `reg_plot_km`

##### Description

Kaplan-Meier survival curves (or cumulative incidence, 1 - S) of
`Surv(time, status) ~ groups` with pointwise confidence bands, censoring
marks, the log-rank p value, and the numbers at risk below the curves at
the time axis breaks, all in one ggplot2 object (the table is a second
panel sharing the time axis).

##### Usage

``` R
reg_plot_km(
  formula,
  data,
  fun = c("surv", "event"),
  conf_int = TRUE,
  level = 0.95,
  conf_type = c("log", "log-log", "plain"),
  risk_table = TRUE,
  censor = TRUE,
  pval = TRUE,
  breaks = NULL,
  xlab = "Time",
  ylab = NULL,
  palette = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `formula` | Surv(time, status) ~ groups (or ~ 1) |
| `data` | data frame |
| `fun` | "surv" (survival) or "event" (cumulative incidence 1 - S) |
| `conf_int` | draw confidence bands |
| `level`, `conf_type` | confidence level and scale (as reg_km_table()) |
| `risk_table` | add the numbers at risk |
| `censor` | mark censored times |
| `pval` | print the log-rank p value |
| `breaks` | time axis breaks (also the times of the numbers at risk) |
| `xlab`, `ylab` | axis titles |
| `palette` | colours of the groups (default: Okabe-Ito) |

### Causal inference and mediation

#### Inverse probability weighting

Topics: `reg_ipw`

##### Description

Fits a logistic propensity-score model for a binary `treatment`, forms
the weights for the estimand (ATE, ATT, ATC, or overlap weights ATO),
and fits the weighted outcome model (`outcome`, a marginal structural
model such as `y ~ treat`; any family). Standard errors stack the
propensity and outcome estimating equations (M-estimation), so they
account for the estimated propensity score (as WeightIt’s
`glm_weightit()`). Weights summary: effective sample sizes and the
largest weights. Use
[`reg_avg_comparisons()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md)
on the result for risk differences and ratios.

##### Usage

``` R
reg_ipw(
  outcome,
  treatment,
  data,
  estimand = c("ATE", "ATT", "ATC", "ATO"),
  family = stats::gaussian(),
  ps_link = "logit"
)
```

##### Arguments

|  |  |
|----|----|
| `outcome` | formula of the outcome model |
| `treatment` | formula of the propensity model, `treat ~ covariates` |
| `data` | data frame |
| `estimand` | "ATE", "ATT", "ATC" or "ATO" |
| `family` | family of the outcome model (gaussian, binomial, poisson, Gamma) |
| `ps_link` | link of the propensity model ("logit"; "probit" and "cloglog" also accepted) |

#### Inverse-probability-weighted GEE for monotone dropout

Topics: `reg_ipw_gee`

##### Description

Robins, Rotnitzky and Zhao’s (1995) weighted estimating equations for
longitudinal data with monotone dropout that is missing at random given
the observed history: a logistic model for remaining in the study at
each wave, given still in at the previous wave (`dropout`, on the rows
at risk of dropping out; it may use lagged outcomes and covariates
stored as columns), gives each observed row the weight 1 / P(still
observed at that wave), the product of the fitted probabilities up to
it; the marginal model is the weighted GEE on the observed rows with an
independence working correlation (with a correlated working structure
the observed-data estimating equations are not unbiased under MAR
dropout). The sandwich covariance accounts for the estimated weights:
each cluster’s influence is A^-1 (U_i + C I^-1 S_i), with U_i the
weighted GEE score, S_i the dropout model’s score, I its information and
C the derivative of the weighted scores in the dropout model’s
coefficients (stacked estimating equations); the naive sandwich that
treats the weights as known (usually larger) is kept as
`vcov(fit, “robust”)`. Weights may be truncated at a quantile
(`truncate`; truncated weights are treated as fixed), or stabilized by a
numerator model (`stabilize`, a formula for the probability of remaining
given baseline covariates only, which then belong in the outcome model
too); the numerator model’s estimation enters the sandwich the same way.

##### Usage

``` R
reg_ipw_gee(
  formula,
  data,
  id,
  waves,
  dropout,
  family = gaussian(),
  stabilize = NULL,
  truncate = NULL,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `formula` | outcome model (the response is NA after dropout) |
| `data` | long data: one row per subject and scheduled wave |
| `id`, `waves` | subject and wave variables (names or vectors) |
| `dropout` | one-sided formula of the dropout (remaining) model’s predictors |
| `family` | outcome family |
| `stabilize` | optional one-sided formula of a numerator model (stabilized weights) |
| `truncate` | optional quantile (e.g. 0.99) at which to truncate the weights |
| `…` | passed to [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) for the outcome model |

##### Value

a GEE fit
([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
result) whose default covariance accounts for the estimated weights;
`⁠$ipw⁠` holds the dropout model, the weights and the naive covariance

#### Augmented inverse probability weighting (doubly robust)

Topics: `reg_aipw`

##### Description

The ATE (or ATT) of a binary treatment from a logistic propensity model
and outcome models fitted separately in each arm (consistent if either
model is right): mean difference (or the risk difference, risk ratio and
odds ratio for binary outcomes) with influence-function standard errors.
Propensity scores are bounded by `trim`.

##### Usage

``` R
reg_aipw(
  outcome,
  treatment,
  data,
  estimand = c("ATE", "ATT"),
  family = stats::gaussian(),
  trim = 0,
  level = 0.95,
  B = 0
)
```

##### Arguments

|  |  |
|----|----|
| `outcome` | formula of the outcome model given covariates, `y ~ covariates` (fitted in each arm) |
| `treatment` | formula of the propensity model, `treat ~ covariates` |
| `data` | data frame |
| `estimand` | "ATE" or "ATT" |
| `family` | outcome family (gaussian, binomial, poisson) |
| `trim` | propensity scores are kept within \[trim, 1 - trim\] |
| `level` | confidence level |
| `B` | bootstrap samples (0: influence-function SEs only). With extreme weights or misspecified working models the influence-function SE can understate the variability; the bootstrap (percentile CIs, in parallel under future.apply) does not rely on either model being right. |

##### Lifecycle

Experimental: validated by simulation (influence-function SEs against
Monte Carlo SDs); the interface and some defaults may change.

#### E-values for unmeasured confounding

Topics: `reg_evalue`

##### Description

The minimum strength of association, on the risk-ratio scale, that an
unmeasured confounder would need with both the treatment and the outcome
to explain away an estimate (and to move its confidence limit to the
null; VanderWeele and Ding 2017). Odds and hazard ratios are converted
to risk ratios (square-root transformation for a common outcome; as is
when rare), mean differences through the standardized mean difference d
(RR = exp(0.91 d)).

##### Usage

``` R
reg_evalue(
  estimate,
  lower = NULL,
  upper = NULL,
  type = c("RR", "OR", "HR", "SMD"),
  rare = FALSE,
  se = NULL,
  true = 1
)
```

##### Arguments

|  |  |
|----|----|
| `estimate` | point estimate (ratio, or standardized mean difference for "SMD") |
| `lower`, `upper` | confidence limits (optional) |
| `type` | "RR", "OR", "HR" or "SMD" |
| `rare` | outcome is rare (\< 15 percent) for OR and HR |
| `se` | standard error of d for "SMD" |
| `true` | the null value on the RR scale (default 1) |

#### Causal mediation analysis

Topics: `reg_mediate`

##### Description

Natural direct and indirect effects of a treatment through one or
several mediators, from fitted mediator models and a fitted outcome
model, by the mediation formula (Pearl 2001; Imai, Keele and Tingley
2010; VanderWeele 2015): the mean potential outcome
`E[Y(a, M_1(a_1), , M_K(a_K))]` is integrated exactly over the
mediators’ fitted distributions given the covariates of each row
(Gaussian mediators by Gauss-Hermite rules, binary and ordinal mediators
by their categories, Poisson and negative binomial mediators by their
probabilities), then averaged over the rows (or set at covariate values
with `at`). No Monte Carlo error enters the estimates. With linear
models the estimates are VanderWeele’s closed forms and, with one
mediator and no interaction, the delta-method SE of the indirect effect
is Sobel’s.

##### Usage

``` R
reg_mediate(
  mediator,
  outcome,
  treatment,
  a = NULL,
  a_star = NULL,
  m_cde = NULL,
  at = NULL,
  compare = FALSE,
  scale = c("difference", "ratio", "odds ratio"),
  ci = c("delta", "sims", "boot"),
  sims = 1000,
  B = 1000,
  boot_type = c("percentile", "bca"),
  cluster = NULL,
  level = 0.95,
  weights = NULL,
  nodes = "auto",
  random = c("conditional", "marginal"),
  time = NULL,
  outcome_level = NULL,
  seed = NULL,
  population = TRUE,
  estimand = c("natural", "interventional"),
  confounders = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `mediator` | fitted mediator model ([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)), or a list of them in causal order; each response is a plain variable |
| `outcome` | fitted outcome model ([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)) containing the mediators and the treatment |
| `treatment` | name of the treatment variable |
| `a`, `a_star` | treatment and reference values (defaults: 1 and 0, or the second and first factor levels); `a` may be a vector (contrasts of several treatment values against `a_star`, e.g. for a continuous treatment) |
| `m_cde` | mediator values for controlled direct effects: a vector (one mediator) or a named list of vectors of equal length (several) |
| `at` | named list of covariate values to condition on (default: average over the data), or a list of such lists (effects at each setting: moderated mediation) |
| `compare` | with several `at` settings, also give each effect’s difference from the first setting |
| `scale` | "difference", "ratio" (risk or rate ratio) or "odds ratio" (binary outcomes) |
| `ci` | "delta", "sims" or "boot" |
| `sims`, `B` | number of parameter draws or bootstrap samples |
| `boot_type` | "percentile" or "bca" |
| `cluster` | optional cluster variable (name or vector) for the bootstrap: whole clusters are resampled |
| `level` | confidence level |
| `weights` | optional weights for averaging over the rows (e.g. survey weights) |
| `nodes` | Gauss-Hermite nodes for Gaussian mediators and integrated random effects; "auto" takes the fewest that agree with a rule of twice as many to 1e-10 |
| `random` | "conditional" or "marginal" treatment of random effects (see Models) |
| `time` | time at which survival probabilities are compared (Cox and AFT outcomes) |
| `outcome_level` | ordinal outcomes: the effects concern P(Y \>= outcome_level) (default: the highest level) |
| `seed` | random seed for `sims` and `boot` |
| `population` | include the sampling variability of the covariate distribution the effects average over (as the bootstrap does); FALSE gives intervals conditional on the observed covariates (as [`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html)) |
| `estimand` | "natural" (default) or "interventional" (see the section) |
| `confounders` | for interventional effects: fitted models of mediator-outcome confounders affected by treatment (one or a list, in causal order) |

##### Value

an object of class `“reg_mediate”`: `effects` (table), `estimates`,
`potential` (mean potential outcomes), and the settings.

##### Effects

For a contrast of treatment values `a` against `a_star` (mediation
package names in brackets): the indirect effect under treatment (total
NIE, ACME treated), under control (pure NIE, ACME control), the direct
effect under control (pure NDE, ADE control) and under treatment (total
NDE, ADE treated), the total effect, the proportion mediated (total NIE
/ TE; on ratio scales VanderWeele’s RR_NDE (RR_NIE - 1) / (RR_TE - 1)),
and controlled direct effects at the mediator values `m_cde`. With
several mediators these are joint effects through all of them, and the
joint indirect effect is split along the causal order given by the list
(VanderWeele and Vansteelandt 2014; Daniel et al. 2015): the part
through mediator j is the change in the outcome when mediator j and
those after it are drawn under `a` instead of `a_star`, those before it
under `a_star`; it includes the paths from mediator j through later
mediators. Mediators that do not depend on one another (parallel
mediators) are drawn independently given treatment and covariates: their
residuals are assumed independent.

##### Models

Mediators: Gaussian (identity link), binary (numeric 0/1 or a two-level
factor; any link), Poisson, negative binomial (`nbinom2`) and ordinal
([`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md))
models; a mediator’s model may contain earlier mediators. Outcomes:
Gaussian, binomial, Poisson, negative binomial, Gamma, beta and other
GLM families (identity, logit, probit, cloglog, log or inverse link),
ordinal outcomes (effects on the probability of a category at or above
`outcome_level`), Cox models (effects on the survival probability at
`time`) and AFT models
([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md):
survival probability at `time`, or mean log time when `time` is missing,
whose differences are log time ratios). Each model must be linear in
each mediator (products of mediators and interactions with treatment and
covariates are fine). Any model may have random effects (LMM, GLMM):
`random = “conditional”` adds each row’s predicted random effects,
`random = “marginal”` integrates them over their fitted normal
distribution (the effect for a new cluster).

##### Intervals

`ci = “delta”`: delta method in all model parameters (and, with
`population = TRUE`, the sampling of the covariate distribution the
effects average over). `“sims”`: quasi-Bayesian draws of the parameters
(King, Tomz and Wittenberg 2000; as
[`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html)).
`“boot”`: nonparametric bootstrap refits of every model, percentile or
BCa (`boot_type`; acceleration from a jackknife: delete one row up to
200 rows or one cluster, else 100 delete-a-group blocks), resampling
whole clusters with `cluster`.

The identification assumptions (no unmeasured treatment-outcome,
mediator-outcome or treatment-mediator confounding, and no
mediator-outcome confounder affected by treatment) cannot be tested;
[`reg_medsens()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medsens.md)
gives the sensitivity analysis of Imai, Keele and Yamamoto (2010).

##### Interventional effects

`estimand = “interventional”` gives interventional (randomized-analogue)
effects (VanderWeele, Vansteelandt and Robins 2014; Vansteelandt and
Daniel 2017): the mediators are set to random draws from their
distribution given treatment and covariates, so they stay identified
when a mediator-outcome confounder is affected by treatment. Give each
such confounder’s fitted model in `confounders` (its draws follow the
outcome’s treatment, independently of the mediators’); the mediator
models must not contain them (they are the mediators’ distributions
given treatment and covariates). Effects: the interventional indirect
effect (joint, through all mediators) and direct effect, each in the
treated and control versions, the overall effect (their sum) and the
proportion mediated; with several mediators, the indirect effect through
each mediator (the mediators drawn independently from their marginal
distributions, those before it under `a`, those after it under `a_star`)
and through the mediators’ mutual dependence (the joint indirect effect
minus their sum). The mediators may be correlated through a mediator
model that contains earlier mediators; the marginal distributions then
integrate over separate draws of those mediators. Integration is exact,
as for natural effects, and all interval types apply. Without
confounders and with one mediator the interventional effects are the
natural effects.

##### Lifecycle

Natural effects are stable (validated against mediation’s `mediate()`).
The interventional effects (`estimand = “interventional”`) are
experimental: validated against the natural effects where they coincide
(no exposure-induced confounder) and against closed forms for linear
models with an exposure-induced confounder and two mediators; their
interface may change.

##### References

Imai, K., Keele, L. and Tingley, D. (2010). A general approach to causal
mediation analysis. Psychological Methods 15, 309-334. Imai, K., Keele,
L. and Yamamoto, T. (2010). Identification, inference and sensitivity
analysis for causal mediation effects. Statistical Science 25, 51-71.
VanderWeele, T. J. (2015). Explanation in Causal Inference. Oxford
University Press. VanderWeele, T. J. and Vansteelandt, S. (2014).
Mediation analysis with multiple mediators. Epidemiologic Methods 2,
95-115. Daniel, R. M., De Stavola, B. L., Cousens, S. N. and
Vansteelandt, S. (2015). Causal mediation analysis with multiple
mediators. Biometrics 71, 1-14. Tingley, D. et al. (2014). mediation: R
package for causal mediation analysis. JSS 59(5).

##### Examples

``` R
set.seed(1); n <- 400
d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
d$m <- 0.5 + 0.8 * d$t + 0.4 * d$x + rnorm(n)
d$y <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.6 * d$m + 0.2 * d$x))
fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m + x, d, family = binomial)
reg_mediate(fm, fy, "t")
reg_mediate(fm, fy, "t", scale = "odds ratio", at = list(list(x = -1), list(x = 1)), compare = TRUE)
```

#### Mediator models for reg()

Topics: `reg_medspec`

##### Description

The mediation specification for
`reg(outcome_formula, data, mediation = reg_medspec(…))`: the mediator
models in causal order, the treatment, and the options of
[`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md).

##### Usage

``` R
reg_medspec(
  ...,
  treatment,
  family = gaussian(),
  args = list(),
  options = list()
)
```

##### Arguments

|  |  |
|----|----|
| `…` | mediator formulas, in causal order (a later mediator’s formula may contain earlier mediators); they may have random-effects terms |
| `treatment` | name of the treatment variable |
| `family` | the mediators’ families: one for all, or a list with one per mediator (default gaussian) |
| `args` | named list of further arguments of each mediator fit (e.g. `list(REML = FALSE)`) |
| `options` | further arguments of [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md) (`a`, `a_star`, `scale`, `ci`, `at`, …), given by name |

##### Value

a specification of class `“reg_med”`

##### Examples

``` R
set.seed(1); n <- 300
d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
d$m <- 0.5 * d$t + rnorm(n); d$y <- d$t + d$m + rnorm(n)
reg(y ~ t + m + x, d, mediation = reg_medspec(m ~ t + x, treatment = "t"))
```

#### Sensitivity analysis for causal mediation

Topics: `reg_medsens`

##### Description

How the average causal mediation effect changes when the mediator and
outcome errors are correlated, as an unmeasured confounder of the
mediator-outcome relation would make them (Imai, Keele and Yamamoto
2010, Theorem 2): for linear mediator and outcome models,

`() = _2 {- },`

with `_2` the treatment coefficient of the mediator model, `_2` its
residual SD, `_1` the residual SD of the outcome model without the
mediator, and the correlation of the two residuals; both follow from the
fitted models (the residual of the outcome without the mediator is
`_2 + _3`, the outcome’s slope in the mediator). With a
treatment-mediator interaction, each arm uses its own slope. Sequential
ignorability is `= 0`. Also returned: the at which each effect is zero,
and the corresponding products of partial `R^2` (`R^2_M R^2_Y = ^2`,
residual variance explained by the confounder) and of total `R^2`
(`^2 (1 - R^2_M)(1 - R^2_Y)`). Bands are delta-method intervals in `_2`.

##### Usage

``` R
reg_medsens(
  mediator,
  outcome,
  treatment,
  rho = seq(-0.9, 0.9, by = 0.01),
  level = 0.95
)
```

##### Arguments

|  |  |
|----|----|
| `mediator`, `outcome` | fitted mediator and outcome models ([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)) without random effects: linear (gaussian, identity link) or probit (binomial, probit link) |
| `treatment` | name of the binary treatment variable |
| `rho` | grid of error correlations |
| `level` | confidence level of the bands |

##### Details

With a binary mediator or outcome fitted by probit regression (Imai,
Keele and Tingley 2010), the errors of the latent probit index and of
the other model are bivariate normal with correlation . The mediator
model does not depend on ; the outcome’s structural coefficients do. A
linear mediator with a probit outcome: given M, the outcome error is
`_2/_2` plus independent noise, so the fitted probit gives the
structural index in closed form for each . A probit mediator: the
outcome is refitted at each by maximum likelihood given M (the
conditional density of the outcome error given the sign of the
mediator’s latent index; with a probit outcome the bivariate normal
probability of both signs), by Newton’s method with the exact Hessian. A
probit mediator with a probit outcome (not in the mediation package) is
included. Effects are the mean potential outcomes over the rows’
covariates under the joint model, for both arms (control and treated),
with the direct effects (`⁠$direct⁠`); at `= 0` they equal
[`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)’s.
Bands are delta-method intervals with the exact gradient and the
two-step (Murphy-Topel) covariance of the outcome’s parameters. The
outcome may contain a treatment-mediator interaction; the `R^2` products
use McKelvey and Zavoina’s `R^2` for probit models.

##### Value

an object of class `“reg_medsens”` with the curves (`curve`), the
zero-crossings and the R^2 products

#### Specifications for reg(): nonlinear, multi-response, joint and causal models

Topics: `reg_specs`, `reg_nlspec`, `reg_mvspec`, `reg_jmspec`,
`reg_causalspec`

##### Description

Arguments of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
that turn the call into another model, so every model is fitted with
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md):

- `reg(y ~ expr, data, nonlinear = reg_nlspec(fixed, random, start))`:
  nonlinear mixed model
  ([`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)).

- `reg(list(y1 ~ x, y2 ~ x), data, multi = reg_mvspec(random = ~ 1 | id))`:
  several responses
  ([`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md)).

- `reg(y ~ time + (1 + time | id), data, joint = reg_jmspec(Surv(t, d) ~ x, data_surv, id, time))`:
  joint model of the longitudinal fit and the event times
  ([`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md)).

- `reg(y ~ a, data, causal = reg_causalspec(a ~ x1 + x2))` (IPW) or
  `reg(y ~ x1 + x2, data, causal = reg_causalspec(a ~ x1 + x2, method = “aipw”))`
  ([`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md),
  [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md)).

##### Usage

``` R
reg_nlspec(
  fixed,
  random = NULL,
  start,
  cov = c("us", "diag"),
  control = list()
)

reg_mvspec(random, residual = c("us", "diag"))

reg_jmspec(
  surv,
  data_surv,
  id,
  time,
  association = c("value", "slope", "both"),
  baseline = c("pwexp", "weibull"),
  knots = 6,
  nK = NULL,
  nGL = 15,
  level = 0.95
)

reg_causalspec(
  treatment,
  method = c("ipw", "aipw"),
  estimand = "ATE",
  ps_link = "logit",
  trim = 0,
  level = 0.95,
  B = 0
)
```

##### Arguments

|  |  |
|----|----|
| `fixed`, `random`, `start`, `cov`, `control` | see [`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md) |
| `residual` | see [`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md) |
| `surv`, `data_surv`, `id`, `time`, `association`, `baseline`, `knots`, `nK`, `nGL` | see [`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md) |
| `level` | confidence level (joint and AIPW fits) |
| `treatment` | treatment model `a ~ covariates` |
| `method` | "ipw" or "aipw" |
| `estimand`, `ps_link`, `trim`, `B` | see [`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md) and [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md) |

##### Value

a specification object for the corresponding argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)

##### Examples

``` R
set.seed(1); n <- 300
d <- data.frame(x = rnorm(n)); d$a <- rbinom(n, 1, plogis(d$x)); d$y <- d$a + d$x + rnorm(n)
reg(y ~ a, d, causal = reg_causalspec(a ~ x))
```

### Inference and tests

#### Summary of a fitted model

Topics: `summary.regfit`

##### Description

Summary of a fitted model

##### Usage

``` R
## S3 method for class 'regfit'
summary(object, ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95, ...)
```

##### Arguments

|  |  |
|----|----|
| `object` | a model fitted by reg() |
| `ddf` | denominator df: "Satterthwaite" (default for linear mixed models), "Kenward-Roger", "between-within", "residual", or "asymptotic" (z tests; default for non-gaussian families) |
| `vcov` | "model" (default) or cluster-robust "CR0", "CR1", "CR2" (Bell-McCaffrey / Pustejovsky-Tipton) or "CR3" (models without random effects) |
| `cluster` | cluster for robust covariance: vector, column name or one-sided formula; default the random-effects grouping factor with the fewest levels |
| `level` | confidence level |
| `…` | unused |

#### Analysis of variance / deviance

Topics: `anova.regfit`

##### Description

With one model: Type III tests of each fixed-effect term
(coding-invariant), with the chosen denominator df. With several models:
likelihood-ratio tests (REML fits of linear mixed models with different
fixed effects are refitted by ML).

##### Usage

``` R
## S3 method for class 'regfit'
anova(
  object,
  ...,
  type = c("III", "II", "I"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `object` | a model fitted by reg() |
| `…` | further regfit objects for likelihood-ratio tests |
| `type` | "III" (default; tests that do not depend on the contrast coding), "II" (hierarchical, SAS / lmerTest containment) or "I" (sequential); also 3, 2, 1 |
| `ddf`, `vcov`, `cluster` | as in summary.regfit |

#### Drop each term: likelihood-ratio tests

Topics: `drop1.regfit`

##### Description

Refits the model without each fixed-effect term that no other term
contains (marginality) and compares it with the full model by a
likelihood-ratio test (REML fits are compared by ML).

##### Usage

``` R
## S3 method for class 'regfit'
drop1(object, scope, ...)
```

##### Arguments

|          |                              |
|----------|------------------------------|
| `object` | a fitted model               |
| `scope`  | unused (all droppable terms) |
| `…`      | unused                       |

#### Confidence intervals

Topics: `confint.regfit`

##### Description

Confidence intervals

##### Usage

``` R
## S3 method for class 'regfit'
confint(
  object,
  parm,
  level = 0.95,
  method = c("Wald", "profile", "boot"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  B = 500,
  seed = NULL,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `object` | a model fitted by reg() |
| `parm` | optional subset of parameter names |
| `level` | confidence level |
| `method` | "Wald" (fixed effects, with the chosen df and covariance), "profile" (profile likelihood for fixed effects and variance parameters) or "boot" (bootstrap intervals from [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md): rows, or clusters for mixed models and GEE, percentile unless `ci` is given) |
| `ddf`, `vcov`, `cluster` | settings for Wald intervals (see summary.regfit) |
| `B`, `seed` | bootstrap settings (replicates, seed) |
| `…` | with method = "boot", further arguments to reg_boot() (type, ci, cluster, statistic) |

#### Profile-likelihood confidence intervals

Topics: `reg_profile`

##### Description

The ML deviance is profiled (REML fits are refitted by ML first, as lme4
does). Intervals for fixed effects, random-effect SDs and correlations,
structure parameters and the residual SD.

##### Usage

``` R
reg_profile(fit, level = 0.95, which = c("all", "fixed", "random"))
```

##### Arguments

|         |                            |
|---------|----------------------------|
| `fit`   | a model fitted by reg()    |
| `level` | confidence level           |
| `which` | "all", "fixed" or "random" |

#### Bootstrap any model, any quantity computed from it, or any analysis

Topics: `reg_boot`

##### Description

Resamples, refits and recomputes, giving bootstrap standard errors,
bias, confidence intervals and p values for any statistic. `x` is a
model fitted by
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(any family or model type: linear, generalized, mixed, ordinal,
multinomial, GEE, Cox and other survival models, quantile, robust, …),
whose call is refitted to each bootstrap sample; or a data frame, with
`statistic` the whole analysis from the data to the numbers of interest.

##### Usage

``` R
reg_boot(
  fit,
  B = 500,
  seed = NULL,
  level = 0.95,
  FUN = NULL,
  type = NULL,
  statistic = NULL,
  ci = c("percentile", "bca", "basic", "normal"),
  cluster = NULL,
  weights = c("rademacher", "mammen", "webb"),
  null = 0,
  parallel = TRUE
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg(), or a data frame |
| `B` | number of bootstrap replicates |
| `seed` | random seed |
| `level` | confidence level |
| `FUN` | optional function of list(beta, sigma, varcor) of each refit (fast with the parametric bootstrap of mixed models); use `statistic` for anything else |
| `type` | resampling: "case", "cluster", "parametric", "residual" or "wild" (default: "cluster" for mixed models and GEE, "case" otherwise) |
| `statistic` | function of the refit (or of the refit and its data; of the data when `fit` is a data frame) returning a numeric vector |
| `ci` | interval type: "percentile", "bca", "basic" or "normal" |
| `cluster` | name of the cluster variable for "cluster" and "wild" resampling |
| `weights` | wild bootstrap weights: "rademacher", "mammen" or "webb" |
| `null` | null value(s) for the p values (one per statistic, or one for all) |
| `parallel` | use future.apply under the current plan when it is installed |

##### Details

The statistic is any function of the refitted model returning a numeric
vector (named, ideally): estimated marginal means or contrasts from
[`effects.regfit()`](https://nateoconnellphd.github.io/omnireg/reference/effects.regfit.md),
marginal effects, predictions at given covariate values, the AUC,
R-squared, an ICC, survival or RMST at a time point, mediation effects,
a ratio of two coefficients, and so on. A function of two arguments gets
the refit and the resampled data. The default is the fixed effects, the
thresholds of ordinal models, the random-effect standard deviations and
correlations, and the residual SD.

Resampling (`type`):

- `“case”`: rows with replacement (Efron 1979). The default for models
  without random effects or clusters.

- `“cluster”`: whole clusters with replacement (Davison and Hinkley
  1997, section 3.8; Field and Welsh 2007), each copy of a cluster, and
  of grouping variables nested in it, relabeled so that it is a cluster
  of its own in the refit. The default for mixed models (the cluster is
  the grouping variable in which the others are nested; crossed grouping
  variables keep their labels) and GEE (the id); `cluster` names
  another.

- `“parametric”`: responses simulated from the fitted model (new random
  effects each time), refitted with the same design (as lme4’s bootMer).
  Mixed models with the default statistic refit through the engine
  directly.

- `“residual”`: linear models; fitted values plus resampled
  leverage-adjusted, centered residuals (Davison and Hinkley 1997,
  algorithm 6.3).

- `“wild”`: linear models; fitted values plus residuals times random
  weights (Rademacher, Mammen or Webb), with the residuals scaled by 1 /
  sqrt(1 - h) (Davidson and Flachaire 2008); with `cluster`, one weight
  per cluster and the raw residuals (the wild cluster bootstrap of
  Cameron, Gelbach and Miller 2008), for few or unequal clusters.

Intervals (`ci`): `“percentile”`; `“bca”` (bias-corrected and
accelerated, Efron 1987, with the acceleration from the jackknife over
the resampling units, grouped into 300 blocks when there are more);
`“basic”`; `“normal”` (bias-corrected, with the bootstrap SE). The p
value of each term is the two-sided symmetric bootstrap p value for the
null value `null`, from the bootstrap distribution centered at the
estimate (Davison and Hinkley 1997, section 4.4): one plus the number of
replicates with \|t\* - t\| \>= \|t - null\|, over B + 1.

Replicates run in chunks with their own seeds, in parallel under the
current future::plan() when future.apply is installed; the results
depend on `seed`, not on the number of workers. Refits that fail are
dropped and counted; refits with warnings are counted. Variables used in
the model’s call (weights, offsets) must be columns of the data, so that
they are resampled with it.

##### Value

an object of class "reg_boot": `ci` (term, estimate, boot.se, bias,
conf.low, conf.high, p.value), `replicates` (B x statistics; failed
refits are NA rows), `estimate`, and the settings

##### Examples

``` R
set.seed(1)
d <- data.frame(g = factor(rep(1:20, each = 6)), trt = rep(c("a", "b"), 60), x = rnorm(120))
d$y <- rnorm(20)[d$g] + 0.5 * (d$trt == "b") + d$x + rnorm(120)
f <- reg(y ~ trt + x + (1 | g), d)
reg_boot(f, B = 200, seed = 1)                          # clusters resampled
# any quantity: the contrast of the two arms
reg_boot(f, B = 200, seed = 1, ci = "bca",
         statistic = function(m) effects(m, ~ trt, adjust = "none")$contrasts$estimate)
# any analysis of the data
reg_boot(d, B = 200, seed = 1, cluster = "g",
         statistic = function(dd) diff(tapply(dd$y, dd$trt, median)))
```

#### Intervals of a bootstrap

Topics: `confint.reg_boot`

##### Description

Intervals of a bootstrap

##### Usage

``` R
## S3 method for class 'reg_boot'
confint(object, parm, level = object$level, type = object$ci_type, ...)
```

##### Arguments

|  |  |
|----|----|
| `object` | a reg_boot object |
| `parm` | statistics (names or positions) |
| `level` | confidence level |
| `type` | interval type; "bca" needs the jackknife, so a bootstrap run with ci = "bca" |
| `…` | unused |

#### Delta-method inference for functions of the coefficients

Topics: `reg_hypothesis`

##### Description

`reg_hypothesis(fit, “b_wt / b_hp”)` or with a function: estimate,
delta-method SE (numerical Jacobian), z (or t with the model’s df rule)
test of equality to `null`, and CI, as car::deltaMethod /
marginaleffects::hypotheses. In a string, coefficients are referred to
by name (backticks for names that are not syntactic) or as b1, b2, … in
order.

##### Usage

``` R
reg_hypothesis(fit, expr, null = 0, vcov = NULL, cluster = NULL, level = 0.95)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model |
| `expr` | a string expression or a function of the coefficient vector |
| `null` | value under the null hypothesis |
| `vcov`, `cluster` | covariance options as summary() |
| `level` | confidence level |

#### Equivalence and non-inferiority tests (TOST)

Topics: `reg_equivalence`

##### Description

Two one-sided tests that an estimate lies within `bounds` (Schuirmann
1987): p = max of the two one-sided p-values, with the (1 - 2 alpha)
confidence interval. Works on the coefficients of a fit, on the
contrasts or means of effects(), or on any table with estimate,
std.error and df columns.

##### Usage

``` R
reg_equivalence(fit, bounds, alpha = 0.05, which = c("contrasts", "means"))
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fit, an effects() result, or a data frame with estimate, std.error (and df) |
| `bounds` | c(lower, upper) equivalence margins; a single value m means c(-m, m) |
| `alpha` | significance level of each one-sided test |
| `which` | for effects() results, "contrasts" (default) or "means" |

#### QIC for GEE fits

Topics: `reg_qic`

##### Description

Quasi-likelihood under the independence model criterion (Pan 2001): QIC
= -2 Q / phi + 2 trace(Omega_I V_robust), with Omega_I the
independence-model information at the fitted coefficients; QICu replaces
the trace by the number of coefficients. phi is 1 for binomial and
Poisson models and the estimated scale for the others.

##### Usage

``` R
reg_qic(fit, ...)
```

##### Arguments

|       |                              |
|-------|------------------------------|
| `fit` | a GEE fit from reg(…, id = ) |
| `…`   | further GEE fits to compare  |

### Effects, contrasts and marginal effects

#### Effects: marginal means, slopes and contrasts in one call

Topics: `effects.regfit`

##### Description

The specs formula says what to compare:
:   A marginal means of A and all pairwise differences
:   A \| B means of A within each level of B and simple pairwise effects
    of A
:   A \* B cell means, simple effects in both directions and interaction
    contrasts (differences of differences)
:   x \| A slope of the numeric predictor x within each level of A, and
    pairwise differences between slopes

##### Usage

``` R
## S3 method for class 'regfit'
effects(
  object,
  specs,
  contrast = "pairwise",
  ref = 1,
  at = list(),
  type = c("link", "response", "prob"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  adjust = NULL,
  level = 0.95,
  weights = "equal",
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `object` | a model fitted by reg() |
| `specs` | formula (see above) |
| `contrast` | contrast method (see reg_contrasts); "none" for means only |
| `ref` | reference level for trt.vs.ctrl |
| `at` | values for covariates (numeric covariates are held at their means otherwise) |
| `type` | "link" (default) or "response": back-transformed means, ratios / odds ratios |
| `ddf` | "Satterthwaite", "Kenward-Roger", "between-within", "residual", "asymptotic" |
| `vcov` | "model", "CR0" or "CR1" |
| `cluster` | cluster for robust covariance |
| `adjust` | multiplicity adjustment (default depends on the contrast method) |
| `level` | confidence level |
| `weights` | "equal" or "proportional" averaging over other factors |
| `…` | unused |

#### Marginal means

Topics: `reg_means`

##### Description

Model-based means for each combination of the named factors, averaged
over the other factors in the model (equal weights by default) with
numeric covariates at their means.

##### Usage

``` R
reg_means(
  fit,
  specs,
  at = list(),
  type = c("link", "response", "prob"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  weights = c("equal", "proportional"),
  bias_adjust = FALSE,
  sigma = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() |
| `specs` | formula naming the factors (and "\| by" factors), e.g. ~ A, ~ A \| B, ~ A \* B |
| `at` | list of values for covariates (numeric covariates are held at their means otherwise) |
| `type` | "link" or "response" (back-transformed); "prob" for ordinal models |
| `ddf`, `vcov`, `cluster` | inference settings as in summary.regfit |
| `level` | confidence level |
| `weights` | "equal" (average over the other factors’ levels equally) or "proportional" |
| `bias_adjust` | with `type = “response”`: the second-order adjustment g^-1(eta) + sigma^2 / 2 (g^-1)”(eta) for averaging over a normal effect on the link scale (emmeans’ `bias.adjust`), for population-averaged means of mixed models or of log-transformed responses |
| `sigma` | SD of that effect on the link scale (default: the random intercepts’ total SD) |

#### Slopes (trends) of a numeric predictor, by factor levels

Topics: `reg_slopes`

##### Description

Slopes (trends) of a numeric predictor, by factor levels

##### Usage

``` R
reg_slopes(
  fit,
  var,
  by = NULL,
  at = list(),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() |
| `var` | name of the numeric predictor |
| `by` | formula or character vector of factors within which slopes are estimated |
| `at`, `ddf`, `vcov`, `cluster`, `level` | as in reg_means |

#### Contrasts among estimated marginal means (or slopes)

Topics: `reg_contrasts`

##### Description

Contrasts among estimated marginal means (or slopes)

##### Usage

``` R
reg_contrasts(
  mtab,
  fit,
  method = "pairwise",
  interaction = FALSE,
  ref = 1,
  adjust = NULL,
  type = c("link", "response"),
  level = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `mtab` | an object from reg_means() or reg_slopes() |
| `fit` | the model |
| `method` | "pairwise", "revpairwise", "trt.vs.ctrl", "consec", "poly", "eff", "del.eff", a named list of coefficient vectors, or a matrix; for interaction contrasts a vector of methods, one per factor |
| `interaction` | logical: contrasts of contrasts across the factors in the specs |
| `ref` | reference level for trt.vs.ctrl |
| `adjust` | "tukey", "dunnett" (the multivariate t of the contrasts, as "mvt"), "mvt", "sidak", "bonferroni", "holm", "hochberg", "hommel", "fdr", "BY", "scheffe", "none" (default depends on method) |
| `type` | "link" or "response" (ratios / odds ratios for log / logit links) |
| `level` | confidence level |

#### Average predictions, comparisons and slopes

Topics: `reg_avg_predictions`, `reg_avg_comparisons`, `reg_avg_slopes`

##### Description

g-computation over the observed (or given) data:
[`reg_avg_predictions()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md)
averages the predictions, overall or within groups of `by`;
[`reg_avg_comparisons()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md)
averages the change in prediction when a variable moves from each level
to the reference (factors) or by `step` (numeric), as a difference (risk
difference) or a ratio of averages (risk ratio, "ratio", tested
against 1) or log ratio;
[`reg_avg_slopes()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md)
averages the derivative of the prediction with respect to numeric
variables. Standard errors by the delta method with the exact Jacobian
in the coefficients and any covariance of summary() (`vcov = “CR2”`,
robust…). Random effects are set to zero (`re.form = NA`) unless
`re.form = NULL`.

##### Usage

``` R
reg_avg_predictions(
  fit,
  by = NULL,
  type = "response",
  newdata = NULL,
  re.form = NA,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)

reg_avg_comparisons(
  fit,
  variables = NULL,
  by = NULL,
  type = "response",
  comparison = c("difference", "ratio", "lnratio"),
  step = 1,
  newdata = NULL,
  re.form = NA,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)

reg_avg_slopes(
  fit,
  variables = NULL,
  by = NULL,
  type = "response",
  newdata = NULL,
  re.form = NA,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model |
| `by` | grouping variables for the averages |
| `type` | "response" (default) or "link" |
| `newdata` | data to average over (default the fitting data) |
| `re.form` | NA (population level, default) or NULL (with the random effects) |
| `vcov`, `cluster` | covariance of the coefficients, as summary() |
| `level` | confidence level |
| `variables` | variables for comparisons / slopes (default: all predictors) |
| `comparison` | "difference", "ratio" (ratio of average predictions) or "lnratio" |
| `step` | change of a numeric variable for comparisons (default 1) |

#### Johnson-Neyman intervals

Topics: `reg_jn`

##### Description

For a model with an interaction of `pred` with a continuous `modx`, the
slope of `pred` as a function of `modx`, its confidence band, and the
values of `modx` where the slope’s (1 - alpha) interval excludes zero
(Johnson and Neyman 1936; Bauer and Curran 2005), on the link scale with
the model’s df rule.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the slope
and band with the significance regions shaded.

##### Usage

``` R
reg_jn(fit, pred, modx, alpha = 0.05, vcov = NULL, cluster = NULL)
```

##### Arguments

|                   |                                 |
|-------------------|---------------------------------|
| `fit`             | a fitted model                  |
| `pred`            | the focal numeric predictor     |
| `modx`            | the continuous moderator        |
| `alpha`           | significance level              |
| `vcov`, `cluster` | covariance options as summary() |

#### Derivatives of one-variable smooths

Topics: `reg_derivatives`

##### Description

First or second derivatives of smooth partial effects by central finite
differences of the basis, with pointwise or simultaneous intervals.
Simultaneous intervals use the quantile of the maximum absolute
standardized deviation over the grid, from draws of the coefficients’
joint normal distribution (Ruppert, Wand and Carroll 2003).

##### Usage

``` R
reg_derivatives(
  fit,
  term = NULL,
  order = 1,
  n = 200,
  level = 0.95,
  interval = c("pointwise", "simultaneous"),
  nsim = 10000,
  seed = NULL,
  unconditional = FALSE
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() with smooth terms |
| `term` | smooth labels; default every one-variable smooth |
| `order` | 1 or 2 |
| `n` | grid points |
| `level` | interval level |
| `interval` | "pointwise" or "simultaneous" |
| `nsim` | draws for simultaneous intervals |
| `seed` | optional seed for those draws |
| `unconditional` | use the smoothing-parameter-corrected covariance when available |

##### Value

a data frame: smooth, the variable, by, derivative, std.error, conf.low,
conf.high

#### Smooth-term table: effective degrees of freedom and approximate significance

Topics: `reg_smooths`

##### Description

For each smooth, the effective degrees of freedom (edf), the reference
df used by the test (Ref.df), and Wood’s (2013) Wald-type test that the
whole smooth (null-space columns included) is zero, as in
[`mgcv::summary.gam`](https://rdrr.io/pkg/mgcv/man/summary.gam.html).
With an estimated scale (Gaussian) the statistic is an F value;
otherwise a chi-square value.

##### Usage

``` R
reg_smooths(fit, part = c("cond", "zi", "disp"))
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() with smooth terms |
| `part` | "cond" (the model for the mean), "zi" (zero-inflation or hurdle model) or "disp" (dispersion model) |

##### Value

a data frame: term, edf, ref.df, statistic, p.value (attribute
"statistic": "F" or "Chi.sq")

#### Smooth terms evaluated on a grid

Topics: `reg_smooth_estimates`

##### Description

Partial effect of each smooth (its contribution to the linear predictor,
centred by the identifiability constraint) with pointwise intervals from
the joint covariance of its coefficients, null-space columns included.

##### Usage

``` R
reg_smooth_estimates(
  fit,
  term = NULL,
  n = 200,
  n2 = 60,
  level = 0.95,
  too_far = 0.1,
  unconditional = FALSE,
  part = c("cond", "zi", "disp")
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() with smooth terms |
| `term` | smooth labels (as in [`reg_smooths()`](https://nateoconnellphd.github.io/omnireg/reference/reg_smooths.md)); default all one- and two-variable smooths |
| `n` | grid points for one-variable smooths |
| `n2` | grid points per axis for two-variable smooths |
| `level` | interval level |
| `too_far` | for two-variable smooths, drop grid points farther than this from any observation (axes scaled to the unit square; 0 keeps every point) |
| `unconditional` | use the covariance corrected for smoothing-parameter uncertainty (Wood, Pya and Saefken 2016) when the fit has it |
| `part` | "cond" (model for the mean), "zi" (zero-inflation / hurdle model) or "disp" (dispersion model); the partial effects are on that part’s linear-predictor scale |

##### Value

a data frame: smooth, the smooth’s variables, by (level of a factor
by-variable), estimate, std.error, conf.low, conf.high

#### Joint covariance of the fixed effects and smooth coefficients

Topics: `reg_vcov_smooth`

##### Description

The Bayesian posterior covariance of the fixed effects and penalized
smooth coefficients (mgcv’s Vp), or with `unconditional = TRUE` that
covariance corrected for the uncertainty of the smoothing parameters
(Wood, Pya and Saefken 2016; mgcv’s Vc), for REML and ML fits of every
family. Random terms other than smooths count their variance parameters
as smoothing parameters (scalar and diagonal terms through their log
precisions, other structures on their own parameter scale).

##### Usage

``` R
reg_vcov_smooth(fit, unconditional = FALSE)
```

##### Arguments

|                 |                                           |
|-----------------|-------------------------------------------|
| `fit`           | a model fitted by reg() with smooth terms |
| `unconditional` | apply the smoothing-parameter correction  |

##### Value

a covariance matrix named by coefficient (fixed effects, then smooth
basis coefficients)

### Effect sizes and imputation

#### Effect sizes for model terms

Topics: `reg_eta2`

##### Description

From the Wald F tests of `anova(fit, type)`: partial eta squared F df1 /
(F df1 + df2); partial epsilon squared (F - 1) df1 / (F df1 + df2);
partial omega squared (F - 1) df1 / (F df1 + N - df1) for linear models
(the sums-of-squares definition) and (F - 1) df1 / (F df1 + df2 + 1)
otherwise, as effectsize’s F_to_omega2 for mixed models; Cohen’s f^2 =
eta^2 / (1 - eta^2). Confidence intervals by inverting the noncentral F
(one-sided, as the effectsize package, so the upper limit is 1).
Negative epsilon and omega estimates are truncated at 0.

##### Usage

``` R
reg_eta2(fit, type = "III", level = 0.95, ...)
```

##### Arguments

|         |                                        |
|---------|----------------------------------------|
| `fit`   | a fitted model                         |
| `type`  | ANOVA type ("III", "II" or "I")        |
| `level` | confidence level                       |
| `…`     | passed to anova() (ddf, vcov, cluster) |

#### Standardized mean differences for contrasts

Topics: `reg_cohens_d`

##### Description

Cohen’s d for the contrasts of `effects(fit, specs)`: each contrast and
its CI divided by sigma. For mixed models sigma is by default the total
SD, the square root of the residual variance plus the random-intercept
variances (Westfall, Kenny and Judd 2014); `sigma = “residual”` uses the
residual SD only, or give a number. The SE treats sigma as known, as
emmeans::eff_size(edf = Inf).

##### Usage

``` R
reg_cohens_d(fit, specs, sigma = c("total", "residual"), ...)
```

##### Arguments

|         |                                          |
|---------|------------------------------------------|
| `fit`   | a fitted gaussian model                  |
| `specs` | passed to effects()                      |
| `sigma` | "total", "residual" or a positive number |
| `…`     | passed to effects()                      |

#### Standardized coefficients

Topics: `reg_std_coef`

##### Description

`method = “refit”` standardizes the numeric predictors (and a gaussian
response) in the data and refits, so interactions and polynomials are
standardized consistently (effectsize’s default); `“basic”` scales each
coefficient by the SD of its model-matrix column (and of the response
for gaussian models), and `“posthoc”` does the same for numeric columns
only (numeric interactions by the product of their variables’ SDs, which
reproduces the refit coefficient), leaving factor contrasts on the
response-SD scale. Confidence intervals use the model’s df rule.

##### Usage

``` R
reg_std_coef(fit, method = c("refit", "basic", "posthoc"), level = 0.95, ...)
```

##### Arguments

|          |                                          |
|----------|------------------------------------------|
| `fit`    | a fitted model                           |
| `method` | "refit", "basic" or "posthoc"            |
| `level`  | confidence level                         |
| `…`      | passed to summary() (ddf, vcov, cluster) |

#### Marginal and conditional R-squared and intraclass correlations

Topics: `reg_r2`

##### Description

Nakagawa & Schielzeth (2013) with Johnson’s (2014) extension to random
slopes: the variance of each random-effects term is averaged over the
observations’ design rows. Observation-level variance: residual variance
(gaussian), pi^2/3 (logit), 1 (probit), pi^2/6 (cloglog), log(1 + 1/mu)
(Poisson, lognormal approximation at the mean).

##### Usage

``` R
reg_r2(fit)
```

##### Arguments

|       |                         |
|-------|-------------------------|
| `fit` | a model fitted by reg() |

#### Fit to multiply imputed data and pool

Topics: `reg_mi`, `reg_mi_effects`

##### Description

`reg_mi(y ~ x + (1 | g), imp)` fits
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) to
every completed data set of a mice `mids` object (or a list of data
frames) and pools the fixed effects by Rubin’s rules: total variance T =
U + (1 + 1/m) B, Barnard-Rubin degrees of freedom with the complete-data
df `dfcom` (residual df for models without random effects, the model’s
df rule otherwise), relative increase in variance, and fraction of
missing information.
[`reg_mi_effects()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mi.md)
pools marginal means and contrasts of effects() the same way.

##### Usage

``` R
reg_mi(formula, data, ..., dfcom = NULL, level = 0.95)

reg_mi_effects(fit, specs, ..., level = 0.95)
```

##### Arguments

|  |  |
|----|----|
| `formula` | model formula, passed to reg() |
| `data` | a mids object or a list of completed data frames |
| `…` | further arguments to reg() (reg_mi) or effects() (reg_mi_effects) |
| `dfcom` | complete-data degrees of freedom (default from the fits) |
| `level` | confidence level |
| `fit` | a reg_mi result |
| `specs` | passed to effects() |

### Simulation studies, power and sample size

#### Simulated study design

Topics: `reg_design`

##### Description

Builds the rows of a simulated study: subjects, optionally within
clusters and measured at several times, with randomized arms (by subject
or by cluster, in a given ratio, exactly balanced), covariates at the
cluster, subject and observation levels, and monotone dropout. The
outcome is then added by
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md).
Every random part is drawn anew at each call, so a design inside a
data-generating function is re-randomized at every replicate of a
simulation; drawn once outside, it stays fixed. Either way
[`reg_power_sim()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power_sim.md)
refits each replicate on the first one’s design when only the response
and fixed-effect variables change (the same clusters, subjects and
times).

##### Usage

``` R
reg_design(
  n = NULL,
  clusters = NULL,
  cluster_size = NULL,
  times = NULL,
  arms = NULL,
  allocation = c("individual", "cluster"),
  ratio = NULL,
  covariates = list(),
  cluster_covariates = list(),
  time_covariates = list(),
  dropout = NULL,
  names = list(cluster = "cluster", id = "id", time = "time", arm = "arm")
)
```

##### Arguments

|  |  |
|----|----|
| `n` | number of subjects (with `clusters`, the total, spread evenly when `cluster_size` is not given) |
| `clusters` | number of clusters |
| `cluster_size` | subjects per cluster: a number, a vector (one per cluster), or a function of the number of clusters returning the sizes (e.g. `function(k) 1 + rpois(k, 19)`) |
| `times` | measurement times of each subject (repeated measures) |
| `arms` | number of arms (2: "control", "treatment") or their labels, the first being the reference |
| `allocation` | randomize "individual" subjects or whole "cluster"s |
| `ratio` | allocation ratio of the arms (default equal) |
| `covariates` | named list of subject-level covariates: functions of the number of subjects (or, when the first argument is named `d`, of the subjects’ data so far, e.g. to depend on the arm), constants or vectors |
| `cluster_covariates` | named list of cluster-level covariates (functions of the number of clusters) |
| `time_covariates` | named list of observation-level covariates (functions of the number of rows, or of the rows’ data) |
| `dropout` | probability of dropping out after each time (one value, or one per time after the first); dropout is monotone and completely at random; for other missingness, remove rows in your own generator |
| `names` | names of the cluster, subject, time and arm columns |

##### Value

a data frame, one row per observation

##### Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

##### Examples

``` R
set.seed(1)
# a cluster-randomized trial: 20 clinics of about 15 patients, randomized 1:1, baseline age
reg_design(clusters = 20, cluster_size = function(k) 10 + rpois(k, 5), arms = 2,
           allocation = "cluster", covariates = list(age = function(n) round(rnorm(n, 60, 10))))
# a longitudinal trial: 100 patients randomized 2:1, four visits, 10% dropout per visit
reg_design(n = 100, times = 0:3, arms = c("placebo", "drug"), ratio = c(1, 2), dropout = 0.1)
```

#### Simulate an outcome from a model

Topics: `reg_simdata`

##### Description

Adds a response drawn from the model `formula` to `data` (typically from
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)),
the model written as it would be fitted: fixed effects, and random
effects in lme4’s syntax (`(1 | cluster)`, `(1 + time | id)`,
`(1 | site/clinic)`). The linear predictor is X beta + Z b (+ offsets),
with b normal with the given SDs and correlations; the response is drawn
from the family.

##### Usage

``` R
reg_simdata(
  data,
  formula,
  coef,
  sd = NULL,
  cor = NULL,
  icc = NULL,
  sigma = 1,
  family = "gaussian",
  link = NULL,
  trials = 1,
  theta = 1,
  thresholds = NULL,
  rate = 0.1,
  shape = 1,
  followup = Inf,
  censor_rate = 0
)
```

##### Arguments

|  |  |
|----|----|
| `data` | data frame of the design (or a design from reg_design()) |
| `formula` | model of the outcome, left side the response name(s) |
| `coef` | fixed effects, named by model-matrix columns |
| `sd` | random-effect SDs, a named list by grouping factor |
| `cor` | random-effect correlations, a named list by grouping factor |
| `icc` | intraclass correlations of random intercepts (instead of their sd) |
| `sigma` | residual SD (gaussian) |
| `family` | "gaussian", "binomial", "poisson", "nbinom2", "ordinal" or "survival", or a family object |
| `link` | link function (default the family’s) |
| `trials` | binomial trials (a number, a vector or a column name) |
| `theta` | negative binomial shape |
| `thresholds` | ordinal thresholds (increasing); the categories are 1, …, K |
| `rate`, `shape` | Weibull baseline hazard of survival outcomes |
| `followup` | administrative censoring time |
| `censor_rate` | rate of exponential random censoring |

##### Details

Families: `“gaussian”` (sd `sigma`); `“binomial”` (logit, probit or
cloglog; `trials`, a number, vector or column name, with the formula’s
left side `cbind(successes, failures)` when it exceeds 1); `“poisson”`;
`“nbinom2”` (negative binomial, variance mu + mu^2 / theta); `“ordinal”`
(cumulative logit or probit: a latent response cut at `thresholds`, an
ordered factor); `“survival”` (left side `Surv(time, status)`: Weibull
event times with baseline hazard `rate * shape * t^(shape - 1)` and
hazard ratio exp(eta), i.e. a proportional-hazards model, the intercept
being the baseline; censored at `followup` and by exponential drop-out
at `censor_rate`). Family objects (`binomial(“probit”)`,
[`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
[`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md))
are accepted.

`coef` gives the fixed effects by the names of the model-matrix columns
(an unnamed vector in column order also works); every column must be
given, and an error lists the names expected. Random effects: `sd` is a
named list by grouping factor (`list(cluster = 0.5, id = c(1, 0.2))`,
one SD per column of the term) and `cor` the correlations (one value for
all pairs, or a matrix). Alternatively `icc` sets random-intercept SDs
from intraclass correlations on the latent scale, icc_g = tau_g^2 / (sum
of tau^2 + residual variance), the residual variance being sigma^2
(gaussian), pi^2 / 3 (logit), 1 (probit) or pi^2 / 6 (cloglog,
survival); one number for a single term, or a named list.

##### Value

`data` with the response column(s) added

##### Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

##### Examples

``` R
set.seed(1)
d <- reg_design(clusters = 20, cluster_size = 15, arms = 2, allocation = "cluster")
d <- reg_simdata(d, y ~ arm + (1 | cluster), coef = c("(Intercept)" = 0, armtreatment = 0.4),
                 icc = 0.05)
fit <- reg(y ~ arm + (1 | cluster), d)
# a binary outcome with a random intercept and slope over time
dl <- reg_design(n = 200, times = 0:3, arms = 2)
dl <- reg_simdata(dl, yb ~ arm * time + (1 + time | id), family = "binomial",
                  coef = c(-1, 0, 0.2, 0.3), sd = list(id = c(1, 0.3)), cor = list(id = -0.2))
```

#### Power by simulation over a grid of design parameters

Topics: `reg_power_sim`, `plot.reg_power_sim`

##### Description

For each combination of the parameters in `grid` (numbers of subjects or
clusters, cluster sizes, ICCs, effect sizes, dropout, …), simulates
`nsim` data sets from `dgm`, fits `model` to each and tests; the power
of each test is the share of replicates with p \<= alpha, with a
Clopper-Pearson interval for its Monte Carlo error, at every alpha in
`alpha` (from the same replicates). A grid point with no effect gives
the type I error. With several tests, the power to reject all of them
(co-primary endpoints) and any of them is added.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws power
against any parameter (power by sample size, by ICC, by effect, by
alpha), and [`summary()`](https://rdrr.io/r/base/summary.html) adds bias
and coverage of tested coefficients when `truth` is given.

##### Usage

``` R
reg_power_sim(
  dgm,
  model,
  test = NULL,
  grid = NULL,
  nsim = 500,
  alpha = 0.05,
  truth = NULL,
  seed = NULL,
  parallel = TRUE,
  packages = NULL,
  ...
)

## S3 method for class 'reg_power_sim'
plot(
  x,
  x_var = NULL,
  colour = NULL,
  facet = NULL,
  alpha = x$alpha[1],
  target = 0.8,
  test = NULL,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `dgm` | function of the parameters returning a data set |
| `model` | formula (fitted by reg() with `…`) or function of the data returning a fit |
| `test` | terms (tested by Type III ANOVA), coefficients (Wald tests), or a function of a fit returning named p values; default the model’s last term |
| `grid` | data frame or named list of parameter values |
| `nsim` | replicates per grid point |
| `alpha` | significance level(s) |
| `truth` | true values of tested coefficients (a named vector or a function of the parameters), for bias and coverage |
| `seed` | random seed |
| `parallel` | run in parallel under the current future plan |
| `packages` | packages the generator needs in parallel workers |
| `…` | arguments to reg() when `model` is a formula |
| `x` | a reg_power_sim object |
| `x_var`, `colour`, `facet` | for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the grid parameter (or "test", or "alpha" for power by alpha) along the x axis, by colour and by panel; by default the parameters that vary, in their order. `alpha` picks the level plotted and `test` the tests |
| `target` | power drawn as a reference line |

##### Details

`dgm(p)` returns a simulated data set for the parameters `p` (a list:
`p`$`n</code>, <code>p`$`icc`, …);
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
and
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
build one, or write your own. `model` is a formula fitted by
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
with the arguments in `…`, or a function of the data (and `p`) returning
a fit. When replicates share their design (only the response is drawn
anew), refits reuse the first replicate’s model frame and design.

##### Value

an object of class "reg_power_sim" (and "reg_simstudy"): `power` (grid
point, test, alpha, power, conf.low, conf.high, n_ok, failed), `results`
and the settings

##### Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

##### Examples

``` R
dgm <- function(p) {
  d <- reg_design(clusters = p$k, cluster_size = p$m, arms = 2, allocation = "cluster")
  reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, p$delta), icc = p$icc)
}
pw <- reg_power_sim(dgm, y ~ arm + (1 | cluster), test = "armtreatment",
                    grid = list(k = c(10, 20, 30), m = 10, icc = c(0.02, 0.1), delta = 0.4),
                    nsim = 100, seed = 1)
pw
plot(pw)                      # power by number of clusters, one curve per ICC
```

#### Sample size (or detectable effect) for a target power, by adaptive simulation

Topics: `reg_sample_size`, `plot.reg_sample_size`

##### Description

Finds the value of the parameter `solve_for` (the number of subjects or
clusters, the cluster size, the number of visits, or the effect size) at
which the power of `test` reaches `target`, by simulation: power is
first simulated at a few values spread over `range`, a probit curve of
power against the parameter (on the square-root scale for counts, linear
for effects) is fitted to the rejections, and further simulations go
where the curve crosses the target, until the solution is known to
within `precision` (relative half-width of its 95% interval) or the
budget `nsim` is spent. The answer (rounded up for counts) is then
checked by a final simulation at that value.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
simulated points, the fitted curve and the solution;
`plot(x, “sample_size”)` the value needed for each target power.

##### Usage

``` R
reg_sample_size(
  dgm,
  model,
  test = NULL,
  solve_for = "n",
  range,
  target = 0.8,
  alpha = 0.05,
  fixed = list(),
  nsim = 3000,
  precision = 0.05,
  integer = NULL,
  combine = c("all", "any"),
  seed = NULL,
  parallel = TRUE,
  packages = NULL,
  ...
)

## S3 method for class 'reg_sample_size'
plot(x, type = c("power", "sample_size"), ...)
```

##### Arguments

|  |  |
|----|----|
| `dgm`, `model`, `test`, `packages`, `…` | as reg_power_sim() |
| `solve_for` | the parameter of `dgm` to solve for |
| `range` | search interval of `solve_for` |
| `target` | target power |
| `alpha` | significance level |
| `fixed` | named list of the other parameters of `dgm` |
| `nsim` | total simulation budget |
| `precision` | stop when the 95% interval of the solution is within this relative half-width |
| `integer` | round the solution up to a whole number (counts) |
| `combine` | with several tests: power to reject "all" of them (co-primary endpoints) or "any" |
| `seed` | random seed |
| `parallel` | run in parallel under the current future plan |
| `x` | a reg_sample_size object |
| `type` | for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): "power" (simulated power against the parameter, the fitted curve and the solution) or "sample_size" (the value needed for each target power, from the fitted curve) |

##### Value

an object of class "reg_sample_size": the solution, its interval, the
simulated points, the fitted curve and the check

##### Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

##### Examples

``` R
dgm <- function(p) { d <- reg_design(n = p$n, arms = 2); reg_simdata(d, y ~ arm, coef = c(0, 0.5)) }
ss <- reg_sample_size(dgm, y ~ arm, test = "armtreatment", solve_for = "n", range = c(20, 300),
                      nsim = 1500, seed = 1)
ss                            # about 128 (two-sample t test, d = 0.5, power 0.80)
plot(ss)
```

#### Simulation study

Topics: `reg_simstudy`, `summary.reg_simstudy`, `plot.reg_simstudy`

##### Description

Runs a simulation study: for each condition of `conditions` and each of
`nsim` replicates, `generate` draws a data set and `analyze` estimates;
[`summary()`](https://rdrr.io/r/base/summary.html) gives the performance
of every estimator (bias, empirical and model SEs, MSE, coverage,
rejection rate) with Monte Carlo SEs, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws any of
them against the conditions.

##### Usage

``` R
reg_simstudy(
  generate,
  analyze,
  conditions = NULL,
  nsim = 1000,
  truth = NULL,
  level = 0.95,
  seed = NULL,
  parallel = TRUE,
  packages = NULL
)

## S3 method for class 'reg_simstudy'
summary(object, alpha = 0.05, ...)

## S3 method for class 'reg_simstudy'
plot(
  x,
  measure = "bias",
  x_var = NULL,
  colour = NULL,
  facet = NULL,
  alpha = 0.05,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `generate` | function of the condition (a list) returning a data set |
| `analyze` | function of the data set and the condition returning estimates (see Details) |
| `conditions` | data frame of conditions, or a named list of values crossed into one (NULL: one condition) |
| `nsim` | replicates per condition |
| `truth` | true values: a named vector by term, or a function of the condition |
| `level` | confidence level of the intervals extracted from fits |
| `seed` | random seed |
| `parallel` | run in parallel under the current future plan |
| `packages` | packages the generator and analysis need in parallel workers |
| `object`, `x` | a reg_simstudy object |
| `alpha` | significance level of the rejection rates |
| `…` | unused |
| `measure` | for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): "bias", "rel_bias", "emp_se", "mod_se", "rel_se_error", "mse", "coverage", "be_coverage", "rejection" or "time" |
| `x_var`, `colour`, `facet` | for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the condition (or "method", "term") along the x axis, by colour and by panel; by default the conditions that vary, in their order |

##### Details

`generate(p)` gets the condition as a list
(`p`$`n</code>, <code>p`$`icc`, …) and returns a data set;
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
and
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
build one from a model. `analyze(data, p)` returns a fit from
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(its fixed effects are taken, with model SEs, intervals and p values), a
named list of fits or results (the names label the methods compared), a
data frame with columns `estimate` and optionally `term`, `std.error`,
`conf.low`, `conf.high`, `p.value`, `method`, or a named numeric vector
of estimates. Replicates whose analysis fails are kept as failures (with
the error message); those with warnings are flagged.

`truth` gives the true values by term: a named vector, or a function of
the condition returning one. Replicates run in chunks with their own
seeds (in parallel under the current future::plan() when future.apply is
installed), so the results depend on `seed` only.

##### Value

an object of class "reg_simstudy": `results` (one row per replicate,
method and term), `conditions`, and the settings

[`summary()`](https://rdrr.io/r/base/summary.html): one row per
condition, method and term, with `n_ok` (analyses that gave the
estimate), `failed`, `warned`, `mean`, `bias`, `rel_bias` (percent of
the true value), `emp_se` (SD of the estimates), `mod_se` (root mean of
the squared model SEs), `rel_se_error` (percent error of the model SE),
`mse`, `coverage`, `be_coverage` (bias-eliminated coverage, the
intervals’ coverage of the mean estimate), `rejection` (share of p \<=
alpha) and `time` (seconds per replicate), each measure with its Monte
Carlo SE (`⁠*_mcse⁠`) as given by Morris et al. (2019)

##### Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

##### References

Morris TP, White IR, Crowther MJ (2019). Using simulation studies to
evaluate statistical methods. Statistics in Medicine 38, 2074-2102.

##### Examples

``` R
gen <- function(p) {
  d <- reg_design(clusters = p$k, cluster_size = 10, arms = 2, allocation = "cluster")
  reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, 0.3), icc = p$icc)
}
ana <- function(d, p) list(mixed = reg(y ~ arm + (1 | cluster), d), naive = reg(y ~ arm, d))
s <- reg_simstudy(gen, ana, conditions = list(k = c(10, 30), icc = c(0.02, 0.1)), nsim = 50,
                  truth = c(armtreatment = 0.3), seed = 1)
summary(s)
plot(s, "coverage", x_var = "k", colour = "method", facet = "icc")
```

#### Power by simulation

Topics: `reg_power`

##### Description

Simulates responses from the fitted model (with fixed effects changed by
`coef`), refits the model to each, and returns the share of fits in
which `test` rejects at `alpha`, with a Clopper-Pearson interval for the
Monte Carlo error. With `along` and `n`, the number of levels of the
grouping factor `along` (or of rows, when `along` is NULL) is first set
to each value of `n` by resampling whole units, giving a power curve.
Random effects and dispersion parameters stay at their fitted values.
Simulations run in parallel through future.apply under the current
future::plan() when that package is installed.

##### Usage

``` R
reg_power(
  fit,
  test = NULL,
  nsim = 200,
  coef = NULL,
  along = NULL,
  n = NULL,
  alpha = 0.05,
  type = "III",
  ddf = NULL,
  seed = NULL,
  parallel = TRUE
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model (reg()) |
| `test` | a model term (tested by anova(type)), a coefficient name (Wald test of summary()), or a function of a refitted model returning a p-value; default the last term of the model |
| `nsim` | number of simulations per sample size |
| `coef` | named values that replace fixed-effect coefficients |
| `along` | grouping factor to extend (NULL: rows) |
| `n` | numbers of levels of `along` (or of rows) |
| `alpha` | significance level |
| `type` | ANOVA type for term tests |
| `ddf` | df rule for the tests (default the model’s) |
| `seed` | random seed |
| `parallel` | use future.apply when installed |

### Diagnostics and performance

#### One-page model check

Topics: `reg_check`

##### Description

Gathers the diagnostics that fit the model into one page of panels:
residuals against fitted values, normal QQ and scale-location plots
(linear models), simulated quantile residuals (QQ and against the
predictions) for every likelihood model, Cook’s distances (per
observation, or per cluster with `influence = TRUE` for mixed models),
collinearity (GVIF) and, for Bayesian fits, the posterior predictive
check. The tests on the simulated residuals are returned as the "tests"
attribute.

##### Usage

``` R
reg_check(fit, nsim = 250, influence = FALSE, seed = 1)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model |
| `nsim` | simulations for the quantile residuals |
| `influence` | compute leave-one-cluster-out influence for mixed models (refits) |
| `seed` | random seed |

#### Convergence diagnostics of a fit

Topics: `reg_convergence`

##### Description

Checks that a fit of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) is
at an optimum of its objective (the REML criterion or -2
log-likelihood), from the gradient and Hessian at the solution in the
parameters the optimizer worked with: the variance parameters and
residual SD of linear mixed models (the fixed effects are profiled out),
all parameters of generalized linear and generalized linear mixed
models.

##### Usage

``` R
reg_convergence(fit, tol_grad = 0.001, tol_eigen = 1e-08)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() |
| `tol_grad` | largest acceptable gradient in standard-error units (log-likelihood scale) |
| `tol_eigen` | smallest acceptable eigenvalue of the scaled Hessian |

##### Details

For each parameter not on a bound, `grad_se` is the absolute derivative
of the log-likelihood times the parameter’s standard error, which is
about the change in log-likelihood that a step of one standard error
would bring: values near zero mean the optimizer stopped where the
log-likelihood is flat. Parameters on a bound (a standard deviation at
zero) are listed as boundary estimates and left out of the gradient and
Hessian checks. `min_eigen` is the smallest eigenvalue of the Hessian
scaled to unit diagonal (a correlation-type matrix): positive at a
minimum, near zero where some combination of parameters is barely
determined, negative at a saddle. Random-effect covariance matrices that
are singular (a standard deviation at zero, or a correlation at +/-1)
are listed as boundary estimates (see
[`reg_singular()`](https://nateoconnellphd.github.io/omnireg/reference/reg_singular.md)).

The status is "converged" when the largest `grad_se` is below `tol_grad`
and `min_eigen` above `tol_eigen`, "converged on the boundary" when that
holds and some parameter is on its bound, and otherwise "check the fit"
with the reason. For models fitted in closed form (linear models without
random effects) the status is "closed form"; for model types without
these pieces (Cox, GEE, quantile and others) only the optimizer’s own
report is given.

##### Value

an object of class "reg_convergence": `status`, `optimizer` (its
message), `evaluations` (objective and gradient), `max_grad_se`,
`min_eigen`, `condition` (ratio of the largest to the smallest
eigenvalue of the scaled Hessian), `boundary` (parameters and covariance
terms on the boundary), and `parameters` (one row per optimizer
parameter: name, estimate, gradient of the log-likelihood, SE, grad_se,
on_bound)

##### Examples

``` R
set.seed(1)
d <- data.frame(g = factor(rep(1:20, each = 5)), x = rnorm(100))
d$y <- d$x + rnorm(20, 0, 0.5)[d$g] + rnorm(100)
reg_convergence(reg(y ~ x + (1 + x | g), d))
```

#### Is a mixed-model fit singular?

Topics: `reg_singular`

##### Description

A fit is singular when an estimated random-effect covariance matrix is
singular: a standard deviation at zero, or (unstructured terms) a
correlation at plus or minus one, seen as a zero on the diagonal of the
term’s Cholesky factor (relative to the residual SD for linear mixed
models), as lme4’s `isSingular()`.

##### Usage

``` R
reg_singular(fit, tol = 1e-04)
```

##### Arguments

|       |                                                          |
|-------|----------------------------------------------------------|
| `fit` | a fitted model                                           |
| `tol` | tolerance on the Cholesky diagonal / standard deviations |

##### Value

`TRUE` or `FALSE`, with attribute `“detail”`: one line per singular term

#### Simulation-based (scaled quantile) residuals

Topics: `reg_simres`

##### Description

Simulates `nsim` responses from the fitted model (new random effects by
default, as DHARMa) and returns each observation’s quantile in its
simulated distribution: uniform on (0, 1) under a correctly specified
model, whatever the family. Discrete responses get the randomized
probability integral transform.
[`reg_simtests()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simtests.md)
tests uniformity, dispersion, zero-inflation and outliers;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
uniform QQ plot and the residuals against the predictions with quantile
regression lines.

##### Usage

``` R
reg_simres(fit, nsim = 250, seed = NULL, re.form = NA, integer = NULL)
```

##### Arguments

|           |                                                               |
|-----------|---------------------------------------------------------------|
| `fit`     | a fitted model                                                |
| `nsim`    | number of simulations                                         |
| `seed`    | random seed                                                   |
| `re.form` | NA (new random effects, default) or NULL (the estimated ones) |
| `integer` | treat the response as discrete; default from the simulations  |

#### Tests on simulated quantile residuals

Topics: `reg_simtests`

##### Description

Uniformity (Kolmogorov-Smirnov), dispersion (observed variance of y -
prediction against the simulated ones; ratio \> 1 is overdispersion),
zero-inflation (observed against simulated numbers of zeros) and
outliers (binomial test of observations beyond every simulation), as
DHARMa’s testUniformity, testDispersion, testZeroInflation and
testOutliers.

##### Usage

``` R
reg_simtests(sr)
```

##### Arguments

|      |                            |
|------|----------------------------|
| `sr` | the result of reg_simres() |

#### Influence diagnostics

Topics: `reg_influence`

##### Description

For models without random effects: leverages (hat values), Cook’s
distances and DFBETAS from the weighted design, as stats’ influence
measures for lm / glm. For GLMs, DFBETA is the one-step change from
deleting a case, from the working residuals, and DFBETAS scale it by the
model’s dispersion where that is fixed (binomial, Poisson): the
definitions stats uses from R 4.6 (earlier versions used deviance
residuals and a leave-one-out scale for every family). With random
effects: the model is refitted without each level of a grouping factor
(`groups`, default the first) and Cook’s distance and the DFBETAS of the
fixed effects are computed from the refits, as lme4’s influence() / car.

##### Usage

``` R
reg_influence(fit, groups = NULL)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model |
| `groups` | for mixed models, the grouping factor whose levels are deleted one at a time |

##### Value

a list with hat, cooks and dfbetas (per observation or per level)

#### Generalized variance inflation factors

Topics: `reg_vif`

##### Description

GVIF and GVIF^(1/(2 df)) for each term of the fixed-effects model, from
the correlation matrix of the coefficient estimates (Fox and Monette
1992; as car::vif, for mixed models too).

##### Usage

``` R
reg_vif(fit)
```

##### Arguments

|       |                |
|-------|----------------|
| `fit` | a fitted model |

#### Binned residuals

Topics: `reg_binned`

##### Description

Average residual (response scale) within bins of the fitted values, with
+/- 2 SE bounds (Gelman and Hill 2007), for binary and binomial models;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them.

##### Usage

``` R
reg_binned(fit, nbins = NULL)
```

##### Arguments

|         |                                                         |
|---------|---------------------------------------------------------|
| `fit`   | a fitted model                                          |
| `nbins` | number of bins (default sqrt(n) for n \>= 100, else 10) |

#### Basis-dimension check for smooth terms

Topics: `reg_kcheck`

##### Description

For each smooth: k’ (its number of coefficients), its edf, the k-index
and a permutation p-value. The k-index compares the mean squared
difference of residuals between neighbouring covariate values with that
of all residuals; values well below 1 with small p-values suggest
pattern left in the residuals along that covariate, and that k may be
too low (Pya and Wood 2016). Neighbours are the ordered values for
one-variable smooths and the three nearest points (axes scaled by the
smooth’s mean absolute gradient for tensor products) otherwise. As in
mgcv, the p-value is random.

##### Usage

``` R
reg_kcheck(fit, subsample = 5000, nsim = 400, seed = NULL)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() with smooth terms |
| `subsample` | rows used when there are more (a random subsample) |
| `nsim` | permutations for the p-value |
| `seed` | optional seed (the session’s RNG state is restored afterwards) |

##### Value

a matrix with columns k’, edf, k-index, p-value

#### Concurvity of smooth terms

Topics: `reg_concurvity`

##### Description

How far each smooth can be approximated by the rest of the model (Wood
2017, section 5.6.3; mgcv’s concurvity): "worst" is the largest squared
cosine between the smooth’s space and the space of the other terms,
"observed" the share of the fitted smooth that the other terms
reproduce, "estimate" a basis-weighted average in between. Values near 1
signal a problem.

##### Usage

``` R
reg_concurvity(fit, full = TRUE)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a model fitted by reg() with smooth terms |
| `full` | TRUE: each smooth against all other terms ("para" is the parametric part); FALSE: a matrix for each pair (list of three matrices: worst, observed, estimate) |

#### Prediction performance with bootstrap optimism correction

Topics: `reg_performance`

##### Description

Binary outcomes: C statistic (AUC), Somers’ Dxy, Brier score,
calibration intercept and slope (logistic recalibration on the linear
predictor) and calibration-in-the-large; continuous outcomes: R2, RMSE,
MAE, calibration intercept and slope. With `B > 0`, Harrell’s bootstrap
optimism: the model is refitted on each bootstrap sample and the indices
on the bootstrap sample minus those on the original data estimate the
optimism, subtracted from the apparent indices (as rms::validate).
Population-level predictions (random effects set to zero) unless
`re.form = NULL`.

##### Usage

``` R
reg_performance(fit, B = 0, newdata = NULL, re.form = NA, seed = NULL)
```

##### Arguments

|           |                                                         |
|-----------|---------------------------------------------------------|
| `fit`     | a fitted model                                          |
| `B`       | number of bootstrap refits (0: apparent indices only)   |
| `newdata` | optional external data (indices on it instead)          |
| `re.form` | NA (population level) or NULL (with the random effects) |
| `seed`    | random seed                                             |

#### ROC curve and calibration plot for binary outcomes

Topics: `reg_roc`, `reg_plot_calibration`

##### Description

[`reg_roc()`](https://nateoconnellphd.github.io/omnireg/reference/reg_roc.md):
the ROC curve of the model’s predicted probabilities (population level
unless `re.form = NULL`), its AUC with the DeLong standard error and CI
(as pROC), and [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
[`reg_plot_calibration()`](https://nateoconnellphd.github.io/omnireg/reference/reg_roc.md):
observed against predicted outcome: the mean observed outcome in
equal-count bins of the prediction (with binomial or t CIs), a loess
curve over all observations, and the identity line; the calibration
intercept and slope (logistic recalibration for binary outcomes) in the
subtitle.

##### Usage

``` R
reg_roc(fit, newdata = NULL, re.form = NA, level = 0.95)

reg_plot_calibration(
  fit,
  newdata = NULL,
  re.form = NA,
  nbins = 10,
  span = 0.75,
  level = 0.95
)
```

##### Arguments

|           |                                                         |
|-----------|---------------------------------------------------------|
| `fit`     | a fitted binary (or, for calibration, any) model        |
| `newdata` | optional data to evaluate on                            |
| `re.form` | NA (population level) or NULL (with the random effects) |
| `level`   | confidence level                                        |
| `nbins`   | number of equal-count bins                              |
| `span`    | loess span                                              |

#### Posterior predictive check

Topics: `reg_ppcheck`

##### Description

Overlays the density (continuous) or the frequencies (discrete) of the
observed response on those of responses simulated from `ndraws`
posterior draws (random effects at each draw’s values).

##### Usage

``` R
reg_ppcheck(fit, ndraws = 50, seed = NULL)
```

##### Arguments

|          |                                |
|----------|--------------------------------|
| `fit`    | a Bayesian fit                 |
| `ndraws` | number of replicated data sets |
| `seed`   | random seed                    |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

### Prediction, simulation and plots

#### Predictions from a fitted model

Topics: `predict.regfit`

##### Description

Predictions from a fitted model

##### Usage

``` R
## S3 method for class 'regfit'
predict(
  object,
  newdata = NULL,
  re.form = NULL,
  type = c("link", "response", "prob", "class", "mean", "conditional", "zprob", "disp"),
  se.fit = FALSE,
  interval = c("none", "confidence", "prediction"),
  level = 0.95,
  allow.new.levels = TRUE,
  unconditional = FALSE,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `object` | a model fitted by reg() |
| `newdata` | data frame (default: the fitting data) |
| `re.form` | NULL (include all random effects), NA or ~0 (population level), or a formula naming the random-effects terms to include. Penalized smooths are always included. |
| `type` | "link", "response"; for ordinal models also "prob" (category probabilities), "class" (most probable category) and "mean" (expected category score); for zero-inflated models "response" is the marginal mean (1 - p) mu, "conditional" the count-process mean mu and "zprob" the zero-inflation probability p; "disp" returns the dispersion (k, shape or precision). For hurdle and zero-truncated models "response" is E\[y\] (zeros included) and "conditional" E\[y \| y \> 0\], the mean of the truncated distribution; for ordered beta "response" includes the masses at 0 and 1 and "conditional" is the mean of the beta part. |
| `se.fit` | return standard errors (population-level part: fixed effects and smooths) |
| `interval` | "none", "confidence" or "prediction" (gaussian models) |
| `level` | confidence level |
| `allow.new.levels` | new grouping levels get random effects of zero |
| `unconditional` | for models with smooths: standard errors from the covariance corrected for smoothing-parameter uncertainty (Wood, Pya and Saefken 2016; `reg_vcov_smooth`) |
| `…` | unused |

#### Simulate responses from a fitted model

Topics: `simulate.regfit`

##### Description

Simulate responses from a fitted model

##### Usage

``` R
## S3 method for class 'regfit'
simulate(object, nsim = 1, seed = NULL, re.form = NA, ...)
```

##### Arguments

|  |  |
|----|----|
| `object` | a model fitted by reg() |
| `nsim` | number of simulated responses |
| `seed` | random seed |
| `re.form` | NA (default: new random effects drawn from their distribution) or NULL (conditional on the estimated random effects) |
| `…` | unused |

#### Plot a fitted model

Topics: `plot.regfit`

##### Description

Plot a fitted model

##### Usage

``` R
## S3 method for class 'regfit'
plot(
  x,
  type = c("forest", "ranef", "diagnostics", "curve", "effects", "smooths",
    "derivatives", "trace", "rank", "density", "partial", "added-variable", "spaghetti",
    "roc", "calibration", "survival", "probabilities"),
  var = NULL,
  by = NULL,
  specs = NULL,
  intercept = FALSE,
  exponentiate = FALSE,
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  scale = c("response", "link"),
  n = 100,
  data = FALSE,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `x` | a reg() fit |
| `type` | "forest" (fixed effects with CIs), "ranef" (caterpillar plot of random effects), "diagnostics" (residuals vs fitted, normal QQ, scale-location, random-effects QQ), "curve" (effect of one numeric predictor, e.g. a spline or smooth, with a CI band), "effects" (marginal means for specs), "smooths" (partial effect of each smooth term with its interval band; filled contours for two-variable smooths; see `reg_smooth_estimates`), or "derivatives" (first or second derivatives of one-variable smooths; see `reg_derivatives`), "partial" (component + residual plots; `reg_plot_partial`), "added-variable" (`reg_plot_av`), "spaghetti" (trajectories over var; `reg_plot_spaghetti`), "roc" (`reg_roc`), "calibration" (`reg_plot_calibration`), "survival" (Cox models; `reg_plot_survival`), "probabilities" (stacked category probabilities of ordinal and multinomial models over var; `reg_plot_ordinal`) |
| `var` | predictor for type = "curve", "spaghetti" and "probabilities"; variables for "partial" and coefficients for "added-variable" |
| `by` | optional factor for separate curves |
| `specs` | formula for type = "effects" |
| `intercept` | include the intercept in the forest plot |
| `exponentiate` | show exp(estimate) (odds ratios / rate ratios) in the forest plot |
| `ddf`, `vcov`, `cluster`, `level` | inference settings (see summary.regfit) |
| `scale` | "link" or "response" for curves and effects |
| `n` | number of grid points for curves |
| `data` | for type = "curve": add the data (partial residuals for gaussian models, binned observed means otherwise) |
| `…` | passed to effects() for type = "effects"; for type = "smooths": term, residuals (add partial residuals), n2, too_far, unconditional, rug, part ("cond", "zi", "disp"); for type = "derivatives": term, order, interval ("pointwise" or "simultaneous"), nsim, seed |

##### Value

a ggplot object (a list of them for diagnostics)

#### Plot marginal means, slopes and contrasts

Topics: `plot.reg_effects`

##### Description

Plot marginal means, slopes and contrasts

##### Usage

``` R
## S3 method for class 'reg_effects'
plot(x, which = c("means", "contrasts"), ...)
```

##### Arguments

|  |  |
|----|----|
| `x` | an object from effects() |
| `which` | "means" (marginal means or slopes; interaction plot for two factors) or "contrasts" (forest plot of the contrasts, with adjusted CIs) |
| `…` | unused |

#### Partial-residual and added-variable plots

Topics: `reg_plot_partial`, `reg_plot_av`

##### Description

[`reg_plot_partial()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_partial.md):
component + residual plots (as car::crPlots) for numeric predictors: the
working residual plus the centered contribution of all terms that
involve the variable (so spline and polynomial terms are shown whole),
against the variable, with the fitted component (line) and a loess
smooth of the partial residuals (dashed). For mixed models the residuals
are conditional on the random effects.
[`reg_plot_av()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_partial.md):
added-variable plots (as car::avPlots) for each coefficient of models
without random effects: the response and the coefficient’s column, each
residualized on the other columns (with the IRLS working weights for
generalized linear models); the fitted line has slope equal to the
coefficient.

##### Usage

``` R
reg_plot_partial(fit, vars = NULL, span = 0.75)

reg_plot_av(fit, vars = NULL)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model |
| `vars` | variables (partial) or coefficient names (added-variable); default all numeric ones |
| `span` | loess span |

#### Spaghetti plot of longitudinal data

Topics: `reg_plot_spaghetti`

##### Description

Each cluster’s observed trajectory over `time` (thin lines), with the
model’s population-level mean curve and confidence band over it (for a
numeric `time` that is in the model), optionally by a factor.

##### Usage

``` R
reg_plot_spaghetti(
  fit,
  time,
  group = NULL,
  by = NULL,
  max_clusters = 300,
  level = 0.95
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model with a grouping factor |
| `time` | the time (or other within-cluster) variable |
| `group` | the cluster variable (default the first grouping factor of the random effects) |
| `by` | optional factor for colours and separate mean curves |
| `max_clusters` | most trajectories drawn (evenly spaced over the clusters; all when fewer) |
| `level` | confidence level of the mean curve |

#### Stacked category probabilities

Topics: `reg_plot_ordinal`

##### Description

For ordinal (cumulative, continuation-ratio, adjacent-category) and
multinomial models: predicted category probabilities across a numeric
`var` (stacked areas) or across the levels of a factor (stacked bars),
with the other predictors at typical values; `by` adds facets.

##### Usage

``` R
reg_plot_ordinal(fit, var, by = NULL, n = 100)
```

##### Arguments

|       |                                 |
|-------|---------------------------------|
| `fit` | an ordinal or multinomial model |
| `var` | the predictor on the x axis     |
| `by`  | optional factor for facets      |
| `n`   | grid size for numeric `var`     |

#### Conditional modes of the random effects with their conditional SDs

Topics: `reg_ranef`

##### Description

Conditional modes of the random effects with their conditional SDs

##### Usage

``` R
reg_ranef(fit)
```

##### Arguments

|       |                         |
|-------|-------------------------|
| `fit` | a model fitted by reg() |

#### Fixed effects, random effects and variance components

Topics: `fixef`, `ranef`, `VarCorr`

##### Description

`fixef(fit)` returns the fixed-effect estimates, `ranef(fit)` the
predicted random effects (one matrix per grouping factor) and
`VarCorr(fit)` the estimated covariance matrices of the random effects.
For omnireg fits, `ranef(fit, condVar = TRUE)` adds to each matrix the
attribute `“postVar”`, an array of the conditional covariance matrices
of each level’s random effects given the data at the estimates (as
lme4’s `condVar`).

##### Usage

``` R
fixef(object, ...)

ranef(object, ...)

VarCorr(x, sigma = 1, ...)
```

##### Arguments

|               |                                                             |
|---------------|-------------------------------------------------------------|
| `object`, `x` | a fitted model                                              |
| `…`           | passed to methods                                           |
| `sigma`       | scale (kept for compatibility with other packages’ methods) |

### Tables and tidiers

#### Publication-ready regression tables

Topics: `reg_table`

##### Description

One model or several side by side. Each model gets an estimate column
and, as chosen, columns for the confidence (or credible) interval,
standard error, test statistic, df and p value, followed by a section of
random-effect variances, ICC, group sizes, number of observations,
R-squared and AIC (QIC for GEE; working correlation and scale for GEE).
Logit and log links are shown as odds ratios / rate ratios by default
(exponentiate = FALSE for the link scale). Inference settings (ddf,
vcov, cluster) are passed to summary(). The table renders through
kableExtra (in the viewer pane for HTML) and copies into Word or Excel
with its formatting.

##### Usage

``` R
reg_table(
  ...,
  ci = TRUE,
  se = FALSE,
  stat = FALSE,
  df = FALSE,
  p = TRUE,
  exponentiate = "auto",
  intercept = TRUE,
  random = TRUE,
  stats = c("icc", "groups", "n", "r2", "aic"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  digits = 2,
  p_digits = 3,
  labels = NULL,
  model_names = NULL,
  collapse = c("none", "ci", "se"),
  title = NULL,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `…` | fitted models (regfit) or one effects table |
| `ci`, `se`, `stat`, `df`, `p` | which columns to show for each model |
| `exponentiate` | "auto" (odds / rate ratios for logit and log links), TRUE or FALSE |
| `intercept` | show the intercept row |
| `random` | show the random-effects (or GEE working correlation) section |
| `stats` | fit statistics to show: any of "n", "groups", "icc", "r2", "aic", "loglik" |
| `ddf`, `vcov`, `cluster`, `level` | inference settings (see summary.regfit) |
| `digits` | digits for estimates |
| `p_digits` | digits for p values (smaller values print as \<0.001 for 3 digits) |
| `labels` | named character vector renaming terms (names = coefficient names) |
| `model_names` | column-group titles (default: the response of each model) |
| `collapse` | "none", "ci" (estimate and CI in one cell) or "se" (estimate and SE in one cell) |
| `title` | table caption |
| `format` | "html" (default), "latex", "markdown", "docx" (a Word file with native tables; needs `file`) or "data.frame" |
| `file` | path of the Word file for format = "docx" (see also reg_docx() for several tables and plots in one file) |

##### Details

A reg_effects, reg_means or reg_contrasts object (from effects()) is
tabulated the same way, as are ANOVA tables, effect sizes, average
marginal effects, pooled multiple-imputation results, power and
equivalence tests, and univariable screening tables (reg_univariable()).

##### Value

a kableExtra table (or a data frame with format = "data.frame")

#### Write tables and plots to a Word document

Topics: `reg_docx`

##### Description

Each argument becomes a native Word table (fitted models through
reg_table(); effects() results; ANOVA, effect-size, marginal-effect,
pooled-MI, power and univariable tables; data frames) or an image
(ggplot objects), in order, in the three-rule journal style, with
captions from the argument names. The document is written only to
`file`.

##### Usage

``` R
reg_docx(..., file, landscape = FALSE, font_size = 10, width = 6, height = 4)
```

##### Arguments

|                   |                                         |
|-------------------|-----------------------------------------|
| `…`               | objects to write; names become captions |
| `file`            | path of the .docx file to write         |
| `landscape`       | landscape pages                         |
| `font_size`       | table font size in points               |
| `width`, `height` | plot size in inches                     |

##### Value

the file path, invisibly

#### Univariable (and multivariable) regression table

Topics: `reg_univariable`

##### Description

Fits `outcome ~ predictor` (plus `adjust` covariates and `random` terms)
for each predictor in turn and tabulates each predictor’s coefficients
(factor levels against their reference level, with an overall test for
factors with several levels), sample size, estimate (odds / rate /
hazard ratios for logit, log and Cox models), CI and p value; with
`multivariable = TRUE`, the model with all predictors goes alongside.

##### Usage

``` R
reg_univariable(
  data,
  outcome,
  predictors,
  adjust = NULL,
  random = NULL,
  multivariable = FALSE,
  exponentiate = "auto",
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  digits = 2,
  p_digits = 3,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL,
  ...
)
```

##### Arguments

|  |  |
|----|----|
| `data` | data frame |
| `outcome` | the response as a string (e.g. "y", "cbind(s, f)", "Surv(time, status)") |
| `predictors` | character vector of predictors |
| `adjust` | optional covariates in every model (not tabulated) |
| `random` | optional random-effects terms as a string, e.g. "(1 \| site)" |
| `multivariable` | add the model with all predictors |
| `exponentiate` | "auto", TRUE or FALSE |
| `ddf`, `vcov`, `cluster`, `level` | inference settings |
| `digits`, `p_digits` | digits for estimates and p values |
| `format` | "html", "latex", "markdown", "docx" (with file) or "data.frame" |
| `file` | Word file for format = "docx" |
| `title` | caption |
| `…` | passed to reg() (family, weights, …) |

#### Descriptive table of characteristics by group (“Table 1”)

Topics: `reg_table1`

##### Description

One row per continuous variable (mean (SD), or median \[Q1, Q3\] for the
variables in `nonnormal`) and one row per level of each categorical
variable (n (%), percentages of the non-missing values), for all rows
and for each group of `by`, with a row of missing counts where a
variable has missing values. With `test = TRUE` each variable gets a p
value for the difference between groups: Welch’s t test or Welch’s
one-way ANOVA for means, the Wilcoxon rank-sum or Kruskal-Wallis test
for medians, and the chi-square test (Fisher’s exact test when an
expected count is below 5) for categorical variables; no test is
suppressed for small groups. `smd = TRUE` adds the standardized mean
difference (the mean of the pairwise ones for more than two groups; Yang
and Dalton’s for categorical variables). With `weights` (e.g. inverse
probability weights) the summaries and SMDs are weighted and no tests
are given, the table then showing balance.

##### Usage

``` R
reg_table1(
  data,
  by = NULL,
  vars = NULL,
  labels = NULL,
  nonnormal = NULL,
  categorical = NULL,
  weights = NULL,
  overall = TRUE,
  test = TRUE,
  smd = TRUE,
  missing = c("ifany", "always", "no"),
  digits = 1,
  pct_digits = 1,
  p_digits = 3,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `data` | data frame |
| `by` | optional grouping variable (name) |
| `vars` | variables to describe (default: all other columns) |
| `labels` | optional named character vector of display labels |
| `nonnormal` | continuous variables summarized by median \[Q1, Q3\] (TRUE for all) |
| `categorical` | numeric variables to treat as categorical |
| `weights` | optional name of a column of non-negative weights |
| `overall` | include the column of all rows |
| `test` | p values for differences between groups |
| `smd` | standardized mean differences |
| `missing` | "ifany" (a missing row where there are missing values), "always" or "no" |
| `digits` | decimals of means, SDs and quantiles; `pct_digits` of percentages; `p_digits` of p values |
| `pct_digits`, `p_digits` | see digits |
| `format` | "html", "latex", "markdown", "docx" (with file) or "data.frame" |
| `file` | Word file for format = "docx" |
| `title` | caption |

#### Treatment effect by subgroup, with interaction tests and a forest plot

Topics: `reg_subgroups`

##### Description

For each subgroup variable, refits the model with the
treatment-by-subgroup interaction (and the subgroup’s main effect when
the model lacks it), and reports the treatment effect within each
subgroup level (odds, rate or hazard ratios for logit, log and Cox
models) with its confidence interval, the subgroup sizes (and events for
binary and survival outcomes), and the Wald test of the interaction; the
effect in the model as given heads the table.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
forest plot.

##### Usage

``` R
reg_subgroups(
  fit,
  treatment,
  subgroups,
  level = 0.95,
  exponentiate = "auto",
  labels = NULL,
  digits = 2,
  p_digits = 3,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a fitted model containing the treatment as a main effect |
| `treatment` | name of a two-level treatment variable (factor, character, logical or 0/1) |
| `subgroups` | names of categorical subgroup variables |
| `level` | confidence level |
| `exponentiate` | "auto" (ratios for logit, log and Cox models), TRUE or FALSE |
| `labels` | optional named vector of display labels of the subgroup variables |
| `digits`, `p_digits` | digits of estimates and p values |
| `format`, `file`, `title` | as reg_table1() |

#### Tidy coefficient table

Topics: `reg_tidy`

##### Description

Tidy coefficient table

##### Usage

``` R
reg_tidy(fit, effects = c("fixed", "random", "all"), ...)
```

##### Arguments

|           |                                                |
|-----------|------------------------------------------------|
| `fit`     | a model fitted by reg()                        |
| `effects` | "fixed", "random" or "all"                     |
| `…`       | passed to summary(): ddf, vcov, cluster, level |

#### Tidy a fitted model

Topics: `tidy.regfit`, `tidy.reg_effects`, `tidy.reg_anova`,
`tidy.reg_mfx`, `tidy.reg_mi`

##### Description

One row per coefficient (`effects = “fixed”`), variance parameter
(`“ran_pars”`: sd\_\_, cor\_\_ terms and the residual SD, as
broom.mixed), or random-effect prediction (`“ran_vals”`, with
conditional SDs).

##### Usage

``` R
## S3 method for class 'regfit'
tidy(
  x,
  effects = c("fixed", "ran_pars"),
  conf.int = TRUE,
  conf.level = 0.95,
  exponentiate = FALSE,
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  ...
)

tidy.reg_effects(x, ...)

tidy.reg_anova(x, ...)

tidy.reg_mfx(x, ...)

tidy.reg_mi(x, ...)
```

##### Arguments

|  |  |
|----|----|
| `x` | a fitted model |
| `effects` | any of "fixed", "ran_pars", "ran_vals" |
| `conf.int`, `conf.level` | include confidence intervals and their level |
| `exponentiate` | exponentiate fixed effects and their CIs (the SE becomes the delta-method SE of the exponentiated estimate, exp(b) SE(b), as broom.mixed; broom’s glm tidier leaves it on the link scale) |
| `ddf`, `vcov`, `cluster` | as summary() |
| `…` | unused |

#### Glance at a fitted model

Topics: `glance.regfit`

##### Description

One row of model statistics: nobs, sigma, logLik, AIC, BIC, deviance,
df.residual; for linear models also r.squared, adj.r.squared and the
overall F test; for mixed models the marginal and conditional R2.

##### Usage

``` R
## S3 method for class 'regfit'
glance(x, ...)
```

##### Arguments

|     |                |
|-----|----------------|
| `x` | a fitted model |
| `…` | unused         |

#### Augment data with fitted values and residuals

Topics: `augment.regfit`

##### Description

The model frame (or `newdata`) with .fitted (response scale), .resid
(response residuals), and for linear and generalized linear models
without random effects .hat, .cooksd and .std.resid; for mixed models
.fixed, the population-level fitted value.

##### Usage

``` R
## S3 method for class 'regfit'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "link"),
  ...
)
```

##### Arguments

|                |                                                       |
|----------------|-------------------------------------------------------|
| `x`            | a fitted model                                        |
| `data`         | data to add the columns to (default the fitting data) |
| `newdata`      | new data to predict for (no residuals)                |
| `type.predict` | "response" or "link"                                  |
| `…`            | unused                                                |

### Bayesian fits

#### Priors for Bayesian fits

Topics: `reg_prior`

##### Description

Each argument is a prior written as a string. Fixed effects ("b", and
"intercept" for the intercept if given separately) take "flat",
"normal(mean, sd)", "student_t(df, location, scale)" or
"cauchy(location, scale)"; b can also be a named list giving priors per
coefficient, with ".default" for the rest. Random-effect SDs ("sd") and
the residual SD ("sigma") take "uniform" (flat on (0, Inf)),
"half_normal(scale)", "half_t(df, scale)", "half_cauchy(scale)" or
"exponential(rate)"; the half-distributions also accept a leading 0
location (half_cauchy(0, 2.5)), and normal(0, s), student_t(df, 0, s) or
cauchy(0, s) given for an SD mean their half versions. Correlation
matrices ("cor") take "lkj(eta)". Extra family parameters ("extra": log
dispersion, zero-inflation coefficients, ordinal threshold parameters)
take "flat" or "normal(mean, sd)" on the scale the model estimates them.

##### Usage

``` R
reg_prior(
  b = "flat",
  intercept = NULL,
  sd = "uniform",
  sigma = "uniform",
  cor = "lkj(1)",
  extra = "flat"
)
```

##### Arguments

|                                                 |                           |
|-------------------------------------------------|---------------------------|
| `b`, `intercept`, `sd`, `sigma`, `cor`, `extra` | prior strings (see above) |

##### Value

a reg_prior object

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

#### Bayesian refit by NUTS for Cox, multinomial, quantile and nonlinear models

Topics: `reg_bayes`

##### Description

Samples the posterior of a fitted Cox model (with random effects /
frailties), multinomial or adjacent-category model (with random
effects), quantile regression or quantile mixed model (asymmetric
Laplace working likelihood; Yu and Moyeed 2001; its posterior SDs are
not calibrated for the quantile, use the likelihood fit’s sandwich or
bootstrap for that), or nonlinear (mixed) model from
[`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md).
`reg(…, method = “bayes”)` calls this for the first three. Random
effects are sampled non-centred, with SD and LKJ correlation priors from
`prior`.

##### Usage

``` R
reg_bayes(
  fit,
  prior = reg_prior(),
  chains = 4,
  iter = 2000,
  warmup = floor(iter/2),
  adapt_delta = 0.8,
  max_treedepth = 10,
  seed = NULL,
  dense_max = 40,
  .setup = FALSE
)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a likelihood fit of one of these types |
| `prior` | [`reg_prior()`](https://nateoconnellphd.github.io/omnireg/reference/reg_prior.md): `b` and `intercept` for the coefficients, `sd` for random-effect SDs, `cor` (lkj) for their correlations, `sigma` for the AL scale or the nonlinear model’s residual SD |
| `chains`, `iter`, `warmup`, `adapt_delta`, `max_treedepth`, `seed` | sampler settings (`iter` includes warmup) |
| `dense_max` | largest dimension for a dense metric |
| `.setup` | internal: return the log posterior and initial values instead of sampling |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

#### Posterior draws

Topics: `reg_draws`

##### Description

Posterior draws

##### Usage

``` R
reg_draws(fit, pars = NULL, format = c("matrix", "array"))
```

##### Arguments

|  |  |
|----|----|
| `fit` | a Bayesian fit from reg(…, method = "bayes") |
| `pars` | optional parameter names (default all) |
| `format` | "matrix" (draws by parameters, chains stacked) or "array" (iterations x chains x parameters) |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

#### Sampler plots for Bayesian fits

Topics: `reg_mcmc_plot`

##### Description

Sampler plots for Bayesian fits

##### Usage

``` R
reg_mcmc_plot(fit, type = c("trace", "rank", "density"), pars = NULL)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a Bayesian fit |
| `type` | "trace", "rank" (rank histograms by chain) or "density" |
| `pars` | parameter names (default: all fixed effects and variance parameters, up to 12) |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

#### Bayesian R2

Topics: `reg_bayes_r2`

##### Description

Gelman, Goodrich, Gabry and Vehtari (2019): per draw, the variance of
the predicted means over the sum of that variance and the expected
residual variance; summarized by its posterior mean and interval.

##### Usage

``` R
reg_bayes_r2(fit, re_form = TRUE)
```

##### Arguments

|  |  |
|----|----|
| `fit` | a Bayesian fit |
| `re_form` | include the random effects (TRUE, conditional R2) or not (marginal) |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

#### Leave-one-out cross-validation and WAIC for Bayesian fits

Topics: `reg_loo`, `reg_waic`

##### Description

Pareto-smoothed importance-sampling LOO (PSIS-LOO; Vehtari, Gelman and
Gabry 2017; Vehtari et al. 2024) from the pointwise log-likelihood
conditional on the random effects, computed in C++ (one thread per block
of observations): elpd_loo, p_loo and looic with their standard errors,
and per observation the elpd, its Monte Carlo SE, the Pareto k
diagnostic, the effective sample size and the relative efficiency of the
draws.
[`reg_waic()`](https://nateoconnellphd.github.io/omnireg/reference/reg_loo.md)
gives the widely applicable information criterion.

##### Usage

``` R
reg_loo(fit)

reg_waic(fit)
```

##### Arguments

|       |                |
|-------|----------------|
| `fit` | a Bayesian fit |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

#### Pointwise log-likelihood of a Bayesian fit

Topics: `reg_loglik_draws`

##### Description

Draws x observations matrix of log p(y_i \| parameters), conditional on
the random effects (each draw’s own), for loo / WAIC. Gaussian,
binomial, Poisson, negative binomial (NB2), Gamma and beta models.

##### Usage

``` R
reg_loglik_draws(fit)
```

##### Arguments

|       |                                   |
|-------|-----------------------------------|
| `fit` | a Bayesian fit (method = "bayes") |

##### Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

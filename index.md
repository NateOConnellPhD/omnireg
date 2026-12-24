# omnireg 1.0.0

[![R-CMD-check](https://github.com/NateOConnellPhD/omnireg/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NateOConnellPhD/omnireg/actions/workflows/R-CMD-check.yaml)

**Disclosure.** The code in this package was largely written by Claude
(Anthropic) at my direction, particularly including the C++ engine. The
methods are implemented from their published descriptions in the
literature. Established R packages that implement the same methods serve
as benchmarks, not sources. Before release the R code was screened for
overlap with those packages’ sources, and the pieces that followed
another package’s implementation were rewritten from the papers. Every
result is benchmarked against the established, validated R package that
implements the same method (lme4, glmmTMB, mgcv, nlme, lmerTest,
pbkrtest, emmeans, ordinal, gee, geepack, sandwich, GLMMadaptive, MASS,
survival, coxme, mmrm, quantreg, nnet, VGAM, car, DHARMa, rms, loo,
marginaleffects, mice, effectsize, broom, cmprsk, riskRegression,
flexsurv, icenReg, robustbase, survey, WeightIt, mediation, JMbayes2,
glmnet, ncvreg, grpreg and others), most to a tolerance of 1e-5 or
tighter. The [Validation](#validation) section lists each comparison and
its tolerance, and the test suite checks them.

Regression in one package, with or without random effects: likelihood
fits (ML, REML, Laplace, quadrature), generalized estimating equations,
and Bayesian fits of the same likelihoods; survival, multinomial,
quantile (with random effects), nonlinear, robust, survey-weighted,
joint longitudinal-survival, multi-response and repeated-measures (MMRM)
models; penalized regression (lasso to group penalties, with the penalty
chosen by my cross-validation procedure); causal estimands (IPW, AIPW,
mediation); and the work after the fit: diagnostics, contrasts, marginal
effects, effect sizes, power, multiple-imputation pooling, plots and
journal tables in HTML, LaTeX or Word. A C++ engine fits the models 8 to
50 times faster than lme4, glmer and glmmTMB on the benchmark suite
below, and covers glmmTMB’s families, zero and dispersion models and
covariance structures. The expensive post-fit computations (CR2,
Kenward-Roger, the Satterthwaite Jacobian) and the GEE and MCMC samplers
are in C++ as well; profile intervals and the bootstrap drive the engine
from R.

``` r

library(omnireg)
fit <- reg(Reaction ~ Days + (Days | Subject), sleepstudy)
summary(fit)                              # Satterthwaite df by default; ddf = "KR", "between-within", ...
fit2 <- reg(y ~ cond * group + x + (1 | subj), d)
anova(fit2)                               # Type III F tests
e <- effects(fit2, ~ cond * group)        # cell means, simple effects both ways, interaction contrasts
plot(e)                                   # interaction plot (ggplot2)
reg_table(fit, fit2)                      # publication table, both models side by side
gee <- reg(resp ~ age * smoke, ohio, family = binomial(), id = id, corstr = "exchangeable", waves = age)
bay <- reg(Reaction ~ Days + (Days | Subject), sleepstudy, method = "bayes")    # NUTS, 4 chains
hur <- reg(count ~ x + (1 | site), d, family = truncated_nbinom2(), ziformula = ~ x + (1 | site))   # hurdle NB
d$pos <- numFactor(d$lon, d$lat)
sp <- reg(y ~ x + exp(0 + pos | region), d, family = poisson())                    # spatial field
cx <- reg(Surv(time, status) ~ age + sex + (1 | site), d)                           # Cox model with a frailty
mm <- reg(FEV1 ~ ARMCD * AVISIT, fev_data, correlation = us(AVISIT | USUBJID))      # MMRM
reg_avg_comparisons(glmfit, variables = "trt", comparison = "ratio")                # g-computation risk ratio
reg_check(fit)                                                                      # one-page diagnostics
reg_docx(`Table 1` = fit, `Table 2` = anova(fit2), `Figure 1` = plot(e), file = "tables.docx")
reg_surv_ate(cx, treatment = "sex", times = 365, tau = 500)                        # standardized survival and RMST
reg(y ~ a, d, causal = reg_causalspec(a ~ x1 + x2, estimand = "ATT"))              # IPW, SEs include the PS model
reg_mediate(reg(m ~ a + x, d), reg(y ~ a * m + x, d, family = binomial()), "a")     # natural direct / indirect effects
qm <- reg(y ~ x + (1 | g), d, family = quantile_family(0.9))                           # quantile mixed model
jm <- reg(marker ~ time + (time | id), long, joint = reg_jmspec(Surv(T, event) ~ trt, surv_data, id = "id", time = "time"))
```

## Installation

From GitHub (the package compiles C++, so it needs Rtools on Windows or
the Xcode command-line tools on macOS):

``` r

# install.packages("remotes")
remotes::install_github("NateOConnellPhD/omnireg")
remotes::install_github("NateOConnellPhD/omnireg", build_vignettes = TRUE)   # with the vignettes
```

Reference pages and articles:
<https://nateoconnellphd.github.io/omnireg/>. Bugs and requests:
<https://github.com/NateOConnellPhD/omnireg/issues>; how to contribute:
`.github/CONTRIBUTING.md`. To cite the package, `citation("omnireg")`.

## Models

`reg(formula, data, family, ...)` fits all of them. Every argument given
to [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
acts on the fit: one the chosen kind of model cannot use (a
`correlation` with GEE, `REML` with a Cox model, `prior` without
`method = "bayes"`) is an error, not silently dropped; arguments at
their default values and settings of the computation (`start`,
`control`) are accepted.

|  |  |
|----|----|
| Families | gaussian (REML/ML; also log and inverse links), binomial (logit, probit, cloglog, log; 0/1, factor, [`cbind()`](https://rdrr.io/r/base/cbind.html), or proportion with weights), poisson (log, identity, sqrt), Gamma (log, inverse, identity), [`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`nbinom1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`nbinom12()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`genpois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`compois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md) (Conway-Maxwell-Poisson), [`bell()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`betabinomial()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`beta_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`ordbeta()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md) (ordered beta), [`t_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`lognormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`skewnormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`tweedie()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`truncated_poisson()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`truncated_nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`truncated_nbinom1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`truncated_genpois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), [`truncated_compois()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md), `cumulative(link, nominal = ~ x, scale = ~ z)` (ordinal: proportional odds, probit/cloglog, with partial proportional odds and scale effects), `cratio(link)` (continuation ratio), `acat(parallel)` (adjacent categories), `multinomial(ref)` (baseline-category logit; VGAM’s [`multinomial()`](https://nateoconnellphd.github.io/omnireg/reference/multinomial.md) and [`acat()`](https://nateoconnellphd.github.io/omnireg/reference/acat.md) are accepted too), `aft(dist)` (accelerated failure time: Weibull, exponential, lognormal, log-logistic, gaussian, logistic), `tobit(left, right)`, `quantile_family(tau)`. See [`?reg_families`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md) |
| Survival | `Surv(time, status)`, `Surv(start, stop, status)` (counting process) and `Surv(..., type = "interval2")` responses. Cox models (the default family for a [`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md) response; `cox(ties = "efron" / "breslow")`) with `strata()`, `cluster()` and random effects (log-normal frailties, random slopes, nested terms; integrated partial likelihood as coxme) or a shared gamma frailty (`cox(frailty = "gamma")`, as coxph); Fine-Gray competing risks with `fine_gray(cause)`; AFT and Tobit models with right, left and interval censoring and random effects. See [Survival models](#survival-models) |
| Repeated measures (MMRM) | `correlation = us(visit \| subject)`, [`toep()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`toeph()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`csh()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`ar1h()`](https://nateoconnellphd.github.io/omnireg/reference/us.md): residual covariance over visits, as the mmrm package and SAS’s REPEATED statement; Satterthwaite (default) or Kenward-Roger df, with `ddf = "KR-observed"` for mmrm’s `"Kenward-Roger-Linear"` |
| Quantile regression | `family = quantile_family(tau)`: Frisch-Newton interior point (Koenker), purified to the exact LP vertex; SEs `vcov = "nid"` (default), `"iid"`, `"ker"`, `"boot"` (cluster bootstrap with `cluster =`); [`reg_quantiles()`](https://nateoconnellphd.github.io/omnireg/reference/reg_quantiles.md) fits a grid of quantiles and plots the coefficient paths. With a random-effects term it is a linear quantile mixed model (asymmetric Laplace errors, Gaussian random effects, as lqmm): one random effect per group has an exact marginal likelihood, several use an adaptive Gauss-Hermite rule in the effects other than the intercept, which is still integrated exactly; SEs `vcov = "sandwich"` (cluster sandwich, default), `"model"` or `"boot"` |
| Robust regression | `family = robust("MM")` (MM-estimator: fast-S start, bisquare, 95% efficiency, Croux–Dhaene–Hoorelbeke covariance) or `robust("M", psi = "huber" / "bisquare" / "hampel")` (IRLS with MAD scale); with `family = binomial()` or [`poisson()`](https://rdrr.io/r/stats/family.html) inside, the Cantoni–Ronchetti robust quasi-likelihood. With random effects, a robust linear mixed model by Koller’s (2016) design-adaptive scale equations (DAS-tau): Huberized Henderson equations for the fixed and random effects, design-adaptive scale equations for the residual SD and each variance component, for scalar, [`diag()`](https://rdrr.io/r/base/diag.html) and `homdiag()` terms on crossed or nested factors |
| Survey designs | `reg(..., design = svy_design(ids = ~ psu, strata = ~ s, weights = ~ w, fpc = ~ N))` for linear models and GLMs: Taylor-linearization covariance with multistage designs, finite-population corrections, lonely-PSU options and domain estimation (`subset`), with design df (survey’s `svyglm`). Two-level mixed models (Gaussian, binomial, Poisson) by multilevel pseudo-likelihood with `weights = ~ cluster_weight + unit_weight` and the design-based sandwich (Pfeffermann et al. 1998; Rabe-Hesketh & Skrondal 2006) |
| Multi-response mixed models | `reg(list(y1 ~ x, y2 ~ x + z), data, multi = reg_mvspec(~ 1 \| id))` (or [`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md)): Gaussian outcomes with their own fixed effects, random effects correlated across outcomes and an unstructured residual covariance across outcomes within a row |
| Nonlinear mixed models | `reg(model, data, nonlinear = reg_nlspec(fixed, random, start))` (or [`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)): Lindstrom-Bates (nlme’s algorithm) with `us` or `diag` random effects, ML or REML; without `random`, Gauss-Newton nonlinear least squares |
| Random effects | lme4 syntax: `(1 \| g)`, `(1 + x \| g)`, `(x \|\| g)`, nested `(1 \| a/b)`, crossed terms, any number of terms |
| Covariance structures | wrap a term: [`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md) (default), [`diag()`](https://rdrr.io/r/base/diag.html), `homdiag()`, [`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), `homcs()`, [`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), `hetar1()`, [`toep()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), `homtoep()`, `propto(term, K)`, reduced rank `rr(0 + trait \| id, d = 2)`, and spatial or continuous-time [`exp()`](https://rdrr.io/r/base/Log.html), `gau()`, `mat()` (Matern, smoothness estimated) and `ou()` over a [`numFactor()`](https://nateoconnellphd.github.io/omnireg/reference/numFactor.md) of positions, e.g. `exp(0 + pos \| g)`; or a custom structure through `cov = list(g = reg_cov(fun, start, lower, upper))` |
| Residual structures (gaussian) | omnireg’s own constructors, no nlme needed: `correlation = car1(t \| id)` (continuous-time AR(1)), `arma(t \| id, p, q)`, `symm(t \| id)`, spatial `sp_exp(x + y \| g, nugget = TRUE)`, [`sp_gau()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), [`sp_lin()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), [`sp_ratio()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), [`sp_sph()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md), and the MMRM structures above; `weights = var_ident(g)`, `var_power(v)`, `var_exp(v)`, `var_constpower(v)`, `var_fixed(v)`, `var_comb(...)`. nlme’s `corStruct`/`varFunc` objects are accepted too |
| No random effects | linear models, GLS with the structures above, GLMs, ordinal and beta regression go through the same engine and methods |
| Splines and smooths | [`ns()`](https://rdrr.io/r/splines/ns.html), [`bs()`](https://rdrr.io/r/splines/bs.html), [`poly()`](https://rdrr.io/r/stats/poly.html), [`rcs()`](https://nateoconnellphd.github.io/omnireg/reference/rcs.md) (restricted cubic, Harrell’s parameterization) as fixed terms; penalized smooths `s()`, `te()`, `ti()`, `t2()` with omnireg’s own bases (thin plate, Duchon, cubic, cyclic, P-spline, B-spline, adaptive, Gaussian process, sphere, random effect, factor-smooth, Markov random field), in the mean, zero-inflation and dispersion models. See [Generalized additive models](#generalized-additive-models) |
| Zero-inflation, hurdles and dispersion | `ziformula` (logit model for structural zeros with count families and [`betabinomial()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md); with a truncated family, [`Gamma()`](https://rdrr.io/r/stats/family.html) or [`lognormal()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md) it is a hurdle model) and `dispformula` (log model for the family’s dispersion, gaussian included). Both take fixed effects and random effects, e.g. `ziformula = ~ x + (1 \| site)`, as in glmmTMB |
| REML | profiled REML for linear mixed models (the default there); `REML = TRUE` for any other family integrates the fixed effects out with the random effects in the Laplace approximation, as glmmTMB’s REML |
| Fixed and tied parameters | `map = list(beta = c(1, NA, 2, 2), cov = ..., zi = ..., disp = ..., family = ...)`: NA fixes a parameter at its value in `start`, equal values tie parameters (as glmmTMB’s map) |
| Other | prior weights, offsets (formula or argument); `nAGQ > 1` adaptive Gauss-Hermite quadrature for random effects on one grouping factor (any number of terms and columns, in the mean, zero and dispersion parts) or on nested factors (school/class/pupil, integrated level by level); `penalty = "firth"` for binomial and Poisson models, with or without random effects; `pql = TRUE` penalized quasi-likelihood for binomial and Poisson models |

## Generalized additive models

Smooth terms are penalized bases fitted as penalized random effects, so
they combine with everything else in
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md):
random effects, any family, zero and dispersion models. The bases are
omnireg’s own code, written from the papers that define them, with
mgcv’s conventions (knot placement, orders, penalty scaling,
constraints), so a model has the same function space and penalties as
the corresponding mgcv model.

``` r

fit <- reg(y ~ s(x) + te(lon, lat) + (1 | site), d, family = poisson(), REML = TRUE)
summary(fit)                               # edf, Ref.df and Wood (2013) tests, as summary.gam
plot(fit, type = "smooths", residuals = TRUE)
plot(fit, type = "derivatives", term = "s(x)", interval = "simultaneous")
reg_kcheck(fit); reg_concurvity(fit)
```

- **Terms:** `s()` with the bases `bs = "tp"` (thin plate regression
  spline, the default; Wood 2003), `"ts"` (with a shrinkage penalty on
  its null space), `"ds"` (Duchon spline), `"cr"`, `"cs"`, `"cc"` (cubic
  and cyclic cubic regression splines), `"ps"`, `"cp"` (P-splines,
  cyclic), `"bs"` (B-splines with derivative penalties), `"ad"`
  (adaptive smoothing), `"gp"` (Gaussian process, Kammann and Wand
  2003), `"sos"` (splines on the sphere), `"re"` (simple random
  effects), `"fs"` and `"sz"` (factor-smooth interactions) and `"mrf"`
  (Markov random fields); `s(x, by = f)` and `s(x, by = w)`; the tensor
  products `te()`, `ti()` and `t2()`. A term with several penalties
  (`te()`, `ti()`, `fs`, `ad`) is one random block whose precision is a
  weighted sum of its penalty matrices, one smoothing parameter each.
  Nested terms (`s(x) + te(x, z)`) get identifiability side constraints
  (aliased columns judged with the penalties, as mgcv). Not available:
  soap film smooths, linked smoothing parameters (`id =`) and fixed ones
  (`sp =`), which are errors rather than silently ignored.
- **Smoothing parameters:** REML (the default for gaussian fits;
  `REML = TRUE` for other families, which gives mgcv’s `method = "REML"`
  Laplace criterion) or ML. `select = TRUE` adds a penalty on each
  smooth’s null space so whole terms can be shrunk out, as mgcv’s
  `select = TRUE`. For binomial and Poisson models the Laplace fit
  starts from a penalized quasi-likelihood fit, which cuts its
  iterations by a factor of 2 to 4.
- **PQL:** `pql = TRUE` fits binomial and Poisson models by penalized
  quasi-likelihood (performance iteration, as `bam` and
  [`MASS::glmmPQL`](https://rdrr.io/pkg/MASS/man/glmmPQL.html)): each
  step fits the weighted gaussian working model by REML or ML with the
  scale held at 1. It is several times faster than the Laplace fit for
  large data; its estimates can be biased for binary responses with
  large variance components. All methods work on the result.
- **Smooths in other parts:** `ziformula = ~ s(z)` and
  `dispformula = ~ s(z)` (with or without random effects there), as
  glmmTMB.
- **Summary:** [`summary()`](https://rdrr.io/r/base/summary.html) lists
  each smooth’s effective degrees of freedom and Wood’s (2013) test of
  the whole term (null space included): an F test with the residual df
  for gaussian fits, chi-square otherwise, and the random-effects form
  of the test for fully penalized terms (`select = TRUE`, shrinkage
  bases), as `summary.gam`. `reg_smooths(fit, part = "zi")` gives the
  table for the zero or dispersion model.
- **Smooths on a grid:**
  [`reg_smooth_estimates()`](https://nateoconnellphd.github.io/omnireg/reference/reg_smooth_estimates.md)
  returns each smooth’s partial effect with pointwise intervals;
  [`reg_derivatives()`](https://nateoconnellphd.github.io/omnireg/reference/reg_derivatives.md)
  gives first or second derivatives with pointwise or simultaneous
  intervals. `plot(fit, type = "smooths")` draws them (filled contours
  for two-variable smooths; `part = "zi"` for the zero model);
  `plot(fit, type = "derivatives")` draws the derivatives.
- **Covariance:** `reg_vcov_smooth(fit)` is the Bayesian covariance of
  the fixed effects and smooth coefficients (mgcv’s Vp);
  `unconditional = TRUE` adds the correction for smoothing-parameter
  uncertainty of Wood, Pya and Säfken (2016) (mgcv’s Vc), also through
  `predict(..., se.fit = TRUE, unconditional = TRUE)`. It works for REML
  and ML fits of every family. Other random terms count their variance
  parameters as smoothing parameters: log precisions for scalar and
  diagonal terms, the structure’s own parameters otherwise.
- **Thin plate parametrization:** thin plate bases span the same space
  with the same penalty as mgcv’s, but their eigenvectors’ signs are
  arbitrary, so the coefficients, the penalty’s scale factor (and with
  it the smoothing parameter’s scale) and the parametrization-dependent
  second-order term of the corrected covariance can differ slightly from
  mgcv’s; fits, criteria, edf and p-values do not.
- **Checks:**
  [`reg_kcheck()`](https://nateoconnellphd.github.io/omnireg/reference/reg_kcheck.md)
  (basis dimension, k-index with permutation p-values, as `k.check`) and
  [`reg_concurvity()`](https://nateoconnellphd.github.io/omnireg/reference/reg_concurvity.md)
  (worst, observed and estimated concurvity, overall or pairwise, as
  `concurvity`).
- **Large data:** `discrete = TRUE` rounds each smooth’s covariates to a
  grid (1,000 values for one-variable smooths, 200 per axis for two),
  builds the basis on the distinct rows only, and forms the
  cross-products over them, as mgcv’s `bam(discrete = TRUE)`. Smooths in
  the zero and dispersion models are binned too. The fitted values and
  smoothing parameters are those of the fit to the rounded covariates.
  The REML criterion can differ from that fit by a constant, because the
  smooth’s unpenalized columns may come in a different parametrization;
  the ML likelihood does not.

## Survival models

``` r

fit <- reg(Surv(time, status) ~ age + sex + strata(inst), lung)          # Cox, Efron ties
fit <- reg(Surv(time, status) ~ age + sex + (1 | inst), lung)            # shared frailty (coxme's model)
gfr <- reg(Surv(time, status) ~ age + sex + (1 | id), kidney, family = cox(frailty = "gamma"))   # gamma frailty
fg  <- reg(Surv(ftime, fstatus) ~ x, d, family = fine_gray(cause = 1))   # subdistribution hazards
fge <- reg(Surv(entry, ftime, fstatus) ~ x, d, family = fine_gray(cause = 1))   # with delayed entry (Geskus)
wb  <- reg(Surv(time, status) ~ age + (1 | inst), lung, family = aft("weibull"))
tb  <- reg(durable ~ age + quantity, tobin, family = tobit(left = 0))
cu  <- reg(Surv(time, status) ~ age, d, family = cure("weibull", cure = ~ stage))   # mixture cure model
rs  <- reg(Surv(time, status) ~ stage, d, family = flexsurv_rp(k = 3, bhazard = ~ exphaz))   # excess hazard
reg_zph(fit); residuals(fit, "schoenfeld"); reg_survfit(fit, newdata); plot(fit, "survival", by = "sex")
reg_surv_ate(wb, "sex", times = 365, tau = 730)                       # standardized survival and RMST
reg_rmst(Surv(time, status) ~ arm, d, tau = 365, cluster = "site")    # clustered RMST

# Markov multi-state models (illness-death)
tr  <- reg_transmat("illness-death")
ms  <- reg_expand_covs(reg_msprep(d, tr, time = c(NA, "rel_t", "death_t"), status = c(NA, "rel", "death"), keep = "age"), "age")
mfit <- reg(Surv(Tstart, Tstop, status) ~ age.1 + age.2 + age.3 + strata(trans), ms)
pt  <- reg_probtrans(reg_msfit(mfit, newdata = profile, trans = tr)); plot(pt); reg_elos(pt, tau = 1000)
```

- **Cox:** the partial likelihood in C++ (Breslow, Efron or exact ties,
  strata, counting-process data, weights, offsets, time-transformed
  covariates through `tt()`) with its exact information matrix;
  `cluster()` gives the robust (Lin-Wei) covariance. Concordance
  (Harrell’s C, counting-process data included), likelihood-ratio, Wald
  and score tests.
- **Random effects:** any lme4-style terms. The integrated partial
  likelihood comes from a Laplace step in the random effects (as coxme),
  maximized over the variance parameters with the fixed effects at the
  joint mode.
- **Marginal survival from frailty models:**
  `reg_survfit(fit, newdata, marginal = TRUE)` and `reg_rmst(fit, ...)`
  give population-averaged survival curves and RMST for random-intercept
  and gamma frailty Cox models, with SEs that include the frailty
  variance’s uncertainty.
- **Gamma frailty:** `cox(frailty = "gamma")` with a random intercept is
  coxph’s shared gamma frailty. The penalized partial likelihood is
  maximized by Newton steps that each take one pass over the data (the
  frailty block as its diagonal less one rank-one term per stratum,
  solved by the Schur complement and the Woodbury identity), and the
  variance is the root of the profile score of the integrated
  likelihood. SEs come from the exact penalized information; `theta =`
  fixes the variance.
- **After the fit:** residuals (martingale, deviance, score, Schoenfeld,
  scaled Schoenfeld, dfbeta, dfbetas);
  [`reg_zph()`](https://nateoconnellphd.github.io/omnireg/reference/reg_zph.md)
  (the Grambsch-Therneau test with the full information matrix, as
  `cox.zph`); [`predict()`](https://rdrr.io/r/stats/predict.html)
  (linear predictor, risk, expected events, survival);
  [`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)
  (survival curves with pointwise CIs for new data);
  `plot(fit, "survival", by =)` (model curves with Kaplan-Meier
  overlays).
- **Competing risks:** `fine_gray(cause)` fits the subdistribution
  hazards model as a Cox model in which each competing-cause subject has
  one extra row whose weight the engine scales by the censoring
  distribution at each event time (no expansion over censoring times),
  with delayed entry (Geskus weights), strata, case weights and random
  effects. With interval-censored data,
  `fine_gray(cause, event = ~ type)` and a
  `Surv(left, right, type = "interval2")` response fit proportional
  subdistribution hazards for all causes jointly by nonparametric
  maximum likelihood (Mao, Lin and Zeng 2017), with profile-likelihood
  standard errors and
  [`predict()`](https://rdrr.io/r/stats/predict.html) for cumulative
  incidences; with one cause it is
  [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md)’s
  NPMLE.
- **Joint and nested frailty:**
  `reg_joint_frailty(Surv(start, stop, event) ~ x, data, terminal = ~ z, id, death)`
  fits the joint gamma frailty model for recurrent events and a terminal
  event (Rondeau et al. 2007), with nonparametric baselines and the
  frailty’s effect on the terminal hazard (gamma) estimated;
  `cox(frailty = "gamma")` with `(1 | a/b)` fits nested gamma frailties.
  Both maximize the marginal likelihood with the baselines profiled out
  (SQUAREM inside, Newton outside) and give profile-likelihood standard
  errors.
- **Parametric models:**
  [`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md)
  and
  [`tobit()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md)
  are families of the main engine, so random effects (Laplace or AGQ),
  dispersion models and every method work; right, left and interval
  censoring through
  [`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md),
  and left truncation (`Surv(start, stop, event)` or `aft(entry = )`).
  `flexsurv_rp(k, scale = "hazard" / "odds" / "normal")` fits
  Royston-Parmar spline models (delayed entry allowed), `pw_exp(cuts)`
  piecewise-exponential models and
  `psurv("gengamma" / "genf" / "gompertz")` the generalized gamma,
  generalized F and Gompertz models.
- **Other partial likelihoods:**
  [`clogistic()`](https://nateoconnellphd.github.io/omnireg/reference/clogistic.md)
  (conditional logistic regression for matched sets, exact, Efron or
  Breslow) and
  [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md):
  the semiparametric Cox model for any mix of exact, left-, right- and
  interval-censored times, with left truncation, strata, weights,
  offsets and a normal random intercept, its nonparametric baseline
  fitted by a constrained Newton method; profile-likelihood or bootstrap
  SEs.
- **Restricted mean and pseudo-observation regression:** `rmst(tau)`
  models E\[min(T, tau) \| x\] directly (Tian, Zhao and Wei 2014;
  censoring weights, SEs that account for them);
  `pseudo_obs("survival", times)` and `pseudo_obs("rmst", tau)` fit
  jackknife pseudo-observations by GEE (Andersen, Hansen and Klein
  2004), and `pseudo_obs("cif", times, cause =)` and
  `pseudo_obs("rmtl", tau, cause =)` do the same for the cumulative
  incidence of a competing cause and the time lost to it (exact
  leave-one-out Aalen-Johansen values in O(n log n));
  [`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md)
  is the Lin-Ying additive hazards model and
  [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
  Aalen’s nonparametric one, with cumulative coefficients and robust
  variances.
- **Results:**
  [`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md)
  restricted mean survival time by group;
  [`reg_logrank()`](https://nateoconnellphd.github.io/omnireg/reference/reg_logrank.md)
  log-rank and Fleming-Harrington G(rho, gamma) tests (stratified,
  delayed entry, weights, trend);
  [`reg_cif()`](https://nateoconnellphd.github.io/omnireg/reference/reg_cif.md)
  cumulative incidence with Gray’s test;
  `reg_surv_ate(fit, treatment, times, tau)` survival, risk and RMST
  standardized over the covariates (g-computation), for Cox models with
  exact influence-function SEs that include the model’s uncertainty and
  for parametric models with delta-method SEs;
  `reg_rmst(fit, newdata, tau)` model-based RMST for profiles;
  [`reg_td_accuracy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_td_accuracy.md)
  time-dependent AUC and Brier score with
  inverse-probability-of-censoring weights;
  [`reg_mcf()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mcf.md)
  the mean cumulative function of recurrent events with the
  Lawless-Nadeau variance.
- **Relative survival:** `flexsurv_rp(bhazard = ~ h)` and
  `psurv(bhazard = ~ h)` fit excess hazard models from each row’s
  expected hazard.
- **Meta-analysis:**
  `reg(yi ~ mods, data, family = meta(~ vi, method = "REML", test = "knha"))`
  with every tau^2 estimator of metafor’s `rma()`, heterogeneity
  statistics and their Q-profile intervals, forest and funnel plots,
  Egger’s test, trim and fill and leave-one-out analysis;
  `random = ~ 1 | study/estimate` or `V =` for multilevel and
  multivariate models, structured `~ inner | outer` terms (`struct =`
  CS, HCS, UN, ID, DIAG, AR, HAR, CAR, spatial, GEN random slopes) and
  known correlation matrices (`R =`, phylogenetic);
  [`meta_mh()`](https://nateoconnellphd.github.io/omnireg/reference/meta_mh.md)
  pools 2 x 2 tables by Mantel-Haenszel or Peto.
- **Cure models:** `cure(dist, type, cure = ~ z)` fits mixture or
  promotion-time cure models with an AFT latency, for any censoring type
  and left truncation.
- **Multi-state models:**
  [`reg_msprep()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msprep.md)
  builds counting-process data from one row per subject,
  [`reg_expand_covs()`](https://nateoconnellphd.github.io/omnireg/reference/reg_expand_covs.md)
  gives transition-specific covariates, a Cox model with `strata(trans)`
  fits the transition hazards, and
  [`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
  /
  [`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)
  /
  [`reg_elos()`](https://nateoconnellphd.github.io/omnireg/reference/reg_elos.md)
  give cumulative hazards, Aalen-Johansen transition probabilities with
  SEs, and expected length of stay;
  [`reg_mssample()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mssample.md)
  predicts Markov and semi-Markov (clock-reset) models by simulating
  paths in C++ (a million paths in 0.1 s).
- **Joint models:**
  `reg_joint(long_fit, Surv(T, d) ~ w, surv_data, id, time)` links a
  mixed model for a marker to the hazard through the marker’s current
  value and/or slope (piecewise-constant or Weibull baseline), by
  maximum likelihood with an adaptive Gauss-Hermite rule and analytic
  gradients. `long_fit` can be a list of fits, one per marker (Gaussian,
  binomial or Poisson), whose random effects are jointly normal with an
  unstructured covariance.

## Penalized regression

``` r

fit <- reg(y ~ ., d, penalty = lasso())                                # penalty chosen by O'Connell's procedure
summary(fit)                                                           # each coefficient's stability over reruns
plot(fit, "cv"); plot(fit, "law"); plot(fit, "stability"); plot(fit, "path")
reg_grid_law(fit, newdata = d[1:5, ])                                  # law of the reported model over reruns
reg_sampling_law(fit)                                                  # variation over datasets (local experiment)
reg(yb ~ ., d, family = binomial(), penalty = elastic_net(0.5))
reg(y ~ x1 + f + ns(age, 4), d, penalty = group_lasso())               # each formula term is a group
reg(y ~ ., d, penalty = mcp(), tune = reg_tune("cv", nfolds = 10, rule = "1se"))
reg(Surv(time, status) ~ . + strata(site), d, penalty = lasso())       # Cox (Efron by default)
reg(cls ~ ., d, family = multinomial(), penalty = lasso())
reg(cbind(y1, y2, y3) ~ ., d, penalty = lasso())                       # several gaussian responses, grouped
reg_penalized(x, y, family = "binomial", penalty = lasso())           # matrix (or sparse dgCMatrix) interface
fit_lava <- reg(y ~ ., d, penalty = lava())                             # dense + sparse signal (ridge + lasso parts)
coef(fit_lava, part = "sparse"); coef(fit_lava, which = "relaxed")     # the sparse part; post-lava
reg(y ~ . - id + (1 + time | id), d, penalty = lasso())                 # fixed effects of a linear mixed model
reg(yb ~ x1 + x2 + x3 + (1 | id), d, family = binomial, penalty = scad())  # GLMM on the Laplace likelihood
reg(y ~ x1 + x2 + x3 + (1 + x1 + x2 || id), d, family = poisson,          # fixed and random effects selected together
    penalty = adaptive_lasso(ranef = TRUE))
```

- **Penalties:**
  [`lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  `elastic_net(alpha)`,
  [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  `mcp(gamma)`, `scad(gamma)` (with an optional ridge part),
  `group_lasso(groups, penalty = "lasso" / "mcp" / "scad")` on groups
  orthonormalized with respect to the weights,
  `sparse_group_lasso(groups, mix)`,
  [`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  and
  [`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  the sum of a ridge part and a lasso part (Chernozhukov, Hansen and
  Liao 2017; squared error), with the dense part profiled out exactly so
  each penalty pair is one lasso on as many rows as the rank of the
  design, both penalties chosen by cross-validation over a grid or by
  Stein’s unbiased risk estimate, and post-lava as the relaxed fit.
  Penalty factors, exclusion, coefficient limits, weights, offsets,
  standardization, fixed penalties or grids, and the relaxed fit
  (`coef(fit, which = "relaxed")`: the unpenalized refit on the selected
  support).
- **Mixed models:** with random-effects terms, the lasso, ridge, elastic
  net, adaptive lasso, MCP and SCAD penalize the fixed effects of linear
  mixed models (the penalized marginal likelihood, solved exactly) and
  generalized linear mixed models (the penalized Laplace likelihood by
  proximal Newton; `pql = TRUE` for penalized quasi-likelihood). For
  linear mixed models coordinate descent runs on the Gram matrix X’V^-1
  X assembled block by block (nothing per observation in a sweep) and
  the covariance parameters take Newton steps on their profile, whose
  gradient is analytic. `ranef = TRUE` selects random effects too: an
  adaptive penalty on the variances of independent components, zero
  exactly when the one-sided score is below the penalty, with the
  penalty chosen by BIC on relaxed refits of paired fixed/random
  supports. The penalty is chosen by BIC, AIC or block-wise
  cross-validation. See
  [`?reg_penalties`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md).
- **Families:** gaussian, binomial (0/1, factor, two-column counts),
  Poisson and any GLM family object (probit, cloglog, Gamma, inverse
  Gaussian, negative binomial with fixed theta by `nbinom2(theta = )`,
  …); multinomial (symmetric, ungrouped or grouped across classes);
  several gaussian responses (group penalty across responses); Cox
  (Breslow or Efron ties, strata, counting-process data).
- **Engine:** coordinate descent on standardized predictors (Friedman,
  Hastie and Tibshirani 2010) with sequential strong rules (Tibshirani
  et al. 2012) and bound-based optimality checks, in C++, dense or
  sparse predictors without densifying. Squared error uses covariance
  updates whose cross-product columns are computed only for predictors
  that move. Cross-validation stops each partition’s fold paths a few
  grid points past the minimum of its curve (`reg_tune(stop_after)`),
  and squared-error ridge cross-validation takes each training set’s
  whole path in closed form from fold-block sums and one
  eigendecomposition. GLMs use IRLS with step halving on the penalized
  objective and AVX2 kernels for the inner products and for exp and
  log1p. Cox models take Newton steps with the exact Hessian of the
  partial likelihood: rows are sorted by time once, a Hessian-vector
  product costs two passes over the data, and the Hessian is reused
  until the linear predictor moves; this cuts the outer iterations of
  the diagonal approximation 3 to 15 fold. Grouped multinomial fits use
  a per-class diagonal bound of each row’s Hessian, which halves the
  outer iterations of the shared bound. MCP and SCAD use the univariate
  closed forms (Breheny and Huang 2011), groups the block closed forms
  (Breheny and Huang 2015) and the sparse group lasso the composition of
  the two thresholds (Simon et al. 2013).
- **Choosing the penalty:** by default the lasso and elastic net
  (gaussian, binomial, Poisson and other GLM families, without limits)
  use the procedure of my paper “The target and stability of
  cross-validated lasso”: the curves of many random K-fold partitions (K
  = 2 by default) are averaged before minimizing, the model is refitted
  at the selected penalty times sqrt((K - 1) / K), which corrects for
  training sets smaller than the sample, and the number of partitions is
  chosen by the sequential rule that certifies, coefficient by
  coefficient, that an independent analysis of the same data would
  report the same status. The search runs on the grid refined around the
  minimum; status boundaries come from the knots of the full-data path
  and the exact right slopes of every partition’s curve there (from the
  derivative of each fold path); competing minima are compared on the
  curves. The knots are found by following the path exactly: the
  squared-error lasso piece by affine piece (updating a Cholesky factor
  as predictors enter and leave), other losses and the elastic net by
  Newton’s method on each smooth piece (Park and Hastie 2007), each knot
  to about 1e-11 of the penalty. This replaces bisection between
  converged fits, which costs thousands of fits and is limited by the
  accuracy of coordinate descent: with p \> n the bisection’s knots can
  be off by a few parts in a million. Each slope is the derivative of
  the fold path at its fit, a linear system in the Hessian of the free
  set. For GLMs on dense data the fit at every slope point is exact: it
  is predicted from the exact fits before it and solved to rounding
  accuracy by Newton’s method with active-set corrections (simplified
  steps through a kept Cholesky factor of the Hessian, with Anderson
  acceleration), and the derivative is solved by conjugate gradients
  preconditioned by the same factor; the refined search runs on the same
  exact fits. Squared error takes the slopes at the coordinate-descent
  fits (a strict threshold in the refined search), except that where
  slope points lie along much of the grid and there are at least as many
  training rows as predictors, the lasso’s fold paths are followed
  exactly, piece by piece, which is then the cheaper route. Sparse data
  use coordinate-descent fits throughout.
  [`summary()`](https://rdrr.io/r/base/summary.html) gives each
  coefficient’s flip probability, its upper confidence bound and
  certification, and the grid law (inclusion probabilities and standard
  deviations over reruns). Other penalties and families use ordinary or
  repeated K-fold cross-validation with the min or 1se rule
  (`tune = reg_tune("cv")`), with the multinomial deviance, squared
  error over responses, or the Verweij-van Houwelingen partial
  likelihood for Cox models. Partitions run in threads; results do not
  depend on the thread count.
- **Results:** [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) (link, response,
  class; at the reported penalty or any other),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (`"path"`,
  `"cv"`, `"law"`, `"stability"`; ggplot2), `tidy()` and `glance()`.
  Penalized fits give no standard errors or p-values.

## Causal inference and mediation

``` r

reg_ipw(y ~ a, a ~ x1 + x2, d, estimand = "ATE")          # also "ATT", "ATC", "ATO" (overlap); any outcome family
reg_aipw(y ~ x1 + x2, a ~ x1 + x2, d)                     # doubly robust; risk difference, ratio and OR for binary y
reg_evalue(1.8, 1.3, 2.5, type = "HR")                    # E-value for the estimate and the confidence limit
reg_mediate(fit_m, fit_y, "a", m_cde = c(0, 1), scale = "ratio", ci = "delta")
reg_mediate(list(fit_m1, fit_m2), fit_y, "a")             # two ordered mediators: joint and path-specific effects
reg(y ~ a * m + x + (1 | site), d, family = binomial(),   # mediation through reg(); mixed models, marginal effects
    mediation = reg_medspec(m ~ a + x + (1 | site), treatment = "a", options = list(random = "marginal")))
reg_mediate(fit_m, fit_cox, "a", time = 5)                # survival probability at 5 (Cox or AFT outcome)
reg_mediate(fit_m, fit_y, "a", at = list(list(x = -1), list(x = 1)), compare = TRUE)   # moderated mediation
reg_medsens(fit_m, fit_y, "a")                            # sensitivity to mediator-outcome confounding (rho)
```

- **IPW:** logistic propensity model, weights for the estimand, weighted
  outcome model; the covariance stacks the propensity and outcome
  estimating equations, so it includes the propensity model’s
  uncertainty (as WeightIt’s `glm_weightit()`). The print shows
  effective sample sizes and the largest weights.
- **AIPW:** outcome models fitted in each arm plus the propensity model;
  influence-function SEs, or the bootstrap with `B =`.
- **Mediation:** the mediation formula for one or several causally
  ordered mediators (a mediator’s model may contain earlier mediators):
  Gaussian, binary, Poisson, negative binomial and ordinal mediators;
  outcomes from any GLM family, ordinal outcomes (P(Y \>= level)), Cox
  models (survival probability at a time, with the baseline hazard’s
  covariance) and AFT models (survival probability or mean log time);
  any model with random effects (`random = "conditional"` or
  `"marginal"`, integrating them out). Exposure-mediator,
  mediator-mediator and covariate interactions are allowed. The
  integrals are exact (Gauss-Hermite for Gaussian mediators, sums for
  discrete ones; a chain of linear Gaussian mediators collapses to one
  dimension), so the estimates carry no Monte Carlo error. Natural
  direct and indirect effects (pure and total), path-specific effects
  along the mediators’ order, controlled direct effects and the
  proportion mediated, on the difference, ratio or odds-ratio scale;
  several settings of moderators (moderated mediation, with differences)
  and several treatment contrasts (continuous treatments). Delta method
  (default), quasi-Bayesian draws (as mediation’s `mediate()`) or the
  bootstrap (percentile or BCa, by rows or clusters). Interventional
  effects (`estimand = "interventional"`; VanderWeele, Vansteelandt and
  Robins 2014; Vansteelandt and Daniel 2017) allow exposure-induced
  mediator-outcome confounders (`confounders =`) and split the indirect
  effect through correlated mediators and their mutual dependence.
  [`reg_medsens()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medsens.md)
  gives Imai, Keele and Yamamoto’s sensitivity analysis, for linear or
  probit mediators and outcomes (probit mediator with probit outcome
  included). With linear models the estimates are VanderWeele’s closed
  forms and, with one mediator and no interaction, the indirect effect’s
  SE is Sobel’s. Mediation runs through
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  with `mediation = reg_medspec(...)`.

## Generalized estimating equations

Giving
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) an
`id` fits GEE instead of a likelihood model (the formula then has no
random-effects terms):
`reg(y ~ x, data, family, id = subject, corstr = "ar1", waves = visit)`.

- **Families:** gaussian, binomial (0/1, factor,
  [`cbind()`](https://rdrr.io/r/base/cbind.html), proportions with
  weights), poisson, Gamma, inverse.gaussian and the quasi versions,
  with their usual links.
- **Working correlations:** `"independence"` (default),
  `"exchangeable"`, `"ar1"`, `"m-dependent"` (`Mv =`), `"unstructured"`,
  `"fixed"` (`R =`). `waves` orders observations within clusters and
  handles gaps. Exchangeable and AR(1) with consecutive waves use
  closed-form inverses.
- **Estimation:** Fisher scoring in C++ alternating with the Liang–Zeger
  moment estimators (the SAS PROC GENMOD conventions: scale on N − p; α
  on the number of pairs − p). `scale_fix` / `scale_value` fix the
  scale.
- **Covariance:** `vcov = "robust"` (sandwich, default), `"model"`
  (naive), `"MD"` (Mancl–DeRouen), `"KC"` (Kauermann–Carroll), `"FG"`
  (Fay–Graubard, bound 0.75), `"MBN"` (Morel–Bokossa–Neerchal, d = 2, r
  = 1), `"CR1"`, in [`summary()`](https://rdrr.io/r/base/summary.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`effects()`](https://rdrr.io/r/stats/effects.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`reg_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table.md).
  `ddf = "cluster"` gives t tests on clusters − p df.
- **QIC:** `reg_qic(fit1, fit2, ...)` gives QIC, QICu and CIC (Pan 2001;
  unit scale for binomial and Poisson).
- **Ordinal responses:** `family = cumulative(link)` fits the
  cumulative-link marginal model; the working association is a global
  odds ratio between the responses of a cluster (`"exchangeable"`) or
  one per pair of waves (`"unstructured"`), or `"independence"` (the ML
  estimates with a cluster-robust covariance). Thresholds get robust SEs
  too.
- **Dropout:**
  `reg_ipw_gee(y ~ x, data, id, waves, dropout = ~ ylag + x)` weights
  the observed rows by the inverse probability of still being observed
  (a logistic model for remaining at each wave, monotone dropout, MAR);
  the default covariance accounts for the estimated weights.
  `stabilize =` and `truncate =` are available.
- An α estimate outside the positive-definite range is truncated with a
  warning; a non-positive-definite unstructured estimate is projected
  (eigenvalues clipped) with a warning; a non-positive-definite
  m-dependent correlation stops with an explanation.

## Bayesian fits

`method = "bayes"` samples the posterior of the same model with the
No-U-Turn sampler (multinomial NUTS with Stan’s windowed adaptation of a
diagonal or, for up to 40 parameters, dense metric, and dual-averaging
step size), written in C++ on the engine’s analytic gradients.

- **Gaussian models** integrate the random effects out analytically.
  With flat or normal priors on the fixed effects they are integrated
  out too, so the sampler moves only over σ and the covariance
  parameters; β and the random effects are then drawn from their exact
  conditional posteriors. Student-t or Cauchy priors on β keep β in the
  sampler.
- **Other families** (binomial, Poisson, NB2, Gamma, beta, ordinal,
  zero-inflated and dispersion models) sample β, the standardized random
  effects (non-centred), the covariance parameters and the extra family
  parameters jointly.
- **Priors** (`prior = reg_prior(...)`, all as strings):
  - fixed effects `"flat"` (default), `"normal(m, s)"`,
    `"student_t(df, m, s)"`, `"cauchy(m, s)"`, per coefficient through a
    named list;
  - random-effect SDs and σ `"uniform"` (default, flat on (0, ∞)),
    `"half_normal(s)"`, `"half_t(df, s)"`, `"half_cauchy(s)"`,
    `"exponential(rate)"`;
  - correlation matrices `"lkj(eta)"` (default `lkj(1)`);
  - extra parameters `"flat"` or `"normal(m, s)"` on the scale they are
    estimated.
- **Convergence:** rank-normalized split R-hat, bulk and tail ESS
  (Vehtari et al. 2021), divergences, tree-depth hits, E-BFMI, with
  warnings when any is off. `plot(fit, "trace" / "rank" / "density")`;
  [`reg_draws()`](https://nateoconnellphd.github.io/omnireg/reference/reg_draws.md)
  returns the draws.
- **Results:** [`summary()`](https://rdrr.io/r/base/summary.html) gives
  posterior means, SDs, medians, equal-tailed credible intervals and the
  probability of direction;
  [`effects()`](https://rdrr.io/r/stats/effects.html) computes marginal
  means and contrasts from the draws (response-scale means and ratios
  transformed draw by draw);
  [`reg_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table.md)
  reports credible intervals and pd.
- **Structures:** every covariance structure. Unstructured,
  [`diag()`](https://rdrr.io/r/base/diag.html) and `homdiag()` terms,
  `s()`, `t2()`, `te()` and `ti()` smooths have their own code in the
  sampler. Every other structure is sampled on its own parameters
  through the structure’s map to the Cholesky factor. Random effects in
  the zero and dispersion parts, continuation-ratio models and `map`
  work as well. Fixed coefficients are held at their values. A fixed
  covariance parameter is held at its absolute value; for gaussian
  models that is its value relative to σ, scaled by the ML estimate of
  σ. Residual correlation and variance structures are likelihood-only
  for now.
- A flat prior on a zero-inflation or dispersion parameter can leave the
  posterior improper when the data do not need that part of the model;
  the fit warns and names the parameter.
- **Cox, multinomial, adjacent-category, quantile and nonlinear models**
  are sampled on their own likelihoods (`method = "bayes"`, or
  `reg_bayes(fit)` for a likelihood fit,
  [`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)
  fits included) with the same NUTS and adaptation; random effects are
  sampled non-centred with SD priors and an LKJ prior on their
  correlations. Quantile fits use the asymmetric Laplace working
  likelihood, whose posterior SDs do not describe the sampling
  variability of a quantile estimate.

## Tables

`reg_table(fit1, fit2, ...)` builds publication tables with kableExtra
(HTML in the viewer pane, copyable into Word or Excel;
`format = "latex"`, `"markdown"` or `"data.frame"`).

- Columns per model: estimate, `ci`, `se`, `stat`, `df`, `p` (pd for
  Bayesian fits), or `collapse = "ci"` / `"se"` for one cell. Logit and
  log links show odds / rate ratios by default (`exponentiate = FALSE`
  for the link scale).
- Section below the coefficients: σ², τ00 / τ11 / ρ01 per grouping
  factor, ICC, N per group, observations, marginal / conditional R²,
  AIC; for GEE the working correlation, scale, clusters and QIC.
- `labels =` renames terms, `model_names =` titles the model columns,
  and the inference options (`ddf`, `vcov`, `cluster`, `level`) are
  those of [`summary()`](https://rdrr.io/r/base/summary.html), stated in
  a footnote.
- `reg_table(effects(...))` tabulates marginal means, simple effects and
  contrasts the same way;
  [`reg_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table.md)
  also takes ANOVA tables, effect sizes, average marginal effects,
  pooled multiple-imputation results, power and equivalence tests.
- **Word:** `reg_table(..., format = "docx", file = )` writes a native
  Word table in the three-rule journal style (rules above and below the
  header and under the last row, grouped column headers, footnotes).
  `reg_docx(...)` writes any number of tables and ggplot figures into
  one document, captioned by the argument names.
- **Univariable screening:**
  `reg_univariable(data, outcome, predictors, adjust, random, multivariable = TRUE)`
  fits one model per predictor (any family, Cox included) and sets the
  multivariable model beside it: factor levels against their reference
  with a joint test per factor.
- **Table 1:**
  `reg_table1(data, by = "arm", vars, nonnormal = , labels = )`
  describes the sample by group: mean (SD) or median \[Q1, Q3\], n (%)
  per level with a missing row where values are missing, an overall
  column, p values (Welch’s t or ANOVA, Wilcoxon or Kruskal-Wallis,
  chi-square or Fisher’s exact test) and standardized mean differences.
  With `weights =` (inverse probability weights) it shows weighted
  summaries and SMDs, a balance table.
- **Survival:**
  `reg_km_table(Surv(time, status) ~ arm, data, times = c(12, 24))`
  gives N, events, median survival with its CI and survival at the
  chosen times, with the log-rank test in a note (the same numbers as
  `survfit()`);
  [`reg_plot_km()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_km.md)
  draws the Kaplan-Meier curves (or cumulative incidence) with
  confidence bands, censoring marks, the log-rank p value and the
  numbers at risk below, as one ggplot.
- **Subgroups:** `reg_subgroups(fit, "arm", c("sex", "stage"))` refits
  the model with each treatment-by-subgroup interaction and tabulates
  the effect within every subgroup (odds, rate or hazard ratios), its
  size and events, and the interaction p value;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) gives the
  forest plot.
- These tables print in the viewer, and
  `reg_table(x, format = "latex")`, `"markdown"`, `"data.frame"` or
  `"docx"` and
  [`reg_docx()`](https://nateoconnellphd.github.io/omnireg/reference/reg_docx.md)
  take them as they take model tables.
- **broom:** `tidy()`, `glance()` and `augment()` methods (broom.mixed’s
  column names: `effects = "fixed"`, `"ran_pars"`, `"ran_vals"`), also
  for effects, ANOVA, marginal-effects and pooled-MI results.

## Inference

[`summary()`](https://rdrr.io/r/base/summary.html) gives one table per
part of the model.

- **Fixed effects:** estimate, SE, df, t or z, p and CI.
  - `ddf` options: `"Satterthwaite"`, `"Kenward-Roger"` (with the
    adjusted covariance), `"between-within"` (nlme’s containment rule),
    `"residual"`, `"asymptotic"`.
  - `vcov = "CR0"` or `"CR1"` gives cluster-robust SEs with clusters − 1
    df. The cluster defaults to the grouping factor with the fewest
    levels.
  - `vcov = "CR2"` gives the Bell–McCaffrey bias-reduced sandwich with
    the fitted model as working model. Single-df tests use its
    Satterthwaite df; multi-df tests in
    [`anova()`](https://rdrr.io/r/stats/anova.html) use the Hotelling T²
    approximation (HTZ) of Pustejovsky & Tipton (2018). Without random
    effects and with one observation per cluster this is HC2.
    - For non-gaussian models the working model is on the response scale
      with inverse-variance weights (Pustejovsky & Tipton 2018),
      extended to random effects nested in the clusters.
  - Kenward-Roger also covers residual correlation and variance
    structures and models with `map`. V is split into the blocks that
    residual clusters and random-effect levels connect, and every trace
    is a sum over blocks; random-effect terms that join the blocks (a
    site effect over subjects, crossed factors, smooths) go through the
    Woodbury identity. An MMRM on 18,000 observations takes 0.1 s. Only
    when no set of terms with at most 500 columns separates the
    observations does it fall back to dense n × n matrices (up to n =
    4,000). Unstructured and diagonal terms take their covariance
    elements as parameters; compound-symmetric residuals are linear in a
    variance and a covariance; other structures include Kenward and
    Roger’s second-derivative terms, as SAS’s default.
  - With residual structures, the Satterthwaite pieces (the information
    of the variance parameters and the Jacobian of the covariance of the
    coefficients) come from the same block algebra: the observed REML
    information is exact up to the second derivatives of the structure,
    where the earlier route differentiated the deviance twice
    numerically.
  - Robust and Kenward-Roger covariances with `map` are computed in the
    free coefficients.
- **Random effects:** SDs and correlations with Wald CIs on the log-SD /
  atanh scale. Structure parameters (ρ, partial autocorrelations,
  residual-structure parameters) get their own SEs.
- **Fit statistics:** logLik, AIC, BIC, and Nakagawa
  marginal/conditional R² with ICCs
  ([`reg_r2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_r2.md)).

`anova(fit)` gives Type III tests that do not depend on the contrast
coding; `type = "II"` and `"I"` give the hierarchical and sequential
tests (Type II uses SAS’s containment rule, as lmerTest, which differs
from car’s for interactions of a factor with a covariate).
`drop1(fit, test = "Chisq")` gives likelihood-ratio tests for each term.
`anova(fit1, fit2)` gives likelihood-ratio tests; REML fits are refitted
by ML when the fixed effects differ.
[`confint()`](https://rdrr.io/r/stats/confint.html) returns Wald
intervals by default. `confint(fit, method = "profile")` (or
[`reg_profile()`](https://nateoconnellphd.github.io/omnireg/reference/reg_profile.md))
gives profile-likelihood intervals for fixed effects, random-effect SDs
and correlations, structure parameters and σ. As in lme4, the ML
deviance is profiled, so REML fits are refitted by ML first (also for
non-gaussian REML fits). With `map`, fixed parameters are held and tied
ones are profiled together. `confint(fit, method = "boot")` gives
bootstrap intervals from
[`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md),
which bootstraps any fit and any quantity computed from it
(`statistic =`), or a whole analysis of a data frame: rows by default,
whole clusters for mixed models and GEE, or `type = "parametric"`,
`"residual"` or `"wild"` (wild cluster with `cluster =`); percentile,
BCa, basic and normal intervals and bootstrap p values, in parallel
under a `future` plan with results that depend only on the seed.

## Effects and contrasts

`effects(fit, specs, ...)` gives marginal means, simple effects,
interaction contrasts and slopes in one call:

| specs | returns |
|----|----|
| `~ A` | marginal means of A and all pairwise differences (Tukey) |
| `~ A \| B` | means of A within each B and the simple effects of A |
| `~ A * B` | cell means, simple effects of A within B and of B within A, interaction contrasts (differences of differences), and the joint Type III tests |
| `~ x \| A` | slopes of numeric x within each A and pairwise differences of slopes |

Further options:

- `contrast` sets the method: `"pairwise"`, `"revpairwise"`,
  `"trt.vs.ctrl"` (with `ref =`), `"consec"`, `"poly"`, `"eff"`,
  `"del.eff"`, or a list or matrix of coefficients.
- `adjust` sets the multiplicity adjustment: `"tukey"`, `"dunnett"`
  (exact, the multivariate t of the contrasts), `"mvt"`, `"sidak"`,
  `"bonferroni"`, `"holm"`, `"hochberg"`, `"hommel"`, `"fdr"`, `"BY"`,
  `"scheffe"`, `"none"`. CIs are adjusted to match.
  - The multivariate t is computed without Monte Carlo when the
    contrasts’ correlation is diagonal plus a matrix of rank three or
    less, as for treatment-versus-control contrasts in a model additive
    in the factor (one common factor for the control mean, one for each
    covariate): quadrature over the common factors. Other correlations,
    singular ones (all pairwise differences) included, use randomized
    lattice rules with shared points; p values below 0.02 are bracketed
    by exact bivariate bounds or, for up to 30 contrasts, computed to 1%
    relative accuracy.
- `type = "response"` back-transforms the means and reports contrasts as
  ratios (log link) or odds ratios (logit).
- `at = list(...)` sets covariate values. `weights = "proportional"`
  averages over the other factors in proportion to the data.
- For ordinal models, means are on the latent scale (the linear
  predictor minus the mean threshold) or `type = "prob"` gives category
  probabilities.
- The df and covariance options are the same as in
  [`summary()`](https://rdrr.io/r/base/summary.html).

The building blocks are exported as
[`reg_means()`](https://nateoconnellphd.github.io/omnireg/reference/reg_means.md),
[`reg_slopes()`](https://nateoconnellphd.github.io/omnireg/reference/reg_slopes.md)
and
[`reg_contrasts()`](https://nateoconnellphd.github.io/omnireg/reference/reg_contrasts.md).

## Results beyond contrasts

- **Average marginal effects (g-computation):**
  [`reg_avg_predictions()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md),
  [`reg_avg_comparisons()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md)
  (differences, ratios of averages, log ratios; factors against their
  reference, numeric variables by `step`) and
  [`reg_avg_slopes()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md),
  over the data or within `by` groups, at the population level (or with
  random effects), with delta-method SEs from the exact Jacobian and any
  covariance option of
  [`summary()`](https://rdrr.io/r/base/summary.html) (robust, CR2, …).
- **Nonlinear functions of the coefficients:**
  `reg_hypothesis(fit, "wt / hp")` (or a function), delta method.
- **Equivalence and non-inferiority:** `reg_equivalence(x, bounds)`: two
  one-sided tests on coefficients, contrasts or means.
- **Johnson-Neyman intervals:** `reg_jn(fit, pred, modx)` gives the
  region where the simple slope is significant;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  slope and band.
- **Effect sizes:**
  [`reg_eta2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_eta2.md)
  (partial η², ε², ω², Cohen’s f² with noncentral-F CIs, any model with
  F tests),
  [`reg_std_coef()`](https://nateoconnellphd.github.io/omnireg/reference/reg_std_coef.md)
  (refit, basic and post-hoc standardized coefficients),
  [`reg_cohens_d()`](https://nateoconnellphd.github.io/omnireg/reference/reg_cohens_d.md)
  (contrasts over σ; total SD for mixed models).
- **Multiple imputation:** `reg_mi(formula, mids_or_list, ...)` fits
  every completed data set and pools by Rubin’s rules with the
  Barnard-Rubin df and the fraction of missing information;
  [`reg_mi_effects()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mi.md)
  pools marginal means and contrasts.
- **Power and sample size by simulation:**
  [`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
  lays out a study (clusters of fixed or variable size, repeated
  measures with dropout, arms randomized by subject or cluster,
  covariates) and
  [`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
  draws an outcome from a model written as it is fitted (fixed effects,
  random-effect SDs and correlations or ICCs; gaussian, binomial,
  Poisson, negative binomial, ordinal or survival).
  `reg_power_sim(dgm, model, test, grid = )` gives power over a grid of
  any parameters at any alpha, with Monte Carlo intervals and the type I
  error at null grid points, and plots power by sample size, clusters,
  ICC, effect or alpha.
  [`reg_sample_size()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sample_size.md)
  solves for the sample size, clusters, cluster size or detectable
  effect by adaptive simulation around the target power.
  [`reg_simstudy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simstudy.md)
  reports bias, SEs, coverage and rejection rates with Monte Carlo SEs
  for simulation studies of several estimators. Replicates are refitted
  on the first one’s design when only the response and fixed-effect
  variables change, and run in parallel.
  `reg_power(fit, test, coef = , along = , n = )` simulates from a
  fitted (or modified) model instead, over a range of numbers of
  clusters or rows (simr’s design).

## Diagnostics

- `reg_check(fit)`: one page of panels chosen for the model (residuals
  vs fitted and QQ for linear models; simulation- residual QQ and
  residual-vs-fitted plots for every family; Cook’s distance;
  collinearity), with the simulation tests (uniformity, dispersion, zero
  inflation, outliers) attached; posterior predictive checks for
  Bayesian fits.
- [`reg_simres()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simres.md):
  randomized-quantile (PIT) residuals from simulations of the fitted
  model, as DHARMa, for every family and random-effects model;
  [`reg_simtests()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simtests.md)
  gives the uniformity, dispersion, zero-inflation and outlier tests.
- [`reg_influence()`](https://nateoconnellphd.github.io/omnireg/reference/reg_influence.md):
  leverage, Cook’s distance, DFBETA(S): closed form without random
  effects, deletion of whole clusters for mixed models (lme4’s scaling).
  [`reg_vif()`](https://nateoconnellphd.github.io/omnireg/reference/reg_vif.md):
  (generalized) variance inflation factors.
- `reg_convergence(fit)`: how the fit ended (the largest gradient
  component in standard errors, the smallest eigenvalue of the scaled
  Hessian, boundary parameters) with a one-line status;
  [`summary()`](https://rdrr.io/r/base/summary.html) prints the same
  line.
- [`reg_binned()`](https://nateoconnellphd.github.io/omnireg/reference/reg_binned.md):
  binned residuals for binary models. `reg_performance(fit, B = 200)`: C
  statistic, Brier score, calibration intercept and slope (or R², RMSE,
  MAE) with Harrell’s bootstrap optimism correction, as rms::validate.
- Bayesian fits:
  [`reg_loo()`](https://nateoconnellphd.github.io/omnireg/reference/reg_loo.md),
  [`reg_waic()`](https://nateoconnellphd.github.io/omnireg/reference/reg_loo.md)
  (pointwise log-likelihood from the draws, random effects included),
  [`reg_bayes_r2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_bayes_r2.md),
  [`reg_ppcheck()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ppcheck.md).

## Prediction and graphics

- **Prediction:**
  - `predict(fit, newdata, re.form = NULL / NA)` predicts with or
    without random effects. New levels get zero.
  - New positions of a spatial or continuous-time term
    ([`exp()`](https://rdrr.io/r/base/Log.html), `gau()`, `mat()`,
    `ou()`) are kriged: their random effect is the conditional mean
    given the fitted positions, as glmmTMB gives for unobserved levels
    of the `numFactor`.
  - Zero-inflated models: `type = "response"` is the marginal mean (1 −
    p)μ, `"conditional"` the count mean μ, `"zprob"` the structural-zero
    probability; `"disp"` returns the modelled dispersion.
  - `type = "link"/"response"` works for every family. Ordinal models
    also take `"prob"`, `"class"` and `"mean"`.
  - `se.fit` and confidence or prediction intervals are available.
  - Spline knots and smooth bases carry over to new data.
- **Other methods:**
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) (response,
  Pearson, deviance, working; normalized for residual structures;
  deviance residuals for every family without a zero part, from each
  observation’s saturated likelihood with the dispersion at its
  estimate), [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`ranef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md),
  [`reg_ranef()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ranef.md)
  (conditional SDs),
  [`VarCorr()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md),
  [`update()`](https://rdrr.io/r/stats/update.html).
- **[`plot()`](https://rdrr.io/r/graphics/plot.default.html)**
  (ggplot2):
  - `plot(fit)` gives a forest plot. `exponentiate = TRUE` shows odds or
    rate ratios.
  - `"ranef"` gives a caterpillar plot with conditional intervals.
  - `"diagnostics"` gives residuals vs fitted, QQ, scale-location and
    random-effect QQ.
  - `"curve", var = "x", by = "g"` draws effect curves for splines and
    smooths with CI bands.
  - `"smooths"` and `"derivatives"` draw smooth terms and their
    derivatives (see [Generalized additive
    models](#generalized-additive-models)).
  - `"effects", specs = ~ A * B` gives an interaction plot.
  - `"curve"` with `data = TRUE` adds partial residuals (gaussian) or
    binned observed means.
  - `"partial"` (component + residual) and `"added-variable"` plots, as
    car’s crPlots and avPlots.
  - `"spaghetti", var = "time"` draws each cluster’s trajectory with the
    population mean curve.
  - `"roc"`
    ([`reg_roc()`](https://nateoconnellphd.github.io/omnireg/reference/reg_roc.md):
    AUC with DeLong CI) and `"calibration"` for binary models.
  - `"survival", by =` for Cox models; `"probabilities", var =` stacks
    the category probabilities of ordinal and multinomial models.
  - `plot(effects(...))` and `plot(effects(...), "contrasts")` plot
    effects objects directly; `plot(reg_jn(...))`,
    `plot(reg_power(...))`, `plot(reg_quantiles(...))` and
    `plot(reg_simres(...))` plot those results.

## Maturity

Each part of the package is labeled by how it has been validated:

- **stable**: compared with an established package (or an exact result)
  at a tight tolerance in `tests/testthat` and `tools/validation`,
  across the model class; the interface is fixed for 1.x.
- **experimental**: validated by simulation, by internal consistency
  (limits, brute-force likelihoods, finite differences) or against a
  reference for part of the model class; results are checked, but the
  interface and some defaults may change.

| Part | Label |
|----|----|
| Linear, generalized linear and ordinal models; linear and generalized linear mixed models (Laplace, adaptive quadrature), covariance structures, residual correlation and variance structures, MMRM | stable |
| glmmTMB’s families, zero-inflation and dispersion models (with random effects) | stable |
| Smooth terms (GAMs) | stable |
| Inference: Satterthwaite, Kenward-Roger, cluster-robust covariances, profile intervals, Type I-III tests; marginal means, contrasts, multiplicity adjustments, marginal effects, effect sizes, multiple-imputation pooling | stable |
| Diagnostics, influence, prediction performance, tables and tidiers | stable |
| Cox models (strata, frailties, random effects), Fine-Gray, AFT and Tobit, interval-censored Cox, conditional logistic regression, RMST, cumulative incidence, multi-state, Royston-Parmar and relative survival | stable |
| GEE, quantile regression, robust (M, MM) regression, survey designs, nonlinear mixed models, multi-response mixed models, meta-analysis | stable |
| Penalized regression (lasso to group penalties, without random effects) and its tuning | stable |
| IPW, E-values, mediation (natural effects) | stable |
| Bootstrap ([`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md)) | stable (new interface in the development version) |
| Simulation tools: [`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md), [`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md), [`reg_power_sim()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power_sim.md), [`reg_sample_size()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sample_size.md), [`reg_simstudy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simstudy.md) | experimental (new) |
| Bayesian fits (No-U-Turn sampler) | experimental |
| Joint longitudinal-survival models, joint frailty models, cure models | experimental |
| Linear quantile mixed models, robust mixed models, survey-weighted mixed models | experimental |
| Penalized mixed models | experimental |
| AIPW; interventional mediation effects | experimental |
| Lava ([`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)) | experimental (new) |
| emmeans and marginaleffects methods | experimental (new) |

## Versioning

omnireg follows semantic versioning from its first CRAN release (the
development version renamed some arguments and functions before it; NEWS
lists them). From then on, within a major version a stable function
keeps its arguments and the meaning of its results; a change that would
break code comes only after a deprecation warning that lasts at least
one minor release. Experimental parts (above, and the Lifecycle section
of their help pages) may change in a minor release, with a NEWS entry.
Numerical results of stable functions change only when a bug is fixed or
an optimum is found more accurately, and NEWS says so.

## Validation

Every item below is checked in `tests/testthat` (all passing under
`R CMD check --as-cran`), except the simulation-based calibration, which
was run separately.

`tools/validation/` (in the repository, not the built package) holds the
full suite. Where omnireg and a reference disagree, each package’s
likelihood is evaluated at both sets of estimates, and the projected
gradient (in SE units) and the Hessian’s eigenvalues confirm that
omnireg’s answer is a maximum. The scripts are run from the package root
with `Rscript tools/validation/<script>.R`:

| Script | What it checks |
|----|----|
| `ref_datasets.R` | sleepstudy, Penicillin, Pastes, Orthodont, cbpp, Contraception, grouseticks, wine and InstEval against lme4, glmmTMB, ordinal and nlme, cross-evaluated; independent Laplace evaluators for cbpp and wine |
| `invariance.R` | row order, relabeled IDs and levels, rescaling, centering, contrasts, unit, zero and frequency weights, nesting, RI = CS, 2-level ordinal = logistic, reversed levels, continuation ratio = expanded binomial, NB(theta -\> Inf) = Poisson |
| `boundary.R` | zero variances, 2 and 3 groups, slopes constant within groups, huge random-effect variances, observation-level effects, unidentifiable terms |
| `glm_numerics.R` | separation, Firth against logistf and brglm2, extreme counts and offsets, small negative binomial theta, beta at 0 and 1, adaptive quadrature against GLMMadaptive |
| `covstruct_nlme.R` | AR(1), ARMA, CAR(1) with irregular times and singletons, unstructured with 10 subjects, varIdent / varPower / varExp / varComb, structures with random effects, spatial with a nugget, REML and ML |
| `design.R` | aliasing, unused and single levels, character and ordered factors, no intercept, offsets, p \> n, infinite and missing values, `na.action`, extreme scales |
| `inference.R` | Satterthwaite and Kenward-Roger t and F tests against lmerTest at the same estimates; emmeans means, contrasts and adjustments; CR0-CR3 against sandwich and the published formulas; parameter counts |
| `predict_simulate.R` | new levels, `re.form`, scales, `se.fit`, intervals, level order, unknown levels, spline bases on new data, moments of simulated responses |
| `optimizer.R` | 15 random starts per model reach the same maximum; identical results on 1 and 2 threads |
| `output_consistency.R` | logLik, AIC, BIC, fixef, VarCorr, ranef, coef, conditional variances and residuals of each type against lm, glm and lme4 |
| `sim_known_truth.R` | coverage, type I error and bias by simulation (Wald, Satterthwaite, Kenward-Roger, profile; chi-bar-square LRT) |
| `random_sweep.R` | 1,000 random mixed models (designs, grouping, covariate scales, slopes, zero variances; gaussian, binomial, Poisson) against lme4, each package’s objective evaluated at both sets of estimates |
| `fingerprint.R` | prints a fixed set of fits on one machine and compares two machines’ outputs |

| What | Reference | Agreement |
|----|----|----|
| lasso, elastic net: gaussian, binomial, Poisson; weights, offsets, penalty factors, limits, sparse x | glmnet | coefficients 1e-7 relative at thresh 1e-16 (1e-12 at 1e-24); same default penalties |
| GLM families (probit, cloglog, Gamma, inverse Gaussian, negative binomial, …) | glmnet (family objects) | optimality conditions 1e-12 (glmnet’s 1e-3 to 1e-5) |
| multinomial (ungrouped, grouped), several gaussian responses | glmnet | 1e-10, 3e-13 relative |
| Cox: Breslow, Efron, strata, counting process, weights, offsets | glmnet | objective 1e-15, coefficients 1e-7 |
| MCP, SCAD (squared error, p \> n, penalty factors) | ncvreg | 1e-10 relative |
| group lasso, group MCP, group SCAD (squared error); group lasso (binomial, Poisson) | grpreg | 1e-9; 1e-8 |
| sparse group lasso | optimality conditions; the lasso at mix = 1 (glmnet) | 1e-9 |
| cross-validation curves, exact right slopes, O’Connell’s procedure | cvlambda (same partitions); strict-threshold fits | curves 1e-12, slopes 1e-10 at strict thresholds; slopes at the default threshold equal the strict ones to 1e-7 (GLMs; the squared-error lasso where its paths are followed); same penalty (1e-10; one mesh step where the averaged curve is flat to 1e-8), status, certification and sampling law |
| status knots of the path (lasso, elastic net; gaussian, binomial with logit/probit/cloglog links, Poisson; weights, offsets, unpenalized terms) | bisection between strict fits; an exact active-set solve of the optimality conditions | same knots; locations within the bisection’s accuracy (1e-8; where p \> n the bisection is off by up to 4e-6 and the followed knots are the ones the exact solve confirms) |
| cross-validation curves (gaussian, binomial, Cox) | refitting each fold; cv.glmnet | 1e-9; Cox and binomial cv.glmnet within 0.2% |
| LMM REML/ML, nested, crossed, slopes, `\|\|` | lme4 | deviance within 1e-5, never worse; at the same parameters (lme4’s deviance function at omnireg’s estimates, and the reverse) 1e-10 |
| prior weights | lme4 | logLik 1e-9 |
| [`diag()`](https://rdrr.io/r/base/diag.html), [`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md) | lme4, glmmTMB | logLik 1e-8 |
| `homcs()` | lme4 `(1\|s) + (1\|s:f)` | 1e-9 (glmmTMB stops at the ρ = -1/3 boundary on this data) |
| binomial logit, Poisson, offsets | glmer | logLik equal or higher (glmer stops early by up to 0.24); at the same parameters the Laplace deviances agree to 1e-9 with glmer’s inner tolerance tightened (at its default, 1e-7, glmer’s own deviance at a point sits up to 1e-3 above the converged value, which an exact per-group Laplace calculation confirms) |
| probit, cloglog, NB2, Gamma, beta | glmmTMB | logLik 1e-9; dispersion parameters to 4 digits |
| cumulative logit/probit (mixed, AGQ, no RE) | ordinal::clmm / clm | 1e-10 (AGQ, no RE), 3e-6 (Laplace) |
| continuation ratio | glmer on the expanded data | logLik higher by 1e-4; the same deviance at the same parameters 1e-9 |
| AGQ | exact numerical integration | 1e-7 |
| NB and beta GLMs | MASS::glm.nb, betareg | 1e-12 |
| Firth | brglm2 | estimates and SEs 1e-6 |
| s() smooths | gamm4 | REML logLik 3e-11 |
| Poisson GAM with `REML = TRUE` | mgcv `gam(method = "REML")` | REML criterion equal to the printed digits, fitted values 2e-5, prediction SEs (mgcv’s Vp) 2e-6 |
| `te()`, `ti()`, `t2()` (gaussian and Poisson), with and without random effects | mgcv `gam(method = "REML")` | REML criterion equal or better (to 1e-5 where the optimum is interior), and equal at the same smoothing parameters (1e-10); fitted values 1e-6, prediction SEs 1e-4 |
| nested smooths `s(x) + te(x, z)` (side constraints) | mgcv | REML criterion within 0.01 or better; at the same smoothing parameters the criteria agree to 1e-10 in one test model and to 2e-6 (fitted values 1e-5) in one with a near-zero `te()` penalty; edf and tests of the non-nested terms 1e-3 |
| smooth tables: edf, Ref.df, F / chi-square, p | mgcv `summary.gam` | edf and Ref.df 1e-4, statistics 1e-3, p-values 1e-5 (away from smoothing-parameter boundaries) |
| `select = TRUE` | mgcv `select = TRUE` | REML criterion equal or better, and equal at the same smoothing parameters (1e-10); fitted values 1e-4, p-values of interior terms 1e-4 |
| smooth partial effects and SEs on a grid; first derivatives | mgcv `predict(type = "terms")`; finite differences of it | 1e-5 |
| smoothing-parameter-corrected covariance | mgcv `vcov(unconditional = TRUE)` through prediction SEs | gaussian 1e-6, Poisson 2e-4 |
| concurvity (worst, estimate) | mgcv `concurvity` | 1e-6 |
| k-index | mgcv `k.check` | 1e-2 (a permutation statistic) |
| smooths in `ziformula` and `dispformula` (ZIP, NB2, with random effects, REML) | glmmTMB | logLik 1e-6, predictions 1e-4 |
| `discrete = TRUE` | the same model fitted to the rounded covariates | fitted values 1e-7 (gaussian), 1e-5 relative (Poisson); edf 1e-6; ML logLik 1e-8 |
| `discrete = TRUE` with smooths in `ziformula` / `dispformula` | the same model fitted to the rounded covariates | fitted values 1e-4, edf 1e-4 |
| `pql = TRUE` (GLMMs) | [`MASS::glmmPQL`](https://rdrr.io/pkg/MASS/man/glmmPQL.html) with `lmeControl(sigma = 1)` | fixed effects 1e-5, variances 1e-5 |
| `pql = TRUE` (GAMs) | mgcv `bam` (binomial); the Laplace fit (Poisson) | linear predictor 1e-4, edf 1e-3 |
| corrected covariance for ML fits; diagonal and unstructured random terms | mgcv `vcov(unconditional = TRUE)` (Poisson ML); the same model written as scalar terms | 2% (mgcv’s ML takes the fixed effects at the joint mode, omnireg maximizes the Laplace likelihood over them, as glmer); 1e-5 |
| kriging at new spatial positions | glmmTMB with the positions as unobserved levels of the `numFactor` | 1e-7 (gaussian), 1e-6 (Poisson, Matern and Gaussian correlation) |
| deviance residuals | glm (Poisson; Gamma times the square root of the shape); glmmTMB (NB2); the saturated likelihood found by [`optimize()`](https://rdrr.io/r/stats/optimize.html) per observation (NB1, truncated NB2, beta, t, lognormal and 13 more) | 1e-6; 1e-6; 1e-12 |
| CR2 for GLMs (Poisson, binomial with trials, Gamma) | the Pustejovsky–Tipton definition coded directly (per-cluster Cholesky factors and inverse square roots) | 1e-15 at the same fitted values |
| CR2 working-model code on an LMM | the gaussian CR2 | 6e-17 |
| Kenward-Roger with `corCompSymm` residuals | pbkrtest on the equivalent random intercept | df 1e-5, adjusted covariance 1e-6 |
| dense Kenward-Roger (residual structures, `map`) on an ordinary LMM | the engine’s Kenward-Roger | 1e-17 |
| Kenward-Roger and CR1 / CR2 with `map` | the model with the fixed coefficient as an offset / a summed column | 1e-10 |
| AGQ for `(1 + x \| g)` | GLMMadaptive (tight tolerances) | logLik 1e-6; omnireg’s likelihood at GLMMadaptive’s estimates 1e-7 |
| AGQ with random intercepts in the mean and zero parts | one node: the Laplace deviance; 15 nodes: brute-force 2-D quadrature | 1e-13; 1e-7 |
| Firth with random effects | random-effect SD fixed at 0: the Firth GLM, logistf | 5e-11, 7e-7 |
| profile intervals for Poisson REML fits | lme4 `confint(glmer, method = "profile")` | 1e-4 |
| profile intervals and bootstrap with `map` | the offset model | 1e-6 |
| Bayesian: other covariance structures | the same model on the native path | posterior means within Monte Carlo error |
| Bayesian `te(x)` smooth | `s(x, bs = "cr")` (the same model) | posterior predictions 1e-3 |
| Bayesian `map` on a coefficient | the offset model | draw for draw |
| Bayesian log-posterior gradient with random effects in the zero part | finite differences | 1e-7 |
| corAR1, corCAR1, varIdent, corCompSymm (gls), varPower | nlme | 1e-11 |
| zero-inflated Poisson / NB2, `ziformula`, `dispformula` (NB2, Gamma, beta) | glmmTMB | logLik 1e-8; zi and dispersion coefficients 1e-4; SEs 1e-3 |
| profile-likelihood intervals (LMM, GLMM) | lme4 `confint(method = "profile")` | 1e-4 |
| CR2 | `sandwich::vcovHC(type = "HC2")`; dense N x N definition | 1e-13; 1e-14 |
| Bell–McCaffrey df, HTZ test | dense formulas from the Isserlis moments | 1e-8 |
| Satterthwaite df, F, p | lmerTest | df 1e-5 relative (given the same estimates) |
| Kenward-Roger df, adjusted SE, F | pbkrtest / lmerTest | df 5e-6, SE 2e-8 |
| Type III under treatment vs sum coding | itself | F identical to 2e-6 |
| CR0/CR1 | dense matrix formula | 1e-6 |
| marginal means, pairwise (Tukey), simple effects (KR), interaction contrasts, slopes, slope differences, Holm | emmeans | estimates/SE 1e-6, df 3e-4, p 1e-6 |
| Dunnett (exact multivariate t) | emmeans `adjust = "mvt"` | p within the Monte Carlo error of the multivariate t integral (2e-3) |
| ordinal latent means | emmeans on clmm | 1e-4 |
| predictions, conditional SDs | lme4 predict, condVar | 1e-5 |
| gradients, all families and links, sparse and block | finite differences | relative 1e-6 |
| C++ CR2 (low-rank per-cluster algorithm), Bell–McCaffrey df, HTZ | the dense R implementation it replaced | 1e-14 |
| analytic Jacobian of vcov(β) (Satterthwaite) | central differences; lmerTest | 1e-5; df agree with the previous finite-difference version to 1e-7 |
| C++ Kenward-Roger | the R version it replaced; pbkrtest | 1e-13; F 1e-6, df 1e-7 |
| profile intervals (secant search) | the bracketing version it replaced | 3e-7 |
| GEE independence / exchangeable | `gee` package | coefficients, robust and naive SEs, scale, α 1e-13 |
| GEE every working correlation, robust / MD / KC / FG | dense brute-force implementation | 1e-10 |
| GEE gaussian exchangeable | geepack | coefficients 1e-5, robust SEs 1e-4 |
| ordinal GEE (independence, exchangeable, unstructured global odds ratios) | ML fit; independent implementation of the estimating equations and sandwich | 1e-10 / 1e-7 |
| IPW-GEE covariance (plain and stabilized weights) | brute-force stacked M-estimation sandwich | 1e-10 |
| Bayesian log-posterior gradients (collapsed gaussian, sampled β, logistic, ordinal, NB2 + ZI, diag) | finite differences | relative 1e-7 |
| Bayesian LMM and logistic GLMM | simulation-based calibration (LMM 400 replicates, GLMM 600) | rank histograms uniform for every parameter (chi-square p \> 0.18) |
| Bayesian normal linear model with flat priors | exact multivariate-t posterior | means 1e-2, SDs within 5% |
| NB1, NB12, generalized Poisson, beta-binomial, Student t, lognormal, gaussian log link, truncated Poisson / NB1 / genpois, truncated NB2 hurdle, Tweedie, ordered beta, Bell, Gamma hurdle (ziGamma), zero-inflated genpois, NB1 `dispformula` | glmmTMB | logLik 1e-4 (most agree to 1e-6); estimates 1e-3; t df, Tweedie power and ordered-beta cutpoints 1e-3 |
| COM-Poisson, truncated COM-Poisson, skew-normal | the log-likelihood coded directly in R (series and root finding by uniroot) | logLik 1e-8 at the estimates; no better optimum found by optim from there (glmmTMB matches COM-Poisson to 4 decimals but takes 50x to 100x longer, and fails on the skew-normal example) |
| gaussian (inverse, log), Poisson (identity), binomial (log) | glmmTMB fails at its starting values on these examples | gradients checked by finite differences |
| gradients of every new family and link, zero and dispersion parts included | Richardson-extrapolated finite differences | relative 2e-6 |
| hurdle moments (fitted values, Pearson variance, E\[y \| y \> 0\]) | brute-force sums over the distribution | 1e-10 (glmmTMB’s Pearson residuals for hurdle models use a different variance) |
| [`exp()`](https://rdrr.io/r/base/Log.html), `gau()`, `mat()`, `ou()` (gaussian and Poisson), `rr(d = 2)` | glmmTMB | logLik 1e-4, fixed effects 1e-4, rr covariance 1e-3 |
| random effects in `ziformula` and `dispformula` (ZIP, NB2, gaussian, truncated NB2 hurdle) | glmmTMB | logLik 1e-4, estimates 1e-3, zi SD, predictions and zi random effects 1e-4 |
| REML for Poisson, binomial, NB2 and gaussian with a dispersion model | glmmTMB `REML = TRUE` | logLik 1e-5, estimates 1e-5, SEs 1e-5 (including the uncertainty of the variance parameters, as TMB’s sdreport) |
| `map`: fixed and tied fixed effects | the same model with an offset / a summed column | logLik 1e-8, Satterthwaite df identical |
| `map`: tied fixed effects with a fixed NB2 dispersion, fixed random-effects SD | glmmTMB `map` | logLik 1e-5, SEs 1e-4, AIC 1e-6 |
| Cox: coefficients, covariance, log-likelihood, concordance, LR / Wald / score tests (Efron, Breslow) | survival `coxph` | 7e-9; tests and concordance to the printed digits |
| Cox with strata and `cluster()` (robust covariance) | `coxph` | 7e-12 |
| Cox residuals (martingale, deviance, score, Schoenfeld, scaled Schoenfeld, dfbeta, dfbetas) | `residuals.coxph` | 1e-11 to 1e-13 |
| proportional-hazards test | `cox.zph` | 1e-13 |
| Cox survival curves and their SEs | `survfit.coxph` | to machine precision |
| Cox with a random intercept; nested random intercepts | coxme | integrated log-likelihood 5e-7 |
| Cox with a random slope | coxme | omnireg reaches a higher integrated likelihood (coxme stops early); an independent Laplace evaluation of the integrated partial likelihood reproduces both packages at their own estimates (1e-10) |
| Fine-Gray: estimates, robust SEs, curves, Schoenfeld residuals, PH test | `coxph` on survival’s `finegray` data; cmprsk `crr` | 1e-14; coefficients 3e-4, SEs 0.6% (crr’s own convergence and tie handling) |
| Fine-Gray with delayed entry (null model) | survival’s Aalen-Johansen `survfit(Surv(entry, time, status))` | 1e-15 |
| Fine-Gray with random effects | coxme on `finegray` data | 1e-6 (coxme’s tolerance) |
| Fine-Gray with interval censoring | [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md) (one cause); numerical derivatives of the likelihood; simulation | 7e-9 / 1e-7 / coverage 0.95-0.98 |
| Joint frailty (recurrent + terminal), nested gamma frailty | gamma = 0: gamma-frailty AG + Cox; variance limits: shared gamma frailty; numerical profile derivatives; simulation | 1e-7 / 2e-6 / 1e-5 / coverage 0.93-0.98 |
| Cox with a shared gamma frailty | coxph `frailty(distribution = "gamma")` | fixed variance: coefficients 1e-8, frailties 1e-7, SEs 1e-12 (against coxph’s exact `sparse = FALSE` information); estimated variance: omnireg’s integrated likelihood is equal or higher (coxph’s outer iterations stop earlier) |
| AFT: Weibull, exponential, lognormal, log-logistic; interval censoring | survival `survreg` | 1e-8; 1e-13 |
| Tobit | AER `tobit` | 3e-12 |
| AFT with a random intercept (AGQ, 25 nodes) | brute-force numerical integration | equal log-likelihood |
| MMRM: `us`, `toep`, `toeph`, `cs`, `csh`, `ar1`, `ar1h` | mmrm | REML log-likelihood 1e-6 (never lower); Satterthwaite df 1e-4 relative; `ddf = "KR-observed"` equals mmrm’s Kenward-Roger-Linear |
| `corSymm` (with `varIdent`), `corARMA`, `varComb`, `corExp` / `corGaus` with nugget | nlme `gls` | 1e-9 |
| `varConstPower`, `corRatio`, `corLin`, `corSpher` with nugget | nlme `gls` | omnireg finds a higher optimum (for `corSpher`, on macOS arm64; elsewhere they are equal); the likelihoods agree at the same parameters (1e-8) |
| multinomial logit | nnet `multinom` | log-likelihood to machine precision, SEs 6e-11 |
| multinomial with a random intercept (two categories) | glmer | 3e-5 (omnireg higher); the same deviance at the same parameters 1e-9 |
| adjacent-category logit, parallel and non-parallel | VGAM `vglm(acat)` | 1e-13 |
| cumulative logit with nominal and scale effects | ordinal `clm` | to machine precision |
| quantile regression: coefficients, objective, iid / nid / ker SEs, weights | quantreg `rq` | to machine precision |
| nonlinear mixed models (Orange, Soybean) | nlme `nlme` with tight convergence | log-likelihood 6e-10 and 5e-7, fixed effects 3e-6 (nlme’s default tolerances stop earlier) |
| nonlinear least squares | `nls` | log-likelihood to machine precision |
| Type I and II tests (lm); Type II (glm) | `anova`, car `Anova` | to machine precision; 1e-5 |
| Type I, II and III tests (LMM) | lmerTest | 1e-4 |
| GLMM fixed-effect covariance | glmmTMB (exact Hessian) | 1e-7 (lme4’s `vcov` differs by about 1%, from its approximate Hessian) |
| influence: leverage, Cook’s distance, DFBETAS (lm; glm) | `lm.influence`, `cooks.distance`, `dfbetas` (GLM DFBETAS as defined from R 4.6: one-step, from the working residuals) | 1e-12; 1e-8 |
| cluster-deletion influence (LMM) | lme4 [`influence()`](https://rdrr.io/r/stats/lm.influence.html) | Cook’s distance 1e-6, DFBETAS 2e-5 |
| VIF / GVIF | car `vif` | to machine precision |
| simulation residuals: dispersion and zero-inflation tests | DHARMa on the same simulations | equal |
| prediction performance and bootstrap optimism | rms `val.prob`, `validate` (same seed) | equal |
| WAIC | loo | equal |
| average predictions, comparisons (difference, ratio) and slopes, overall and by group | marginaleffects | estimates 1e-8, SEs 1e-5 (marginaleffects differentiates numerically) |
| delta method | car `deltaMethod` | estimate 1e-11, SE 2e-8 |
| equivalence tests (TOST) | marginaleffects `hypotheses(equivalence =)` | 1e-7 |
| Johnson-Neyman bounds | root of the t statistic by `uniroot` | 1e-7 |
| Rubin’s rules with Barnard-Rubin df (lm; logistic) | mice `pool` | 1e-13; estimates 6e-10, SEs 1e-6 |
| partial η², ε², ω² and the η² CI (lm; LMM) | effectsize | 2e-14 and 1.5e-7; 2e-9 |
| standardized coefficients (refit, basic) | effectsize `standardize_parameters` | 1e-13 |
| Cohen’s d of contrasts | emmeans `eff_size` | 1e-8 |
| simulation power | `power.t.test` | within Monte Carlo error (2,000 simulations) |
| `tidy()`, `glance()`, `augment()` (lm, glm); mixed models | broom; broom.mixed | 1e-10; random-effect values 2e-4 (lme4’s own estimates) |
| partial residuals; added-variable slopes | `residuals(type = "partial")`; the coefficient | 1e-12; 1e-13 |
| ROC AUC and its DeLong SE | pROC | to machine precision |
| fast refits ([`reg_power()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power.md), bootstrap): lm, weighted lm, LMM, Poisson and binomial GLMM, ordinal, MMRM | a full [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) fit to the new response | exact; 1e-12; 9e-9; 8e-7; 7e-6; exact |
| random slopes with AR(1) residuals (the 0.7.0 bug) | dense multivariate-normal likelihood | 1e-8 |
| RMST and its SE | survival `print(survfit, rmean =)` | 1e-13 |
| standardized survival / risks and their SEs from a Cox model | riskRegression `ate` | risks 1e-11; SEs 2e-7 without ties, equal to the numerical influence function with tied times (Breslow and Efron) |
| standardized RMST and its SE | exact integral of the standardized curve; bootstrap | equal; within bootstrap error |
| cumulative incidence, its variance, Gray’s test (stratified, `rho`, tied times) | cmprsk `cuminc` | estimates 1e-15, variances 1e-16, test statistics 1e-14 relative |
| conditional logistic regression (exact, Efron, Breslow): coefficients, SEs, log-likelihood, LR / score tests, concordance | survival `clogit` | 1e-11, 1e-12, exact |
| interval-censored Cox | icenReg `ic_sp` | log-likelihood equal or higher (by up to 2e-8), coefficients 3e-7 |
| interval-censored Cox with exact and right-censored times only | survival `coxph` (Breslow ties) | coefficients 1e-10, log-likelihood ratio 1e-10, profile SEs 2e-3 |
| interval-censored Cox with left truncation, strata, weights, exact times; with a random intercept | brute-force maximization of the same likelihood | log-likelihood equal or higher |
| log-rank and Fleming-Harrington tests (stratified) | survival `survdiff` | 1e-10 |
| Cox with exact ties (strata; delayed entry against `clogit` on the risk sets) | survival `coxph(ties = "exact")` | 1e-13 |
| Cox with `tt()` terms | survival `coxph(tt = )` | 1e-9 |
| AFT with left truncation (Weibull, lognormal, log-logistic, exponential) | flexsurv `flexsurvreg` | log-likelihood equal or higher |
| generalized gamma, generalized F, Gompertz | flexsurv `flexsurvreg` | log-likelihood equal or higher (by 3e-7 to 1.6e-3) |
| pseudo-observations (survival at times, restricted mean) | leave-one-out Kaplan-Meier refits | 1e-13 |
| RMST regression | the Kaplan-Meier restricted mean (intercept only); the bootstrap | 1e-12; SEs within bootstrap error |
| additive hazards (Lin-Ying): estimates, robust and model covariances | timereg `aalen` with `const()` | 1e-10 |
| pseudo-observations (cumulative incidence, restricted mean time lost) | leave-one-out Aalen-Johansen refits | 1e-15 |
| Aalen nonparametric additive model: cumulative coefficients, model and robust variances; delayed entry | timereg `aalen` | 1e-14 |
| mean cumulative function and its Lawless-Nadeau variance | timereg `aalen` with `cluster()`; the formula by hand | 3e-15 |
| standardized survival and RMST of parametric models (AFT, Royston-Parmar, piecewise exponential, gengamma, genF, Gompertz) and their gradients | brute-force integration (`integrate`) and numerical differentiation; flexsurv `standsurv` (parameter-only SEs) | 1e-13 (gradients 1e-10); SEs 1e-5 |
| AFT survival curves and profile RMST with SEs | the delta method on survreg’s covariance | 1e-11 |
| clustered RMST SEs | the cluster bootstrap (2,000 resamples) | within resampling error |
| Cox profile RMST | survival `survfit(coxph, newdata)` restricted mean; the bootstrap for its SE | 2e-11; within bootstrap error |
| relative survival (excess hazard) Royston-Parmar and generalized gamma models | flexsurv `flexsurvspline` / `flexsurvreg` with `bhazard` | log-likelihood equal or higher (1e-7) |
| multilevel meta-analysis (nested, crossed, known covariance V; REML and ML) | metafor `rma.mv` | its convergence tolerance (1e-8); log-likelihood equal or higher |
| structured random effects (CS, HCS, UN, ID, DIAG, AR, HAR, CAR, SPEXP, SPGAU, SPLIN, SPRAT, SPSPH, GEN; known R) | metafor `rma.mv` | log-likelihood 1e-8 (equal or higher), coefficients 1e-6 |
| trim and fill (L0, R0, Q0; counts, SEs, filled estimates) | metafor `trimfill` | equal counts; estimates 1e-8 |
| Mantel-Haenszel (OR, RR, RD) and Peto pooling, Q, I^2, CMH and Tarone tests | metafor `rma.mh`, `rma.peto` | 1e-14 |
| meta-analysis and meta-regression: tau^2 (REML, ML, DL, HE, SJ, EB, HS, FE), coefficients, SEs, Q, I^2, H^2, Knapp-Hartung, Q-profile CIs, Egger’s test | metafor `rma`, `confint`, `regtest` | 1e-8 |
| cure models (mixture, promotion-time; 3 latency distributions; right, interval and left censoring; left truncation) | direct maximization of the likelihood (`optim`), numerical Hessian | log-likelihood 1e-8; SEs 1e-6 |
| multi-state data, transition hazards and their covariances, Aalen-Johansen probabilities and SEs (Aalen and Greenwood types), expected length of stay | mstate `msprep`, `msfit`, `probtrans`, `ELOS` | equal rows; 1e-16 (with covariates, `beta = "increments"`: 1e-15) |
| Royston-Parmar (hazard, odds, normal scales; k = 0 to 3; delayed entry) | flexsurv `flexsurvspline` | log-likelihood equal or higher in all 12 settings (1e-10 to 2e-5); delayed entry 1e-9 |
| piecewise exponential | `glm` on survival’s `survSplit` data | 2e-8 |
| time-dependent AUC and Brier score (model and null) | riskRegression `Score` (`cens.model = "km"`) | exact |
| M-estimation (Huber, bisquare, Hampel) | MASS `rlm` | 1e-10 |
| MM-estimation, its covariance | robustbase `lmrob` | 1e-6 to 1e-12 (the resampled S start can reach other local optima on data built to break it, e.g. hbk); the covariance at lmrob’s own fit 1e-13 |
| robust binomial (binary and with trials) and Poisson GLMs, log and sqrt links | robustbase `glmrob` (`acc = 1e-12`) | coefficients 1e-16, covariance 1e-13 |
| survey designs: stratified with fpc, cluster, two- and three-stage with fpc and stage-2 strata, every lonely-PSU rule, Poisson, domains; design df | survey `svyglm` | 1e-14 (gaussian); 1e-8 (binomial, svyglm’s convergence); df equal |
| IPW (ATE, ATT, ATC, overlap; continuous and binary outcomes) with M-estimation SEs | WeightIt `glm_weightit` | coefficients 1e-11, SEs 3e-7 |
| AIPW influence-function SEs | Monte Carlo SD of the estimate (300 data sets) | within 1% (with extreme weights, as in `lalonde`, the bootstrap SE is larger, 1,289 vs 925; `reg_aipw(B =)` gives it) |
| E-values (RR, OR, HR, SMD) | VanderWeele and Ding (2017) formulas and published examples | exact |
| mediation, linear models with interaction | VanderWeele’s closed forms; Sobel’s SE without interaction | 1e-15; exact |
| mediation formula, Gaussian / binary / Poisson / negative binomial mediator with a logit outcome | direct numerical integration or summation | 1e-15 |
| mediation estimates and intervals | mediation `mediate` (quasi-Bayesian, 4,000 draws) | estimates within its Monte Carlo error; SEs within 2% for Gaussian mediators (for binary mediators `mediate`’s SDs are larger by its simulated-mediator noise) |
| mediation delta-method SEs | Monte Carlo SD of the estimates (800 data sets) | within 2% |
| quantile mixed model, one random effect: marginal likelihood (down to an AL scale of 0.001) | piecewise adaptive numerical integration | 1e-12 |
| quantile mixed model: maximum likelihood | Nelder-Mead on the brute-force likelihood | parameters 3e-7, equal likelihood |
| quantile mixed model with a random slope: gradient; 9 vs 25 nodes | finite differences; itself | 1e-8; estimates differ by 0.4% of their SE |
| quantile mixed model SEs (cluster sandwich) | Monte Carlo SD (300 data sets); cluster bootstrap | within 5%; within bootstrap error |
| joint model marginal likelihood (random intercept, piecewise-constant baseline) | direct numerical integration with the exact cumulative hazard | 5e-13 |
| joint model on `pbc2` (value; value and slope) | JMbayes2 `jm` posterior means (B-spline baseline) | association 1.232 vs 1.250; 1.011 / 3.23 vs 1.048 / 3.03 |
| multi-response LMM | glmmTMB on the stacked data with an observation-level [`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md) term; nlme `lme` with `corSymm` and `varIdent` | log-likelihood equal to 7 digits, estimates 1e-5; 1e-6 |
| multinomial Laplace gradient; block-diagonal version | finite differences; the dense version | 1e-7; 1e-14 |
| Bayesian Cox, multinomial, quantile and nonlinear models: log-posterior gradients | finite differences | relative 1e-6 |
| Bayesian Cox and multinomial with flat priors (n = 2,000) | maximum likelihood estimates and SEs | posterior means within 0.05 SE, posterior SDs within 5% |

## Speed

`options(omnireg.threads = k)` sets the threads for the C++ loops
(default: the physical cores; 2 under `_R_CHECK_LIMIT_CORES_`). The
per-observation work of generalized mixed models (weights, scores,
deviance terms, the Laplace gradient’s third-derivative terms), the
joint-model and quantile-mixed-model likelihoods, mediation integrals
and the standardized-survival influence functions run in threads; sums
are formed in row order after the parallel part, so results do not
depend on the thread count. Bayesian chains run in threads, each with
its own random stream. Refits (bootstrap, simulation power,
cluster-deletion influence) run in parallel under a `future` plan.

Dense linear algebra in the mixed-model engine uses the BLAS and LAPACK
that R links or Eigen’s own kernels, whichever is faster on the machine
(timed once per session; `options(omnireg.blas = "blas" | "eigen")`
chooses). R’s reference BLAS, the default on macOS and Windows, is
several times slower than Eigen; with an optimized BLAS (Accelerate,
OpenBLAS, MKL) the BLAS is used.

Seconds for one call with one thread for every package
(`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`,
`options(omnireg.threads = 1)`, `glmmTMBControl(parallel = 1)`), after
one untimed small fit per package; median of 5 runs below 1 s, 3 below
30 s, else 1. “Fit” is the fitting call alone; “+ table” adds the
coefficient table with p values (Satterthwaite df from lmerTest for
lme4; z tests for the GLMMs). Δcrit is omnireg’s REML criterion (LMMs)
or -2 log-likelihood (GLMMs) minus the reference’s, each at its own
estimates; negative means omnireg’s optimum is better.
`tools/benchmarks/bench_fits.R full` (data generators and seed in the
script); R 4.5.3, Ubuntu 24.04, a 2-core cloud machine; omnireg
1.0.0.9000, lme4 2.0.6, lmerTest 3.2.1, glmmTMB 1.1.14; 2026-12-24.

LMMs (REML) vs lme4:

| scenario | n | lme4 fit | omnireg fit | speedup | lmerTest + table | omnireg + table | speedup | Δcrit |
|----|----|----|----|----|----|----|----|----|
| L1 `(1 \| g)` | 1,000,000 | 9.24 | 0.265 | 35x | 20.1 | 0.295 | 68x | 3e-7 |
| L2 `(1 + x \| g)` | 1,000,000 | 19.1 | 0.703 | 27x | 46.8 | 1.21 | 39x | -2e-7 |
| L3 crossed `(1 \| subj) + (1 \| item)` | 1,000,000 | 53.2 | 2.43 | 22x | 146 | 3.24 | 45x | 1e-7 |
| L4 maximal `(1 + a*b \| subj) + (1 + a*b \| item)` | 64,000 | 216 | 2.40 | 90x | 542 | 5.24 | 103x | -8.9e-6 |
| L5 nested `(1 \| school/class)` | 1,000,000 | 22.5 | 0.616 | 37x | 46.1 | 0.728 | 63x | -1.4e-5 |

At n = 1,000 to 100,000 the speedups are 8x to 30x. The vector-valued
block path stacks each level’s neighbour blocks and updates the Schur
complement with BLAS rank-k updates where the neighbourhoods are dense,
column by column where they are sparse. The covariance parameters are
fitted by Newton’s method with the average-information matrix and the
exact gradient (2 to 8 iterations).

GLMMs (Laplace):

| scenario | n | glmer fit | glmmTMB fit | omnireg fit | vs glmer | vs glmmTMB | glmer + table | glmmTMB + table | omnireg + table | Δcrit glmer | Δcrit glmmTMB |
|----|----|----|----|----|----|----|----|----|----|----|----|
| G1 binomial `(1 \| g)` | 100,000 | 19.1 | 13.6 | 0.402 | 48x | 34x | 20.0 | 11.9 | 0.563 | -0.089 | -1e-7 |
| G2 binomial `(1 + x \| g)` | 100,000 | 62.6 | 15.5 | 0.936 | 67x | 17x | 57.9 | 18.2 | 0.777 | -0.48 | -1e-7 |
| G3 Poisson crossed | 100,000 | 26.6 | 22.0 | 0.740 | 36x | 30x | 30.9 | 23.1 | 0.753 | -1.7e-5 | 0 |

glmer stops short of the optimum that omnireg and glmmTMB reach in G1
and G2 (-2 log-likelihood higher by 0.09 and 0.48;
`tools/validation/DISCREPANCIES.md`). Repeated runs of the same call
vary by about 20% on this machine.

Many small models, as in power analyses and simulation studies
(`tools/benchmarks/bench_simulation.R`, 500 cluster-randomized trials
per condition, each fitted by all three packages; one thread;
milliseconds per fit, including the coefficient table with p values;
coverage of the 95% interval of the treatment effect, Monte Carlo SE
about 0.01; Satterthwaite intervals for omnireg and lmerTest, z
intervals for glmmTMB and all binomial fits):

| outcome | clusters x size | ICC | effect | omnireg ms | lme4 ms | glmmTMB ms | coverage omnireg / lme4 / glmmTMB |
|----|----|----|----|----|----|----|----|
| gaussian | 10 x 10 | 0.05 | 0 | 6.6 | 56 | 70 | 0.954 / 0.954 / 0.936 |
| gaussian | 30 x 10 | 0.05 | 0 | 6.3 | 55 | 72 | 0.970 / 0.970 / 0.968 |
| gaussian | 10 x 10 | 0.20 | 0 | 6.7 | 57 | 67 | 0.962 / 0.962 / 0.926 |
| gaussian | 30 x 10 | 0.20 | 0 | 6.8 | 60 | 76 | 0.946 / 0.946 / 0.940 |
| gaussian | 10 x 10 | 0.05 | 0.3 | 6.3 | 53 | 66 | 0.972 / 0.972 / 0.958 |
| gaussian | 30 x 10 | 0.05 | 0.3 | 6.9 | 60 | 77 | 0.928 / 0.928 / 0.916 |
| gaussian | 10 x 10 | 0.20 | 0.3 | 6.3 | 53 | 61 | 0.954 / 0.954 / 0.918 |
| gaussian | 30 x 10 | 0.20 | 0.3 | 6.0 | 53 | 67 | 0.956 / 0.956 / 0.948 |
| binomial | 10 x 20 | 0.10 | OR 1 | 7.0 | 67 | 59 | 0.884 / 0.884 / 0.884 |
| binomial | 30 x 20 | 0.10 | OR 1 | 8.4 | 101 | 71 | 0.936 / 0.934 / 0.936 |
| binomial | 10 x 20 | 0.10 | OR 1.5 | 6.6 | 66 | 58 | 0.908 / 0.908 / 0.908 |
| binomial | 30 x 20 | 0.10 | OR 1.5 | 9.0 | 109 | 77 | 0.938 / 0.934 / 0.938 |

No fit failed or warned in any package. omnireg and lme4 reach the same
estimates: bias, empirical SE and coverage agree to the digits shown for
the linear models and within 0.002 for the binomial ones. The z
intervals cover less with 10 clusters, as do all the binomial fits,
which use z tests. The full table, with the boundary fits, bias,
empirical SEs and rejection rates, is printed by the script;
`tools/benchmarks/README.md` lists what is held equal across packages.
The single-fit benchmark (`bench_fits.R`, 10,000 rows) gives 18x to 25x
over lmerTest and 64x to 97x over glmmTMB for the linear models and 27x
and 31x over glmer and glmmTMB for a binomial GLMM. A crossed Poisson
GLMM in which one variance is near zero runs only 3.8x and 2.5x faster:
there the Newton iterations hand over to L-BFGS-B (0.34 s against 0.07 s
when the variance is well away from zero).

Inference is cheap on top of the fit. Satterthwaite reuses the analytic
gradient. Kenward-Roger works in the q-dimensional random-effects space
(Woodbury identities), never with n x n matrices, so it handles designs
where pbkrtest runs out of memory.

Post-fit work at scale (crossed `(x | g) + (1 | h)`, this machine,
seconds):

| step | before (R) | now (C++) |
|----|----|----|
| CR2 covariance with its df and joint tests, n = 50,000, 1,000 clusters | 3.9 | 0.12 |
| the same, n = 1,000,000, 10,000 clusters | out of memory | 2.9 |
| CR2 with 5 clusters of 20,000 rows | refused (\> 3,000 rows) | 0.1 |
| Kenward-Roger summary, n = 50,000 (q = 2,200) | 6.4 | 2.4 |
| Satterthwaite summary, n = 1,000,000 | 8.7 | 5.9 |
| Type III anova, n = 1,000,000 | 1.4 | 0.17 |
| profile intervals, n = 5,000 | 2.75 | 1.30 |
| [`predict()`](https://rdrr.io/r/stats/predict.html) on the fitting data (repeated) | 0.025 per call | 0.0006 per call |
| [`simulate()`](https://rdrr.io/r/stats/simulate.html), n = 1,000,000 | 0.55 | 0.04 |
| diagnostics plot, n = 1,000,000 (build + render) | loess on every point | 0.65 + 0.74 |

GEE against geepack: 11x faster at 100,000 rows; 1.8 s at 1,000,000 rows
in 100,000 clusters.

Bayesian fits (4 chains x 2,000 iterations unless stated): sleepstudy
LMM 0.4 s; cbpp logistic GLMM 0.3 s; a 50,000-row crossed LMM (2 chains
x 600) 137 s, since every NUTS step needs a full gradient (about 10 ms
at that size).

Families and structures that glmmTMB fits (seconds, median of 3 runs;
one random intercept, n = 1,500 unless stated):

| model | glmmTMB | omnireg | speedup |
|----|----|----|----|
| NB1 | 0.42 | 0.09 | 4.6x |
| generalized Poisson | 0.13 | 0.07 | 1.9x |
| beta-binomial | 1.48 | 0.10 | 14.5x |
| Student t | 0.17 | 0.11 | 1.6x |
| lognormal | 0.53 | 0.13 | 4.2x |
| Tweedie | 0.57 | 0.16 | 3.5x |
| ordered beta | 1.28 | 0.13 | 10.1x |
| truncated NB2 hurdle | 0.66 | 0.10 | 6.9x |
| COM-Poisson | 53.2 | 0.49 | 108x |
| Poisson, REML | 0.13 | 0.02 | 6.9x |
| zero-inflated Poisson with a random intercept in `ziformula` | 0.21 | 0.15 | 1.4x |
| truncated NB2 hurdle with a random intercept in `ziformula` | 0.59 | 0.17 | 3.5x |
| NB2 with a random intercept in `dispformula` | 0.63 | 0.25 | 2.5x |
| [`exp()`](https://rdrr.io/r/base/Log.html) spatial LMM, 100 positions, n = 500 | 0.32 | 0.03 | 12.2x |
| [`exp()`](https://rdrr.io/r/base/Log.html) spatial Poisson GLMM, 100 positions, n = 500 | 0.29 | 0.07 | 3.9x |
| [`exp()`](https://rdrr.io/r/base/Log.html) spatial LMM, 200 positions, n = 1,000 | 1.21 | 0.09 | 13.4x |
| [`exp()`](https://rdrr.io/r/base/Log.html) spatial Poisson GLMM, 200 positions, n = 1,000 | 1.12 | 0.41 | 2.7x |

Generalized additive models, n = 20,000, REML (seconds; mgcv’s `gam`
gets random effects as `s(g, bs = "re")`; the last column is
`pql = TRUE`, bam’s method):

| model | mgcv gam | mgcv bam | omnireg | omnireg PQL |
|----|----|----|----|----|
| gaussian `s(x) + s(w)` | 1.51 | 0.73 | 0.37 |  |
| gaussian `te(x, z) + s(w)` | 1.26 | 0.43 | 0.23 |  |
| Poisson `te(x, z) + s(w)` | 1.40 | 1.24 | 0.75 | 0.28 |
| Poisson `ti(x) + ti(z) + ti(x, z)` | 0.67 | 0.28 | 0.88 | 0.14 |
| gaussian `te(x, z) + s(w) + (1 \| g)`, 200 groups | 34.1 | 0.98 | 0.23 |  |
| Poisson `te(x, z) + s(w) + (1 \| g)`, 200 groups | 40.4 | 5.49 | 1.04 | 0.38 |
| n = 200,000, `discrete = TRUE`: gaussian `te(x, z) + s(w) + (1 \| g)` |  | 0.60 | 0.58 |  |
| n = 200,000, `discrete = TRUE`: Poisson `te(x, z) + s(w) + (1 \| g)` |  | 1.24 | 5.23 | 0.94 |

The Laplace fit of the `ti()` model is the one case slower than mgcv’s
`gam`. A term there is penalized to its null space, and the optimizer
probes whether a restart from the middle of that parameter’s range finds
a better optimum.

The new families are written once in C++ as a log-likelihood and
evaluated on truncated Taylor polynomials (“jets”), which give the exact
derivatives the Laplace gradient needs; each step asks only for the
order it uses. COM-Poisson solves for its rate once in doubles and
builds the derivatives from the cumulants of one series pass; the
Tweedie series does not involve the mean and is computed once per
observation and dispersion value. With random effects in the zero or
dispersion model, each observation’s derivatives in the two or three
linear predictors come from a few directional jets; for positive counts
and hurdle zeros the zero model separates and its derivatives are
written out. Spatial and other wide terms (nearly dense random-effects
matrices) use compressed design rows, LAPACK Cholesky and inverse, and
BLAS products, and the structure’s Jacobian is computed once per
parameter value.

Penalized regression (seconds, this machine, one path of the default
length; the reference fitted at the same penalties; O’Connell’s
procedure with 80 partitions and 2 threads, against cvlambda 0.4.0 on
the same partitions):

| task | reference | omnireg | speedup |
|----|----|----|----|
| lasso, gaussian, n = 10,000, p = 400 | glmnet 0.285 | 0.079 | 3.6 |
| lasso, binomial, n = 10,000, p = 400 | glmnet 0.749 | 0.574 | 1.3 |
| lasso, Poisson, n = 10,000, p = 400 | glmnet 0.522 | 0.480 | 1.1 |
| lasso, gaussian, n = 500, p = 20,000 | glmnet 0.653 | 0.276 | 2.4 |
| lasso, binomial, n = 500, p = 20,000 | glmnet 0.666 | 0.347 | 1.9 |
| lasso, gaussian, sparse 2%, n = 5,000, p = 2,000 | glmnet 0.084 | 0.084 | 1.0 |
| Cox (Efron), n = 5,000, p = 200 | glmnet 0.253 | 0.097 | 2.6 |
| Cox (Efron), n = 1,000, p = 5,000 | glmnet 5.31 | 2.01 | 2.6 |
| multinomial, 4 classes, ungrouped / grouped, n = 5,000, p = 200 | glmnet 0.721 / 1.547 | 0.622 / 1.154 | 1.2 / 1.3 |
| three gaussian responses, n = 5,000, p = 200 | glmnet 0.214 | 0.148 | 1.4 |
| MCP gaussian, n = 5,000, p = 200 / n = 500, p = 3,000 | ncvreg 0.345 / 0.170 | 0.017 / 0.036 | 20 / 4.7 |
| MCP binomial, n = 5,000, p = 200 / n = 500, p = 3,000 | ncvreg 1.340 / 0.478 | 0.212 / 0.600 | 6.3 / 0.8 |
| group lasso gaussian, n = 5,000, p = 200 / n = 500, p = 3,000 | grpreg 0.165 / 0.277 | 0.083 / 0.055 | 2.0 / 5.0 |
| group lasso binomial, n = 5,000, p = 200 / n = 500, p = 3,000 | grpreg 0.633 / 0.499 | 0.351 / 0.162 | 1.8 / 3.1 |
| O’Connell’s procedure, gaussian, n = 2,000, p = 200 | cvlambda 25.4 | 2.6 | 9.8 |
| O’Connell’s procedure, gaussian, n = 400, p = 2,000 | cvlambda 42.1 | 6.7 | 6.3 |
| O’Connell’s procedure, binomial, n = 2,000, p = 200 / n = 500, p = 1,000 | cvlambda 22.4 / 16.3 | 10.7 / 8.0 | 2.1 / 2.0 |
| O’Connell’s procedure, Poisson, n = 1,500, p = 80 | cvlambda 3.5 | 1.9 | 1.9 |
| status knots of the path, gaussian lasso, n = 400, p = 2,000 | bisection 30.2 | 0.22 | 137 |
| status knots of the path, binomial lasso, n = 2,000, p = 200 / n = 500, p = 1,000 | bisection (2 threads) 7.1 / 13.1 | 0.78 / 1.78 | 9 / 7 |

The one slower row is MCP for a binomial model with p \> n near the end
of the path, where the penalty is flat past gamma lambda and the fit
runs toward separation; the path stops there once the deviance ratio
passes 0.99 (as ncvreg’s does). ncvreg’s GLM fits use a rescaled
objective whose solutions are not stationary for the stated one, so the
two do not do the same work there. The procedure’s remaining time is the
fold fits along the grid and at every slope point, which run in parallel
over partitions.

Survival, repeated-measures and diagnostics (seconds, this machine):

| task | reference | omnireg |
|----|----|----|
| Cox with a random intercept | coxme 0.22 | 0.18 |
| Cox with a random slope | coxme 4.7 | 2.0 |
| Cox with a gamma frailty, 1,000 groups, n = 10,000 | coxph 0.56 | 0.20 |
| Cox with a gamma frailty, 2,000 groups, n = 40,000 | coxph 5.0 | 1.6 |
| MMRM on `fev_data`, seven structures | mmrm 0.03 to 0.04 | 0.01 to 0.06 |
| quantile regression, n = 5,000 | quantreg `br` | the same |
| cluster-deletion influence for an LMM | lme4 [`influence()`](https://rdrr.io/r/stats/lm.influence.html) | 15x faster |

Newer models (this machine, seconds):

| task | reference | omnireg |
|----|----|----|
| standardized survival with SEs (Cox, n = 20,000, 2 threads) | riskRegression `ate` 25.5 | 1.6 |
| conditional logistic regression, large matched sets | survival `clogit` 0.054 | 0.018 |
| interval-censored Cox, n = 20,000, 14 inspection times | icenReg `ic_sp` 4.8 | 0.06 |
| interval-censored Cox, n = 100,000, continuous inspection times (45,878 Turnbull intervals) | icenReg `ic_sp` 22.2 | 1.5 |
| log-rank test, n = 2,000,000 | survival `survdiff` 6.1 | 2.3 |
| Royston-Parmar, five fits | flexsurv `flexsurvspline` 0.57 | 0.051 |
| joint model on `pbc2` (value association) | JMbayes2 `jm` (MCMC) 35 | 3.1 |
| multivariate meta-analysis, 1,000 studies, 2,002 estimates, unstructured 3 x 3 (`struct = "UN"`) | metafor `rma.mv` 178 (45 with `sparse = TRUE`) | 0.5 |
| multi-response LMM, 2 outcomes, 400 rows | glmmTMB (stacked) 0.28 | 0.03 |
| multinomial GLMM, n = 2,000, 100 groups, 3 logits | 0.7.0 (numerical gradients) 8.0 | 1.45 |
| binomial GLMM, n = 300,000, 1 / 2 threads |  | 1.35 / 0.73 |
| negative binomial GLMM, n = 300,000, 1 / 2 threads |  | 5.7 / 3.1 |

## How the engine works

- **Data pass:** Z is never formed. Each random-effects term is stored
  as integer level codes plus its model matrix, and one pass builds Z’Z
  as dense blocks between levels.
- **Factorization:** a sparse Cholesky with a fixed pattern (AMD once),
  or, for crossed designs, block elimination of the largest factor with
  a dense Schur complement factored by LAPACK.
- **Gradients:** exact for every family. The trace terms come from a
  Takahashi selected inverse, and the Laplace gradient uses the envelope
  theorem plus one adjoint solve.
- **Optimization:** L-BFGS-B, typically in 5 to 50 iterations against
  lme4’s 13 to 1,100 derivative-free evaluations.
- **Structures:** covariance structures map their parameters to the
  Cholesky factor, with a chain-rule gradient. Residual structures
  whiten the data within clusters.

## Conventions worth knowing

- A linear model without random effects or residual structure follows
  [`lm()`](https://rdrr.io/r/stats/lm.html): σ from the residual df, and
  the log-likelihood, AIC and likelihood-ratio tests at the ML variance.
  `REML = TRUE` given explicitly keeps the REML criterion (as `gls`).
- Residuals and fitted values follow glm and lme4: Pearson and deviance
  residuals are not divided by the dispersion (`type = "normalized"`
  divides by sigma and whitens a residual correlation, as nlme),
  binomial models with trials give proportions, and aliased coefficients
  are `NA` in [`coef()`](https://rdrr.io/r/stats/coef.html) (as
  [`lm()`](https://rdrr.io/r/stats/lm.html)) while
  [`fixef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md)
  keeps the estimable ones (as lme4).
- Kenward-Roger uses the expected information by default (pbkrtest,
  SAS); `ddf = "KR-observed"` uses the observed information (mmrm’s
  default).
- Effect plots and typical-value predictions set numeric variables to
  their means and factors to their reference level (ggeffects’
  convention).
- Penalized fits follow glmnet’s objective for the lasso, elastic net
  and ridge (the squared-error response is standardized, penalty factors
  are rescaled to sum to the number of predictors), ncvreg’s for MCP and
  SCAD (the response is not standardized) and grpreg’s for group
  penalties. The default convergence threshold is glmnet’s `1e-7`, but
  the internal criterion is ten times tighter, so default fits are
  closer to the exact solution than glmnet’s. Cross-validation curves
  are those of fold fits at the grid penalties; glmnet 5.0’s
  `cv.glmnet()` curves differ from refitting each fold at those
  penalties by up to 0.2%.

## Not yet included

- Bayesian fits with residual correlation or variance structures, or
  with tied covariance parameters in `map`. Bayesian effects that
  involve `s()` smooths hold the smooth’s penalized coefficients at
  their posterior-mean estimates.
- AGQ with crossed grouping factors (nested factors are integrated level
  by level; crossed ones use the Laplace approximation).
- CR2 when random effects cross the clusters (smooth terms included):
  observations in different clusters are then correlated, so the
  clusters are not independent and the bias-reduced correction is not
  defined (clubSandwich refuses these models too). CR0/CR1 work there.
- Kenward-Roger beyond n = 4,000 when no set of random-effect terms with
  at most 500 columns separates the observations into blocks of at most
  2,000; Satterthwaite covers these.
- Marginal (bam-style) discretization of tensor products: they are
  binned jointly (200 values per axis).
- Group penalties in mixed models, and selection of correlated
  (unstructured) random effects; cross-validation over the relaxed
  lasso’s blend parameter (the relaxed fit is the full refit);
  O’Connell’s procedure for multinomial and Cox models (they use
  cross-validation).
- Robust linear mixed models with correlated random effects
  (unstructured blocks); diagonal terms are fitted. Survey-weighted
  mixed models with more than two levels or crossed factors.
- Natural (as opposed to interventional) effects under exposure-induced
  mediator-outcome confounding, which are not identified (lavaan-style
  path models are out of scope).
- `nAGQ > 1` and analytic Laplace gradients for multinomial models with
  crossed random effects (they use the dense path).

The internal engine functions
[`engine_dev()`](https://nateoconnellphd.github.io/omnireg/reference/omnireg-internal.md)
and
[`engine_grad()`](https://nateoconnellphd.github.io/omnireg/reference/omnireg-internal.md)
return the unpenalized (RE)ML or Laplace deviance and its exact gradient
for any parameter vector, so a penalized optimizer only needs to add its
own term.

# Fit a regression model, with or without random effects

`reg()` fits linear, generalized linear, ordinal, beta and zero-inflated
models, with or without random effects, by (RE)ML or Laplace/adaptive
Gauss-Hermite quadrature.

## Usage

``` r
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

## Arguments

- formula:

  lme4-style formula. Random-effects terms: (1 \| g), (1 + x \| g), (x
  \|\| g), nested (1 \| a/b) and crossed terms. Covariance structures
  wrap a term: diag(), homdiag(), cs(), homcs(), ar1(), hetar1(),
  toep(), homtoep(), propto(term, K); us() is the default. Penalized
  smooths: s(x), s(x, by = f), te(x, z) (mgcv bases, smoothing
  parameters by (RE)ML). Regression splines ns(), bs(), poly() and rcs()
  can be used as fixed terms.

- data:

  data frame

- family:

  gaussian(), binomial(link), poisson(), nbinom2(), Gamma("log"),
  beta_family(), cumulative(link) (ordinal cumulative link),
  cratio(link) (continuation ratio). With the gaussian family an
  ordered-factor response is modeled as continuous on its level codes 1,
  ..., K (with a warning when `family` is not given, pointing to
  cumulative()); an unordered factor or character response stops. A
  family written as a call to its constructor, such as
  [`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md)
  or
  [`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  is omnireg's even where a package attached later (timereg, glmmTMB,
  VGAM) has a function of that name; so is a penalty such as
  [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  (survival).

- REML:

  restricted maximum likelihood. The default (NULL) is TRUE for linear
  mixed models (profiled REML) and FALSE otherwise; TRUE for other
  families integrates the fixed effects out with the random effects in
  the Laplace approximation (flat prior), as glmmTMB's REML = TRUE.

- weights:

  prior weights (precision weights for gaussian; for binomial with a
  proportion response, the number of trials), or a residual variance
  function
  ([`var_ident()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  [`var_power()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  ...; nlme's are accepted)

- offset:

  offset added to the linear predictor

- correlation:

  residual correlation within clusters for linear mixed models: an nlme
  correlation
  ([`car1()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`arma()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`symm()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  spatial
  [`sp_exp()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  ..., the visit structures
  [`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md),
  [`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md),
  [`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md),
  [`toep()`](https://nateoconnellphd.github.io/omnireg/reference/us.md);
  nlme's corStruct objects are accepted), e.g. car1(time \| id)

- cov:

  named list of custom covariance structures (reg_cov()) for
  random-effects terms, by grouping-factor name

- ziformula:

  one-sided formula for the zero-inflation probability (logit link;
  fixed effects), e.g. ~ 1 or ~ x; Poisson and nbinom2 families. Default
  ~0 (none)

- dispformula:

  one-sided formula for the log dispersion (NB2 size k, Gamma shape,
  beta precision); default ~1 (constant)

- penalty:

  "none", "firth" (Firth's bias-reduction penalty; binomial and Poisson
  models without random effects), or a penalty for penalized regression:
  [`lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`elastic_net()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`mcp()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`scad()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`sparse_group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  (gaussian, binomial, Poisson and other GLM families, multinomial,
  several gaussian responses (`cbind(y1, y2) ~ ...`) and Cox models;
  with random-effects terms, the fixed effects of linear and generalized
  linear mixed models, see the "Mixed models" section of
  [reg_penalties](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)).
  The penalty level is chosen as `tune` says. Penalized fits give no
  standard errors.

- tune:

  for penalized fits: how the penalty level is chosen,
  [`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)
  (default: O'Connell's procedure for the lasso and elastic net,
  cross-validation otherwise; BIC for mixed models)

- nAGQ:

  number of adaptive Gauss-Hermite points per random-effect dimension (1
  = Laplace); \> 1 needs the random-effects terms on one grouping
  factor, or on factors nested in one another (integrated level by
  level)

- contrasts:

  contrasts for factors, as in model.matrix

- control:

  list: factr, pgtol, maxit, m (L-BFGS-B settings)

- method:

  "likelihood" (default: ML, REML or Laplace / quadrature) or "bayes"
  (posterior sampling of the same model by NUTS; see prior, chains,
  iter). Gaussian models integrate the random effects out analytically.

- start:

  optional list(psi = , beta = , extra = ) of starting values

- id:

  cluster variable: giving it fits generalized estimating equations
  (GEE) instead of a likelihood model. The formula then has no
  random-effects terms.

- corstr:

  GEE working correlation: "independence" (default), "exchangeable",
  "ar1", "m-dependent", "unstructured" or "fixed". With
  `family = cumulative()` (ordinal GEE: a cumulative-link marginal
  model, Lipsitz, Kim and Zhao 1994) the working association between two
  responses of a cluster is a global odds ratio: "independence" (the
  estimates are the cumulative-link ML estimates, with cluster-robust
  covariance), "exchangeable" (one odds ratio for all pairs) or
  "unstructured" (one per pair of waves), estimated by moment equations;
  the robust, CR1 and model-based covariances are available

- waves:

  GEE: position of each observation within its cluster (time); default
  the data order

- Mv:

  GEE: number of lags for "m-dependent"

- R:

  GEE: the working correlation matrix for corstr = "fixed" (one row per
  wave)

- scale_fix, scale_value:

  GEE: fix the scale parameter at scale_value instead of estimating it

- prior:

  priors for method = "bayes", from reg_prior(); default flat on fixed
  effects, uniform on SDs, LKJ(1)

- chains, iter, warmup:

  number of chains, iterations per chain (including warmup), warmup
  iterations

- adapt_delta:

  target acceptance rate of the step-size adaptation (raise toward 0.95
  after divergences)

- max_treedepth:

  maximum NUTS tree depth

- seed:

  random seed for the chains

- factorization:

  sparse-matrix method: "auto", "sparse" or "block"

- map:

  fix or tie parameters, as glmmTMB's map: a list with any of `beta`
  (fixed effects), `cov` (covariance parameters, in the order of
  `fit$map$names`), `zi`, `disp` (zero-inflation and dispersion
  coefficients) and `family` (family parameters). Each is a vector with
  one entry per parameter: NA fixes the parameter at its value in
  `start` (`start$beta`, `start$psi`, `start$extra`; the default start
  otherwise) and equal values tie parameters to one estimate.

- select:

  smooth-term selection (as mgcv's `select = TRUE`): each smooth also
  gets a penalty on its null space, so the whole term can be shrunk out
  of the model

- discrete:

  for large data with smooth terms (as mgcv's `bam(discrete = TRUE)`):
  the smooths' covariates are rounded to an equal-spaced grid (1000
  values for one-variable smooths, 200 per axis for two-variable
  smooths, 40 for more; or a number of values given here), and the
  engine forms its cross-products over the distinct basis rows instead
  of all observations. An approximation: the fit is the model for the
  rounded covariates.

- pql:

  fit binomial and poisson models by penalized quasi-likelihood
  (performance iteration, as
  [`mgcv::bam`](https://rdrr.io/pkg/mgcv/man/bam.html)): each step fits
  the weighted gaussian working model by REML (or ML), with the scale
  held at 1. Much faster than the Laplace fit for large data; the
  estimates are PQL's, which can be biased for binary data with large
  variance components. Every method then works on the fit as usual. With
  a `penalty` and random effects, `pql = TRUE` fits the penalized GLMM
  by penalized quasi-likelihood (as glmmLasso) instead of the penalized
  Laplace likelihood.

- design:

  a complex survey design from svy_design(): design-weighted estimates
  with linearization standard errors. With random effects (one grouping
  factor, Gaussian, binomial or Poisson), a two-level model by
  multilevel pseudo-likelihood with
  `svy_design(weights = ~ cluster_weight + unit_weight)` and the
  design-based sandwich covariance

- mediation:

  causal mediation:
  [`reg_medspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medspec.md)
  with the mediator models; `formula` is then the outcome model, each
  mediator model is fitted with the same data, weights and other
  arguments, and the result is that of
  [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)
  on the fits

- nonlinear:

  nonlinear mixed model:
  [`reg_nlspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md);
  `formula` is `response ~ nonlinear expression` (fitted by
  [`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md))

- multi:

  several responses with shared random effects and correlated residuals:
  [`reg_mvspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md);
  `formula` is a list of formulas, one per response (fitted by
  [`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md))

- joint:

  joint longitudinal and survival model:
  [`reg_jmspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md);
  `formula` is the longitudinal mixed model, fitted first, then the
  joint model by
  [`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md)

- causal:

  average treatment effects by weighting:
  [`reg_causalspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md);
  `formula` is the outcome model `y ~ treatment` (IPW) or
  `y ~ covariates` (AIPW), fitted by
  [`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md)
  or
  [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md)

- na.action:

  rows with missing values are left out of the fit; `na.omit` (default)
  gives residuals, fitted values and predictions for the rows used,
  `na.exclude` pads them with `NA` to one value per row of `data`,
  `na.fail` stops when any row is incomplete

## Details

Every argument that is given acts on the fit: an argument the chosen
kind of model cannot use is an error rather than silently ignored.
Arguments at their defaults, and `start`, `control` and `factorization`,
are always accepted.

## Lifecycle

Stable, except these experimental parts (validated by simulation,
internal consistency or against a reference for part of the model class;
their interface and defaults may change): Bayesian fits
(`method = "bayes"`), quantile regression with random effects, robust
(DAS-tau) mixed models, survey-weighted mixed models, and penalized fits
with random effects. See the README's Maturity section.

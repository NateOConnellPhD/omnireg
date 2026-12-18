# Fit a regression model, with or without random effects

\`reg()\` fits linear, generalized linear, ordinal, beta and
zero-inflated models, with or without random effects, by (RE)ML or
Laplace/adaptive Gauss-Hermite quadrature.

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
  scale.fix = FALSE,
  scale.value = 1,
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
  design = NULL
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
  cratio(link) (continuation ratio)

- REML:

  restricted maximum likelihood. The default (NULL) is TRUE for linear
  mixed models (profiled REML) and FALSE otherwise; TRUE for other
  families integrates the fixed effects out with the random effects in
  the Laplace approximation (flat prior), as glmmTMB's REML = TRUE.

- weights:

  prior weights (precision weights for gaussian; for binomial with a
  proportion response, the number of trials), or an nlme variance
  function (varIdent, varPower, varExp)

- offset:

  offset added to the linear predictor

- correlation:

  residual correlation within clusters for linear mixed models: an nlme
  corStruct (corAR1, corCAR1, corCompSymm), e.g. corAR1(form = ~ time \|
  id)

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
  \[lasso()\], \[elastic_net()\], \[ridge()\], \[mcp()\], \[scad()\],
  \[group_lasso()\], \[sparse_group_lasso()\], \[adaptive_lasso()\]
  (fixed effects only; gaussian, binomial, Poisson and other GLM
  families, multinomial, several gaussian responses (\`cbind(y1, y2) ~
  ...\`) and Cox models). The penalty level is chosen as \`tune\` says.
  Penalized fits give no standard errors.

- tune:

  for penalized fits: how the penalty level is chosen, \[reg_tune()\]
  (default: O'Connell's procedure for the lasso and elastic net,
  cross-validation otherwise)

- nAGQ:

  number of adaptive Gauss-Hermite points (1 = Laplace); \> 1 needs a
  single scalar random-effects term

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
  "ar1", "m-dependent", "unstructured" or "fixed"

- waves:

  GEE: position of each observation within its cluster (time); default
  the data order

- Mv:

  GEE: number of lags for "m-dependent"

- R:

  GEE: the working correlation matrix for corstr = "fixed" (one row per
  wave)

- scale.fix, scale.value:

  GEE: fix the scale parameter at scale.value instead of estimating it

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

  fix or tie parameters, as glmmTMB's map: a list with any of \`beta\`
  (fixed effects), \`cov\` (covariance parameters, in the order of
  \`fit\$map\$names\`), \`zi\`, \`disp\` (zero-inflation and dispersion
  coefficients) and \`family\` (family parameters). Each is a vector
  with one entry per parameter: NA fixes the parameter at its value in
  \`start\` (\`start\$beta\`, \`start\$psi\`, \`start\$extra\`; the
  default start otherwise) and equal values tie parameters to one
  estimate.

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
  variance components. Every method then works on the fit as usual.

- design:

  a complex survey design from svy_design(): design-weighted estimates
  with linearization standard errors

## Details

Every argument that is given acts on the fit: an argument the chosen
kind of model cannot use is an error rather than silently ignored.
Arguments at their defaults, and \`start\`, \`control\` and
\`factorization\`, are always accepted.

# Meta-analysis and meta-regression

`reg(yi ~ mods, data, family = meta_reg(~ vi))` fits the random-effects
(or fixed-effect) meta-analysis model y_i = x_i'beta + u_i + e_i, u_i ~
N(0, tau^2), e_i ~ N(0, v_i) with known sampling variances v_i (as
metafor's `rma()`). `yi ~ 1` is the meta-analysis of the average effect;
covariates give a meta-regression.

## Usage

``` r
meta_reg(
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

## Arguments

- vi:

  sampling variances: a one-sided formula or column name (or give `sei`
  for standard errors)

- method:

  tau^2 estimator

- test:

  "z" or "knha"

- sei:

  standard errors instead of `vi`

- slab:

  study labels: a one-sided formula or column name

- random:

  multilevel meta-analysis: random intercepts such as
  `~ 1 | study/estimate` (nested) or a list of such terms (crossed),
  each level with its own variance (REML or ML, as metafor's
  `rma.mv()`); levels with one row each join the diagonal of the
  sampling covariance and the others enter through the Woodbury identity

- V:

  a known sampling covariance matrix (multivariate meta-analysis),
  instead of `vi`

- struct:

  for `~ inner | outer` terms in `random` (in order; recycled): "CS"
  (compound symmetry, default), "HCS", "UN", "ID", "DIAG", "AR", "HAR",
  "CAR" (continuous-time AR; `time | outer`), "SPEXP", "SPGAU", "SPLIN",
  "SPRAT", "SPSPH" (spatial; `x + y | outer`), or "GEN" (random
  intercepts and slopes `x | outer`, unstructured), as metafor's
  `rma.mv()`. The marginal covariance is block diagonal over the
  clusters the terms define; blocks are factored in C++ and the REML or
  ML likelihood is maximized with its exact gradient

- R:

  named list of known correlation matrices for `~ 1 | id` terms
  (phylogenetic or genetic correlation), with row and column names
  matching the levels of `id`

- Rscale:

  scaling of `R`: "cor" (cov2cor), "none", "cor0" or "cov0" (as metafor)

- fix:

  list with one entry per random-effects component (in the order the
  terms expand), each `NULL` or a vector of that component's parameters
  with `NA` for those to estimate and values for those held fixed
  (variances; for the heteroscedastic structures, SDs; correlations;
  CAR/spatial: tau^2 and rho)

## Details

Estimators of tau^2 (`method`): "REML" (default) and "ML" by Fisher
scoring on the exact score to 1e-12; "DL" (DerSimonian-Laird;
Raudenbush's generalized form for meta-regression), "HE" (Hedges), "SJ"
(Sidik-Jonkman), "PM" (Paule-Mandel: the generalized Q statistic equal
to its degrees of freedom), "EB" (Morris's empirical Bayes, the same
estimating equation), "HS" (Hunter-Schmidt), and "FE" (tau^2 = 0).
Coefficients are weighted least squares with weights 1 / (v_i + tau^2);
`test = "knha"` gives the Knapp-Hartung adjustment (t and F tests with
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

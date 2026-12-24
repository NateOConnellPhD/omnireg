# Bootstrap any model, any quantity computed from it, or any analysis

Resamples, refits and recomputes, giving bootstrap standard errors,
bias, confidence intervals and p values for any statistic. `x` is a
model fitted by
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(any family or model type: linear, generalized, mixed, ordinal,
multinomial, GEE, Cox and other survival models, quantile, robust, ...),
whose call is refitted to each bootstrap sample; or a data frame, with
`statistic` the whole analysis from the data to the numbers of interest.

## Usage

``` r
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

## Arguments

- fit:

  a model fitted by reg(), or a data frame

- B:

  number of bootstrap replicates

- seed:

  random seed

- level:

  confidence level

- FUN:

  optional function of list(beta, sigma, varcor) of each refit (fast
  with the parametric bootstrap of mixed models); use `statistic` for
  anything else

- type:

  resampling: "case", "cluster", "parametric", "residual" or "wild"
  (default: "cluster" for mixed models and GEE, "case" otherwise)

- statistic:

  function of the refit (or of the refit and its data; of the data when
  `fit` is a data frame) returning a numeric vector

- ci:

  interval type: "percentile", "bca", "basic" or "normal"

- cluster:

  name of the cluster variable for "cluster" and "wild" resampling

- weights:

  wild bootstrap weights: "rademacher", "mammen" or "webb"

- null:

  null value(s) for the p values (one per statistic, or one for all)

- parallel:

  use future.apply under the current plan when it is installed

## Value

an object of class "reg_boot": `ci` (term, estimate, boot.se, bias,
conf.low, conf.high, p.value), `replicates` (B x statistics; failed
refits are NA rows), `estimate`, and the settings

## Details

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

- `"case"`: rows with replacement (Efron 1979). The default for models
  without random effects or clusters.

- `"cluster"`: whole clusters with replacement (Davison and Hinkley
  1997, section 3.8; Field and Welsh 2007), each copy of a cluster, and
  of grouping variables nested in it, relabeled so that it is a cluster
  of its own in the refit. The default for mixed models (the cluster is
  the grouping variable in which the others are nested; crossed grouping
  variables keep their labels) and GEE (the id); `cluster` names
  another.

- `"parametric"`: responses simulated from the fitted model (new random
  effects each time), refitted with the same design (as lme4's bootMer).
  Mixed models with the default statistic refit through the engine
  directly.

- `"residual"`: linear models; fitted values plus resampled
  leverage-adjusted, centered residuals (Davison and Hinkley 1997,
  algorithm 6.3).

- `"wild"`: linear models; fitted values plus residuals times random
  weights (Rademacher, Mammen or Webb), with the residuals scaled by 1 /
  sqrt(1 - h) (Davidson and Flachaire 2008); with `cluster`, one weight
  per cluster and the raw residuals (the wild cluster bootstrap of
  Cameron, Gelbach and Miller 2008), for few or unequal clusters.

Intervals (`ci`): `"percentile"`; `"bca"` (bias-corrected and
accelerated, Efron 1987, with the acceleration from the jackknife over
the resampling units, grouped into 300 blocks when there are more);
`"basic"`; `"normal"` (bias-corrected, with the bootstrap SE). The p
value of each term is the two-sided symmetric bootstrap p value for the
null value `null`, from the bootstrap distribution centered at the
estimate (Davison and Hinkley 1997, section 4.4): one plus the number of
replicates with \|t\* - t\| \>= \|t - null\|, over B + 1.

Replicates run in chunks with their own seeds, in parallel under the
current future::plan() when future.apply is installed; the results
depend on `seed`, not on the number of workers. Refits that fail are
dropped and counted; refits with warnings are counted. Variables used in
the model's call (weights, offsets) must be columns of the data, so that
they are resampled with it.

## Examples

``` r
set.seed(1)
d <- data.frame(g = factor(rep(1:20, each = 6)), trt = rep(c("a", "b"), 60), x = rnorm(120))
d$y <- rnorm(20)[d$g] + 0.5 * (d$trt == "b") + d$x + rnorm(120)
f <- reg(y ~ trt + x + (1 | g), d)
reg_boot(f, B = 200, seed = 1)                          # clusters resampled
#> Bootstrap (20 clusters of g resampled): 200 of 200 refits succeeded; 95% percentile intervals
#>                term estimate boot.se      bias conf.low conf.high p.value
#>         (Intercept)  -0.2723 0.22510  0.002034  -0.7635     0.165   0.244
#>                trtb   0.5536 0.21000  0.016320   0.1190     1.016   0.020
#>                   x   1.0230 0.12800  0.013830   0.7702     1.314   0.005
#>  sd(g: (Intercept))   0.8023 0.15580 -0.042210   0.4778     1.087   0.005
#>               sigma   1.0830 0.06165 -0.011870   0.9476     1.190   0.005
# any quantity: the contrast of the two arms
reg_boot(f, B = 200, seed = 1, ci = "bca",
         statistic = function(m) effects(m, ~ trt, adjust = "none")$contrasts$estimate)
#> Bootstrap (20 clusters of g resampled): 200 of 200 refits succeeded; 95% bca intervals
#>  term estimate boot.se     bias conf.low conf.high p.value
#>    t1  -0.5536    0.21 -0.01632   -1.017   -0.1228   0.020
# any analysis of the data
reg_boot(d, B = 200, seed = 1, cluster = "g",
         statistic = function(dd) diff(tapply(dd$y, dd$trt, median)))
#> Bootstrap (20 clusters of g resampled): 200 of 200 refits succeeded; 95% percentile intervals
#>  term estimate boot.se      bias conf.low conf.high p.value
#>     b   0.4841  0.3839 0.0002998 -0.09754     1.255   0.224
```

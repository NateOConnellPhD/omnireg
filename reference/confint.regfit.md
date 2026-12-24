# Confidence intervals

Confidence intervals

## Usage

``` r
# S3 method for class 'regfit'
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

## Arguments

- object:

  a model fitted by reg()

- parm:

  optional subset of parameter names

- level:

  confidence level

- method:

  "Wald" (fixed effects, with the chosen df and covariance), "profile"
  (profile likelihood for fixed effects and variance parameters) or
  "boot" (bootstrap intervals from
  [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md):
  rows, or clusters for mixed models and GEE, percentile unless `ci` is
  given)

- ddf, vcov, cluster:

  settings for Wald intervals (see summary.regfit)

- B, seed:

  bootstrap settings (replicates, seed)

- ...:

  with method = "boot", further arguments to reg_boot() (type, ci,
  cluster, statistic)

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
  nsim = 500,
  seed = NULL,
  ...
)
```

## Arguments

- object:

  an regfit

- parm:

  optional subset of parameter names

- level:

  confidence level

- method:

  "Wald" (fixed effects, with the chosen df and covariance), "profile"
  (profile likelihood for fixed effects and variance parameters) or
  "boot" (parametric bootstrap percentile)

- ddf, vcov, cluster:

  settings for Wald intervals (see summary.regfit)

- nsim, seed:

  bootstrap settings

- ...:

  unused

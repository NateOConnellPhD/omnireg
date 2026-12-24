# Summary of a fitted model

Summary of a fitted model

## Usage

``` r
# S3 method for class 'regfit'
summary(object, ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95, ...)
```

## Arguments

- object:

  a model fitted by reg()

- ddf:

  denominator df: "Satterthwaite" (default for linear mixed models),
  "Kenward-Roger", "between-within", "residual", or "asymptotic" (z
  tests; default for non-gaussian families)

- vcov:

  "model" (default) or cluster-robust "CR0", "CR1", "CR2"
  (Bell-McCaffrey / Pustejovsky-Tipton) or "CR3" (models without random
  effects)

- cluster:

  cluster for robust covariance: vector, column name or one-sided
  formula; default the random-effects grouping factor with the fewest
  levels

- level:

  confidence level

- ...:

  unused

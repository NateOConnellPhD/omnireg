# Slopes (trends) of a numeric predictor, by factor levels

Slopes (trends) of a numeric predictor, by factor levels

## Usage

``` r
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

## Arguments

- fit:

  a model fitted by reg()

- var:

  name of the numeric predictor

- by:

  formula or character vector of factors within which slopes are
  estimated

- at, ddf, vcov, cluster, level:

  as in reg_means

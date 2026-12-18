# Custom random-effects covariance structure

Custom random-effects covariance structure

## Usage

``` r
reg_cov(
  fun,
  start,
  lower = rep(-Inf, length(start)),
  upper = rep(Inf, length(start)),
  names = NULL
)
```

## Arguments

- fun:

  function of a parameter vector returning the k x k covariance matrix
  of the term (relative to the residual variance in linear mixed models)

- start, lower, upper:

  starting values and bounds for the parameters

- names:

  optional parameter names

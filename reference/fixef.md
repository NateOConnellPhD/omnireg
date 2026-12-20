# Fixed effects, random effects and variance components

`fixef(fit)` returns the fixed-effect estimates, `ranef(fit)` the
predicted random effects (one matrix per grouping factor) and
`VarCorr(fit)` the estimated covariance matrices of the random effects.

## Usage

``` r
fixef(object, ...)

ranef(object, ...)

VarCorr(x, sigma = 1, ...)
```

## Arguments

- object, x:

  a fitted model

- ...:

  passed to methods

- sigma:

  scale (kept for compatibility with other packages' methods)

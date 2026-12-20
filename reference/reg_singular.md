# Is a mixed-model fit singular?

A fit is singular when an estimated random-effect covariance matrix is
singular: a standard deviation at zero, or (unstructured terms) a
correlation at plus or minus one, seen as a zero on the diagonal of the
term's Cholesky factor (relative to the residual SD for linear mixed
models), as lme4's `isSingular()`.

## Usage

``` r
reg_singular(fit, tol = 1e-04)
```

## Arguments

- fit:

  a fitted model

- tol:

  tolerance on the Cholesky diagonal / standard deviations

## Value

`TRUE` or `FALSE`, with attribute `"detail"`: one line per singular term

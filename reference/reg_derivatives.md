# Derivatives of one-variable smooths

First or second derivatives of smooth partial effects by central finite
differences of the basis, with pointwise or simultaneous intervals.
Simultaneous intervals use the quantile of the maximum absolute
standardized deviation over the grid, from draws of the coefficients'
joint normal distribution (Ruppert, Wand and Carroll 2003).

## Usage

``` r
reg_derivatives(
  fit,
  term = NULL,
  order = 1,
  n = 200,
  level = 0.95,
  interval = c("pointwise", "simultaneous"),
  nsim = 10000,
  seed = NULL,
  unconditional = FALSE
)
```

## Arguments

- fit:

  a model fitted by reg() with smooth terms

- term:

  smooth labels; default every one-variable smooth

- order:

  1 or 2

- n:

  grid points

- level:

  interval level

- interval:

  "pointwise" or "simultaneous"

- nsim:

  draws for simultaneous intervals

- seed:

  optional seed for those draws

- unconditional:

  use the smoothing-parameter-corrected covariance when available

## Value

a data frame: smooth, the variable, by, derivative, std.error, conf.low,
conf.high

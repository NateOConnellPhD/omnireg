# Smooth terms evaluated on a grid

Partial effect of each smooth (its contribution to the linear predictor,
centred by the identifiability constraint) with pointwise intervals from
the joint covariance of its coefficients, null-space columns included.

## Usage

``` r
reg_smooth_estimates(
  fit,
  term = NULL,
  n = 200,
  n2 = 60,
  level = 0.95,
  too_far = 0.1,
  unconditional = FALSE,
  part = c("cond", "zi", "disp")
)
```

## Arguments

- fit:

  a model fitted by reg() with smooth terms

- term:

  smooth labels (as in
  [`reg_smooths()`](https://nateoconnellphd.github.io/omnireg/reference/reg_smooths.md));
  default all one- and two-variable smooths

- n:

  grid points for one-variable smooths

- n2:

  grid points per axis for two-variable smooths

- level:

  interval level

- too_far:

  for two-variable smooths, drop grid points farther than this from any
  observation (axes scaled to the unit square; 0 keeps every point)

- unconditional:

  use the covariance corrected for smoothing-parameter uncertainty
  (Wood, Pya and Saefken 2016) when the fit has it

- part:

  "cond" (model for the mean), "zi" (zero-inflation / hurdle model) or
  "disp" (dispersion model); the partial effects are on that part's
  linear-predictor scale

## Value

a data frame: smooth, the smooth's variables, by (level of a factor
by-variable), estimate, std.error, conf.low, conf.high

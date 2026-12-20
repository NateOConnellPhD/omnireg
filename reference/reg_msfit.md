# Cumulative transition hazards of a multi-state Cox model

From a Cox model stratified by transition (`strata(trans)`), the
cumulative hazard of each transition for a covariate profile, on the
union of all transitions' event times, with the covariances of every
pair: the Breslow (or Efron) martingale part, plus the coefficients'
part through their joint covariance (as mstate's `msfit()`,
`vartype = "aalen"`).

## Usage

``` r
reg_msfit(fit, newdata = NULL, trans, variance = TRUE)
```

## Arguments

- fit:

  a Cox model from reg() with `strata(trans)`

- newdata:

  one row per transition (in transition order), with the
  transition-specific covariates; NULL: all covariates 0

- trans:

  transition matrix

- variance:

  compute the covariances

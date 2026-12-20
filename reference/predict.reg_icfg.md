# Cumulative incidence from an interval-censored Fine-Gray fit

Cumulative incidence from an interval-censored Fine-Gray fit

## Usage

``` r
# S3 method for class 'reg_icfg'
predict(object, newdata, times = object$time, cause = object$cause, ...)
```

## Arguments

- object:

  a fit from
  `reg(Surv(l, r, type = "interval2") ~ x, data, family = fine_gray(cause, event = ~ e))`.

- newdata:

  data frame of covariate values (one curve per row).

- times:

  time points; default the grid of the estimate.

- cause:

  the cause whose cumulative incidence is returned (default the cause of
  interest).

- ...:

  unused.

## Value

A matrix of cumulative incidences, one row per row of `newdata`, one
column per time.

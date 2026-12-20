# Accelerated failure time and censored regression families

`aft(dist)` fits parametric survival models to a
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
response, as survreg: right-censored `Surv(time, status)`, left-censored
`Surv(time, status, type = "left")` and interval-censored
`Surv(lower, upper, type = "interval2")` data. The linear predictor is
the location of log time (Weibull, exponential, lognormal, log-logistic)
or of the response itself ("gaussian", "logistic"), and the scale is a
dispersion parameter, so `dispformula` models it. Random effects work as
in any other family. `tobit(left, right)` is censored normal regression
of a numeric response censored at known bounds.

## Usage

``` r
aft(
  dist = c("weibull", "exponential", "lognormal", "loglogistic", "gaussian", "logistic"),
  entry = NULL
)

tobit(left = 0, right = Inf)
```

## Arguments

- dist:

  "weibull", "exponential", "lognormal", "loglogistic", "gaussian" or
  "logistic"

- entry:

  one-sided formula giving each subject's entry (left truncation) time

- left, right:

  censoring bounds of the response (values at or beyond them are
  censored)

## Details

Left truncation (delayed entry): `Surv(start, stop, event)`
counting-process data, or `entry = ~ e` with any censoring type; each
subject's likelihood is then conditional on survival to its entry time
(as flexsurv).

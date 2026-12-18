# Accelerated failure time and censored regression families

\`aft(dist)\` fits parametric survival models to a \`Surv()\` response,
as survreg: right-censored \`Surv(time, status)\`, left-censored
\`Surv(time, status, type = "left")\` and interval-censored
\`Surv(lower, upper, type = "interval2")\` data. The linear predictor is
the location of log time (Weibull, exponential, lognormal, log-logistic)
or of the response itself ("gaussian", "logistic"), and the scale is a
dispersion parameter, so \`dispformula\` models it. Random effects work
as in any other family. \`tobit(left, right)\` is censored normal
regression of a numeric response censored at known bounds.

## Usage

``` r
aft(
  dist = c("weibull", "exponential", "lognormal", "loglogistic", "gaussian", "logistic")
)

tobit(left = 0, right = Inf)
```

## Arguments

- dist:

  "weibull", "exponential", "lognormal", "loglogistic", "gaussian" or
  "logistic"

- left, right:

  censoring bounds of the response (values at or beyond them are
  censored)

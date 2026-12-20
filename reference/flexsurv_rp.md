# Flexible parametric survival models

Royston and Parmar's models: the log cumulative hazard
(`scale = "hazard"`, proportional hazards), log cumulative odds
(`"odds"`, proportional odds) or probit of the survival function
(`"normal"`) is a restricted cubic spline in log time plus the linear
predictor, as flexsurv's `flexsurvspline()`. `k` internal knots sit at
quantiles of the log event times, the boundary knots at their extremes
(or give `knots`). Right censoring and delayed entry
(`Surv(start, stop, event)`).

## Usage

``` r
flexsurv_rp(
  k = 1,
  scale = c("hazard", "odds", "normal"),
  knots = NULL,
  bhazard = NULL
)
```

## Arguments

- k:

  number of internal knots

- scale:

  "hazard", "odds" or "normal"

- knots:

  optional knots on the log-time scale (boundary knots included)

- bhazard:

  relative survival: the expected (population) hazard at each row's exit
  time, as a one-sided formula or column name (from a life table matched
  on age, sex and calendar year); the spline then models the excess
  hazard, h(t) = h\*(t) + lambda(t \| x), and each event contributes
  log(h\* + lambda) + log S of the excess model (Nelson, Lambert et al.
  2007; as flexsurv's and rstpm2's `bhazard`)

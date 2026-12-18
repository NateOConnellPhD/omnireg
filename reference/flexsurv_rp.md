# Flexible parametric survival models

Royston and Parmar's models: the log cumulative hazard (\`scale =
"hazard"\`, proportional hazards), log cumulative odds (\`"odds"\`,
proportional odds) or probit of the survival function (\`"normal"\`) is
a restricted cubic spline in log time plus the linear predictor, as
flexsurv's \`flexsurvspline()\`. \`k\` internal knots sit at quantiles
of the log event times, the boundary knots at their extremes (or give
\`knots\`). Right censoring and delayed entry (\`Surv(start, stop,
event)\`).

## Usage

``` r
flexsurv_rp(k = 1, scale = c("hazard", "odds", "normal"), knots = NULL)
```

## Arguments

- k:

  number of internal knots

- scale:

  "hazard", "odds" or "normal"

- knots:

  optional knots on the log-time scale (boundary knots included)

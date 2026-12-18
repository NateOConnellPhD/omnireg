# Survival curves from a Cox model

For flexible parametric (\`flexsurv_rp()\`) and piecewise exponential
(\`pw_exp()\`) models the curves are the model's, with delta-method
standard errors of the cumulative hazard, at \`times\` (default a grid
over follow-up). For Cox models: Predicted survival curves S(t \| x) =
exp(-H0(t) exp(eta)) for each row of \`newdata\`, with the baseline
hazard estimated as in the fit (Breslow or Efron) and standard errors of
the cumulative hazard that include the uncertainty of the coefficients
(Tsiatis), as survfit.coxph. Confidence intervals are on the
log-survival scale. Random effects enter for known levels when re.form
is NULL.

## Usage

``` r
reg_survfit(fit, newdata, times = NULL, level = 0.95, re.form = NA)
```

## Arguments

- fit:

  a Cox fit

- newdata:

  covariate profiles (one curve per row); with strata, the strata
  variables too

- times:

  optional times at which to report the curves (step function values)

- level:

  confidence level

- re.form:

  NULL (include random effects of known levels) or NA (population level,
  b = 0)

## Value

a data frame: curve, stratum, time, surv, cumhaz, std.err (of the
cumulative hazard), lower, upper

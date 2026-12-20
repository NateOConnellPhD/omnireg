# Survival curves from a survival model

For parametric models
([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md),
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
[`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md))
the curves are the model's, with delta-method standard errors of the log
cumulative hazard from the parameters' joint covariance (for AFT models,
the coefficients and log sigma together), at `times` (default a grid
over follow-up). For restricted mean survival times of the same
profiles, see
[`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md)
with a fitted model. For Cox models: Predicted survival curves S(t \| x)
= exp(-H0(t) exp(eta)) for each row of `newdata`, with the baseline
hazard estimated as in the fit (Breslow or Efron) and standard errors of
the cumulative hazard that include the uncertainty of the coefficients
(Tsiatis), as survfit.coxph. Confidence intervals are on the
log-survival scale. Random effects enter for known levels when re.form
is NULL.

## Usage

``` r
reg_survfit(
  fit,
  newdata,
  times = NULL,
  level = 0.95,
  re.form = NA,
  marginal = FALSE
)
```

## Arguments

- fit:

  a Cox or parametric survival fit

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

- marginal:

  for Cox models with random intercepts or a gamma frailty:
  population-averaged survival, the conditional survival integrated over
  the frailty distribution of a new cluster (gamma: (1 + theta
  H)^(-1/theta); log-normal: by Gauss-Hermite, with the baseline
  weighted by the posterior means of the frailties), with delta-method
  SEs that include the frailty variance's uncertainty.
  [`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md)
  with such a fit gives the marginal restricted mean survival time

## Value

a data frame: curve, stratum, time, surv, cumhaz, std.err (of the
cumulative hazard), lower, upper

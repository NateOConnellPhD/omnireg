# Joint model of a longitudinal marker and a time to event

Shared-random-effects joint model: the longitudinal model is a fitted
Gaussian linear mixed model
([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md),
one random-effects term grouped by subject), and the hazard is h_i(t) =
h0(t) exp(W_i gamma + alpha m_i(t)), where m_i(t) is the subject's true
marker value at t (fixed plus random part of the mixed model; with
`association = "slope"` its time derivative, with "both" the two). The
baseline hazard is piecewise constant (knots at quantiles of the event
times, as JM) or Weibull. The marginal likelihood integrates the random
effects with a Gauss-Hermite rule centred and scaled at each subject's
posterior (re-centred at the joint fit until the likelihood settles) and
the cumulative hazard with Gauss-Legendre points on each baseline
interval; gradients are analytic.

## Usage

``` r
reg_joint(
  long,
  surv,
  data_surv,
  id,
  time,
  association = c("value", "slope", "both"),
  baseline = c("pwexp", "weibull"),
  knots = 6,
  nK = NULL,
  nGL = 15,
  level = 0.95
)
```

## Arguments

- long:

  fitted longitudinal model: Gaussian LMM from
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  with one random-effects term (subject)

- surv:

  survival formula `Surv(time, status) ~ baseline covariates`

- data_surv:

  one row per subject, with the subject identifier

- id:

  name of the subject identifier (the grouping variable of the mixed
  model)

- time:

  name of the time variable in the longitudinal model

- association:

  "value", "slope" or "both"

- baseline:

  "pwexp" (piecewise constant) or "weibull"

- knots:

  number of internal knots of the piecewise-constant baseline

- nK:

  Gauss-Hermite nodes per random-effect dimension (default 15, 9, 7 for
  1, 2, 3+ dimensions)

- nGL:

  Gauss-Legendre points per baseline interval

- level:

  confidence level

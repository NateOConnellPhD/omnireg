# Joint model of longitudinal markers and a time to event

Shared-random-effects joint model. Each marker is a fitted mixed model
from
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
with one random-effects term grouped by subject: a Gaussian LMM, a
binomial GLMM (logit link) or a Poisson GLMM (log link). The random
effects of all markers are jointly normal with an unstructured
covariance, and the hazard is h_i(t) = h0(t) exp(W_i gamma + sum_k
alpha_k m_ik(t)), where m_ik(t) is marker k's linear predictor at t
(fixed plus random part: the true value of a Gaussian marker, the logit
or log mean of a binomial or Poisson one); with `association = "slope"`
its time derivative, with "both" the two. The baseline hazard is
piecewise constant (knots at quantiles of the event times, as JM) or
Weibull. The marginal likelihood integrates the random effects with a
Gauss-Hermite rule centred and scaled at each subject's posterior
(re-centred at the joint fit until the likelihood settles) and the
cumulative hazard with Gauss-Legendre points on each baseline interval;
gradients are analytic.

## Usage

``` r
reg_joint(
  long,
  surv,
  data_surv,
  id,
  time,
  association = "value",
  baseline = c("pwexp", "weibull"),
  knots = 6,
  nK = NULL,
  nGL = 15,
  level = 0.95
)
```

## Arguments

- long:

  fitted longitudinal model, or a list of them (one per marker; names
  label the markers). Each has one random-effects term grouped by `id`,
  no weights, offsets or residual structures

- surv:

  survival formula `Surv(time, status) ~ baseline covariates`

- data_surv:

  one row per subject, with the subject identifier

- id:

  name of the subject identifier (the grouping variable of the mixed
  models)

- time:

  name of the time variable in the longitudinal models

- association:

  "value", "slope" or "both"; one for all markers or one per marker

- baseline:

  "pwexp" (piecewise constant) or "weibull"

- knots:

  number of internal knots of the piecewise-constant baseline

- nK:

  Gauss-Hermite nodes per random-effect dimension (default 15, 9, 7, 5,
  4, 3 for 1, 2, 3, 4, 5, 6+ dimensions in all)

- nGL:

  Gauss-Legendre points per baseline interval

- level:

  confidence level

## Lifecycle

Experimental: validated against direct numerical integration of the
likelihood and against JMbayes2 (approximate agreement only); the
interface and some defaults may change.

# Adjusted survival, risk and restricted mean survival time from a survival model

g-computation: the survival curve of the whole sample with `treatment`
set to each level, averaged over the observed covariates, at `times`,
and its integral up to `tau` (the adjusted RMST). Contrasts against the
first level: risk differences and ratios, RMST differences and ratios.

## Usage

``` r
reg_surv_ate(fit, treatment, times = NULL, tau = NULL, level = 0.95)
```

## Arguments

- fit:

  a survival model from reg() without random effects: Cox or parametric

- treatment:

  the treatment variable (a factor or binary variable of the model, not
  a strata variable)

- times:

  times for survival and risk

- tau:

  truncation time for RMST (NULL: none)

- level:

  confidence level

## Details

- Cox models: standard errors from the influence functions of the
  coefficients, the baseline hazard and the covariate distribution (as
  riskRegression's `ate()`; cluster-robust when the model has
  `cluster()`).

- Parametric models
  ([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md)
  with Weibull, exponential, lognormal or log-logistic errors,
  [`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
  [`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
  [`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md)):
  the model's survival function averaged over the rows, the RMST by
  adaptive Gauss-Kronrod quadrature in log time (nodes shared by all
  rows, refined until the 7- and 15-point rules agree to 1e-12 tau), and
  standard errors from the delta method with the parameters' joint
  covariance plus the variance of the covariate sample. One pass over
  the rows per arm in C++, with the gradient in every parameter
  accumulated in the same pass. Survival at `times` also works for AFT
  models on the time scale (gaussian, logistic errors).

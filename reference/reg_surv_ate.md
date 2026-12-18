# Adjusted survival, risk and restricted mean survival time from a Cox model

g-computation: the survival curve of the whole sample with \`treatment\`
set to each level, averaged over the observed covariates, at \`times\`,
and its integral up to \`tau\` (the adjusted RMST), with standard errors
from the influence functions of the coefficients, the baseline hazard
and the covariate distribution (as riskRegression's \`ate()\`;
cluster-robust when the model has \`cluster()\`). Contrasts against the
first level: risk differences and ratios, survival ratios, RMST
differences and ratios.

## Usage

``` r
reg_surv_ate(fit, treatment, times = NULL, tau = NULL, level = 0.95)
```

## Arguments

- fit:

  a Cox model from reg() without random effects

- treatment:

  the treatment variable (a factor or binary variable of the model, not
  a strata variable)

- times:

  times for survival and risk

- tau:

  truncation time for RMST (NULL: none)

- level:

  confidence level

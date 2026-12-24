# Profile-likelihood confidence intervals

The ML deviance is profiled (REML fits are refitted by ML first, as lme4
does). Intervals for fixed effects, random-effect SDs and correlations,
structure parameters and the residual SD.

## Usage

``` r
reg_profile(fit, level = 0.95, which = c("all", "fixed", "random"))
```

## Arguments

- fit:

  a model fitted by reg()

- level:

  confidence level

- which:

  "all", "fixed" or "random"

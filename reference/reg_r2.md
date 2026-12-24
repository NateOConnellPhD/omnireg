# Marginal and conditional R-squared and intraclass correlations

Nakagawa & Schielzeth (2013) with Johnson's (2014) extension to random
slopes: the variance of each random-effects term is averaged over the
observations' design rows. Observation-level variance: residual variance
(gaussian), pi^2/3 (logit), 1 (probit), pi^2/6 (cloglog), log(1 + 1/mu)
(Poisson, lognormal approximation at the mean).

## Usage

``` r
reg_r2(fit)
```

## Arguments

- fit:

  a model fitted by reg()

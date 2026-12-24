# Cure models

`reg(Surv(time, status) ~ x, data, family = cure_reg("weibull", cure = ~ z))`
fits a parametric cure model by maximum likelihood:

## Usage

``` r
cure_reg(
  dist = c("weibull", "lognormal", "loglogistic", "exponential"),
  type = c("mixture", "nonmixture"),
  cure = NULL
)
```

## Arguments

- dist:

  latency distribution: "weibull", "lognormal", "loglogistic" or
  "exponential"

- type:

  "mixture" or "nonmixture"

- cure:

  one-sided formula for the cure model (default: the formula's
  right-hand side)

## Details

- `type = "mixture"` (Boag 1949; Farewell 1982): S(t) = pi + (1 - pi)
  S_u(t), a fraction pi of subjects never has the event, with logit(pi)
  linear in the `cure` covariates;

- `type = "nonmixture"` (promotion time; Yakovlev and Tsodikov 1996;
  Chen, Ibrahim and Sinha 1999): S(t) = exp(-theta F_u(t)), cure
  probability exp(-theta), log(theta) linear in the `cure` covariates.

The latency distribution S_u is an accelerated failure time model in the
formula's covariates: log T = x'beta + sigma W with W Weibull (extreme
value), lognormal, log-logistic or exponential (sigma = 1). Right-,
left- and interval-censored times (`Surv(..., type = "interval2")`),
left truncation (`Surv(start, stop, event)`), case weights and offsets.
The score and information are exact (each observation's log-likelihood
and its first and second derivatives in the cure and latency linear
predictors and log sigma, in one C++ pass), so the Newton iterations
converge quadratically and the standard errors are the inverse
information.

[`summary()`](https://rdrr.io/r/base/summary.html) shows the latency
coefficients, the cure model's coefficients and log sigma;
`predict(fit, newdata, type = "cure")` gives the cure probability,
`type = "uncured"` its complement, and
`reg_survfit(fit, newdata, times)` the population survival curve with
delta-method intervals.

## Lifecycle

Experimental: validated against direct maximization of the likelihood
and by simulation; the interface and some defaults may change.

# Restricted mean survival time regression

`reg(Surv(time, status) ~ x, data, family = rmst_reg(tau))` models the
restricted mean survival time E\[min(T, tau) \| x\] directly (Tian, Zhao
and Wei 2014): g(E\[min(T, tau) \| x\]) = x'beta with g the identity
(differences in mean time) or log (ratios). The estimating equation
weights each subject whose restricted time is observed (an event before
tau, or follow-up reaching tau) by the inverse of the Kaplan-Meier
estimate of the censoring distribution at that time. Standard errors are
the sandwich of the estimating equation's influence functions including
the term for the estimated censoring distribution (so they are not
conservative). Right-censored data; case weights.

## Usage

``` r
rmst_reg(tau, link = c("identity", "log"))
```

## Arguments

- tau:

  restriction time

- link:

  "identity" or "log"

# Generalized gamma, generalized F and Gompertz survival models

`reg(Surv(time, status) ~ x, data, family = psurv("gengamma"))` fits a
parametric survival model with the covariates on the location of log
time (generalized gamma, generalized F: accelerated failure time) or on
the log rate (Gompertz: proportional hazards), by maximum likelihood.

## Usage

``` r
psurv(dist = c("gengamma", "genf", "gompertz"), entry = NULL, bhazard = NULL)
```

## Arguments

- dist:

  "gengamma", "genf" or "gompertz"

- entry:

  one-sided formula giving each subject's entry (left truncation) time

- bhazard:

  relative survival: the expected (population) hazard at each row's exit
  time, as a one-sided formula or column name; the model is then for the
  excess hazard, h(t) = h\*(t) + lambda(t \| x), and each event
  contributes log(h\* + lambda) + log S of the excess model (as
  flexsurv's `bhazard`)

## Details

- "gengamma": Prentice's (1974) generalized gamma, log T = mu + sigma W
  with W = log(G / g) / Q, G ~ Gamma(g = Q^-2); Q = 1 is the Weibull, Q
  = sigma the gamma, Q = 0 the lognormal. Ancillary parameters sigma and
  Q.

- "genf": Prentice's (1975) generalized F, W = log(F) / d with F ~ F(2
  m1, 2 m2), d = (Q^2 + 2P)^(1/2), m1 = 2 / (d (d + Q)), m2 = 2 / (d
  (d - Q)); P = 0 is the generalized gamma, so it nests the gamma,
  Weibull, lognormal and log-logistic. Ancillary parameters sigma, Q and
  P.

- "gompertz": hazard b exp(a t) with log b the linear predictor;
  ancillary parameter a (any sign; a \< 0 gives a cured fraction exp(b /
  a)).

Right-, left- and interval-censored data through
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md),
left truncation through `Surv(start, stop, event)` or `entry = ~ e`,
case weights and offsets. The coefficients' score and information are
exact; those of the ancillary parameters come from differences of the
likelihood.
[`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)
gives survival curves with delta-method intervals. Parametrizations
follow flexsurv's, so its estimates are directly comparable.

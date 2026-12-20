# Specifications for reg(): nonlinear, multi-response, joint and causal models

Arguments of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
that turn the call into another model, so every model is fitted with
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md):

- `reg(y ~ expr, data, nonlinear = reg_nlspec(fixed, random, start))`:
  nonlinear mixed model
  ([`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)).

- `reg(list(y1 ~ x, y2 ~ x), data, multi = reg_mvspec(random = ~ 1 | id))`:
  several responses
  ([`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md)).

- `reg(y ~ time + (1 + time | id), data, joint = reg_jmspec(Surv(t, d) ~ x, data_surv, id, time))`:
  joint model of the longitudinal fit and the event times
  ([`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md)).

- `reg(y ~ a, data, causal = reg_causalspec(a ~ x1 + x2))` (IPW) or
  `reg(y ~ x1 + x2, data, causal = reg_causalspec(a ~ x1 + x2, method = "aipw"))`
  ([`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md),
  [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md)).

## Usage

``` r
reg_nlspec(
  fixed,
  random = NULL,
  start,
  cov = c("us", "diag"),
  control = list()
)

reg_mvspec(random, residual = c("us", "diag"))

reg_jmspec(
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

reg_causalspec(
  treatment,
  method = c("ipw", "aipw"),
  estimand = "ATE",
  ps_link = "logit",
  trim = 0,
  level = 0.95,
  B = 0
)
```

## Arguments

- fixed, random, start, cov, control:

  see
  [`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)

- residual:

  see
  [`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md)

- surv, data_surv, id, time, association, baseline, knots, nK, nGL:

  see
  [`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md)

- level:

  confidence level (joint and AIPW fits)

- treatment:

  treatment model `a ~ covariates`

- method:

  "ipw" or "aipw"

- estimand, ps_link, trim, B:

  see
  [`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md)
  and
  [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md)

## Value

a specification object for the corresponding argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)

## Examples

``` r
set.seed(1); n <- 300
d <- data.frame(x = rnorm(n)); d$a <- rbinom(n, 1, plogis(d$x)); d$y <- d$a + d$x + rnorm(n)
reg(y ~ a, d, causal = reg_causalspec(a ~ x))
#> Inverse probability weighting (ATE): propensity model a ~ x; M-estimation SEs that include the propensity model
#> Effective sample size: treated 118.8, control 127.4 | largest weight: treated 7.63, control 5.81
#> 
#> Linear model [omnireg]
#> Formula: y ~ a
#> deviance 1080.15 | logLik -540.08 | AIC 1086.15 | BIC 1097.27 | n = 300
#> 
#> Residual standard deviation (Wald 95% CI on the log scale)
#>     Group Term    Estimate Lower Upper
#>  Residual      SD    1.986 1.832 2.152
#> 
#> Fixed effects (z tests; M-estimation SE including the propensity model; 95% CI)
#>             Estimate     SE      z      p   Lower  Upper
#> (Intercept) -0.09697 0.1144 -0.848  0.397 -0.3211 0.1272
#> a            1.08600 0.1463  7.425 <1e-04  0.7994 1.3730
```

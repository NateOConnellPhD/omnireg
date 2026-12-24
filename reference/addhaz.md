# Additive hazards regression (Lin and Ying 1994)

`reg(Surv(time, status) ~ x, data, family = addhaz())` fits the
semiparametric additive hazards model lambda(t \| x) = lambda0(t) +
x'beta: covariates add to the hazard (risk differences per unit time)
instead of multiplying it. The estimator is in closed form (Lin and Ying
1994), with an unspecified baseline; standard errors are robust
(sandwich of the estimating-function residuals) by default, or
model-based. Right-censored and counting-process (delayed entry,
time-varying covariates) data. The cumulative baseline hazard is
returned. timereg's
[`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
with `const()` terms fits the same model.

## Usage

``` r
addhaz(vcov = c("robust", "model"))
```

## Arguments

- vcov:

  "robust" (default) or "model"

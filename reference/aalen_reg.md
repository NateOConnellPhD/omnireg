# Aalen's nonparametric additive hazards model

`reg(Surv(time, status) ~ x, data, family = aalen_reg())` fits lambda(t
\| x) = b0(t) + x'b(t) with every coefficient an unspecified function of
time (Aalen 1989): the estimates are the cumulative coefficients \\B(t)
= \int_0^t b(s) ds\\, a step function with steps \\(X'Y X)^{-1} X' dN\\
at the event times, where the rows of X are the subjects at risk.
Variances: model-based (Aalen's, \\\sum X^- \mathrm{diag}(dN)
X^{-\prime}\\) and robust (from each subject's martingale-residual
process), with pointwise intervals. Right-censored or counting-process
(delayed entry) data with time-fixed covariates; the estimates stop at
the last event time where the at-risk design has full rank. One sweep
over the sorted entry and exit times maintains \\X'Y X\\; each event
time costs a factorization of a p x p matrix and the subjects at risk.
Equal to timereg's `aalen()`. `coef(fit, times)` gives B at times;
`plot(fit)` the cumulative coefficients with bands. For constant effects
use
[`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md).

## Usage

``` r
aalen_reg(vcov = c("robust", "model"))
```

## Arguments

- vcov:

  "robust" (default) or "model": which variance gives the reported
  intervals

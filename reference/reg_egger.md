# Funnel plot and regression test for funnel-plot asymmetry

`reg_funnel(fit)` plots the effects against their standard errors with
the pseudo-confidence region around the pooled estimate.
`reg_egger(fit)` adds the standard error as a moderator to the model
(Egger's test, its mixed-effects version: same tau^2 estimator and
test), reporting the test of its coefficient and the limit estimate as
the standard error goes to 0 (as metafor's `regtest()`).

## Usage

``` r
reg_egger(fit, level = 0.95)

reg_funnel(fit, level = 0.95)
```

## Arguments

- fit:

  a meta-analysis from `reg(..., family = meta_reg())`

- level:

  confidence level

# Cumulative incidence (Aalen-Johansen) and Gray's test

Cumulative incidence of each cause by group, with Aalen's (1978)
variance, and Gray's (1988) K-sample test of the cumulative incidence of
each cause across groups (optionally stratified; weight (1 - F)^rho).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
curves with pointwise CIs (log(-log) scale).

## Usage

``` r
reg_cif(formula, data, strata = NULL, cencode = 0, rho = 0, level = 0.95)
```

## Arguments

- formula:

  Surv(time, status) ~ group (or ~ 1), where status codes censoring by
  `cencode` and causes by other values (numbers or factor levels)

- data:

  data frame

- strata:

  optional variable (name) for a stratified test

- cencode:

  the censoring code

- rho:

  power of the weight of Gray's test

- level:

  confidence level

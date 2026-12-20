# Multi-response linear mixed model

Fits several Gaussian outcomes jointly: outcome k has its own fixed
effects (`formulas[[k]]`) and random effects (`random`, the same terms
for every outcome), the random effects of all outcomes for a group are
correlated, and the residuals of the outcomes on the same row have an
unstructured covariance (`residual = "us"`) or independent
outcome-specific variances ("diag"). Rows where an outcome is missing
still contribute their other outcomes. The stacked model is the one
glmmTMB fits with `us(0 + outcome | id)` terms; the result carries the
fit (`$fit`) and the covariance matrices across outcomes.

## Usage

``` r
reg_multi(formulas, data, random, residual = c("us", "diag"), REML = TRUE, ...)
```

## Arguments

- formulas:

  list of two-sided formulas, one per outcome (`y1 ~ x + time`,
  `y2 ~ x`)

- data:

  data frame (wide: one column per outcome)

- random:

  random-effects formula shared by the outcomes, e.g. `~ 1 | id` or
  `~ 1 + time | id`

- residual:

  "us" (correlated residuals across outcomes on a row) or "diag"

- REML:

  REML (default) or ML

- ...:

  further arguments to
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)

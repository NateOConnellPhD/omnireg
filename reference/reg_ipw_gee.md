# Inverse-probability-weighted GEE for monotone dropout

Robins, Rotnitzky and Zhao's (1995) weighted estimating equations for
longitudinal data with monotone dropout that is missing at random given
the observed history: a logistic model for remaining in the study at
each wave, given still in at the previous wave (`dropout`, on the rows
at risk of dropping out; it may use lagged outcomes and covariates
stored as columns), gives each observed row the weight 1 / P(still
observed at that wave), the product of the fitted probabilities up to
it; the marginal model is the weighted GEE on the observed rows with an
independence working correlation (with a correlated working structure
the observed-data estimating equations are not unbiased under MAR
dropout). The sandwich covariance accounts for the estimated weights:
each cluster's influence is A^-1 (U_i + C I^-1 S_i), with U_i the
weighted GEE score, S_i the dropout model's score, I its information and
C the derivative of the weighted scores in the dropout model's
coefficients (stacked estimating equations); the naive sandwich that
treats the weights as known (usually larger) is kept as
`vcov(fit, "robust")`. Weights may be truncated at a quantile
(`truncate`; truncated weights are treated as fixed), or stabilized by a
numerator model (`stabilize`, a formula for the probability of remaining
given baseline covariates only, which then belong in the outcome model
too); the numerator model's estimation enters the sandwich the same way.

## Usage

``` r
reg_ipw_gee(
  formula,
  data,
  id,
  waves,
  dropout,
  family = gaussian(),
  stabilize = NULL,
  truncate = NULL,
  ...
)
```

## Arguments

- formula:

  outcome model (the response is NA after dropout)

- data:

  long data: one row per subject and scheduled wave

- id, waves:

  subject and wave variables (names or vectors)

- dropout:

  one-sided formula of the dropout (remaining) model's predictors

- family:

  outcome family

- stabilize:

  optional one-sided formula of a numerator model (stabilized weights)

- truncate:

  optional quantile (e.g. 0.99) at which to truncate the weights

- ...:

  passed to
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  for the outcome model

## Value

a GEE fit
([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
result) whose default covariance accounts for the estimated weights;
`$ipw` holds the dropout model, the weights and the naive covariance

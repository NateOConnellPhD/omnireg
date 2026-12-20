# Inverse probability weighting

Fits a logistic propensity-score model for a binary `treatment`, forms
the weights for the estimand (ATE, ATT, ATC, or overlap weights ATO),
and fits the weighted outcome model (`outcome`, a marginal structural
model such as `y ~ treat`; any family). Standard errors stack the
propensity and outcome estimating equations (M-estimation), so they
account for the estimated propensity score (as WeightIt's
`glm_weightit()`). Weights summary: effective sample sizes and the
largest weights. Use
[`reg_avg_comparisons()`](https://nateoconnellphd.github.io/omnireg/reference/reg_avg_predictions.md)
on the result for risk differences and ratios.

## Usage

``` r
reg_ipw(
  outcome,
  treatment,
  data,
  estimand = c("ATE", "ATT", "ATC", "ATO"),
  family = stats::gaussian(),
  ps_link = "logit"
)
```

## Arguments

- outcome:

  formula of the outcome model

- treatment:

  formula of the propensity model, `treat ~ covariates`

- data:

  data frame

- estimand:

  "ATE", "ATT", "ATC" or "ATO"

- family:

  family of the outcome model (gaussian, binomial, poisson, Gamma)

- ps_link:

  link of the propensity model ("logit"; "probit" and "cloglog" also
  accepted)

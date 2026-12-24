# Augmented inverse probability weighting (doubly robust)

The ATE (or ATT) of a binary treatment from a logistic propensity model
and outcome models fitted separately in each arm (consistent if either
model is right): mean difference (or the risk difference, risk ratio and
odds ratio for binary outcomes) with influence-function standard errors.
Propensity scores are bounded by `trim`.

## Usage

``` r
reg_aipw(
  outcome,
  treatment,
  data,
  estimand = c("ATE", "ATT"),
  family = stats::gaussian(),
  trim = 0,
  level = 0.95,
  B = 0
)
```

## Arguments

- outcome:

  formula of the outcome model given covariates, `y ~ covariates`
  (fitted in each arm)

- treatment:

  formula of the propensity model, `treat ~ covariates`

- data:

  data frame

- estimand:

  "ATE" or "ATT"

- family:

  outcome family (gaussian, binomial, poisson)

- trim:

  propensity scores are kept within \[trim, 1 - trim\]

- level:

  confidence level

- B:

  bootstrap samples (0: influence-function SEs only). With extreme
  weights or misspecified working models the influence-function SE can
  understate the variability; the bootstrap (percentile CIs, in parallel
  under future.apply) does not rely on either model being right.

## Lifecycle

Experimental: validated by simulation (influence-function SEs against
Monte Carlo SDs); the interface and some defaults may change.

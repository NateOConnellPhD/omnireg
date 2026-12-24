# Marginal means

Model-based means for each combination of the named factors, averaged
over the other factors in the model (equal weights by default) with
numeric covariates at their means.

## Usage

``` r
reg_means(
  fit,
  specs,
  at = list(),
  type = c("link", "response", "prob"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  weights = c("equal", "proportional"),
  bias_adjust = FALSE,
  sigma = NULL
)
```

## Arguments

- fit:

  a model fitted by reg()

- specs:

  formula naming the factors (and "\| by" factors), e.g. ~ A, ~ A \| B,
  ~ A \* B

- at:

  list of values for covariates (numeric covariates are held at their
  means otherwise)

- type:

  "link" or "response" (back-transformed); "prob" for ordinal models

- ddf, vcov, cluster:

  inference settings as in summary.regfit

- level:

  confidence level

- weights:

  "equal" (average over the other factors' levels equally) or
  "proportional"

- bias_adjust:

  with `type = "response"`: the second-order adjustment g^-1(eta) +
  sigma^2 / 2 (g^-1)”(eta) for averaging over a normal effect on the
  link scale (emmeans' `bias.adjust`), for population-averaged means of
  mixed models or of log-transformed responses

- sigma:

  SD of that effect on the link scale (default: the random intercepts'
  total SD)

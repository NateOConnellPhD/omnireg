# Predictions from a fitted model

Predictions from a fitted model

## Usage

``` r
# S3 method for class 'regfit'
predict(
  object,
  newdata = NULL,
  re.form = NULL,
  type = c("link", "response", "prob", "class", "mean", "conditional", "zprob", "disp"),
  se.fit = FALSE,
  interval = c("none", "confidence", "prediction"),
  level = 0.95,
  allow.new.levels = TRUE,
  unconditional = FALSE,
  ...
)
```

## Arguments

- object:

  a model fitted by reg()

- newdata:

  data frame (default: the fitting data)

- re.form:

  NULL (include all random effects), NA or ~0 (population level), or a
  formula naming the random-effects terms to include. Penalized smooths
  are always included.

- type:

  "link", "response"; for ordinal models also "prob" (category
  probabilities), "class" (most probable category) and "mean" (expected
  category score); for zero-inflated models "response" is the marginal
  mean (1 - p) mu, "conditional" the count-process mean mu and "zprob"
  the zero-inflation probability p; "disp" returns the dispersion (k,
  shape or precision). For hurdle and zero-truncated models "response"
  is E\[y\] (zeros included) and "conditional" E\[y \| y \> 0\], the
  mean of the truncated distribution; for ordered beta "response"
  includes the masses at 0 and 1 and "conditional" is the mean of the
  beta part.

- se.fit:

  return standard errors (population-level part: fixed effects and
  smooths)

- interval:

  "none", "confidence" or "prediction" (gaussian models)

- level:

  confidence level

- allow.new.levels:

  new grouping levels get random effects of zero

- unconditional:

  for models with smooths: standard errors from the covariance corrected
  for smoothing-parameter uncertainty (Wood, Pya and Saefken 2016;
  `reg_vcov_smooth`)

- ...:

  unused

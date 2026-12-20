# Predictions from a penalized mixed model

Predictions from a penalized mixed model

## Usage

``` r
# S3 method for class 'reg_penmm'
predict(
  object,
  newdata = NULL,
  type = c("link", "response"),
  re.form = NULL,
  lambda = NULL,
  newoffset = NULL,
  ...
)
```

## Arguments

- object:

  a `reg_penmm` fit (from
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  with random-effects terms and a penalty).

- newdata:

  optional data frame; the fitted rows when missing.

- type:

  `"link"` (linear predictor) or `"response"`.

- re.form:

  `NULL` (the default) adds the predicted random effects, zero for
  levels not in the fit; `NA` or `~0` gives the population-level
  prediction.

- lambda:

  optional penalty from the path (nearest one used); the selected
  penalty by default. With `lambda`, the random effects are those of
  that solution.

- newoffset:

  offset for `newdata`.

- ...:

  unused.

## Value

A numeric vector.

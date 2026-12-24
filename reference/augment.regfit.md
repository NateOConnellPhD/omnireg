# Augment data with fitted values and residuals

The model frame (or `newdata`) with .fitted (response scale), .resid
(response residuals), and for linear and generalized linear models
without random effects .hat, .cooksd and .std.resid; for mixed models
.fixed, the population-level fitted value.

## Usage

``` r
# S3 method for class 'regfit'
augment(
  x,
  data = NULL,
  newdata = NULL,
  type.predict = c("response", "link"),
  ...
)
```

## Arguments

- x:

  a fitted model

- data:

  data to add the columns to (default the fitting data)

- newdata:

  new data to predict for (no residuals)

- type.predict:

  "response" or "link"

- ...:

  unused

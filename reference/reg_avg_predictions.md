# Average predictions, comparisons and slopes

g-computation over the observed (or given) data:
\`reg_avg_predictions()\` averages the predictions, overall or within
groups of \`by\`; \`reg_avg_comparisons()\` averages the change in
prediction when a variable moves from each level to the reference
(factors) or by \`step\` (numeric), as a difference (risk difference) or
a ratio of averages (risk ratio, "ratio", tested against 1) or log
ratio; \`reg_avg_slopes()\` averages the derivative of the prediction
with respect to numeric variables. Standard errors by the delta method
with the exact Jacobian in the coefficients and any covariance of
summary() (\`vcov = "CR2"\`, robust...). Random effects are set to zero
(\`re.form = NA\`) unless \`re.form = NULL\`.

## Usage

``` r
reg_avg_predictions(
  fit,
  by = NULL,
  type = "response",
  newdata = NULL,
  re.form = NA,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)

reg_avg_comparisons(
  fit,
  variables = NULL,
  by = NULL,
  type = "response",
  comparison = c("difference", "ratio", "lnratio"),
  step = 1,
  newdata = NULL,
  re.form = NA,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)

reg_avg_slopes(
  fit,
  variables = NULL,
  by = NULL,
  type = "response",
  newdata = NULL,
  re.form = NA,
  vcov = NULL,
  cluster = NULL,
  level = 0.95
)
```

## Arguments

- fit:

  a fitted model

- by:

  grouping variables for the averages

- type:

  "response" (default) or "link"

- newdata:

  data to average over (default the fitting data)

- re.form:

  NA (population level, default) or NULL (with the random effects)

- vcov, cluster:

  covariance of the coefficients, as summary()

- level:

  confidence level

- variables:

  variables for comparisons / slopes (default: all predictors)

- comparison:

  "difference", "ratio" (ratio of average predictions) or "lnratio"

- step:

  change of a numeric variable for comparisons (default 1)

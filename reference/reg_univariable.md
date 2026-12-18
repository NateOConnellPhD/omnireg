# Univariable (and multivariable) regression table

Fits \`outcome ~ predictor\` (plus \`adjust\` covariates and \`random\`
terms) for each predictor in turn and tabulates each predictor's
coefficients (factor levels against their reference level, with an
overall test for factors with several levels), sample size, estimate
(odds / rate / hazard ratios for logit, log and Cox models), CI and p
value; with \`multivariable = TRUE\`, the model with all predictors goes
alongside.

## Usage

``` r
reg_univariable(
  data,
  outcome,
  predictors,
  adjust = NULL,
  random = NULL,
  multivariable = FALSE,
  exponentiate = "auto",
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  digits = 2,
  p_digits = 3,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL,
  ...
)
```

## Arguments

- data:

  data frame

- outcome:

  the response as a string (e.g. "y", "cbind(s, f)", "Surv(time,
  status)")

- predictors:

  character vector of predictors

- adjust:

  optional covariates in every model (not tabulated)

- random:

  optional random-effects terms as a string, e.g. "(1 \| site)"

- multivariable:

  add the model with all predictors

- exponentiate:

  "auto", TRUE or FALSE

- ddf, vcov, cluster, level:

  inference settings

- digits, p_digits:

  digits for estimates and p values

- format:

  "html", "latex", "markdown", "docx" (with file) or "data.frame"

- file:

  Word file for format = "docx"

- title:

  caption

- ...:

  passed to reg() (family, weights, ...)

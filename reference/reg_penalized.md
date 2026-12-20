# Penalized regression on a design matrix

The matrix interface of penalized fits: the same engine, penalties and
tuning as `reg(..., penalty = )`, for a predictor matrix (dense or a
sparse `dgCMatrix`, fitted without densifying) and a response.

## Usage

``` r
reg_penalized(
  x,
  y,
  family = "gaussian",
  penalty = lasso(),
  tune = reg_tune(),
  weights = NULL,
  offset = NULL,
  intercept = TRUE,
  strata = NULL
)
```

## Arguments

- x:

  predictor matrix without an intercept column (numeric matrix, data
  frame of numeric columns, or sparse matrix)

- y:

  response: numeric; binary (factor, logical, 0/1) or two-column counts
  for binomial; counts for Poisson; a factor for multinomial; a numeric
  matrix for several gaussian responses; a `Surv` object for Cox models

- family:

  family object or name ("gaussian", "binomial", "poisson",
  "multinomial", "cox", or a glm family such as `Gamma("log")`)

- penalty:

  a penalty from
  [reg_penalties](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)

- tune:

  a tuning specification from
  [`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)

- weights:

  observation weights

- offset:

  offset of the linear predictor

- intercept:

  fit an unpenalized intercept

- strata:

  Cox models: stratum of each observation

## Value

an object of class `"reg_pen"`

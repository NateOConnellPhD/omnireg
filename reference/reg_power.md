# Power by simulation

Simulates responses from the fitted model (with fixed effects changed by
\`coef\`), refits the model to each, and returns the share of fits in
which \`test\` rejects at \`alpha\`, with a Clopper-Pearson interval for
the Monte Carlo error. With \`along\` and \`n\`, the number of levels of
the grouping factor \`along\` (or of rows, when \`along\` is NULL) is
first set to each value of \`n\` by resampling whole units, giving a
power curve. Random effects and dispersion parameters stay at their
fitted values. Simulations run in parallel through future.apply under
the current future::plan() when that package is installed.

## Usage

``` r
reg_power(
  fit,
  test = NULL,
  nsim = 200,
  coef = NULL,
  along = NULL,
  n = NULL,
  alpha = 0.05,
  type = "III",
  ddf = NULL,
  seed = NULL,
  parallel = TRUE
)
```

## Arguments

- fit:

  a fitted model (reg())

- test:

  a model term (tested by anova(type)), a coefficient name (Wald test of
  summary()), or a function of a refitted model returning a p-value;
  default the last term of the model

- nsim:

  number of simulations per sample size

- coef:

  named values that replace fixed-effect coefficients

- along:

  grouping factor to extend (NULL: rows)

- n:

  numbers of levels of \`along\` (or of rows)

- alpha:

  significance level

- type:

  ANOVA type for term tests

- ddf:

  df rule for the tests (default the model's)

- seed:

  random seed

- parallel:

  use future.apply when installed

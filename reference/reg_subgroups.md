# Treatment effect by subgroup, with interaction tests and a forest plot

For each subgroup variable, refits the model with the
treatment-by-subgroup interaction (and the subgroup's main effect when
the model lacks it), and reports the treatment effect within each
subgroup level (odds, rate or hazard ratios for logit, log and Cox
models) with its confidence interval, the subgroup sizes (and events for
binary and survival outcomes), and the Wald test of the interaction; the
effect in the model as given heads the table.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
forest plot.

## Usage

``` r
reg_subgroups(
  fit,
  treatment,
  subgroups,
  level = 0.95,
  exponentiate = "auto",
  labels = NULL,
  digits = 2,
  p_digits = 3,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL
)
```

## Arguments

- fit:

  a fitted model containing the treatment as a main effect

- treatment:

  name of a two-level treatment variable (factor, character, logical or
  0/1)

- subgroups:

  names of categorical subgroup variables

- level:

  confidence level

- exponentiate:

  "auto" (ratios for logit, log and Cox models), TRUE or FALSE

- labels:

  optional named vector of display labels of the subgroup variables

- digits, p_digits:

  digits of estimates and p values

- format, file, title:

  as reg_table1()

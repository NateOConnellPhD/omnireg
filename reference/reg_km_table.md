# Kaplan-Meier summary table

For each group of `Surv(time, status) ~ groups`: the number of subjects
and events, the median survival with its confidence interval (as
survival::survfit: the times where the confidence limits of S(t) cross
one half), and the survival probability with its confidence interval at
`times`; the log-rank test of the groups in a note.

## Usage

``` r
reg_km_table(
  formula,
  data,
  times = NULL,
  level = 0.95,
  conf.type = c("log", "log-log", "plain"),
  digits = 1,
  pct_digits = 1,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL
)
```

## Arguments

- formula:

  Surv(time, status) ~ groups (or ~ 1)

- data:

  data frame

- times:

  optional times for survival probabilities

- level:

  confidence level

- conf.type:

  "log" (default, as survfit), "log-log" or "plain"

- digits:

  decimals of times; survival probabilities get `pct_digits` decimals as
  percentages

- pct_digits:

  see digits

- format, file, title:

  as reg_table1()

# Kaplan-Meier curves with the numbers at risk

Kaplan-Meier survival curves (or cumulative incidence, 1 - S) of
`Surv(time, status) ~ groups` with pointwise confidence bands, censoring
marks, the log-rank p value, and the numbers at risk below the curves at
the time axis breaks, all in one ggplot2 object (the table is a second
panel sharing the time axis).

## Usage

``` r
reg_plot_km(
  formula,
  data,
  fun = c("surv", "event"),
  conf.int = TRUE,
  level = 0.95,
  conf.type = c("log", "log-log", "plain"),
  risk.table = TRUE,
  censor = TRUE,
  pval = TRUE,
  breaks = NULL,
  xlab = "Time",
  ylab = NULL,
  palette = NULL
)
```

## Arguments

- formula:

  Surv(time, status) ~ groups (or ~ 1)

- data:

  data frame

- fun:

  "surv" (survival) or "event" (cumulative incidence 1 - S)

- conf.int:

  draw confidence bands

- level, conf.type:

  confidence level and scale (as reg_km_table())

- risk.table:

  add the numbers at risk

- censor:

  mark censored times

- pval:

  print the log-rank p value

- breaks:

  time axis breaks (also the times of the numbers at risk)

- xlab, ylab:

  axis titles

- palette:

  colours of the groups (default: Okabe-Ito)

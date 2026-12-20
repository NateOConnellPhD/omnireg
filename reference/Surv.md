# Survival response

`Surv(time, event)` (right-censored), `Surv(start, stop, event)`
(counting process: delayed entry, time-varying covariates),
`Surv(time, event, type = "left")`,
`Surv(time, time2, event, type = "interval")` or
`Surv(left, right, type = "interval2")` (interval censoring; `NA` marks
an open end). The event indicator is logical, 0/1, 1/2 (2 = event) or,
for competing risks, a factor whose first level means censored.

## Usage

``` r
Surv(
  time,
  time2,
  event,
  type = c("right", "left", "interval", "counting", "interval2", "mstate"),
  origin = 0
)
```

## Arguments

- time:

  follow-up time, or the start of the interval for counting-process data

- time2:

  stop time (counting process) or upper limit (interval censoring)

- event:

  event indicator

- type:

  "right", "left", "interval", "counting", "interval2" or "mstate"; by
  default from the arguments given

- origin:

  subtracted from the times

## Value

a matrix of class `c("omni_surv", "Surv")` with a `"type"` attribute

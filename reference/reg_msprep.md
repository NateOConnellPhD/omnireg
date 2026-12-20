# Multi-state data in long (counting-process) format

From one row per subject with, for each state, the time it was reached
(or the censoring time) and an indicator that it was, builds one row per
subject and transition at risk (as mstate's `msprep()`): `id`, `from`,
`to`, `trans`, `Tstart`, `Tstop`, `time` (= Tstop - Tstart) and
`status`, plus the `keep` columns. From each state the next is the
reachable state with the earliest observed time (ties: the
lower-numbered state); with none observed the subject is censored at the
earliest of the reachable states' times. Fit the transition hazards with
`reg(Surv(Tstart, Tstop, status) ~ ... + strata(trans), data)` (clock
forward, Markov) or `Surv(time, status)` (clock reset); covariate
effects per transition come from
[`reg_expand_covs()`](https://nateoconnellphd.github.io/omnireg/reference/reg_expand_covs.md).

## Usage

``` r
reg_msprep(
  data,
  trans,
  time,
  status,
  keep = NULL,
  id = NULL,
  start_state = 1L,
  start_time = 0
)
```

## Arguments

- data:

  one row per subject

- trans:

  transition matrix from
  [`reg_transmat()`](https://nateoconnellphd.github.io/omnireg/reference/reg_transmat.md)

- time, status:

  column names (or matrices) per state; NA for the starting state

- keep:

  columns of `data` to carry along

- id:

  subject identifier column (default 1, 2, ...)

- start_state, start_time:

  starting state (default 1) and time (default 0), scalars or column
  names

## Value

a data frame of class `reg_msdata` with attribute `trans`

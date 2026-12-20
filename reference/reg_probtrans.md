# Transition probabilities of a Markov multi-state model

Aalen-Johansen estimates P(s, t) of being in each state at times t \> s
given the state at `predt` = s, as the product integral of the
transition hazards from
[`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
(forward in time), with standard errors from the martingale recursion of
Andersen et al. (1993) (Aalen or Greenwood type) plus, for Cox models
with covariates, the coefficients' part through the derivative of the
product integral (de Wreede, Fiocco and Putter 2010). One pass over the
event times in C++. Valid for clock-forward (Markov) models.

## Usage

``` r
reg_probtrans(
  msfit,
  predt = 0,
  method = c("aalen", "greenwood"),
  covariance = FALSE,
  beta = c("exact", "increments")
)
```

## Arguments

- msfit:

  a `reg_msfit` object

- predt:

  the starting time s

- method:

  "aalen" (default; each step's noise is also propagated through I +
  dA(t)) or "greenwood" (the first-order delta method), as mstate's
  `probtrans()`

- covariance:

  also return each starting state's full covariance matrices

- beta:

  for Cox models with covariates: "exact" (default) carries the
  derivative of the product integral in the coefficients, so their
  covariance enters at every pair of times; "increments" adds each
  time's increment of the hazards' covariance (coefficients' part
  included) to the step's noise, which drops that covariance across
  times (mstate's `probtrans()`)

## Value

a list with one data frame per starting state (time, pstate1..S,
se1..S), class `reg_probtrans`

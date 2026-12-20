# Simulation-based prediction for multi-state models (Markov and semi-Markov)

Samples `M` paths through the multi-state model from the cumulative
transition hazards of
[`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
(or an mstate `msfit` object), as mstate's `mssample()` (Fiocco, Putter
and van Houwelingen 2008): from each state the next transition time
follows the state's discrete hazard (product-limit), on calendar time
for clock-forward models or on the time since entering the state for
clock-reset (semi-Markov) models, where
[`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)'s
product integral does not apply; the transition is drawn in proportion
to the transition hazards' increments. For a Markov model the simulated
state occupation probabilities have the Aalen-Johansen estimates as
their mean. `beta_state` (states x transitions) adds log-hazard effects
of the times at which earlier states were entered (`tstate`). The
simulation runs in C++ over threads, each path with its own generator,
so `M` in the hundreds of thousands takes a fraction of a second; the
Monte Carlo SE of each probability is returned.

## Usage

``` r
reg_mssample(
  msfit,
  trans = NULL,
  tvec,
  history = list(state = 1, time = 0, tstate = NULL),
  M = 1e+05,
  clock = NULL,
  beta_state = NULL,
  output = c("state", "path", "data"),
  seed = NULL
)
```

## Arguments

- msfit:

  cumulative hazards from
  [`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
  or [`mstate::msfit()`](https://rdrr.io/pkg/mstate/man/msfit.html)

- trans:

  transition matrix (default: the one in `msfit`)

- tvec:

  times at which to give the state occupation (or path) probabilities

- history:

  list of the starting `state` and `time` (scalars or vectors recycled
  over the paths) and `tstate` (entry times of earlier states, for
  `beta_state`)

- M:

  number of paths

- clock:

  "forward" or "reset" (default: from `msfit`)

- beta_state:

  optional states x transitions matrix of effects of earlier states'
  entry times

- output:

  "state" (occupation probabilities), "path" (probabilities of each
  sequence of visited states) or "data" (the sampled paths in long
  format, as mssample's "data")

- seed:

  seed of the paths' generators (default: drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) applies)

## Value

an object of class `"reg_mssample"`

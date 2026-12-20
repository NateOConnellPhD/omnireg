# Expected length of stay in each state

The area under the transition probability curves of
[`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)
from s to `tau`: for each starting state, the expected time spent in
each state before `tau` (the restricted mean time in state), exact for
the step functions.

## Usage

``` r
reg_elos(probtrans, tau)
```

## Arguments

- probtrans:

  a `reg_probtrans` object

- tau:

  horizon

## Value

a matrix, starting states by states

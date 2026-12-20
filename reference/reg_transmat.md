# Transition matrix of a multi-state model

`reg_transmat(list(c(2, 3), 3, integer(0)))` numbers the possible
transitions: element i of the list holds the states reachable directly
from state i. Shortcuts: `"illness-death"` (healthy -\> illness, healthy
-\> death, illness -\> death) and `"competing"` (state 1 to each of
`ncause` absorbing causes). The result is an S x S matrix with the
transition numbers and `NA` where no direct transition exists.

## Usage

``` r
reg_transmat(x, names = NULL, ncause = 2)
```

## Arguments

- x:

  a list of reachable states, or "illness-death" or "competing"

- names:

  state names

- ncause:

  number of causes for "competing"

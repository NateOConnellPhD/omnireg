# Simulate responses from a fitted model

Simulate responses from a fitted model

## Usage

``` r
# S3 method for class 'regfit'
simulate(object, nsim = 1, seed = NULL, re.form = NA, ...)
```

## Arguments

- object:

  a model fitted by reg()

- nsim:

  number of simulated responses

- seed:

  random seed

- re.form:

  NA (default: new random effects drawn from their distribution) or NULL
  (conditional on the estimated random effects)

- ...:

  unused

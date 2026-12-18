# Posterior draws

Posterior draws

## Usage

``` r
reg_draws(fit, pars = NULL, format = c("matrix", "array"))
```

## Arguments

- fit:

  a Bayesian fit from reg(..., method = "bayes")

- pars:

  optional parameter names (default all)

- format:

  "matrix" (draws by parameters, chains stacked) or "array" (iterations
  x chains x parameters)

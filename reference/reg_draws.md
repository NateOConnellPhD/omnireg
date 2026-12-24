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

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

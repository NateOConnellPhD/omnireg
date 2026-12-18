# Parametric bootstrap

Simulates responses from the fitted model (new random effects each
time), refits through the engine with the original design, and returns
percentile intervals for the fixed effects, random-effect SDs and
correlations, and the residual SD. Runs in parallel with future.apply
when a future plan is set.

## Usage

``` r
reg_boot(fit, nsim = 500, seed = NULL, level = 0.95, FUN = NULL)
```

## Arguments

- fit:

  an regfit

- nsim:

  number of bootstrap samples

- seed:

  random seed

- level:

  interval level

- FUN:

  optional function of a refit summary list(beta, sigma, varcor)
  returning a numeric vector

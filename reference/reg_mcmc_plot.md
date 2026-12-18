# Sampler plots for Bayesian fits

Sampler plots for Bayesian fits

## Usage

``` r
reg_mcmc_plot(fit, type = c("trace", "rank", "density"), pars = NULL)
```

## Arguments

- fit:

  a Bayesian fit

- type:

  "trace", "rank" (rank histograms by chain) or "density"

- pars:

  parameter names (default: all fixed effects and variance parameters,
  up to 12)

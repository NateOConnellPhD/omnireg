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

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

# Posterior predictive check

Overlays the density (continuous) or the frequencies (discrete) of the
observed response on those of responses simulated from `ndraws`
posterior draws (random effects at each draw's values).

## Usage

``` r
reg_ppcheck(fit, ndraws = 50, seed = NULL)
```

## Arguments

- fit:

  a Bayesian fit

- ndraws:

  number of replicated data sets

- seed:

  random seed

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

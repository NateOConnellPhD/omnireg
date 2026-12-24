# Leave-one-out cross-validation and WAIC for Bayesian fits

Pareto-smoothed importance-sampling LOO (PSIS-LOO; Vehtari, Gelman and
Gabry 2017; Vehtari et al. 2024) from the pointwise log-likelihood
conditional on the random effects, computed in C++ (one thread per block
of observations): elpd_loo, p_loo and looic with their standard errors,
and per observation the elpd, its Monte Carlo SE, the Pareto k
diagnostic, the effective sample size and the relative efficiency of the
draws. `reg_waic()` gives the widely applicable information criterion.

## Usage

``` r
reg_loo(fit)

reg_waic(fit)
```

## Arguments

- fit:

  a Bayesian fit

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

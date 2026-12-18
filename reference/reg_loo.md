# Leave-one-out cross-validation and WAIC for Bayesian fits

PSIS-LOO (Vehtari, Gelman and Gabry 2017) through the loo package, from
the pointwise log-likelihood conditional on the random effects;
\`reg_waic()\` the widely applicable information criterion.

## Usage

``` r
reg_loo(fit, ...)

reg_waic(fit)
```

## Arguments

- fit:

  a Bayesian fit

- ...:

  passed to loo::loo

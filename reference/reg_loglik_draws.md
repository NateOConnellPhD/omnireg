# Pointwise log-likelihood of a Bayesian fit

Draws x observations matrix of log p(y_i \| parameters), conditional on
the random effects (each draw's own), for loo / WAIC. Gaussian,
binomial, Poisson, negative binomial (NB2), Gamma and beta models.

## Usage

``` r
reg_loglik_draws(fit)
```

## Arguments

- fit:

  a Bayesian fit (method = "bayes")

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

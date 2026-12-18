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

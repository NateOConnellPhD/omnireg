# Bayesian R2

Gelman, Goodrich, Gabry and Vehtari (2019): per draw, the variance of
the predicted means over the sum of that variance and the expected
residual variance; summarized by its posterior mean and interval.

## Usage

``` r
reg_bayes_r2(fit, re_form = TRUE)
```

## Arguments

- fit:

  a Bayesian fit

- re_form:

  include the random effects (TRUE, conditional R2) or not (marginal)

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

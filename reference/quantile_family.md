# Quantile regression family

`reg(y ~ x, data, family = quantile_family(0.5))` fits the conditional
tau-quantile by minimizing the check loss, as quantreg's rq().
`summary(fit, vcov = )` chooses the standard errors: "nid" (default;
Hendricks- Koenker sandwich with a local sparsity estimate), "iid",
"ker" (Powell kernel), "boot" (xy-pairs bootstrap) or, with a cluster,
the cluster bootstrap.
[`reg_quantiles()`](https://nateoconnellphd.github.io/omnireg/reference/reg_quantiles.md)
fits several quantiles and plots the coefficients across them.

## Usage

``` r
quantile_family(tau = 0.5, nK = 9L)
```

## Arguments

- tau:

  the quantile, in (0, 1)

- nK:

  Gauss-Hermite nodes per random-effect dimension (quantile mixed models
  with several random effects)

## Details

With one random-effects term,
`reg(y ~ x + (1 | g), data, family = quantile_family(tau))` fits a
linear quantile mixed model (Geraci and Bottai 2014; lqmm): asymmetric
Laplace errors at quantile tau and Gaussian random effects, so the
coefficients are conditional tau-quantile effects given the random
effects. One random effect per group (a random intercept, or a single
random slope) has an exact marginal likelihood (no quadrature). With
several random effects per group the random intercept is still
integrated exactly given the others, which leaves a smooth integrand for
an `nK`-point Gauss-Hermite rule in the remaining dimensions, centred
and scaled at each group's posterior (lqmm applies a fixed rule to the
non-smooth integrand in every dimension). `summary(fit, vcov = )`:
"sandwich" (default; cluster-robust sandwich of the working likelihood),
"model" or "boot" (cluster bootstrap).

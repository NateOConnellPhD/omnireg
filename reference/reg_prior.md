# Priors for Bayesian fits

Each argument is a prior written as a string. Fixed effects ("b", and
"intercept" for the intercept if given separately) take "flat",
"normal(mean, sd)", "student_t(df, location, scale)" or
"cauchy(location, scale)"; b can also be a named list giving priors per
coefficient, with ".default" for the rest. Random-effect SDs ("sd") and
the residual SD ("sigma") take "uniform" (flat on (0, Inf)),
"half_normal(scale)", "half_t(df, scale)", "half_cauchy(scale)" or
"exponential(rate)"; the half-distributions also accept a leading 0
location (half_cauchy(0, 2.5)), and normal(0, s), student_t(df, 0, s) or
cauchy(0, s) given for an SD mean their half versions. Correlation
matrices ("cor") take "lkj(eta)". Extra family parameters ("extra": log
dispersion, zero-inflation coefficients, ordinal threshold parameters)
take "flat" or "normal(mean, sd)" on the scale the model estimates them.

## Usage

``` r
reg_prior(
  b = "flat",
  intercept = NULL,
  sd = "uniform",
  sigma = "uniform",
  cor = "lkj(1)",
  extra = "flat"
)
```

## Arguments

- b, intercept, sd, sigma, cor, extra:

  prior strings (see above)

## Value

a reg_prior object

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

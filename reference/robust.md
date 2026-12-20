# Robust linear regression

`reg(y ~ x, data, family = robust())` fits an MM-estimator (default;
Yohai 1987): a fast-S estimate of the coefficients and scale (bisquare
chi, 50% breakdown) followed by a bisquare M-step at that scale with 95%
efficiency at the normal, and the asymptotic covariance of Croux, Dhaene
and Hoorelbeke (2003), which allows for the estimated scale and
asymmetric errors. `method = "M"` gives Huber, bisquare or Hampel
M-estimation by IRLS with the MAD scale, with Huber's (1981) covariance
correction. Robustness weights are in `fit$robust$weights`.

## Usage

``` r
robust(
  method = c("MM", "M"),
  psi = c("huber", "bisquare", "hampel"),
  tuning = NULL,
  nresample = 500,
  seed = NULL,
  family = NULL
)
```

## Arguments

- method:

  "MM" or "M"

- psi:

  for method "M": "huber", "bisquare" or "hampel"

- tuning:

  tuning constants (defaults 1.345 Huber, 4.685 bisquare, c(2, 4, 8)
  Hampel; MM: c(chi = 1.54764, psi = 4.685061))

- nresample:

  fast-S subsamples

- seed:

  optional seed for the subsampling

- family:

  binomial() or poisson() for robust generalized linear models: Huber
  quasi-likelihood on Pearson residuals with the Fisher-consistency
  correction (Cantoni and Ronchetti 2001), tuning constant 1.345,
  sandwich covariance

# Robust linear regression and robust linear mixed models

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
  method = c("MM", "M", "DAStau"),
  psi = c("huber", "bisquare", "hampel"),
  tuning = NULL,
  nresample = 500,
  seed = NULL,
  family = NULL,
  scale_tuning = NULL,
  maxit = 500,
  tol = 1e-10
)
```

## Arguments

- method:

  "MM" or "M" (no random effects); "DAStau" with random effects (the
  default there)

- psi:

  for method "M": "huber", "bisquare" or "hampel"

- tuning:

  tuning constants (defaults 1.345 Huber, 4.685 bisquare, c(2, 4, 8)
  Hampel; MM: c(chi = 1.54764, psi = 4.685061)); with random effects the
  smoothed Huber constant k for the residuals and the random effects
  (default 1.345, 95% efficiency for the fixed effects), one value or
  c(residuals, random effects)

- nresample:

  fast-S subsamples

- seed:

  optional seed for the subsampling

- family:

  binomial() or poisson() for robust generalized linear models: Huber
  quasi-likelihood on Pearson residuals with the Fisher-consistency
  correction (Cantoni and Ronchetti 2001), tuning constant 1.345,
  sandwich covariance

- scale_tuning:

  with random effects: k of the Proposal II weights in the equations for
  the residual SD and the variance components (default `tuning`, as
  robustlmm); one value, or the residual SD's followed by one per
  variance component (in the order of `fit$varcor`, a
  [`diag()`](https://rdrr.io/r/base/diag.html) term contributing one per
  column). k = 2.28 gives the scale estimates 95% efficiency (Koller
  2016, Table 2)

- maxit, tol:

  with random effects: passes and relative tolerance of the outer
  (scale) iteration, accelerated by SQUAREM

## Details

With random effects in the formula, `family = robust()` fits a robust
linear mixed model by the design-adaptive scale estimating equations of
Koller (2016; method "DAStau"): fixed and random effects from Huberized
Henderson equations (smoothed Huber psi on the residuals and on the
spherical random effects), and the residual SD and each variance
component from design-adaptive scale equations with Proposal II weights.
Random-effect terms need a diagonal covariance: scalar terms,
[`diag()`](https://rdrr.io/r/base/diag.html) terms and `homdiag()` terms
on any grouping factors, crossed or nested. The covariance of the fixed
effects is the sandwich of the linearized estimating equations; tests
are Wald z tests. There is no likelihood, so no logLik, AIC or
likelihood-ratio tests. Robustness weights of the observations and of
the random effects are in `fit$robust$weights` and
`fit$robust$re_weights`.

# Bayesian refit by NUTS for Cox, multinomial, quantile and nonlinear models

Samples the posterior of a fitted Cox model (with random effects /
frailties), multinomial or adjacent-category model (with random
effects), quantile regression or quantile mixed model (asymmetric
Laplace working likelihood; Yu and Moyeed 2001; its posterior SDs are
not calibrated for the quantile, use the likelihood fit's sandwich or
bootstrap for that), or nonlinear (mixed) model from
[`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md).
`reg(..., method = "bayes")` calls this for the first three. Random
effects are sampled non-centred, with SD and LKJ correlation priors from
`prior`.

## Usage

``` r
reg_bayes(
  fit,
  prior = reg_prior(),
  chains = 4,
  iter = 2000,
  warmup = floor(iter/2),
  adapt_delta = 0.8,
  max_treedepth = 10,
  seed = NULL,
  dense_max = 40,
  .setup = FALSE
)
```

## Arguments

- fit:

  a likelihood fit of one of these types

- prior:

  [`reg_prior()`](https://nateoconnellphd.github.io/omnireg/reference/reg_prior.md):
  `b` and `intercept` for the coefficients, `sd` for random-effect SDs,
  `cor` (lkj) for their correlations, `sigma` for the AL scale or the
  nonlinear model's residual SD

- chains, iter, warmup, adapt_delta, max_treedepth, seed:

  sampler settings (`iter` includes warmup)

- dense_max:

  largest dimension for a dense metric

- .setup:

  internal: return the log posterior and initial values instead of
  sampling

## Lifecycle

Experimental: validated by simulation-based calibration,
finite-difference gradients, exact posteriors and the likelihood fits,
not against another Bayesian package; the interface (priors in
particular) and some defaults may change.

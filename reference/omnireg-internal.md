# Low-level engine interface

Direct access to the C++ engine: `engine_setup()` builds the engine from
integer level codes and per-term model matrices; `engine_dev()` and
`engine_grad()` return the (RE)ML or Laplace deviance and its analytic
gradient; `engine_optimize()` runs L-BFGS-B in C++; `engine_results()`
returns the estimates at the last evaluation. These are for developers
and benchmarking.

## Usage

``` r
engine_setup(X, y, codes, Xt, nlev, family, reml, mode, trials = NULL,
  offset = NULL, link = 0L, pweights = NULL, nx = 0L, Xz = NULL, Xd = NULL,
  nsp = 0L, hurdle = FALSE, pred = NULL, penalized = NULL, init = TRUE,
  ycon = NULL, entry = NULL)
engine_dev(ptr, par)
engine_grad(ptr, par)
engine_mode(ptr)
engine_set_reml(ptr, reml)
engine_set_y(ptr, y)
engine_results(ptr)
engine_optimize(ptr, par0, lower, factr, pgtol, maxit, lmm_m)
```

## Arguments

- X:

  fixed-effects model matrix

- y:

  response

- codes:

  list of 0-based integer level codes, one per random-effects term

- Xt:

  list of per-term model matrices

- nlev:

  number of levels per term

- family:

  0 gaussian, 1 binomial, 2 poisson, 3 negative binomial, 4 Gamma, 5
  beta, 6 ordinal

- reml:

  logical

- mode:

  0 auto, 1 sparse, 2 block

- trials, offset, pweights:

  binomial trials, offset, prior weights

- link:

  link code for binomial and ordinal models: 0 logit, 1 probit, 2
  cloglog

- nx:

  number of extra family parameters

- Xz, Xd:

  zero-inflation and log-dispersion design matrices

- ycon:

  per-observation censoring codes for the survival families (0 exact, 1
  right, 2 left, 3 interval)

- entry:

  per-observation left-truncation times for the survival families (AFT),
  or NULL

- ptr:

  engine handle

- par, par0:

  parameter vector: theta (LMM), or theta, beta and extra parameters
  (GLMM)

- lower:

  lower bounds

- factr, pgtol, maxit, lmm_m:

  L-BFGS-B settings

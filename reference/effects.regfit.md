# Effects: marginal means, slopes and contrasts in one call

The specs formula says what to compare: ~ A marginal means of A and all
pairwise differences ~ A \| B means of A within each level of B and
simple pairwise effects of A ~ A \* B cell means, simple effects in both
directions and interaction contrasts (differences of differences) ~ x \|
A slope of the numeric predictor x within each level of A, and pairwise
differences between slopes

## Usage

``` r
# S3 method for class 'regfit'
effects(
  object,
  specs,
  contrast = "pairwise",
  ref = 1,
  at = list(),
  type = c("link", "response", "prob"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  adjust = NULL,
  level = 0.95,
  weights = "equal",
  ...
)
```

## Arguments

- object:

  a model fitted by reg()

- specs:

  formula (see above)

- contrast:

  contrast method (see reg_contrasts); "none" for means only

- ref:

  reference level for trt.vs.ctrl

- at:

  values for covariates (numeric covariates are held at their means
  otherwise)

- type:

  "link" (default) or "response": back-transformed means, ratios / odds
  ratios

- ddf:

  "Satterthwaite", "Kenward-Roger", "between-within", "residual",
  "asymptotic"

- vcov:

  "model", "CR0" or "CR1"

- cluster:

  cluster for robust covariance

- adjust:

  multiplicity adjustment (default depends on the contrast method)

- level:

  confidence level

- weights:

  "equal" or "proportional" averaging over other factors

- ...:

  unused

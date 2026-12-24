# Plot a fitted model

Plot a fitted model

## Usage

``` r
# S3 method for class 'regfit'
plot(
  x,
  type = c("forest", "ranef", "diagnostics", "curve", "effects", "smooths",
    "derivatives", "trace", "rank", "density", "partial", "added-variable", "spaghetti",
    "roc", "calibration", "survival", "probabilities"),
  var = NULL,
  by = NULL,
  specs = NULL,
  intercept = FALSE,
  exponentiate = FALSE,
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  scale = c("response", "link"),
  n = 100,
  data = FALSE,
  ...
)
```

## Arguments

- x:

  a reg() fit

- type:

  "forest" (fixed effects with CIs), "ranef" (caterpillar plot of random
  effects), "diagnostics" (residuals vs fitted, normal QQ,
  scale-location, random-effects QQ), "curve" (effect of one numeric
  predictor, e.g. a spline or smooth, with a CI band), "effects"
  (marginal means for specs), "smooths" (partial effect of each smooth
  term with its interval band; filled contours for two-variable smooths;
  see `reg_smooth_estimates`), or "derivatives" (first or second
  derivatives of one-variable smooths; see `reg_derivatives`), "partial"
  (component + residual plots; `reg_plot_partial`), "added-variable"
  (`reg_plot_av`), "spaghetti" (trajectories over var;
  `reg_plot_spaghetti`), "roc" (`reg_roc`), "calibration"
  (`reg_plot_calibration`), "survival" (Cox models;
  `reg_plot_survival`), "probabilities" (stacked category probabilities
  of ordinal and multinomial models over var; `reg_plot_ordinal`)

- var:

  predictor for type = "curve", "spaghetti" and "probabilities";
  variables for "partial" and coefficients for "added-variable"

- by:

  optional factor for separate curves

- specs:

  formula for type = "effects"

- intercept:

  include the intercept in the forest plot

- exponentiate:

  show exp(estimate) (odds ratios / rate ratios) in the forest plot

- ddf, vcov, cluster, level:

  inference settings (see summary.regfit)

- scale:

  "link" or "response" for curves and effects

- n:

  number of grid points for curves

- data:

  for type = "curve": add the data (partial residuals for gaussian
  models, binned observed means otherwise)

- ...:

  passed to effects() for type = "effects"; for type = "smooths": term,
  residuals (add partial residuals), n2, too_far, unconditional, rug,
  part ("cond", "zi", "disp"); for type = "derivatives": term, order,
  interval ("pointwise" or "simultaneous"), nsim, seed

## Value

a ggplot object (a list of them for diagnostics)

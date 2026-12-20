# ROC curve and calibration plot for binary outcomes

`reg_roc()`: the ROC curve of the model's predicted probabilities
(population level unless `re.form = NULL`), its AUC with the DeLong
standard error and CI (as pROC), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).
`reg_plot_calibration()`: observed against predicted outcome: the mean
observed outcome in equal-count bins of the prediction (with binomial or
t CIs), a loess curve over all observations, and the identity line; the
calibration intercept and slope (logistic recalibration for binary
outcomes) in the subtitle.

## Usage

``` r
reg_roc(fit, newdata = NULL, re.form = NA, level = 0.95)

reg_plot_calibration(
  fit,
  newdata = NULL,
  re.form = NA,
  nbins = 10,
  span = 0.75,
  level = 0.95
)
```

## Arguments

- fit:

  a fitted binary (or, for calibration, any) model

- newdata:

  optional data to evaluate on

- re.form:

  NA (population level) or NULL (with the random effects)

- level:

  confidence level

- nbins:

  number of equal-count bins

- span:

  loess span

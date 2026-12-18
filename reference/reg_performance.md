# Prediction performance with bootstrap optimism correction

Binary outcomes: C statistic (AUC), Somers' Dxy, Brier score,
calibration intercept and slope (logistic recalibration on the linear
predictor) and calibration-in-the-large; continuous outcomes: R2, RMSE,
MAE, calibration intercept and slope. With \`B \> 0\`, Harrell's
bootstrap optimism: the model is refitted on each bootstrap sample and
the indices on the bootstrap sample minus those on the original data
estimate the optimism, subtracted from the apparent indices (as
rms::validate). Population-level predictions (random effects set to
zero) unless \`re.form = NULL\`.

## Usage

``` r
reg_performance(fit, B = 0, newdata = NULL, re.form = NA, seed = NULL)
```

## Arguments

- fit:

  a fitted model

- B:

  number of bootstrap refits (0: apparent indices only)

- newdata:

  optional external data (indices on it instead)

- re.form:

  NA (population level) or NULL (with the random effects)

- seed:

  random seed

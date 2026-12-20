# Time-dependent prediction accuracy of survival models

At each of `times`: the cumulative/dynamic AUC with inverse probability
of censoring weights (Kaplan-Meier censoring model; as timeROC's
`weighting = "marginal"`), the IPCW Brier score of the predicted risks
(as riskRegression's `Score(cens.model = "km")`), the null model's Brier
score (Kaplan-Meier risk) and the index of prediction accuracy IPA = 1 -
Brier / Brier_null; calibration in deciles of predicted risk against
Kaplan-Meier risk
([`plot()`](https://rdrr.io/r/graphics/plot.default.html)). Bootstrap
CIs (`B > 0`; the model held fixed, in parallel under future.apply).

## Usage

``` r
reg_td_accuracy(fit, times, newdata = NULL, B = 0, level = 0.95)
```

## Arguments

- fit:

  a Cox, flexible parametric or piecewise exponential fit

- times:

  evaluation times

- newdata:

  optional validation data (with the survival outcome)

- B:

  bootstrap samples for CIs (0 for none)

- level:

  confidence level

# Johnson-Neyman intervals

For a model with an interaction of `pred` with a continuous `modx`, the
slope of `pred` as a function of `modx`, its confidence band, and the
values of `modx` where the slope's (1 - alpha) interval excludes zero
(Johnson and Neyman 1936; Bauer and Curran 2005), on the link scale with
the model's df rule.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the slope
and band with the significance regions shaded.

## Usage

``` r
reg_jn(fit, pred, modx, alpha = 0.05, vcov = NULL, cluster = NULL)
```

## Arguments

- fit:

  a fitted model

- pred:

  the focal numeric predictor

- modx:

  the continuous moderator

- alpha:

  significance level

- vcov, cluster:

  covariance options as summary()

# Binned residuals

Average residual (response scale) within bins of the fitted values, with
+/- 2 SE bounds (Gelman and Hill 2007), for binary and binomial models;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them.

## Usage

``` r
reg_binned(fit, nbins = NULL)
```

## Arguments

- fit:

  a fitted model

- nbins:

  number of bins (default sqrt(n) for n \>= 100, else 10)

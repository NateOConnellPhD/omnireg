# Quantile regression at several quantiles

Fits `reg(formula, data, family = quantile_family(tau))` for each tau
and returns the fits with a table of the coefficients and their
confidence intervals;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
draws each coefficient against tau (as quantreg's plot of summary.rqs)
with the least-squares estimate for reference.

## Usage

``` r
reg_quantiles(
  formula,
  data,
  taus = c(0.1, 0.25, 0.5, 0.75, 0.9),
  vcov = "nid",
  level = 0.95,
  ...
)
```

## Arguments

- formula, data:

  as in reg()

- taus:

  the quantiles

- vcov:

  standard errors: "nid", "iid", "ker" or "boot"

- level:

  confidence level

- ...:

  further arguments to reg()

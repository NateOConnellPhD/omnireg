# Trim and fill

Duval and Tweedie's (2000) nonparametric trim-and-fill analysis of a
meta-analysis without moderators: the number of studies missing on one
side of the funnel plot is estimated from the signed ranks of the
centered effects (`"L0"`, `"R0"` or `"Q0"`), the model (the same tau^2
estimator) is refitted without that many of the most extreme studies on
the other side until the count is stable, and the missing studies are
imputed as mirror images of the trimmed ones about the trimmed estimate.
The side defaults to the one indicated by Egger's test. The SE of the
count is Duval and Tweedie's; with `"R0"`, the test of no missing
studies has p = 2^-(R0 + 1).

## Usage

``` r
reg_trimfill(fit, side = NULL, estimator = c("L0", "R0", "Q0"), maxiter = 100)
```

## Arguments

- fit:

  a meta-analysis from `reg(yi ~ 1, data, family = meta_reg(~ vi))`

- side:

  "left" or "right" (side of the missing studies)

- estimator:

  "L0", "R0" or "Q0"

- maxiter:

  maximum iterations

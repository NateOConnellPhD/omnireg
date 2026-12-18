# Adjacent-category logit family

\`reg(y ~ x, data, family = acat())\` for an ordered response: log(P(Y =
k + 1) / P(Y = k)) = theta_k + x'beta, with one slope per predictor
(parallel = TRUE, as VGAM's acat(parallel = TRUE)) or one per logit.
Random effects enter every adjacent logit equally (scaled by the
category number on the baseline scale).

## Usage

``` r
acat(parallel = TRUE)
```

## Arguments

- parallel:

  one slope per predictor (TRUE) or one per adjacent logit (FALSE)

# Tidy coefficient table

Tidy coefficient table

## Usage

``` r
reg_tidy(fit, effects = c("fixed", "random", "all"), ...)
```

## Arguments

- fit:

  a model fitted by reg()

- effects:

  "fixed", "random" or "all"

- ...:

  passed to summary(): ddf, vcov, cluster, level

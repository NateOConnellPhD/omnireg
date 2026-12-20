# Numeric factor of positions for spatial and continuous-time covariance structures

Codes one or more coordinate vectors as a factor whose levels hold the
coordinates, "(x,y)", for use in
[`exp()`](https://rdrr.io/r/base/Log.html), `gau()`, `mat()` and `ou()`
random-effects terms, e.g. `reg(y ~ x + exp(0 + pos | g), d)` with
`d$pos <- numFactor(d$lon, d$lat)`.

## Usage

``` r
numFactor(x, ...)
```

## Arguments

- x, ...:

  coordinate vectors of equal length

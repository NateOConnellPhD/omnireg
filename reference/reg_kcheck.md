# Basis-dimension check for smooth terms

For each smooth: k' (its number of coefficients), its edf, the k-index
and a permutation p-value. The k-index compares the mean squared
difference of residuals between neighbouring covariate values with that
of all residuals; values well below 1 with small p-values suggest
pattern left in the residuals along that covariate, and that k may be
too low (Pya and Wood 2016). Neighbours are the ordered values for
one-variable smooths and the three nearest points (axes scaled by the
smooth's mean absolute gradient for tensor products) otherwise. As in
mgcv, the p-value is random.

## Usage

``` r
reg_kcheck(fit, subsample = 5000, nsim = 400, seed = NULL)
```

## Arguments

- fit:

  a model fitted by reg() with smooth terms

- subsample:

  rows used when there are more (a random subsample)

- nsim:

  permutations for the p-value

- seed:

  optional seed (the session's RNG state is restored afterwards)

## Value

a matrix with columns k', edf, k-index, p-value

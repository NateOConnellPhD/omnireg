# Equivalence and non-inferiority tests (TOST)

Two one-sided tests that an estimate lies within `bounds` (Schuirmann
1987): p = max of the two one-sided p-values, with the (1 - 2 alpha)
confidence interval. Works on the coefficients of a fit, on the
contrasts or means of effects(), or on any table with estimate,
std.error and df columns.

## Usage

``` r
reg_equivalence(fit, bounds, alpha = 0.05, which = c("contrasts", "means"))
```

## Arguments

- fit:

  a fit, an effects() result, or a data frame with estimate, std.error
  (and df)

- bounds:

  c(lower, upper) equivalence margins; a single value m means c(-m, m)

- alpha:

  significance level of each one-sided test

- which:

  for effects() results, "contrasts" (default) or "means"

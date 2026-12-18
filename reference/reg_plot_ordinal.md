# Stacked category probabilities

For ordinal (cumulative, continuation-ratio, adjacent-category) and
multinomial models: predicted category probabilities across a numeric
\`var\` (stacked areas) or across the levels of a factor (stacked bars),
with the other predictors at typical values; \`by\` adds facets.

## Usage

``` r
reg_plot_ordinal(fit, var, by = NULL, n = 100)
```

## Arguments

- fit:

  an ordinal or multinomial model

- var:

  the predictor on the x axis

- by:

  optional factor for facets

- n:

  grid size for numeric \`var\`

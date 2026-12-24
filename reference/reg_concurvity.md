# Concurvity of smooth terms

How far each smooth can be approximated by the rest of the model (Wood
2017, section 5.6.3; mgcv's concurvity): "worst" is the largest squared
cosine between the smooth's space and the space of the other terms,
"observed" the share of the fitted smooth that the other terms
reproduce, "estimate" a basis-weighted average in between. Values near 1
signal a problem.

## Usage

``` r
reg_concurvity(fit, full = TRUE)
```

## Arguments

- fit:

  a model fitted by reg() with smooth terms

- full:

  TRUE: each smooth against all other terms ("para" is the parametric
  part); FALSE: a matrix for each pair (list of three matrices: worst,
  observed, estimate)

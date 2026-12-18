# Survey design specification

Passed to \`reg(..., design = svy_design(...))\`. Sampling units by
stage (\`ids = ~ psu\` or \`~ psu + ssu\`, \`~ 1\` for none), strata
(\`~ stratum\`, one per stage at most), sampling weights, and finite
population corrections (population sizes or sampling fractions, one per
stage). \`nest = TRUE\` relabels PSUs within strata. \`lonely_psu\` sets
what a stratum with one PSU contributes (as options(survey.lonely.psu)).

## Usage

``` r
svy_design(
  ids = ~1,
  strata = NULL,
  weights = NULL,
  fpc = NULL,
  nest = FALSE,
  lonely_psu = c("fail", "adjust", "average", "remove", "certainty"),
  subset = NULL
)
```

## Arguments

- ids, strata, weights, fpc:

  one-sided formulas (or NULL)

- nest:

  relabel PSU ids within strata

- lonely_psu:

  "fail", "adjust", "average", "remove" or "certainty"

- subset:

  optional logical expression (evaluated in the data): a domain; the
  variance keeps every PSU
